//! Per-source summary of many light curves at once.

use crate::clip::sigma_clipped_stats;
use crate::ls::{self, Grid, Peak, Prepared};
use crate::mag::flux_to_mag;
use rayon::prelude::*;

#[derive(Clone, Copy, Debug)]
pub struct Options {
    pub zero_point: f64,
    pub sigma: f64,
    pub maxiters: usize,
    /// Highest trial frequency in cycles per day. Zero skips the period search.
    pub fmax: f64,
    pub samples_per_peak: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct Summary {
    /// Epochs with a positive flux, a positive error and a finite time.
    pub n: usize,
    /// Inverse-variance weighted mean magnitude and its error.
    pub mean_mag: f64,
    pub mean_mag_err: f64,
    pub clipped: crate::clip::Clipped,
    /// Chi-squared per degree of freedom about the weighted mean; far above 1 means variable.
    pub chi2_red: f64,
    /// Highest Lomb-Scargle peak. NaN with fewer than five usable epochs.
    pub peak: Peak,
}

#[derive(Default)]
struct Scratch {
    t: Vec<f64>,
    f: Vec<f64>,
    e: Vec<f64>,
    m: Vec<f64>,
    me: Vec<f64>,
    sort: Vec<f64>,
    power: Vec<f64>,
    prepared: Prepared,
    ls: ls::Workspace,
}

/// Source `i` is the epochs `offsets[i]..offsets[i + 1]`.
pub fn summarize(time: &[f64], flux: &[f64], err: &[f64], offsets: &[usize], opt: Options) -> Vec<Summary> {
    assert!(time.len() == flux.len() && time.len() == err.len());
    let n = offsets.len().saturating_sub(1);
    (0..n)
        .into_par_iter()
        .map_init(Scratch::default, |s, i| {
            let r = offsets[i]..offsets[i + 1];
            one(&time[r.clone()], &flux[r.clone()], &err[r], opt, s)
        })
        .collect()
}

fn base_stats(time: &[f64], flux: &[f64], err: &[f64], opt: Options, s: &mut Scratch) -> Summary {
    s.t.clear();
    s.f.clear();
    s.e.clear();
    for ((&t, &f), &e) in time.iter().zip(flux).zip(err) {
        if t.is_finite() && f.is_finite() && f > 0.0 && e.is_finite() && e > 0.0 {
            s.t.push(t);
            s.f.push(f);
            s.e.push(e);
        }
    }
    let n = s.t.len();
    s.m.resize(n, 0.0);
    s.me.resize(n, 0.0);
    flux_to_mag(&s.f, &s.e, opt.zero_point, &mut s.m, &mut s.me);
    let (mut sw, mut swm) = (0.0, 0.0);
    for (m, e) in s.m.iter().zip(&s.me) {
        sw += 1.0 / (e * e);
        swm += m / (e * e);
    }
    let mean = swm / sw;
    let chi2: f64 = s.m.iter().zip(&s.me).map(|(m, e)| ((m - mean) / e).powi(2)).sum();
    let clipped = sigma_clipped_stats(&s.m, opt.sigma, opt.maxiters, &mut s.sort);
    Summary {
        n,
        mean_mag: mean,
        mean_mag_err: if n > 0 { sw.sqrt().recip() } else { f64::NAN },
        clipped,
        chi2_red: if n > 1 { chi2 / (n - 1) as f64 } else { f64::NAN },
        peak: Peak { freq: f64::NAN, power: f64::NAN, fap: f64::NAN },
    }
}

fn one(time: &[f64], flux: &[f64], err: &[f64], opt: Options, s: &mut Scratch) -> Summary {
    let mut summary = base_stats(time, flux, err, opt, s);
    if summary.n >= 5 && opt.fmax > 0.0 {
        let grid = Grid::auto(&s.t, opt.samples_per_peak, opt.fmax);
        if grid.n > 0 {
            s.power.resize(grid.n, 0.0);
            s.prepared.fill(&s.t, &s.m, &s.me);
            ls::power_into(&s.prepared, grid, &mut s.ls, &mut s.power);
            summary.peak = ls::best_peak(&s.t, &s.me, grid, &s.power);
        }
    }
    summary
}

/// Like [`summarize`], offloading eligible Lomb-Scargle period searches to `gpu` when provided
/// while dense high-epoch stars (`n > ls_gpu::MAX_EPOCHS`) run concurrently on the CPU pool.
#[cfg(feature = "gpu")]
pub fn try_summarize_with_gpu(
    time: &[f64],
    flux: &[f64],
    err: &[f64],
    offsets: &[usize],
    opt: Options,
    gpu: Option<&crate::ls_gpu::GpuLs>,
) -> anyhow::Result<Vec<Summary>> {
    use crate::ls_gpu::{self, BATCH_STARS, GpuEpoch, GpuStar, MAX_EPOCHS, TOP_K};

    assert!(time.len() == flux.len() && time.len() == err.len());
    let Some(gpu) = gpu else {
        return Ok(summarize(time, flux, err, offsets, opt));
    };
    let n_stars = offsets.len().saturating_sub(1);
    if n_stars == 0 || opt.fmax <= 0.0 {
        return Ok(summarize(time, flux, err, offsets, opt));
    }

    const SUPER_CHUNK: usize = BATCH_STARS * 4;
    let low_exact = ls_gpu::low_freq_exact(opt.samples_per_peak);
    let mut out = Vec::with_capacity(n_stars);

    struct GpuJob {
        local_idx: usize,
        t: Vec<f64>,
        me: Vec<f64>,
        prepared: Prepared,
        grid: Grid,
        start_freq: usize,
        epochs: Vec<GpuEpoch>,
    }

    struct CpuJob {
        local_idx: usize,
        t: Vec<f64>,
        me: Vec<f64>,
        prepared: Prepared,
        grid: Grid,
    }

    enum PreparedStar {
        Done(Summary),
        Gpu(Summary, GpuJob),
        Cpu(Summary, CpuJob),
    }

    for chunk_start in (0..n_stars).step_by(SUPER_CHUNK) {
        let chunk_end = (chunk_start + SUPER_CHUNK).min(n_stars);
        let chunk_len = chunk_end - chunk_start;

        let prepared: Vec<PreparedStar> = (0..chunk_len)
            .into_par_iter()
            .map_init(Scratch::default, |s, local_idx| {
                let i = chunk_start + local_idx;
                let r = offsets[i]..offsets[i + 1];
                let summary = base_stats(&time[r.clone()], &flux[r.clone()], &err[r], opt, s);
                if summary.n < 5 {
                    return PreparedStar::Done(summary);
                }
                let grid = Grid::auto(&s.t, opt.samples_per_peak, opt.fmax);
                if grid.n == 0 {
                    return PreparedStar::Done(summary);
                }
                let p = Prepared::new(&s.t, &s.m, &s.me);
                if summary.n <= MAX_EPOCHS && grid.n > low_exact && grid.n <= (u32::MAX - 3) as usize && p.yy > 1e-20 && p.yy.is_finite() {
                    let mut epochs = Vec::with_capacity(summary.n);
                    ls_gpu::pack_epochs(&p, grid, &mut epochs);
                    PreparedStar::Gpu(
                        summary,
                        GpuJob { local_idx, t: s.t.clone(), me: s.me.clone(), prepared: p, grid, start_freq: low_exact, epochs },
                    )
                } else {
                    PreparedStar::Cpu(summary, CpuJob { local_idx, t: s.t.clone(), me: s.me.clone(), prepared: p, grid })
                }
            })
            .collect();

        let mut chunk_summaries = Vec::with_capacity(chunk_len);
        let mut gpu_jobs = Vec::new();
        let mut cpu_jobs = Vec::new();
        for item in prepared {
            match item {
                PreparedStar::Done(s) => chunk_summaries.push(s),
                PreparedStar::Gpu(s, job) => {
                    chunk_summaries.push(s);
                    gpu_jobs.push(job);
                }
                PreparedStar::Cpu(s, job) => {
                    chunk_summaries.push(s);
                    cpu_jobs.push(job);
                }
            }
        }

        // Group stars with similar compute cost so adjacent GPU workgroups finish together.
        gpu_jobs.sort_unstable_by_key(|j| j.epochs.len() * j.grid.n);

        // Run GPU batches on a dedicated OS thread (never tying up a Rayon worker while waiting on GPU)
        // while the Rayon pool processes dense/fallback CPU stars concurrently.
        let (gpu_res, cpu_peaks) = std::thread::scope(|scope| {
            let gpu_handle = scope.spawn(|| -> anyhow::Result<Vec<[u32; TOP_K]>> {
                let mut all_cands = Vec::with_capacity(gpu_jobs.len());
                let mut batch_stars = Vec::with_capacity(BATCH_STARS);
                let mut batch_epochs = Vec::with_capacity(BATCH_STARS * 64);
                for batch in gpu_jobs.chunks(BATCH_STARS) {
                    batch_stars.clear();
                    batch_epochs.clear();
                    for job in batch {
                        let epoch_offset = batch_epochs.len() as u32;
                        batch_epochs.extend_from_slice(&job.epochs);
                        batch_stars.push(GpuStar {
                            epoch_offset,
                            n_epochs: job.epochs.len() as u32,
                            n_freq: job.grid.n as u32,
                            start_freq: job.start_freq as u32,
                        });
                    }
                    all_cands.extend(gpu.scan_batch(&batch_stars, &batch_epochs)?);
                }
                Ok(all_cands)
            });

            let cpu_peaks: Vec<(usize, Peak)> = cpu_jobs
                .par_iter()
                .map_init(
                    || (ls::Workspace::default(), Vec::<f64>::new()),
                    |(ws, power), job| {
                        power.resize(job.grid.n, 0.0);
                        ls::power_into(&job.prepared, job.grid, ws, power);
                        (job.local_idx, ls::best_peak(&job.t, &job.me, job.grid, power))
                    },
                )
                .collect();

            let gpu_res = gpu_handle.join().expect("gpu worker thread panicked");
            (gpu_res, cpu_peaks)
        });

        let cands = gpu_res?;
        let gpu_peaks: Vec<(usize, Peak)> = gpu_jobs
            .par_iter()
            .zip(&cands)
            .map(|(job, &c)| {
                let peak = ls_gpu::GpuLs::refine_peak(&job.t, &job.me, &job.prepared, job.grid, job.start_freq, c);
                (job.local_idx, peak)
            })
            .collect();

        for (idx, peak) in cpu_peaks {
            chunk_summaries[idx].peak = peak;
        }
        for (idx, peak) in gpu_peaks {
            chunk_summaries[idx].peak = peak;
        }
        out.extend(chunk_summaries);
    }

    Ok(out)
}
