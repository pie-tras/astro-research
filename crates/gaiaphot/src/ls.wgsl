// Batched floating-mean Lomb-Scargle periodogram peak finder (WGSL compute shader).
//
// Each workgroup (256 threads) scans one star over frequencies `[start_freq, n_freq)` in
// blocks of 4 consecutive frequencies (`FINE = 4`). Coarse phase reduction uses wrapping
// 32-bit unsigned fixed-point turns (`phase0 + j * dphase4`), precomputed in f64 on CPU so
// multi-year baselines (|f * t| ~ 10,000 turns) keep full 24-bit f32 angle precision without
// requiring f64 hardware on the GPU. Each workgroup reduces to its top-4 `(idx, power)`
// candidates in shared memory so the full 100k-point periodogram never touches VRAM.

const WG: u32 = 256u;
const MAX_EPOCHS: u32 = 256u;
const TOP_K: u32 = 4u;
// 2*pi / 2^32 radians per fixed-point turn unit.
const TAU_OVER_2P32: f32 = 1.4629181e-9;
// Rejects exact evenly-spaced cadence aliases (det == 0 in exact math, ~1e-7 noise in f32).
// Very low frequencies (k < start_freq, where det can be ~1e-6) are evaluated in f64 on CPU.
const DET_MIN: f32 = 1e-6;
// Exact GLS power is bounded in [0, 1]; rejects any near-singular blowup.
const MAX_VALID_POWER: f32 = 1.05;

struct Star {
    epoch_offset: u32,
    n_epochs: u32,
    n_freq: u32,
    start_freq: u32,
}

struct Epoch {
    phase0: u32,
    dphase4: u32,
    dc: f32,
    ds: f32,
    w: f32,
    wy: f32,
}

struct Candidate {
    idx: u32,
    power: f32,
}

@group(0) @binding(0) var<storage, read> stars: array<Star>;
@group(0) @binding(1) var<storage, read> epochs: array<Epoch>;
@group(0) @binding(2) var<storage, read_write> out_peaks: array<Candidate>;

var<workgroup> sh_epochs: array<Epoch, 256>;
var<workgroup> sh_p: array<vec4<f32>, 256>;
var<workgroup> sh_i: array<vec4<u32>, 256>;

fn push_cand(p: f32, idx: u32, bp: ptr<function, vec4<f32>>, bi: ptr<function, vec4<u32>>) {
    if (!(p > (*bp).w)) {
        return;
    }
    if (p > (*bp).x) {
        *bp = vec4<f32>(p, (*bp).x, (*bp).y, (*bp).z);
        *bi = vec4<u32>(idx, (*bi).x, (*bi).y, (*bi).z);
    } else if (p > (*bp).y) {
        *bp = vec4<f32>((*bp).x, p, (*bp).y, (*bp).z);
        *bi = vec4<u32>((*bi).x, idx, (*bi).y, (*bi).z);
    } else if (p > (*bp).z) {
        *bp = vec4<f32>((*bp).x, (*bp).y, p, (*bp).z);
        *bi = vec4<u32>((*bi).x, (*bi).y, idx, (*bi).z);
    } else {
        (*bp).w = p;
        (*bi).w = idx;
    }
}

@compute @workgroup_size(256)
fn main(
    @builtin(workgroup_id) wid: vec3<u32>,
    @builtin(local_invocation_id) lid: vec3<u32>,
) {
    let tid = lid.x;
    let star = stars[wid.x];
    let n_epochs = min(star.n_epochs, MAX_EPOCHS);
    let n_freq = star.n_freq;

    if (tid < n_epochs) {
        sh_epochs[tid] = epochs[star.epoch_offset + tid];
    }
    workgroupBarrier();

    let start_block = star.start_freq >> 2u;
    let n_blocks = (n_freq + 3u) >> 2u;
    var bp = vec4<f32>(-1.0, -1.0, -1.0, -1.0);
    var bi = vec4<u32>(0xffffffffu, 0xffffffffu, 0xffffffffu, 0xffffffffu);

    for (var j = start_block + tid; j < n_blocks; j += WG) {
        var yc = vec4<f32>(0.0);
        var ys = vec4<f32>(0.0);
        var cm = vec4<f32>(0.0);
        var sm = vec4<f32>(0.0);
        var cc = vec4<f32>(0.0);
        var cs = vec4<f32>(0.0);

        for (var e = 0u; e < n_epochs; e += 1u) {
            let ep = sh_epochs[e];
            let angle = f32(bitcast<i32>(ep.phase0 + j * ep.dphase4)) * TAU_OVER_2P32;
            let c0 = cos(angle);
            let s0 = sin(angle);
            let dc = ep.dc;
            let ds = ep.ds;
            let c1 = fma(c0, dc, -(s0 * ds));
            let s1 = fma(s0, dc, c0 * ds);
            let c2 = fma(c1, dc, -(s1 * ds));
            let s2 = fma(s1, dc, c1 * ds);
            let c3 = fma(c2, dc, -(s2 * ds));
            let s3 = fma(s2, dc, c2 * ds);

            let cv = vec4<f32>(c0, c1, c2, c3);
            let sv = vec4<f32>(s0, s1, s2, s3);
            let w = ep.w;
            let v = ep.wy;
            let wc = w * cv;
            yc = fma(vec4<f32>(v), cv, yc);
            ys = fma(vec4<f32>(v), sv, ys);
            cm += wc;
            sm = fma(vec4<f32>(w), sv, sm);
            cc = fma(wc, cv, cc);
            cs = fma(wc, sv, cs);
        }

        let ccv = cc - cm * cm;
        let ssv = (vec4<f32>(1.0) - cc) - sm * sm;
        let csv = cs - cm * sm;
        let det = ccv * ssv - csv * csv;
        let num = ssv * yc * yc + ccv * ys * ys - 2.0 * csv * yc * ys;
        let safe_det = max(det, vec4<f32>(DET_MIN));
        let p = select(vec4<f32>(0.0), num / safe_det, det > vec4<f32>(DET_MIN));

        let k0 = j << 2u;
        if (k0 < n_freq && p.x <= MAX_VALID_POWER) {
            push_cand(p.x, k0, &bp, &bi);
        }
        if (k0 + 1u < n_freq && p.y <= MAX_VALID_POWER) {
            push_cand(p.y, k0 + 1u, &bp, &bi);
        }
        if (k0 + 2u < n_freq && p.z <= MAX_VALID_POWER) {
            push_cand(p.z, k0 + 2u, &bp, &bi);
        }
        if (k0 + 3u < n_freq && p.w <= MAX_VALID_POWER) {
            push_cand(p.w, k0 + 3u, &bp, &bi);
        }
    }

    sh_p[tid] = bp;
    sh_i[tid] = bi;
    workgroupBarrier();

    for (var stride = WG >> 1u; stride > 0u; stride >>= 1u) {
        if (tid < stride) {
            var ap = sh_p[tid];
            var ai = sh_i[tid];
            let op = sh_p[tid + stride];
            let oi = sh_i[tid + stride];
            push_cand(op.x, oi.x, &ap, &ai);
            push_cand(op.y, oi.y, &ap, &ai);
            push_cand(op.z, oi.z, &ap, &ai);
            push_cand(op.w, oi.w, &ap, &ai);
            sh_p[tid] = ap;
            sh_i[tid] = ai;
        }
        workgroupBarrier();
    }

    if (tid == 0u) {
        let base = wid.x * TOP_K;
        let fp = sh_p[0];
        let fi = sh_i[0];
        out_peaks[base + 0u] = Candidate(fi.x, fp.x);
        out_peaks[base + 1u] = Candidate(fi.y, fp.y);
        out_peaks[base + 2u] = Candidate(fi.z, fp.z);
        out_peaks[base + 3u] = Candidate(fi.w, fp.w);
    }
}
