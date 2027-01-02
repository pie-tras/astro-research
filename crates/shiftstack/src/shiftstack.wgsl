// KBMOD-style shift-and-stack compute shader with in-shader deferred top-K trimming
// (trim_top_k <= 2) and optional sigma clipping.
//
// Deferred eviction keeps the current top-K positive epochs outside the running sum
// so extreme cosmic rays never cause f32 catastrophic cancellation.

struct Params {
    nx: u32,
    ny: u32,
    n_epochs: u32,
    n_vel: u32,
    vel_offset: u32,
    min_epochs: u32,
    trim_top_k: u32,
    use_bilinear: u32,
    clip_sigma: f32,
    vx_steps: u32,
    _pad0: u32,
    _pad1: u32,
}

struct PixelBest {
    snr: f32,
    flux: f32,
    flux_err: f32,
    vx_idx: u32,
    vy_idx: u32,
    n_epochs: u32,
    snr_untrimmed: f32,
    n_trimmed: u32,
}

@group(0) @binding(0) var<uniform> params: Params;
@group(0) @binding(1) var<storage, read> frames_psi_phi: array<vec2<f32>>;
@group(0) @binding(2) var<storage, read> epochs: array<vec4<f32>>;
@group(0) @binding(3) var<storage, read> velocities: array<vec2<f32>>;
@group(0) @binding(4) var<storage, read_write> best_out: array<PixelBest>;

fn sample_frame(frame_idx: u32, xk: f32, yk: f32) -> vec2<f32> {
    let nx = params.nx;
    let ny = params.ny;
    let base = frame_idx * nx * ny;
    if (params.use_bilinear == 0u) {
        let ix = i32(floor(xk + 0.5));
        let iy = i32(floor(yk + 0.5));
        if (ix < 0 || ix >= i32(nx) || iy < 0 || iy >= i32(ny)) {
            return vec2<f32>(0.0, 0.0);
        }
        return frames_psi_phi[base + u32(iy) * nx + u32(ix)];
    }

    let max_x = f32(nx - 1u);
    let max_y = f32(ny - 1u);
    if (xk < 0.0 || xk > max_x || yk < 0.0 || yk > max_y) {
        return vec2<f32>(0.0, 0.0);
    }
    let x0 = u32(floor(xk));
    let y0 = u32(floor(yk));
    let x1 = min(x0 + 1u, nx - 1u);
    let y1 = min(y0 + 1u, ny - 1u);
    let fx = xk - f32(x0);
    let fy = yk - f32(y0);
    let w00 = (1.0 - fx) * (1.0 - fy);
    let w10 = fx * (1.0 - fy);
    let w01 = (1.0 - fx) * fy;
    let w11 = fx * fy;
    let p00 = frames_psi_phi[base + y0 * nx + x0];
    let p10 = frames_psi_phi[base + y0 * nx + x1];
    let p01 = frames_psi_phi[base + y1 * nx + x0];
    let p11 = frames_psi_phi[base + y1 * nx + x1];
    return w00 * p00 + w10 * p10 + w01 * p01 + w11 * p11;
}

@compute @workgroup_size(8, 8, 1)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    let x = gid.x;
    let y = gid.y;
    if (x >= params.nx || y >= params.ny) {
        return;
    }

    let pix_idx = y * params.nx + x;
    let x0 = f32(x);
    let y0 = f32(y);

    var best = PixelBest(0.0, 0.0, 0.0, 0u, 0u, 0u, 0.0, 0u);
    var has_best = false;
    if (params.vel_offset > 0u) {
        let prev = best_out[pix_idx];
        if (prev.n_epochs >= params.min_epochs) {
            best = prev;
            has_best = true;
        }
    }

    let clip_on = params.clip_sigma > 0.0;
    let trim_k = params.trim_top_k;

    for (var vi = 0u; vi < params.n_vel; vi += 1u) {
        let vel = velocities[vi];
        let vx = vel.x;
        let vy = vel.y;

        var raw_psi = 0.0;
        var raw_phi = 0.0;
        var raw_n = 0u;

        var sum_psi = 0.0;
        var sum_phi = 0.0;
        var kept_n = 0u;

        var t0_s = 0.0;
        var t0_psi = 0.0;
        var t0_phi = 0.0;
        var t0_has = false;

        var t1_s = 0.0;
        var t1_psi = 0.0;
        var t1_phi = 0.0;
        var t1_has = false;

        for (var e = 0u; e < params.n_epochs; e += 1u) {
            let ep = epochs[e];
            let xk = x0 + vx * ep.x + ep.y;
            let yk = y0 + vy * ep.x + ep.z;
            let sp = sample_frame(e, xk, yk);
            let psi = sp.x;
            let phi = sp.y;
            if (!(phi > 0.0)) {
                continue;
            }
            let s = psi * inverseSqrt(phi);

            raw_psi += psi;
            raw_phi += phi;
            raw_n += 1u;

            if (trim_k == 0u) {
                if (!clip_on || abs(s) <= params.clip_sigma) {
                    sum_psi += psi;
                    sum_phi += phi;
                    kept_n += 1u;
                }
            } else if (trim_k == 1u) {
                if (s > t0_s) {
                    if (t0_has && (!clip_on || abs(t0_s) <= params.clip_sigma)) {
                        sum_psi += t0_psi;
                        sum_phi += t0_phi;
                        kept_n += 1u;
                    }
                    t0_s = s;
                    t0_psi = psi;
                    t0_phi = phi;
                    t0_has = true;
                } else if (!clip_on || abs(s) <= params.clip_sigma) {
                    sum_psi += psi;
                    sum_phi += phi;
                    kept_n += 1u;
                }
            } else {
                // trim_k == 2u
                if (s > t0_s) {
                    if (t1_has && (!clip_on || abs(t1_s) <= params.clip_sigma)) {
                        sum_psi += t1_psi;
                        sum_phi += t1_phi;
                        kept_n += 1u;
                    }
                    t1_s = t0_s;
                    t1_psi = t0_psi;
                    t1_phi = t0_phi;
                    t1_has = t0_has;
                    t0_s = s;
                    t0_psi = psi;
                    t0_phi = phi;
                    t0_has = true;
                } else if (s > t1_s) {
                    if (t1_has && (!clip_on || abs(t1_s) <= params.clip_sigma)) {
                        sum_psi += t1_psi;
                        sum_phi += t1_phi;
                        kept_n += 1u;
                    }
                    t1_s = s;
                    t1_psi = psi;
                    t1_phi = phi;
                    t1_has = true;
                } else if (!clip_on || abs(s) <= params.clip_sigma) {
                    sum_psi += psi;
                    sum_phi += phi;
                    kept_n += 1u;
                }
            }
        }

        if (kept_n >= params.min_epochs && sum_phi > 0.0) {
            let inv_sqrt_phi = inverseSqrt(sum_phi);
            let snr = sum_psi * inv_sqrt_phi;
            if (!has_best || snr > best.snr) {
                let global_v = params.vel_offset + vi;
                let snr_raw = select(0.0, raw_psi * inverseSqrt(raw_phi), raw_phi > 0.0);
                best = PixelBest(
                    snr,
                    sum_psi / sum_phi,
                    inv_sqrt_phi,
                    global_v % params.vx_steps,
                    global_v / params.vx_steps,
                    kept_n,
                    snr_raw,
                    raw_n - kept_n,
                );
                has_best = true;
            }
        }
    }

    best_out[pix_idx] = best;
}
