// Draws raw float pixels. Stretch and colour are applied here, so changing them costs no upload.
override SRGB_TARGET: bool = false;

struct Tile {
    @location(0) rect: vec4f,   // left, bottom, right, top in clip space
    @location(1) size: vec2f,   // pixels in the tile
    @location(2) limits: vec2f, // black and white level
    @location(3) mode: vec4u,   // colour map, stretch, unused, unused
}

struct Fragment {
    @builtin(position) position: vec4f,
    @location(0) pixel: vec2f,
    @location(1) @interpolate(flat) size: vec2f,
    @location(2) @interpolate(flat) limits: vec2f,
    @location(3) @interpolate(flat) mode: vec4u,
}

@group(0) @binding(0) var pixels: texture_2d<f32>;

@vertex
fn vertex(@builtin(vertex_index) i: u32, tile: Tile) -> Fragment {
    let corner = vec2f(f32(i & 1u), f32(i >> 1u));
    var out: Fragment;
    out.position = vec4f(mix(tile.rect.xy, tile.rect.zw, corner), 0.0, 1.0);
    out.pixel = corner * tile.size;
    out.size = tile.size;
    out.limits = tile.limits;
    out.mode = tile.mode;
    return out;
}

fn is_masked(v: f32) -> bool {
    // Tests the bits, because shader compilers may assume that NaN never occurs.
    return (bitcast<u32>(v) & 0x7f800000u) == 0x7f800000u;
}

fn to_linear(c: vec3f) -> vec3f {
    return select(pow((c + 0.055) / 1.055, vec3f(2.4)), c / 12.92, c <= vec3f(0.04045));
}

@fragment
fn fragment(in: Fragment) -> @location(0) vec4f {
    let at = vec2u(clamp(in.pixel, vec2f(0.0), in.size - 1.0));
    let v = textureLoad(pixels, at, 0).r;
    var color: vec3f;
    if is_masked(v) {
        // Diagonal stripes, which no colour map can produce.
        let stripe = (u32(in.position.x + in.position.y) / 4u) % 2u;
        color = select(vec3f(0.30, 0.16, 0.36), vec3f(0.20, 0.11, 0.24), stripe == 0u);
    } else {
        let span = in.limits.y - in.limits.x;
        var t = 0.5;
        if abs(span) >= 1e-30 {
            t = clamp((v - in.limits.x) / span, 0.0, 1.0);
        }
        let diverging = in.mode.x >= 2u;
        if in.mode.y == 1u {
            if diverging {
                t = 0.5 + 0.5 * asinh(3.0 * (2.0 * t - 1.0)) / asinh(3.0);
            } else {
                t = asinh(10.0 * t) / asinh(10.0);
            }
        }
        if in.mode.x == 1u || in.mode.x == 3u { t = 1.0 - t; }
        if in.mode.x == 4u {
            // Blue for fainter than the reference, red for brighter, dark gray for no change.
            let s = abs(2.0 * t - 1.0);
            let middle = vec3f(0.13);
            let strong = select(vec3f(0.92, 0.38, 0.39), vec3f(0.20, 0.55, 0.93), t < 0.5);
            color = select(mix(strong, vec3f(1.0), (s - 0.7) / 0.3 * 0.75), mix(middle, strong, s / 0.7), s < 0.7);
        } else {
            color = vec3f(t);
        }
    }
    if SRGB_TARGET { color = to_linear(color); }
    return vec4f(color, 1.0);
}
