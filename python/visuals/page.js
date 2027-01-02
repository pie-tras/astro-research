// Interactive 3D solar system and night sky maps, object picker, images, and flow steps. Data comes from finding.js and sky.js.
{
const F = window.FINDING, SKY = window.SKY, S = F.scene, $ = id => document.getElementById(id);
const FIND = '#ff7a52', KNOWN = '#5fa8e8', INK = '#f2f1ec', SOFT = '#a5a8b0', ECLIPTIC = '#d6c182';
const FONT = '"Schibsted Grotesk",system-ui,sans-serif';
const el = (tag, text, cls) => { const e = document.createElement(tag); if (text) e.textContent = text; if (cls) e.className = cls; return e; };
const rad = Math.PI / 180, clamp = (v, lo, hi) => Math.min(hi, Math.max(lo, v));
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const norm = v => { const n = Math.hypot(v[0], v[1], v[2]) || 1; return [v[0] / n, v[1] / n, v[2] / n]; };
const unit = (ra, dec) => [Math.cos(dec * rad) * Math.cos(ra * rad), Math.cos(dec * rad) * Math.sin(ra * rad), Math.sin(dec * rad)];
const lerpAngle = (a, b, t) => a + (((b - a) % 360 + 540) % 360 - 180) * t;
const TILT = 23.4392911 * rad, COS_T = Math.cos(TILT), SIN_T = Math.sin(TILT);
const eqToEcl = u => [u[0], u[1] * COS_T + u[2] * SIN_T, u[2] * COS_T - u[1] * SIN_T];

const PLANET_STYLE = {
  Earth: { color: '#5ca9ff', r: 4.4, label: 'Earth / Roman', halo: 'rgba(92,169,255,0.28)' },
  Jupiter: { color: '#d9b382', r: 5.0, label: 'Jupiter' },
  Saturn: { color: '#ead292', r: 4.5, label: 'Saturn', ring: true },
  Uranus: { color: '#7dd4e8', r: 4.0, label: 'Uranus' },
  Neptune: { color: '#4d7ef2', r: 4.3, label: 'Neptune' },
};

// Precompute sky geometry once at load: real stars in equatorial and ecliptic frames, Milky Way, ecliptic, and Magellanic Clouds.
const skyStars = (SKY.stars || []).map(([ra, dec, mag]) => [unit(ra, dec), mag]);
const eclStars = skyStars.map(([u, mag]) => [eqToEcl(u), mag]);
const skyConstellations = (SKY.constellations || []).map(x => ({
  name: x.name, at: unit(x.at[0], x.at[1]),
  lines: x.lines.map(l => l.map(p => unit(p[0], p[1]))),
}));
const eclipticRing = Array.from({ length: 121 }, (_, i) => {
  const a = i * 3 * rad;
  return [Math.cos(a), Math.sin(a) * COS_T, Math.sin(a) * SIN_T];
});
// IAU J2000 North Galactic Pole: RA 192.85948 deg, Dec +27.12825 deg.
const ngp = unit(192.85948, 27.12825);
const galU = norm(cross([0, 0, 1], ngp)), galV = cross(ngp, galU);
const milkyWayRing = Array.from({ length: 181 }, (_, i) => {
  const a = i * 2 * rad, ca = Math.cos(a), sa = Math.sin(a);
  return [galU[0] * ca + galV[0] * sa, galU[1] * ca + galV[1] * sa, galU[2] * ca + galV[2] * sa];
});
function skyEllipse(raDeg, decDeg, semiA, semiB, paDeg, n = 48) {
  const u0 = unit(raDeg, decDeg);
  const east = norm([-Math.sin(raDeg * rad), Math.cos(raDeg * rad), 0]);
  const north = cross(u0, east);
  const pa = paDeg * rad, cp = Math.cos(pa), sp = Math.sin(pa);
  const e1 = [north[0] * cp + east[0] * sp, north[1] * cp + east[1] * sp, north[2] * cp + east[2] * sp];
  const e2 = [-north[0] * sp + east[0] * cp, -north[1] * sp + east[1] * cp, -north[2] * sp + east[2] * cp];
  const a = semiA * rad, b = semiB * rad;
  return Array.from({ length: n + 1 }, (_, i) => {
    const t = i / n * Math.PI * 2, ca = Math.cos(t) * a, sb = Math.sin(t) * b;
    return norm([u0[0] + e1[0] * ca + e2[0] * sb, u0[1] + e1[1] * ca + e2[1] * sb, u0[2] + e1[2] * ca + e2[2] * sb]);
  });
}
const CLOUDS = [
  { name: 'Large Magellanic Cloud', short: 'LMC', ra: 80.894, dec: -69.756, a: 5.2, b: 4.1, pa: 170 },
  { name: 'Small Magellanic Cloud', short: 'SMC', ra: 13.158, dec: -72.800, a: 2.6, b: 1.6, pa: 45 },
].map(m => ({
  ...m, center: unit(m.ra, m.dec),
  outer: skyEllipse(m.ra, m.dec, m.a, m.b, m.pa, 56),
  inner: skyEllipse(m.ra, m.dec, m.a * 0.54, m.b * 0.48, m.pa, 40),
}));

const canvas = $('view'), c = canvas.getContext('2d'), stage = $('stage'), viewerCard = $('viewer-card');
const motionQuery = matchMedia('(prefers-reduced-motion: reduce)');
let still = motionQuery.matches;
motionQuery.addEventListener?.('change', e => { still = e.matches; if (still) turning = false; });

const withOrbit = S.objects.filter(o => o.orbit);
const farVec = S.planets ? S.objects.reduce((a, o) => [a[0] + o.at[0], a[1] + o.at[1]], [0, 0]) : [1, 0];
const startAz = Math.atan2(farVec[1], farVec[0]) / rad - 74;
const centerU = unit(S.center[0], S.center[1]);
const objMaxAngDeg = S.objects.reduce((m, o) => Math.max(m, Math.acos(clamp(dot(unit(o.ra, o.dec), centerU), -1, 1)) / rad), 0);
const fieldMaxAngDeg = (S.field || []).reduce((m, seg) => seg.reduce((mm, p) => Math.max(mm, Math.acos(clamp(dot(unit(p[0], p[1]), centerU), -1, 1)) / rad), m), 0);
const skySpanDeg = Math.max(objMaxAngDeg, fieldMaxAngDeg * 0.92);

let chosen = F.lead, mode = S.planets ? 'solar' : 'sky', solarTarget = 'sun', skyPreset = 'field';
let turning = !still && mode === 'solar', playing = false, years = 0, hovered = null, hits = [], W = 800, H = 480;
let cam3d = { a: startAz, h: 24, s: 0.012, pivot: [0, 0, 0], orbitMix: 0 };
let camSky = { a: S.center[0], h: S.center[1], z: 1.2 };
let anim = null, legendKey = '';

// Populate header summary, key-facts strip, links, and section titles.
$('summary').textContent = F.summary;
for (const x of F.links || []) { const a = el('a', x.text); a.href = x.url; $('links').append(a); }
$('how').textContent = F.flow_title;
{
  const kf = $('keyfacts'), n = S.objects.length;
  const addFact = (text, dotFlag) => { const s = el('span'); if (dotFlag) s.append(el('span', '', 'dot')); s.append(text); kf.append(s); };
  if (S.planets) {
    addFact(`${n} ${n === 1 ? 'distant body' : 'distant bodies'}`, true);
    const aus = S.objects.map(o => o.au).filter(Number.isFinite);
    if (aus.length) {
      const lo = Math.min(...aus), hi = Math.max(...aus);
      addFact(hi - lo > 0.5 ? `${lo.toFixed(0)}–${hi.toFixed(0)} au` : `${lo.toFixed(1)} au`);
    }
    if (withOrbit.length) addFact(`${withOrbit.length} with ${withOrbit.length === 1 ? 'orbit' : 'orbits'}`);
    addFact(`Constellation ${S.place}`);
  } else {
    addFact(`${n} ${n === 1 ? 'variable star' : 'variable stars'}`, true);
    addFact(`Constellation ${S.place}`);
    if (Math.acos(clamp(dot(centerU, CLOUDS[0].center), -1, 1)) / rad < 9) addFact('Large Magellanic Cloud');
  }
}

// Keep the "When taken" jump link visible if and only if #observed is visible (observatory.js runs after page.js).
const syncObservedJump = () => { const obs = $('observed'), j = $('jump-observed'); if (obs && j) j.hidden = obs.hidden; };
if ($('observed')) new MutationObserver(syncObservedJump).observe($('observed'), { attributes: true, attributeFilter: ['hidden'] });
syncObservedJump();
addEventListener('DOMContentLoaded', syncObservedJump);

if (!S.planets) { $('solar').remove(); $('sun-view').remove(); }
if (!withOrbit.length) $('orbits').remove();
else if (withOrbit.length > 1) $('orbits').textContent = 'Whole orbits';
if (S.objects.length < 2) $('stage-step').hidden = true;
if (!document.fullscreenEnabled) $('full').hidden = true;

// Orbit mechanics (Kepler two-body around the Sun for shape visualization).
function along([a, e, i, node, peri, mean], after) {
  const m = ((mean + after * 360 / a ** 1.5) % 360 + 360) % 360 * rad;
  let x = m + e * Math.sin(m);
  for (let n = 0; n < 30; n++) x -= (x - e * Math.sin(x) - m) / (1 - e * Math.cos(x));
  const p = a * (Math.cos(x) - e), q = a * Math.sqrt(1 - e * e) * Math.sin(x), w = peri * rad, o = node * rad, t = i * rad;
  const u = p * Math.cos(w) - q * Math.sin(w), s = p * Math.sin(w) + q * Math.cos(w);
  return [u * Math.cos(o) - s * Math.sin(o) * Math.cos(t), u * Math.sin(o) + s * Math.cos(o) * Math.cos(t), s * Math.sin(t)];
}
const cycle = o => o.elements ? o.elements[0] ** 1.5 : 1;
function extent(o) {
  const mid = [0, 1, 2].map(i => { const x = o.orbit.map(p => p[i]); return (Math.min(...x) + Math.max(...x)) / 2; });
  return [mid, Math.max(...o.orbit.map(p => Math.hypot(p[0] - mid[0], p[1] - mid[1], p[2] - mid[2])))];
}

// 3D camera basis and exact auto-fit helpers so objects are never clipped on 1400px or 390px viewports.
function basis3D(aDeg, hDeg) {
  const a = aDeg * rad, h = hDeg * rad;
  const right = [-Math.sin(a), Math.cos(a), 0];
  const back = [Math.cos(h) * Math.cos(a), Math.cos(h) * Math.sin(a), Math.sin(h)];
  const up = [-Math.sin(h) * Math.cos(a), -Math.sin(h) * Math.sin(a), Math.cos(h)];
  return { right, back, up };
}
function fitScale3D(pts, pivot, aDeg, hDeg, padX = 0.13, padY = 0.16) {
  const { right, back, up } = basis3D(aDeg, hDeg);
  const w = W || 800, h = H || 480, m = Math.min(w, h);
  let maxR = 8;
  for (const g of pts) maxR = Math.max(maxR, Math.hypot(g[0] - pivot[0], g[1] - pivot[1], g[2] - pivot[2]));
  const eye = Math.max(160, maxR * 4.2);
  let maxU = 4, maxV = 4;
  for (const g of pts) {
    const p = [g[0] - pivot[0], g[1] - pivot[1], g[2] - pivot[2]];
    const d = dot(p, back), z = eye / Math.max(eye * 0.15, eye - d);
    maxU = Math.max(maxU, Math.abs(dot(p, right) * z));
    maxV = Math.max(maxV, Math.abs(dot(p, up) * z));
  }
  const k = Math.min((w * (0.5 - padX)) / maxU, (h * (0.5 - padY)) / maxV);
  return clamp(k / m, 0.0009, 0.12);
}
function sunOverviewTarget() {
  const pts = [[0, 0, 0]];
  for (let i = 0; i < 24; i++) { const t = i / 24 * Math.PI * 2; pts.push([31 * Math.cos(t), 31 * Math.sin(t), 0]); }
  let zSum = 0;
  for (const o of S.objects) {
    zSum += o.at[2];
    pts.push(o.at, [o.at[0], o.at[1], 0]);
    if (o.near) pts.push(o.near);
    if (o.far) pts.push(o.far);
  }
  const avgZ = S.objects.length ? zSum / S.objects.length : 0;
  const pivot = [0, 0, avgZ * 0.45];
  const a = startAz, h = 21;
  return { a, h, s: fitScale3D(pts, pivot, a, h, 0.13, 0.17), pivot, orbitMix: 0 };
}
function focusSolarTarget(o, keepAngle) {
  const phi = Math.atan2(o.at[1], o.at[0]) / rad;
  let a = keepAngle ? cam3d.a : phi - 70;
  // Avoid looking nearly straight down the sightline so the error bar and vertical drop-line stay clearly readable.
  if (Math.abs(Math.sin((a - phi) * rad)) < 0.34) a = phi - 70;
  const h = keepAngle ? clamp(cam3d.h, 14, 48) : 24;
  const pad = Math.max(11, Math.abs(o.at[2]) * 0.85, (o.err || 0) * 4.5);
  const pts = [
    o.at, [o.at[0], o.at[1], 0],
    [o.at[0] + pad, o.at[1], o.at[2]], [o.at[0] - pad, o.at[1], o.at[2]],
    [o.at[0], o.at[1] + pad, o.at[2]], [o.at[0], o.at[1] - pad, o.at[2]],
    [o.at[0], o.at[1], o.at[2] - pad * 0.6],
  ];
  if (o.near) pts.push(o.near);
  if (o.far) pts.push(o.far);
  return { a, h, s: fitScale3D(pts, o.at, a, h, 0.16, 0.18), pivot: [...o.at], orbitMix: 0 };
}
function orbitFrameTarget(o) {
  const [mid] = extent(o);
  const p0 = o.orbit[0], p1 = o.orbit[180] || o.orbit[Math.floor(o.orbit.length / 2)];
  const a = Math.atan2(p1[1] - p0[1], p1[0] - p0[0]) / rad - 90, h = 34;
  const pts = [[0, 0, 0], ...o.orbit.filter((_, i) => i % 4 === 0)];
  for (let i = 0; i < 16; i++) { const t = i / 16 * Math.PI * 2; pts.push([30 * Math.cos(t), 30 * Math.sin(t), 0]); }
  return { a, h, s: fitScale3D(pts, mid, a, h, 0.14, 0.17), pivot: mid, orbitMix: 1 };
}

// Night Sky zoom presets (auto-fitted to true spherical extent).
function skyBaseK() { return Math.min(W || 800, (H || 480) * 1.6) / 1.25; }
function skyFieldZoom() {
  const w = W || 800, h = H || 480, bk = skyBaseK();
  if (S.objects.length <= 1 && !S.field) {
    // Single star: show ~14 degrees across so the full Large Magellanic Cloud and surrounding constellation frame it nicely.
    const wantPx = Math.min(w, h) * 0.36;
    return clamp(wantPx / (7 * rad * bk / 2), 4, 24);
  }
  const span = Math.max(skySpanDeg, 0.035);
  const wantPx = Math.min(w, h) * 0.33;
  return clamp(wantPx / (span * rad * bk / 2), 4, 650);
}
function skyMaxZoom() { return Math.max(1200, skyFieldZoom() * 14); }
function skyFocusZoom(o) {
  const w = W || 800, h = H || 480, bk = skyBaseK(), fz = skyFieldZoom();
  if (o.path && o.path.length > 1) {
    const p0 = unit(o.path[0][0], o.path[0][1]), p1 = unit(o.path.at(-1)[0], o.path.at(-1)[1]);
    const pathDeg = Math.acos(clamp(dot(p0, p1), -1, 1)) / rad;
    if (pathDeg > 0.0005) {
      const wantPx = Math.min(w, h) * 0.22;
      return clamp(wantPx / (pathDeg * rad * bk / 2), Math.max(fz * 1.8, 35), skyMaxZoom());
    }
  }
  if (S.objects.length <= 1) return clamp(fz * 5.5, 45, 220);
  // Find nearest neighbor star so focusing frames the chosen star and its close neighborhood cleanly.
  const u0 = unit(o.ra, o.dec);
  let nn = 90;
  for (const x of S.objects) {
    if (x.name === o.name) continue;
    nn = Math.min(nn, Math.acos(clamp(dot(u0, unit(x.ra, x.dec)), -1, 1)) / rad);
  }
  const targetHalfDeg = clamp(nn * 2.4, 0.015, Math.max(0.06, skySpanDeg * 0.45));
  const z = (Math.min(w, h) * 0.26) / (targetHalfDeg * rad * bk / 2);
  return clamp(Math.max(z, fz * 1.9), 24, skyMaxZoom());
}

function go3D(to, instant) {
  if (still || instant) { cam3d = { ...to, pivot: [...to.pivot] }; anim = null; draw(); return; }
  anim = { kind: '3d', from: { ...cam3d, pivot: [...cam3d.pivot] }, to: { ...to, pivot: [...to.pivot] }, t0: performance.now(), dur: 460 };
}
function goSky(to, instant) {
  const clean = { a: ((to.a % 360) + 360) % 360, h: clamp(to.h, -89.5, 89.5), z: clamp(to.z, 0.65, skyMaxZoom()) };
  if (still || instant) { camSky = clean; anim = null; draw(); return; }
  anim = { kind: 'sky', from: { ...camSky }, to: clean, t0: performance.now(), dur: 460 };
}

// Drawing primitives.
function strokePath(points, color, width, dash) {
  c.beginPath();
  let down = false;
  for (const p of points) {
    if (!p) { down = false; continue; }
    down ? c.lineTo(p[0], p[1]) : c.moveTo(p[0], p[1]);
    down = true;
  }
  c.strokeStyle = color; c.lineWidth = width; c.setLineDash(dash || []); c.stroke(); c.setLineDash([]);
}
function disc(p, r, color, edge, edgeW = 2) {
  c.beginPath(); c.arc(p[0], p[1], r, 0, Math.PI * 2);
  c.fillStyle = color; c.fill();
  if (edge) { c.strokeStyle = edge; c.lineWidth = edgeW; c.stroke(); }
}
function word(text, x, y, color, size = 12, weight = 400, align = 'left') {
  c.font = `${weight} ${size}px ${FONT}`;
  c.fillStyle = color; c.textAlign = align; c.textBaseline = 'alphabetic';
  c.fillText(text, x, y); c.textAlign = 'left';
}
function roundRect(x, y, w, h, r) {
  c.beginPath();
  c.moveTo(x + r, y); c.arcTo(x + w, y, x + w, y + h, r); c.arcTo(x + w, y + h, x, y + h, r);
  c.arcTo(x, y + h, x, y, r); c.arcTo(x, y, x + w, y, r); c.closePath();
}
// Crisp, never-clipped pill label with subtle dark backing, collision avoidance, and optional leader line if shifted.
function pillLabel(text, ax, ay, opts = {}) {
  const size = opts.size || 14, weight = opts.weight || 700, padX = 9, padY = 5;
  c.font = `${weight} ${size}px ${FONT}`;
  const tw = c.measureText(text).width, bw = tw + padX * 2, bh = size + padY * 2;
  const preferRight = opts.prefer === 'left' ? false : ax + 14 + bw < W - 10;
  let rx = preferRight ? ax + 14 : ax - 14 - bw;
  let ry = opts.dy != null ? ay + opts.dy - bh / 2 : ay - bh / 2;
  rx = clamp(rx, 10, Math.max(10, W - bw - 10));
  ry = clamp(ry, 10, Math.max(10, H - bh - 44));
  // On narrow screens, horizontal clamping can slide a wide pill over its own anchor dot; lift it cleanly above/below.
  if (opts.dy == null && ax > rx - 10 && ax < rx + bw + 10 && ay > ry - 10 && ay < ry + bh + 10) {
    ry = ay - bh - 14 >= 10 ? ay - bh - 14 : clamp(ay + 14, 10, Math.max(10, H - bh - 44));
  }
  if (opts.avoid?.length) {
    const hitsRect = (x, y) => opts.avoid.some(([x0, y0, x1, y1]) => x < x1 + 4 && x + bw > x0 - 4 && y < y1 + 4 && y + bh > y0 - 4);
    if (hitsRect(rx, ry)) {
      const tries = [
        [rx, ry - bh - 8], [rx, ry + bh + 8],
        [ax - 14 - bw, ry], [ax + 14, ry],
        [rx, ry - (bh + 8) * 2], [rx, ry + (bh + 8) * 2],
      ];
      for (const [tx, ty] of tries) {
        const cx = clamp(tx, 10, Math.max(10, W - bw - 10));
        const cy = clamp(ty, 10, Math.max(10, H - bh - 44));
        if (!hitsRect(cx, cy)) { rx = cx; ry = cy; break; }
      }
    }
  }
  const nearX = clamp(ax, rx, rx + bw), nearY = clamp(ay, ry, ry + bh);
  if (Math.hypot(nearX - ax, nearY - ay) > 10) {
    strokePath([[ax, ay], [nearX, nearY]], opts.border || 'rgba(242,241,236,0.35)', 1);
  }
  roundRect(rx, ry, bw, bh, 7);
  c.fillStyle = opts.bg || 'rgba(12,13,16,0.88)'; c.fill();
  c.strokeStyle = opts.border || 'rgba(255,122,82,0.72)'; c.lineWidth = 1.2; c.stroke();
  c.fillStyle = opts.color || INK; c.textAlign = 'left'; c.textBaseline = 'middle';
  c.fillText(text, rx + padX, ry + bh / 2 + 0.5);
  c.textBaseline = 'alphabetic';
  return [rx, ry, rx + bw, ry + bh];
}
function errorBar(p, q, selected) {
  if (!p || !q) return;
  const dx = q[0] - p[0], dy = q[1] - p[1], n = Math.hypot(dx, dy) || 1;
  const cap = selected ? 6 : 4, ux = -dy / n * cap, uy = dx / n * cap;
  const col = selected ? FIND : 'rgba(255,122,82,0.68)', w = selected ? 2.4 : 1.5;
  if (selected) strokePath([p, q], 'rgba(255,122,82,0.28)', 6);
  strokePath([p, q], col, w);
  for (const e of [p, q]) strokePath([[e[0] - ux, e[1] - uy], [e[0] + ux, e[1] + uy]], col, w);
}
function drawBackdrop() {
  const g = c.createRadialGradient(W * 0.5, H * 0.48, 20, W * 0.5, H * 0.5, Math.max(W, H) * 0.72);
  g.addColorStop(0, '#10141e'); g.addColorStop(0.55, '#0b0d13'); g.addColorStop(1, '#08090d');
  c.fillStyle = g; c.fillRect(0, 0, W, H);
}

// Depth-shaded 3D orbit curve: far segments rendered dimmer than near segments.
function drawOrbit3D(pts3d, to, midD, opts) {
  const proj = pts3d.map(to);
  const segs = [[], []]; // 0 = back, 1 = front
  let prevSide = -1;
  for (let i = 0; i < proj.length - 1; i++) {
    const p = proj[i], q = proj[i + 1];
    if (!p || !q) { prevSide = -1; continue; }
    const side = (p[2] + q[2]) * 0.5 >= midD ? 1 : 0;
    if (side !== prevSide) {
      if (segs[side].length) segs[side].push(null);
      segs[side].push(p);
    }
    segs[side].push(q);
    prevSide = side;
  }
  if (opts.glow && segs[1].length) strokePath(segs[1], opts.glow, opts.width + 4.5, opts.dash);
  if (segs[0].length) strokePath(segs[0], opts.back, Math.max(1, opts.width * 0.8), opts.dash);
  if (segs[1].length) strokePath(segs[1], opts.front, opts.width, opts.dash);
}

function updateHudScale(pxPerUnit, units, focusNodes) {
  let chosenU = units[0], px = units[0].v * pxPerUnit, bestDiff = Infinity;
  for (const u of units) {
    const w = u.v * pxPerUnit;
    if (w >= 54 && w <= 145) { chosenU = u; px = w; break; }
    const diff = Math.abs(w - 90);
    if (diff < bestDiff) { bestDiff = diff; chosenU = u; px = w; }
  }
  $('scale-bar').style.width = `${Math.max(4, Math.round(px))}px`;
  $('scale-label').textContent = chosenU.label;
  $('focus-tag').replaceChildren(...focusNodes);
}

function setLegend(key, items, says) {
  $('says').textContent = says;
  if (legendKey === key) return;
  legendKey = key;
  const box = $('swatches'); box.replaceChildren();
  for (const it of items) {
    const wrap = el('span', '', 'sw'), sw = el('span', '', it.cls);
    if (it.color) sw.style[it.cls === 'sw-dot' ? 'background' : 'color'] = it.color;
    wrap.append(sw, it.label); box.append(wrap);
  }
}

// 3D Solar System and Whole Orbit renderer.
function drawSolar() {
  drawBackdrop();
  const { right, back, up } = basis3D(cam3d.a, cam3d.h);
  const k = cam3d.s * Math.min(W, H), piv = cam3d.pivot, later = years > 0;
  const spanAu = Math.min(W, H) / Math.max(k, 0.05);
  const eye = Math.max(140, spanAu * 2.25);
  const to = g => {
    const p = [g[0] - piv[0], g[1] - piv[1], g[2] - piv[2]], d = dot(p, back);
    if (d > eye * 0.9) return null;
    const z = eye / (eye - d);
    return [W / 2 + dot(p, right) * z * k, H / 2 - dot(p, up) * z * k, d];
  };

  // Real sky starfield in true ecliptic orientation, turning smoothly with the 3D camera.
  const fStar = Math.max(W, H) * 1.1;
  for (const [u, mag] of eclStars) {
    const bDot = dot(u, back);
    if (bDot > 0.25) continue;
    const denom = 1 - bDot;
    const sx = W / 2 + dot(u, right) / denom * fStar;
    const sy = H / 2 - dot(u, up) / denom * fStar;
    if (sx < -2 || sx > W + 2 || sy < -2 || sy > H + 2) continue;
    const a = clamp((5.6 - mag) * 0.085, 0.08, 0.44);
    const r = clamp((5.5 - mag) * 0.26, 0.55, 1.45);
    c.fillStyle = `rgba(214,226,248,${a.toFixed(2)})`;
    c.fillRect(sx - r * 0.5, sy - r * 0.5, r, r);
  }

  // Labeled ecliptic reference plane (z = 0): radial spokes + distance rings that scale cleanly with zoom.
  const visR = Math.max(W, H) / Math.max(k, 0.05) * 0.72;
  let rings = [10, 30, 50, 75, 100];
  if (visR < 40) rings = [5, 10, 20, 30, 40, 50, 60, 75, 100];
  else if (visR > 260) rings = [30, 100, 200, 300, 400];
  else if (visR > 120) rings = [30, 50, 100, 150, 200, 250];
  const outerRing = rings[rings.length - 1];
  for (let i = 0; i < 4; i++) {
    const ang = i * Math.PI / 2;
    strokePath([to([-outerRing * Math.cos(ang), -outerRing * Math.sin(ang), 0]), to([outerRing * Math.cos(ang), outerRing * Math.sin(ang), 0])], 'rgba(180,192,216,0.08)', 1);
  }
  const labelAng = (cam3d.a + 180) * rad; // put ring labels on the calm side away from the objects
  for (const r of rings) {
    const pts = [];
    for (let i = 0; i <= 96; i++) {
      const t = i / 96 * Math.PI * 2;
      pts.push(to([r * Math.cos(t), r * Math.sin(t), 0]));
    }
    const major = r === 30 || r === 50 || r === 100 || r === 200 || r === 300;
    strokePath(pts, major ? 'rgba(165,178,205,0.2)' : 'rgba(165,178,205,0.11)', 1, major ? [] : [4, 5]);
    const lp = to([r * Math.cos(labelAng), r * Math.sin(labelAng), 0]);
    if (lp && lp[0] > 32 && lp[0] < W - 44 && lp[1] > 18 && lp[1] < H - 46) {
      word(`${r} au`, lp[0] + 4, lp[1] - 3, 'rgba(165,174,194,0.62)', 11, 500);
    }
  }

  // Known distant bodies backdrop (Kuiper belt / TNOs on the same day).
  if (!later && S.bodies) {
    c.fillStyle = 'rgba(128,138,160,0.28)';
    const frontDots = [];
    const dotSize = k > 9 ? 1.9 : 1.4;
    for (const b of S.bodies) {
      const p = to(b); if (!p || p[0] < -4 || p[0] > W + 4 || p[1] < -4 || p[1] > H + 4) continue;
      if (p[2] > 0) frontDots.push(p);
      else c.fillRect(p[0], p[1], dotSize, dotSize);
    }
    c.fillStyle = 'rgba(164,174,196,0.48)';
    for (const p of frontDots) c.fillRect(p[0], p[1], dotSize, dotSize);
  }

  const sunP = to([0, 0, 0]), sunD = sunP ? sunP[2] : 0;
  // Depth-shaded planet orbits.
  for (const pl of S.planets) {
    const st = PLANET_STYLE[pl.name] || { color: '#c3c7d1', r: 3.5, label: pl.name };
    const isNeptune = pl.name === 'Neptune';
    drawOrbit3D(pl.orbit, to, sunD, {
      back: isNeptune ? 'rgba(77,126,242,0.28)' : 'rgba(130,140,162,0.26)',
      front: isNeptune ? 'rgba(98,148,255,0.58)' : 'rgba(155,166,188,0.5)',
      width: isNeptune ? 1.4 : 1.1,
    });
  }

  const place = o => later ? (o.elements ? along(o.elements, years) : null) : o.at;
  // Object orbits (draw unselected first, selected on top with front/back shading and gentle glow).
  const orderedOrbits = [...S.objects.filter(o => o.orbit && o.name !== chosen), ...S.objects.filter(o => o.orbit && o.name === chosen)];
  for (const o of orderedOrbits) {
    const on = o.name === chosen;
    const [mid] = extent(o), midP = to(mid), midD = midP ? midP[2] : sunD;
    drawOrbit3D(o.orbit, to, midD, {
      back: on ? 'rgba(95,168,232,0.55)' : 'rgba(95,168,232,0.22)',
      front: on ? '#7dc1ff' : 'rgba(95,168,232,0.48)',
      glow: on ? 'rgba(95,168,232,0.18)' : null,
      width: on ? 2.4 : 1.25,
      dash: o.rough ? [7, 5] : null,
    });
  }

  // Sightline rays from Earth/Roman, vertical drop-lines to ecliptic plane with foot markers, and distance error bars.
  const hereP = !later && S.here ? to(S.here) : null;
  for (const o of S.objects) {
    const g = place(o), p = g && to(g); if (!p) continue;
    const on = o.name === chosen;
    if (hereP) strokePath([hereP, p], on ? 'rgba(255,122,82,0.78)' : 'rgba(255,122,82,0.18)', on ? 1.7 : 0.9);
    const foot = to([g[0], g[1], 0]);
    if (foot) {
      strokePath([p, foot], on ? 'rgba(255,160,126,0.75)' : 'rgba(130,140,164,0.42)', on ? 1.4 : 1, [3, 3]);
      // Tiny foot marker on the ecliptic plane.
      c.beginPath(); c.arc(foot[0], foot[1], on ? 3.5 : 2.1, 0, Math.PI * 2);
      c.strokeStyle = on ? 'rgba(255,160,126,0.9)' : 'rgba(154,162,182,0.55)'; c.lineWidth = on ? 1.4 : 1; c.stroke();
      if (on) { disc(foot, 1.4, FIND); }
    }
    if (!later && o.near) errorBar(to(o.near), to(o.far), on);
  }

  // Depth-sorted 3D bodies: Sun, planets, perihelion/aphelion, and findings.
  const drawList = [], bodyLabels = [];
  if (sunP) {
    drawList.push({
      d: sunP[2],
      fn: () => {
        const gr = clamp(k * 2.4, 16, 28);
        const grad = c.createRadialGradient(sunP[0], sunP[1], 2, sunP[0], sunP[1], gr);
        grad.addColorStop(0, 'rgba(255,244,204,0.95)');
        grad.addColorStop(0.28, 'rgba(255,214,122,0.42)');
        grad.addColorStop(0.65, 'rgba(255,176,78,0.12)');
        grad.addColorStop(1, 'rgba(255,160,60,0)');
        c.fillStyle = grad; c.beginPath(); c.arc(sunP[0], sunP[1], gr, 0, Math.PI * 2); c.fill();
        disc(sunP, 5.2, '#fff7dc');
      },
    });
    if (sunP[0] > 34 && sunP[0] < W - 20 && sunP[1] > 18 && sunP[1] < H - 40) {
      bodyLabels.push({ prio: 0, text: 'Sun', x: sunP[0] - 32, y: sunP[1] + 4, color: INK, size: 13, weight: 600 });
    }
  }
  const PLANET_PRIO = { Earth: 1, Neptune: 2, Saturn: 3, Uranus: 4, Jupiter: 5 };
  for (const pl of S.planets) {
    if (later && !['Uranus', 'Neptune'].includes(pl.name)) continue;
    const g = later ? along(pl.elements, years) : pl.at, q = to(g); if (!q) continue;
    const st = PLANET_STYLE[pl.name] || { color: '#c3c7d1', r: 3.5, label: pl.name };
    drawList.push({
      d: q[2],
      fn: () => {
        if (st.halo) { c.fillStyle = st.halo; c.beginPath(); c.arc(q[0], q[1], st.r * 2.4, 0, Math.PI * 2); c.fill(); }
        if (st.ring) {
          c.save(); c.translate(q[0], q[1]); c.rotate(-0.22);
          c.beginPath(); c.ellipse(0, 0, st.r * 2.4, st.r * 2.4 * clamp(Math.abs(Math.sin(cam3d.h * rad)), 0.24, 0.72), 0, 0, Math.PI * 2);
          c.strokeStyle = 'rgba(234,210,146,0.75)'; c.lineWidth = 1.6; c.stroke(); c.restore();
        }
        disc(q, st.r, st.color, '#0c0d10', 1.3);
      },
    });
    const showName = mode === 'orbits' ? (pl.name === 'Neptune' || k > 3.5) : true;
    if (showName && q[0] > 12 && q[0] < W - 55 && q[1] > 20 && q[1] < H - 44) {
      const lyOff = pl.name === 'Earth' ? -9 : (pl.name === 'Saturn' ? 14 : 4);
      bodyLabels.push({
        prio: PLANET_PRIO[pl.name] ?? 6,
        text: st.label, x: q[0] + st.r + 5, y: q[1] + lyOff,
        color: pl.name === 'Earth' ? '#9ecbff' : SOFT, size: 12, weight: pl.name === 'Earth' ? 600 : 400,
      });
    }
  }

  // Selected orbit perihelion/aphelion markers in Whole Orbit mode.
  const selObj = S.objects.find(o => o.name === chosen);
  const apsisLabels = [];
  if (selObj?.orbit && (mode === 'orbits' || cam3d.orbitMix > 0.55)) {
    const periP = to(selObj.orbit[0]), aphP = to(selObj.orbit[180]);
    if (periP) {
      drawList.push({ d: periP[2], fn: () => disc(periP, 4.2, '#0c0d10', KNOWN, 2.2) });
      apsisLabels.push({ p: periP, text: `Closest: ${selObj.reach[0].toFixed(0)} au`, dy: -22 });
    }
    if (aphP) {
      drawList.push({ d: aphP[2], fn: () => disc(aphP, 4.2, '#0c0d10', KNOWN, 2.2) });
      apsisLabels.push({ p: aphP, text: `Farthest: ${selObj.reach[1].toFixed(0)} au`, dy: 20 });
    }
  }

  // Findings markers + hit testing list.
  hits = [];
  let chosenPt = null;
  for (const o of S.objects) {
    const g = place(o), p = g && to(g); if (!p) continue;
    hits.push([o, p]);
    const on = o.name === chosen, hov = hovered && hovered.name === o.name;
    if (on) chosenPt = [o, p, g];
    drawList.push({
      d: on ? p[2] + 0.01 : p[2],
      fn: () => {
        if (on) {
          c.fillStyle = 'rgba(255,122,82,0.22)'; c.beginPath(); c.arc(p[0], p[1], 14, 0, Math.PI * 2); c.fill();
          if (mode === 'solar' && solarTarget === 'selected') {
            c.strokeStyle = 'rgba(255,122,82,0.5)'; c.lineWidth = 1.2;
            c.beginPath(); c.arc(p[0], p[1], 18, 0, Math.PI * 2); c.stroke();
          }
          disc(p, 7, FIND, INK, 2.2);
        } else {
          if (hov) { c.strokeStyle = 'rgba(242,241,236,0.75)'; c.lineWidth = 1.5; c.beginPath(); c.arc(p[0], p[1], 9, 0, Math.PI * 2); c.stroke(); }
          disc(p, hov ? 5.8 : 4.6, FIND, '#0c0d10', 1.6);
        }
      },
    });
  }
  drawList.sort((a, b) => a.d - b.d);
  for (const item of drawList) item.fn();

  // Priority-sorted planet/Sun labels with bounding-box collision checks so labels never overlap.
  bodyLabels.sort((a, b) => a.prio - b.prio);
  const usedLabelBoxes = [];
  for (const bl of bodyLabels) {
    c.font = `${bl.weight} ${bl.size}px ${FONT}`;
    const tw = c.measureText(bl.text).width;
    const box = [bl.x - 3, bl.y - bl.size, bl.x + tw + 3, bl.y + 3];
    if (usedLabelBoxes.some(([x0, y0, x1, y1]) => box[0] < x1 && box[2] > x0 && box[1] < y1 && box[3] > y0)) continue;
    word(bl.text, bl.x, bl.y, bl.color, bl.size, bl.weight);
    usedLabelBoxes.push(box);
  }

  // Crisp, never-clipped labels drawn on top with collision avoidance.
  const placedPills = [];
  if (chosenPt) {
    const [o, p, g] = chosenPt;
    const dist = later ? Math.hypot(g[0], g[1], g[2]) : o.au;
    const distStr = o.err && !later ? `${o.au.toFixed(1)} ± ${o.err.toFixed(1)} au` : `${dist.toFixed(1)} au`;
    placedPills.push(pillLabel(`${o.name} · ${distStr}`, p[0], p[1], { size: 14, weight: 700, border: 'rgba(255,122,82,0.85)' }));
  }
  for (const ap of apsisLabels) {
    if (ap.p[0] > -20 && ap.p[0] < W + 20 && ap.p[1] > -20 && ap.p[1] < H + 20) {
      placedPills.push(pillLabel(ap.text, ap.p[0], ap.p[1], { size: 12, weight: 500, color: '#b4dafc', border: 'rgba(95,168,232,0.6)', dy: ap.dy, avoid: placedPills }));
    }
  }

  // HUD scale bar and focus badge.
  const auUnits = [0.2, 0.5, 1, 2, 5, 10, 20, 25, 50, 100, 200, 500].map(v => ({ v, label: `${v} au` }));
  const focusNodes = mode === 'orbits'
    ? ['Orbit of ', el('b', chosen)]
    : (solarTarget === 'selected' ? ['Centered on ', el('b', chosen)] : ['Centered on ', el('b', 'Sun')]);
  updateHudScale(k, auUnits, focusNodes);

  // HTML Legend + plain caption below canvas.
  const items = [{ cls: 'sw-dot', color: FIND, label: 'This finding' }];
  if (withOrbit.length) items.push({ cls: 'sw-line', color: KNOWN, label: 'Published orbit' });
  if (withOrbit.some(o => o.rough)) items.push({ cls: 'sw-dash', color: KNOWN, label: 'Rough orbit' });
  if (!later && S.objects.some(o => o.err)) items.push({ cls: 'sw-bar', label: 'Distance error (3×)' });
  if (!later) items.push({ cls: 'sw-dot', color: '#9ea8bd', label: 'Known distant bodies' });
  if (!later) items.push({ cls: 'sw-dot', color: '#5ca9ff', label: 'Earth / Roman' });
  const says = later
    ? 'Only the Sun pulls on them here, so centuries ahead shows the shape of the motion, not a precise prediction.' + (withOrbit.length < S.objects.length ? ' Bodies without an orbit are left out.' : '') + ' Planets inside Uranus move too fast to follow.'
    : (withOrbit.length
      ? 'Vertical dashed lines drop each object to the planets\' plane (the ecliptic). Blue curves show published orbits' + (withOrbit.some(o => o.rough) ? '; dashed orbits are rough without a known error.' : '.') + (withOrbit.length < S.objects.length ? ' For the others, only direction and distance are measured.' : '')
      : 'No orbit is known yet, so none is drawn. Orange rays run from Earth / Roman; vertical dashed lines drop each body to the planets\' plane.');
  setLegend(`solar-${later}-${withOrbit.length}-${S.objects.some(o => o.err)}`, items, says);
}

// Night Sky renderer (Milky Way, LMC/SMC, ecliptic, constellations, coordinate grid, field, mover tracks, and scale bar).
function drawSky() {
  drawBackdrop();
  const v = camSky, f = unit(v.a, v.h);
  const east = [-Math.sin(v.a * rad), Math.cos(v.a * rad), 0];
  const north = cross(f, east);
  const k = skyBaseK() * v.z;
  const place = u => {
    const z = dot(u, f);
    if (z < -0.22) return null;
    const s = k / (1 + z);
    return [W / 2 - dot(u, east) * s, H / 2 - dot(u, north) * s];
  };
  const to = p => place(unit(p[0], p[1]));
  const pxPerDeg = (k / 2) * rad;

  // Milky Way galactic plane band (fades smoothly when zoomed deep into a small detector field).
  const mwAlpha = clamp((28 - v.z) / 24, 0, 1);
  if (mwAlpha > 0.03) {
    const pts = milkyWayRing.map(place);
    c.save(); c.lineCap = 'round'; c.lineJoin = 'round';
    for (const [degW, a] of [[15, 0.045], [9, 0.055], [4.5, 0.05]]) {
      const lw = clamp(degW * pxPerDeg, 10, Math.min(W, H) * 0.42);
      strokePath(pts, `rgba(154,186,238,${(a * mwAlpha).toFixed(3)})`, lw);
    }
    c.restore();
    if (v.z < 3.5) {
      // Find a clean on-screen Milky Way point for a subtle label.
      let best = null;
      for (const p of pts) {
        if (p && p[0] > 80 && p[0] < W - 100 && p[1] > 32 && p[1] < H - 64) {
          if (!best || Math.abs(p[0] - W * 0.25) < Math.abs(best[0] - W * 0.25)) best = p;
        }
      }
      if (best) word('Milky Way', best[0], best[1], `rgba(164,192,238,${(0.55 * mwAlpha).toFixed(2)})`, 12, 500, 'center');
    }
  }

  // Subtle adaptive RA/Dec coordinate graticule.
  const fovDeg = Math.max(W, H) / Math.max(pxPerDeg, 1e-4);
  const stepDeg = [30, 15, 10, 5, 2, 1, 0.5, 0.2, 0.1, 0.05, 0.02].find(s => s * pxPerDeg <= 140) || 0.02;
  const decMin = Math.ceil(clamp(v.h - fovDeg * 0.75, -85, 85) / stepDeg) * stepDeg;
  const decMax = Math.floor(clamp(v.h + fovDeg * 0.75, -85, 85) / stepDeg) * stepDeg;
  const raStep = clamp(stepDeg / Math.max(0.25, Math.cos(v.h * rad)), stepDeg, 45);
  const niceRaStep = [45, 30, 15, 10, 5, 2, 1, 0.5, 0.2, 0.1, 0.05].find(s => s <= raStep * 1.25) || 0.05;
  const raHalf = Math.min(180, (fovDeg * 0.75) / Math.max(0.18, Math.cos(v.h * rad)));
  const raStart = Math.floor((v.a - raHalf) / niceRaStep) * niceRaStep;
  const raEnd = Math.ceil((v.a + raHalf) / niceRaStep) * niceRaStep;
  const gridCol = 'rgba(180,192,220,0.065)';
  const decPrec = stepDeg < 0.099 ? 2 : (stepDeg < 0.99 ? 1 : 0);
  const raPrec = niceRaStep < 0.099 ? 2 : (niceRaStep < 0.99 ? 1 : 0);
  const sampleN = 28;
  for (let dec = decMin; dec <= decMax + 1e-6; dec += stepDeg) {
    if (Math.abs(dec) > 89) continue;
    const pts = [];
    for (let i = 0; i <= sampleN; i++) {
      const ra = raStart + (raEnd - raStart) * (i / sampleN);
      pts.push(to([ra, dec]));
    }
    strokePath(pts, gridCol, 1);
    if (v.z >= 6) {
      const p = to([v.a + (W * 0.45) / Math.max(pxPerDeg * Math.max(0.2, Math.cos(v.h * rad)), 1), dec]);
      if (p && p[1] > 30 && p[1] < H - 48) {
        word(`${dec >= 0 ? '+' : ''}${dec.toFixed(decPrec)}°`, 10, p[1] - 3, 'rgba(155,164,184,0.45)', 10, 400);
      }
    }
  }
  for (let ra = raStart; ra <= raEnd + 1e-6; ra += niceRaStep) {
    const pts = [];
    for (let i = 0; i <= sampleN; i++) {
      const dec = decMin + (decMax - decMin) * (i / sampleN);
      pts.push(to([ra, dec]));
    }
    strokePath(pts, gridCol, 1);
    if (v.z >= 6) {
      const p = to([ra, clamp(v.h + (H * 0.44) / Math.max(pxPerDeg, 1), -89, 89)]);
      if (p && p[0] > 42 && p[0] < W - 42) {
        const raNorm = ((ra % 360) + 360) % 360;
        word(`${raNorm.toFixed(raPrec)}°`, p[0] + 3, 16, 'rgba(155,164,184,0.45)', 10, 400);
      }
    }
  }

  // Large & Small Magellanic Clouds at their true J2000 coordinates.
  for (const m of CLOUDS) {
    const cp = place(m.center);
    if (!cp) continue;
    const diamPx = m.a * 2 * pxPerDeg;
    if (diamPx > Math.max(W, H) * 7) continue; // zoomed deep inside; avoid covering whole screen in haze
    const fade = diamPx > Math.max(W, H) * 1.4 ? clamp((Math.max(W, H) * 7 - diamPx) / (Math.max(W, H) * 5.6), 0.18, 1) : 1;
    const drawPoly = (ring, fill, stroke) => {
      const pts = ring.map(place).filter(Boolean);
      if (pts.length < 12) return;
      c.beginPath();
      pts.forEach((p, i) => (i ? c.lineTo(p[0], p[1]) : c.moveTo(p[0], p[1])));
      c.closePath();
      if (fill) { c.fillStyle = fill; c.fill(); }
      if (stroke) { c.strokeStyle = stroke; c.lineWidth = 1.1; c.setLineDash([4, 4]); c.stroke(); c.setLineDash([]); }
    };
    drawPoly(m.outer, `rgba(155,190,245,${(0.065 * fade).toFixed(3)})`, `rgba(165,198,248,${(0.28 * fade).toFixed(3)})`);
    drawPoly(m.inner, `rgba(185,212,250,${(0.065 * fade).toFixed(3)})`, null);
    if (diamPx >= 18 && diamPx < Math.max(W, H) * 1.35 && cp[0] > 30 && cp[0] < W - 30 && cp[1] > 20 && cp[1] < H - 48) {
      const lbl = diamPx > 85 ? m.name : m.short;
      word(lbl, cp[0], cp[1] + Math.min(diamPx * 0.44 + 13, 86), 'rgba(180,208,248,0.78)', diamPx > 85 ? 12 : 11, 500, 'center');
    }
  }

  // Ecliptic plane line.
  const eclPts = eclipticRing.map(place);
  strokePath(eclPts, 'rgba(214,193,130,0.52)', 1.3);
  if (v.z < 5) {
    for (const p of eclPts) {
      if (p && p[0] > 60 && p[0] < W - 70 && p[1] > 26 && p[1] < H - 56) {
        word('Ecliptic', p[0] + 6, p[1] - 6, 'rgba(214,193,130,0.72)', 11, 500);
        break;
      }
    }
  }

  // Constellation lines and labels, fading smoothly as user zooms deep into a Roman field.
  const constLineA = clamp((28 - v.z) / 22, 0, 1);
  const constTextA = clamp((16 - v.z) / 12, 0, 1);
  if (constLineA > 0.02) {
    const lineCol = `rgba(92,102,126,${(0.85 * constLineA).toFixed(2)})`;
    const textCol = `rgba(148,156,176,${(0.88 * constTextA).toFixed(2)})`;
    for (const x of skyConstellations) {
      for (const l of x.lines) strokePath(l.map(place), lineCol, 1);
      if (constTextA > 0.05) {
        const p = place(x.at);
        if (p && p[0] > 20 && p[0] < W - 40 && p[1] > 18 && p[1] < H - 46) word(x.name, p[0], p[1], textCol, 12, 400, 'center');
      }
    }
  }

  // Real catalog stars (d3-celestial).
  for (const [u, mag] of skyStars) {
    const p = place(u);
    if (!p || p[0] < -4 || p[0] > W + 4 || p[1] < -4 || p[1] > H + 4) continue;
    const r = Math.max(0.55, (5.8 - mag) * (v.z > 8 ? 0.72 : 0.6));
    if (mag < 2.2) {
      c.fillStyle = 'rgba(220,232,255,0.22)'; c.beginPath(); c.arc(p[0], p[1], r * 2.4, 0, Math.PI * 2); c.fill();
    }
    disc(p, r, '#ebeff8');
  }

  // Survey field outline (when present, e.g., XMM-LSS).
  for (const seg of S.field || []) strokePath(seg.map(to), 'rgba(255,122,82,0.52)', v.z > 8 ? 1.5 : 1.1);

  // Motion tracks and directional arrowheads for movers (when zoomed in enough to read the path).
  const hasPaths = S.objects.some(o => o.path && o.path.length > 1);
  if (hasPaths) {
    for (const o of S.objects) {
      if (!o.path || o.path.length < 2) continue;
      const pts = o.path.map(to).filter(Boolean);
      if (pts.length < 2) continue;
      const p0 = pts[0], p1 = pts[pts.length - 1];
      const len = Math.hypot(p1[0] - p0[0], p1[1] - p0[1]);
      if (len < 4) continue;
      const on = o.name === chosen;
      if (on) strokePath(pts, 'rgba(255,122,82,0.28)', 6);
      strokePath(pts, on ? FIND : 'rgba(255,122,82,0.72)', on ? 2.4 : 1.5);
      // Directional arrowhead pointing toward latest observation.
      const prev = pts[pts.length - 2], ang = Math.atan2(p1[1] - prev[1], p1[0] - prev[0]);
      const head = on ? 9 : 6.5;
      c.beginPath();
      c.moveTo(p1[0], p1[1]);
      c.lineTo(p1[0] - head * Math.cos(ang - 0.44), p1[1] - head * Math.sin(ang - 0.44));
      c.lineTo(p1[0] - head * Math.cos(ang + 0.44), p1[1] - head * Math.sin(ang + 0.44));
      c.closePath();
      c.fillStyle = on ? FIND : 'rgba(255,122,82,0.85)'; c.fill();
    }
  }

  // Whole-sky locator circle when the entire field is tiny on screen.
  const fieldPx = skySpanDeg * 2 * pxPerDeg;
  const close = skyPreset !== 'whole' && (fieldPx >= 26 || v.z >= 3.8);
  if (!close) {
    const cp = place(centerU);
    if (cp) {
      const r = Math.max(22, fieldPx * 0.65);
      c.beginPath(); c.arc(cp[0], cp[1], r, 0, Math.PI * 2);
      c.fillStyle = 'rgba(255,122,82,0.08)'; c.fill();
      c.strokeStyle = FIND; c.lineWidth = 2; c.stroke();
      pillLabel(F.field, cp[0] + r * 0.7, cp[1] - r * 0.5, { size: 13, weight: 700, border: 'rgba(255,122,82,0.85)' });
    }
  }

  // Plot individual objects (clickable even when clustered).
  hits = [];
  let chosenPt = null;
  for (const o of S.objects) {
    const p = to([o.ra, o.dec]); if (!p) continue;
    hits.push([o, p]);
    const on = o.name === chosen, hov = hovered && hovered.name === o.name;
    if (on) { chosenPt = [o, p]; continue; }
    if (hov) { c.strokeStyle = 'rgba(242,241,236,0.8)'; c.lineWidth = 1.5; c.beginPath(); c.arc(p[0], p[1], 8.5, 0, Math.PI * 2); c.stroke(); }
    disc(p, close ? (hov ? 5.8 : 4.5) : 2.2, FIND, close ? '#0c0d10' : null, 1.5);
  }
  if (chosenPt) {
    const [o, p] = chosenPt;
    c.fillStyle = 'rgba(255,122,82,0.22)'; c.beginPath(); c.arc(p[0], p[1], close ? 14 : 9, 0, Math.PI * 2); c.fill();
    disc(p, close ? 6.8 : 4, FIND, INK, 2.2);
    if (close) {
      const extra = o.au ? ` · ${o.err ? `${o.au.toFixed(1)} ± ${o.err.toFixed(1)}` : o.au.toFixed(1)} au` : '';
      pillLabel(o.name + extra, p[0], p[1], { size: 14, weight: 700, border: 'rgba(255,122,82,0.85)' });
    }
  }

  // Dynamic angular scale bar (degrees, arcminutes, or arcseconds).
  const angUnits = [
    { v: 60, label: '60°' }, { v: 45, label: '45°' }, { v: 30, label: '30°' }, { v: 20, label: '20°' },
    { v: 10, label: '10°' }, { v: 5, label: '5°' }, { v: 2, label: '2°' }, { v: 1, label: '1°' },
    { v: 0.5, label: '30′' }, { v: 1 / 3, label: '20′' }, { v: 1 / 6, label: '10′' }, { v: 1 / 12, label: '5′' },
    { v: 1 / 30, label: '2′' }, { v: 1 / 60, label: '1′' },
    { v: 1 / 120, label: '30″' }, { v: 1 / 240, label: '15″' }, { v: 1 / 360, label: '10″' },
    { v: 1 / 720, label: '5″' }, { v: 1 / 1800, label: '2″' }, { v: 1 / 3600, label: '1″' },
  ];
  const offFieldDeg = Math.acos(clamp(dot(f, centerU), -1, 1)) / rad;
  const viewNodes = skyPreset === 'whole'
    ? ['Whole sky']
    : (skyPreset === 'focus'
      ? ['Focused on ', el('b', chosen)]
      : (offFieldDeg > Math.max(skySpanDeg * 2.5, 14) ? ['Night sky'] : [`${F.field} · `, el('b', S.place)]));
  updateHudScale(pxPerDeg, angUnits, viewNodes);

  const items = [{ cls: 'sw-dot', color: FIND, label: 'This finding' }];
  if (hasPaths) items.push({ cls: 'sw-line', color: FIND, label: 'Motion track & direction' });
  if (S.field?.length) items.push({ cls: 'sw-line', color: 'rgba(255,122,82,0.65)', label: 'Roman field outline' });
  items.push({ cls: 'sw-line', color: ECLIPTIC, label: 'Ecliptic (planets\' plane)' });
  if (!S.planets) items.push({ cls: 'sw-cloud', label: 'Magellanic Clouds' });
  const says = close
    ? `Sky view in ${S.place} (north up, east left). Click any orange dot to select it, or choose "Whole sky" to see surrounding constellations.`
    : `In the constellation ${S.place}. Choose "Zoom to field" or "Focus selected" to see individual objects.`;
  setLegend(`sky-${close}-${hasPaths}-${Boolean(S.field?.length)}`, items, says);
}

// Docked distance uncertainty graph (never overlaps the canvas).
function certain(o) {
  const box = $('certain'), both = $('both'), g = o.certain;
  const hide = !g || mode === 'sky';
  box.hidden = hide;
  both.classList.toggle('has-certain', !hide);
  // Refresh canvas dimensions immediately after toggling the side panel so auto-fit uses the updated width.
  W = canvas.clientWidth || W; H = canvas.clientHeight || H;
  if (hide) return;
  const svg = box.querySelector('svg'), L = 46, R = 304, T = 8, B = 128, most = Math.max(...g.au), last = g.from + g.au.length - 1;
  const step = [1, 2, 5].flatMap(n => [-4, -3, -2, -1, 0].map(p => n * 10 ** p)).sort((a, b) => a - b).find(s => s * 2 >= most) || most;
  const top = Math.max(most * 1.05, step);
  const x = yr => L + (yr - g.from) / (last - g.from) * (R - L);
  const y = val => (T + B) / 2 - val / top * (B - T) / 2;
  const size = val => val.toFixed(Math.max(0, -Math.floor(Math.log10(val))));
  const add = (tag, attrs, text) => {
    const e = document.createElementNS('http://www.w3.org/2000/svg', tag);
    for (const k in attrs) e.setAttribute(k, attrs[k]);
    if (text) e.textContent = text;
    svg.append(e); return e;
  };
  const today = 2000 + (S.mjd - 51544.5) / 365.25;
  const value = t => { const i = clamp(Math.floor(t - g.from), 0, g.au.length - 2), f = t - g.from - i; return g.au[i] * (1 - f) + g.au[i + 1] * f; };
  const fmtMkm = au => { const m = au * 149.6; return m < 1 ? m.toFixed(1) : Math.round(m).toLocaleString('en-US'); };
  svg.replaceChildren();
  box.querySelector('h3').textContent = `Distance uncertainty: ${o.name}`;
  for (let v = -Math.floor(top / step) * step; v <= top + step * 0.01; v += step) {
    const zero = Math.abs(v) < step / 2;
    add('line', { x1: L, x2: R, y1: y(v), y2: y(v), stroke: zero ? '#3c4252' : '#242834' });
    add('text', { x: L - 6, y: y(v) + 4, 'text-anchor': 'end' }, zero ? '0' : (v > 0 ? '+' : '−') + size(Math.abs(v)));
  }
  for (let t = Math.ceil(g.from / 20) * 20; t <= last; t += 20) add('text', { x: x(t), y: 164, 'text-anchor': t === last ? 'end' : 'middle' }, t);
  const poly = s => g.au.map((v, i) => `${x(g.from + i).toFixed(1)},${y(s * v).toFixed(1)}`);
  add('polygon', { points: [...poly(1), ...poly(-1).reverse()].join(' '), fill: KNOWN, 'fill-opacity': 0.28 });
  for (const s of [1, -1]) add('polyline', { points: poly(s).join(' '), fill: 'none', stroke: KNOWN, 'stroke-width': 1.5 });
  if (g.span) add('line', { x1: x(g.span[0]), x2: x(g.span[1]), y1: 141, y2: 141, stroke: INK, 'stroke-width': 4 });
  for (const t of g.images) add('line', { x1: x(t), x2: x(t), y1: 136, y2: 146, stroke: INK, 'stroke-width': 1.2, 'stroke-opacity': 0.8 });
  const first = g.span ? g.span[0] : g.images[0];
  if (first != null) add('text', { x: x(first) - 6, y: 145, 'text-anchor': 'end' }, 'Images');
  add('circle', { cx: x(today), cy: y(0), r: 4.5, fill: FIND, stroke: '#0c0d10', 'stroke-width': 2 });
  const hair = add('line', { y1: T, y2: 132, stroke: SOFT, visibility: 'hidden' }), say = box.querySelector('.cert-read');
  const tell = t => {
    say.textContent = t
      ? `${t}: ± ${value(t).toFixed(3)} au (${fmtMkm(value(t))} million km)`
      : `In au. December 2026: ± ${g.today.toFixed(3)} au (${fmtMkm(g.today)} million km). Orange dot: image date. Move pointer or arrows to inspect years.`;
    hair.setAttribute('visibility', t ? 'visible' : 'hidden');
    if (t) { hair.setAttribute('x1', x(t)); hair.setAttribute('x2', x(t)); }
  };
  let on = Math.round(today);
  svg.onpointermove = svg.onpointerdown = e => {
    const b = svg.getBoundingClientRect();
    on = Math.round(clamp(g.from + ((e.clientX - b.left) / b.width * 312 - L) / (R - L) * (last - g.from), g.from, last));
    tell(on);
  };
  svg.onpointerleave = svg.onblur = () => tell();
  svg.onkeydown = e => { const d = { ArrowLeft: -1, ArrowRight: 1 }[e.key]; if (d) { e.preventDefault(); on = clamp(on + d, g.from, last); tell(on); } };
  svg.setAttribute('aria-label', `Error of the distance of ${o.name} from ${g.from} to ${last}: ± ${g.au[0].toFixed(3)} au in ${g.from}, ± ${g.today.toFixed(3)} au in December 2026, ± ${g.au.at(-1).toFixed(3)} au in ${last}.`);
  tell();
}

function draw() {
  const d = devicePixelRatio || 1;
  W = canvas.clientWidth || 800; H = canvas.clientHeight || 480;
  const rw = Math.round(W * d), rh = Math.round(H * d);
  if (canvas.width !== rw || canvas.height !== rh) { canvas.width = rw; canvas.height = rh; }
  c.setTransform(d, 0, 0, d, 0, 0);
  c.clearRect(0, 0, W, H);
  mode === 'sky' ? drawSky() : drawSolar();
}

function updateToolbarState() {
  for (const k of ['solar', 'orbits', 'sky']) if ($(k)) $(k).setAttribute('aria-pressed', String(k === mode));
  if ($('sun-view')) { $('sun-view').hidden = mode !== 'solar'; $('sun-view').setAttribute('aria-pressed', String(mode === 'solar' && solarTarget === 'sun')); }
  $('field-view').hidden = mode !== 'sky';
  $('whole-sky').hidden = mode !== 'sky';
  $('field-view').setAttribute('aria-pressed', String(mode === 'sky' && skyPreset === 'field'));
  $('whole-sky').setAttribute('aria-pressed', String(mode === 'sky' && skyPreset === 'whole'));
  $('focus').setAttribute('aria-pressed', String((mode === 'solar' && solarTarget === 'selected') || (mode === 'sky' && skyPreset === 'focus')));
  $('time').hidden = mode !== 'orbits';
}

function clock() {
  const o = S.objects.find(x => x.name === chosen);
  if (!o) return;
  const per = cycle(o);
  $('when').value = per ? years / per * 1000 : 0;
  $('year').textContent = years ? `Year ${Math.floor(2000 + (S.mjd - 51544.5) / 365.25 + years)}` : 'Today';
  $('today-btn').hidden = years <= 0;
  $('play').textContent = playing ? 'Pause' : 'Play';
  $('play').setAttribute('aria-label', playing ? 'Pause orbit animation' : 'Play orbit animation');
  if (o.reach) {
    const yrs = Math.round(o.reach[2] / 10) * 10;
    $('period').textContent = `Period: ~${yrs.toLocaleString('en-US')} years${o.rough ? ' (rough)' : ''}`;
  } else $('period').textContent = '';
}

function focusSelected(instant = false) {
  const o = S.objects.find(x => x.name === chosen);
  if (!o) return;
  turning = false;
  if (mode === 'solar') {
    solarTarget = 'selected';
    updateToolbarState();
    go3D(focusSolarTarget(o, false), instant);
  } else if (mode === 'orbits') {
    if (!o.orbit) { playing = false; years = 0; mode = 'solar'; solarTarget = 'selected'; updateToolbarState(); clock(); go3D(focusSolarTarget(o, false), instant); return; }
    updateToolbarState();
    go3D(orbitFrameTarget(o), instant);
  } else {
    skyPreset = 'focus';
    updateToolbarState();
    goSky({ a: o.ra, h: o.dec, z: skyFocusZoom(o) }, instant);
  }
}

function centerOnSun(instant = false) {
  if (!S.planets) return;
  if (mode !== 'solar') { mode = 'solar'; playing = false; years = 0; }
  solarTarget = 'sun'; turning = false;
  updateToolbarState();
  certain(S.objects.find(x => x.name === chosen));
  go3D(sunOverviewTarget(), instant);
}

function zoomToField(instant = false) {
  if (mode !== 'sky') { mode = 'sky'; playing = false; years = 0; }
  skyPreset = 'field';
  updateToolbarState();
  const o = S.objects.find(x => x.name === chosen);
  const target = S.objects.length === 1 && o ? [o.ra, o.dec] : S.center;
  goSky({ a: target[0], h: target[1], z: skyFieldZoom() }, instant);
}

function showWholeSky(instant = false) {
  if (mode !== 'sky') { mode = 'sky'; playing = false; years = 0; }
  skyPreset = 'whole';
  updateToolbarState();
  goSky({ a: S.center[0], h: S.center[1], z: 1.15 }, instant);
}

function resetView() {
  if (mode === 'solar') centerOnSun(false);
  else if (mode === 'orbits') {
    playing = false; years = 0; clock();
    const o = S.objects.find(x => x.name === chosen);
    if (o?.orbit) go3D(orbitFrameTarget(o), false);
  } else zoomToField(false);
}

function show(m, instant = false) {
  if (m === 'orbits' && !S.objects.find(o => o.name === chosen)?.orbit && withOrbit.length) {
    choose(withOrbit[0].name, { focus: false });
  }
  if (m !== 'orbits') { playing = false; years = 0; }
  mode = m;
  if (m !== 'solar') turning = false;
  const o = S.objects.find(x => x.name === chosen);
  certain(o); updateToolbarState(); clock();
  if (m === 'solar') {
    go3D(solarTarget === 'selected' ? focusSolarTarget(o, false) : sunOverviewTarget(), instant);
  } else if (m === 'orbits' && o?.orbit) {
    go3D(orbitFrameTarget(o), instant);
  } else if (m === 'sky') {
    if (skyPreset === 'whole') showWholeSky(instant);
    else if (skyPreset === 'focus') focusSelected(instant);
    else zoomToField(instant);
  }
}

function syncSkyPreset() {
  const o = S.objects.find(x => x.name === chosen);
  const fz = skyFieldZoom();
  const offDeg = o ? Math.acos(clamp(dot(unit(camSky.a, camSky.h), unit(o.ra, o.dec)), -1, 1)) / rad : 99;
  const pxPerDeg = (skyBaseK() * camSky.z / 2) * rad;
  const focusTolDeg = (Math.min(W, H) * 0.18) / Math.max(pxPerDeg, 1e-4);
  if (camSky.z < 2.2) skyPreset = 'whole';
  else if (camSky.z >= fz * 1.4 && offDeg <= focusTolDeg) skyPreset = 'focus';
  else skyPreset = 'field';
  updateToolbarState();
}

function zoom(f) {
  anim = null; turning = false;
  if (mode === 'sky') {
    camSky.z = clamp(camSky.z * f, 0.65, skyMaxZoom());
    syncSkyPreset();
  } else {
    cam3d.s = clamp(cam3d.s * f, 0.0008, 0.25);
  }
  draw();
}

function turn(dx, dy) {
  anim = null; turning = false;
  if (mode === 'sky') {
    const pxPerDeg = (skyBaseK() * camSky.z / 2) * rad;
    const s = 1 / Math.max(pxPerDeg, 1e-4);
    camSky.a = ((camSky.a + dx * s / Math.max(0.18, Math.cos(camSky.h * rad))) % 360 + 360) % 360;
    camSky.h = clamp(camSky.h + dy * s, -89.5, 89.5);
    syncSkyPreset();
  } else {
    cam3d.a -= dx * 0.36;
    cam3d.h = clamp(cam3d.h + dy * 0.36, -86, 86);
  }
  draw();
}

// Animation loop (smooth focus transitions, orbit playback, gentle solar drift when motion is allowed).
let seen = true, lastT = 0;
new IntersectionObserver(e => { seen = e[0].isIntersecting; }).observe(canvas);
function tick(t) {
  const dt = lastT ? Math.min(t - lastT, 50) : 16;
  let moved = false;
  if (anim) {
    const u = anim.dur ? clamp((t - anim.t0) / anim.dur, 0, 1) : 1;
    const e = 1 - (1 - u) ** 3;
    if (anim.kind === '3d') {
      cam3d.a = lerpAngle(anim.from.a, anim.to.a, e);
      cam3d.h = anim.from.h + (anim.to.h - anim.from.h) * e;
      cam3d.s = anim.from.s * (anim.to.s / anim.from.s) ** e;
      cam3d.orbitMix = anim.from.orbitMix + (anim.to.orbitMix - anim.from.orbitMix) * e;
      cam3d.pivot = [0, 1, 2].map(i => anim.from.pivot[i] + (anim.to.pivot[i] - anim.from.pivot[i]) * e);
    } else {
      camSky.a = ((lerpAngle(anim.from.a, anim.to.a, e) % 360) + 360) % 360;
      camSky.h = anim.from.h + (anim.to.h - anim.from.h) * e;
      camSky.z = anim.from.z * (anim.to.z / anim.from.z) ** e;
    }
    if (u >= 1) anim = null;
    moved = true;
  } else if (turning && seen && mode === 'solar' && solarTarget === 'sun') {
    cam3d.a += dt * 0.0024;
    moved = true;
  }
  if (playing && seen && mode === 'orbits') {
    const whole = cycle(S.objects.find(o => o.name === chosen));
    years = (years + whole * dt / 24000) % whole;
    clock(); moved = true;
  }
  if (moved) draw();
  lastT = t;
  requestAnimationFrame(tick);
}
new ResizeObserver(() => { draw(); }).observe(canvas);

// Toolbar button wiring.
if ($('solar')) $('solar').onclick = () => show('solar');
if ($('orbits')) $('orbits').onclick = () => show('orbits');
$('sky').onclick = () => show('sky');
$('focus').onclick = () => focusSelected(false);
if ($('sun-view')) $('sun-view').onclick = () => centerOnSun(false);
$('field-view').onclick = () => zoomToField(false);
$('whole-sky').onclick = () => showWholeSky(false);
$('reset').onclick = resetView;
$('near').onclick = () => zoom(1.45);
$('wide').onclick = () => zoom(1 / 1.45);
$('play').onclick = () => { playing = !playing; clock(); };
$('today-btn').onclick = () => { playing = false; years = 0; clock(); draw(); };
$('when').oninput = e => { playing = false; years = e.target.value / 1000 * cycle(S.objects.find(o => o.name === chosen)); clock(); draw(); };
$('full').onclick = () => {
  if (!document.fullscreenElement) viewerCard.requestFullscreen?.().catch(() => {});
  else document.exitFullscreen?.().catch(() => {});
};
document.addEventListener('fullscreenchange', () => {
  const on = document.fullscreenElement === viewerCard;
  $('full').setAttribute('aria-pressed', String(on));
  $('full').setAttribute('aria-label', on ? 'Exit fullscreen' : 'Enter fullscreen');
  $('full').textContent = on ? '✕' : '⛶';
  setTimeout(draw, 40);
});

// Pointer interactions: drag to orbit/pan, two-finger pinch-zoom, tap to select, double-click/double-tap to focus, hover tooltip.
const activePointers = new Map();
let dragDist = 0, pinchDist = 0, lastTap = 0, toastTimer = 0;
function nearestHit(cx, cy, maxR = 24) {
  const b = canvas.getBoundingClientRect(), x = cx - b.left, y = cy - b.top;
  let best = null, bestD = maxR;
  for (const [o, p] of hits) {
    const d = Math.hypot(p[0] - x, p[1] - y);
    if (d < bestD) { bestD = d; best = [o, p, d]; }
  }
  return best;
}
function updateTip(hit, cx, cy) {
  const tip = $('tip');
  if (!hit || activePointers.size) {
    if (hovered) { hovered = null; draw(); }
    tip.hidden = true; canvas.classList.remove('hovering'); return;
  }
  const [o] = hit;
  if (hovered !== o) { hovered = o; draw(); }
  canvas.classList.add('hovering');
  const b = stage.getBoundingClientRect();
  let sub = '';
  if (o.au) {
    const zText = o.at ? ` · ${Math.abs(o.at[2]).toFixed(1)} au ${o.at[2] < 0 ? 'below' : 'above'} ecliptic` : '';
    sub = (o.err ? `${o.au.toFixed(1)} ± ${o.err.toFixed(1)} au` : `${o.au.toFixed(2)} au`) + (o.reach ? ` · orbit ~${(Math.round(o.reach[2] / 10) * 10).toLocaleString('en-US')} yr` : zText);
  } else if (o.note) {
    sub = o.note.length > 74 ? o.note.slice(0, 72) + '…' : o.note;
  } else {
    sub = `${o.ra.toFixed(3)}°, ${o.dec.toFixed(3)}°`;
  }
  tip.replaceChildren(el('b', o.name), el('span', sub));
  tip.hidden = false;
  const px = cx - b.left, py = cy - b.top;
  const tw = tip.offsetWidth || 180, th = tip.offsetHeight || 50;
  tip.style.left = `${clamp(px + 14, 8, Math.max(8, W - tw - 8))}px`;
  tip.style.top = `${clamp(py - th - 12, 8, Math.max(8, H - th - 8))}px`;
}

canvas.onpointerdown = e => {
  canvas.setPointerCapture(e.pointerId);
  activePointers.set(e.pointerId, { x: e.clientX, y: e.clientY });
  $('tip').hidden = true; hovered = null;
  if (activePointers.size === 1) { dragDist = 0; canvas.classList.add('dragging'); }
  else if (activePointers.size === 2) {
    const [p1, p2] = [...activePointers.values()];
    pinchDist = Math.hypot(p2.x - p1.x, p2.y - p1.y);
    dragDist = 99;
  }
};
canvas.onpointermove = e => {
  if (!activePointers.size) {
    if (e.pointerType !== 'touch') updateTip(nearestHit(e.clientX, e.clientY, 22), e.clientX, e.clientY);
    return;
  }
  const prev = activePointers.get(e.pointerId);
  if (!prev) return;
  const dx = e.clientX - prev.x, dy = e.clientY - prev.y;
  activePointers.set(e.pointerId, { x: e.clientX, y: e.clientY });
  if (activePointers.size === 1) {
    dragDist += Math.abs(dx) + Math.abs(dy);
    if (dragDist > 2) turn(dx, dy);
  } else if (activePointers.size === 2) {
    const [p1, p2] = [...activePointers.values()];
    const d = Math.hypot(p2.x - p1.x, p2.y - p1.y);
    if (pinchDist > 8 && d > 8) zoom(d / pinchDist);
    pinchDist = d;
  }
};
function endPointer(e) {
  const wasSingle = activePointers.size === 1;
  activePointers.delete(e.pointerId);
  if (!activePointers.size) canvas.classList.remove('dragging');
  if (activePointers.size < 2) pinchDist = 0;
  if (!wasSingle || dragDist >= 7) return;
  const now = performance.now(), isDouble = now - lastTap < 330;
  lastTap = now;
  const hit = nearestHit(e.clientX, e.clientY, 26);
  if (hit) {
    selectObject(hit[0].name, { updateHash: true, focus: true, strongFocus: isDouble });
  } else if (isDouble) {
    focusSelected(false);
  } else if (mode === 'sky' && skyPreset === 'whole') {
    // Clicking inside the whole-sky locator ring zooms cleanly into the field.
    const b = canvas.getBoundingClientRect(), x = e.clientX - b.left, y = e.clientY - b.top;
    const f = unit(camSky.a, camSky.h), east = [-Math.sin(camSky.a * rad), Math.cos(camSky.a * rad), 0], north = cross(f, east);
    const k = skyBaseK() * camSky.z, z = dot(centerU, f);
    if (z > 0) {
      const s = k / (1 + z), cx = W / 2 - dot(centerU, east) * s, cy = H / 2 - dot(centerU, north) * s;
      if (Math.hypot(x - cx, y - cy) < 34) zoomToField(false);
    }
  }
}
canvas.onpointerup = endPointer;
canvas.onpointercancel = e => { activePointers.delete(e.pointerId); if (!activePointers.size) canvas.classList.remove('dragging'); };
canvas.onpointerleave = () => { if (!activePointers.size) updateTip(null, 0, 0); };

// Non-hijacking wheel zoom: zooms on Ctrl/Cmd+wheel (and trackpad pinch); normal scroll still scrolls the page cleanly.
canvas.addEventListener('wheel', e => {
  if (e.ctrlKey || e.metaKey) {
    e.preventDefault();
    zoom(Math.exp(-e.deltaY / 200));
  } else if (Math.abs(e.deltaY) > 12) {
    const toast = $('wheel-toast');
    toast.classList.add('show');
    clearTimeout(toastTimer);
    toastTimer = setTimeout(() => toast.classList.remove('show'), 1800);
  }
}, { passive: false });

// Keyboard controls: canvas arrows + global shortcuts (ignoring inputs and modifier combos).
canvas.onkeydown = e => {
  const k = { ArrowLeft: [-22, 0], ArrowRight: [22, 0], ArrowUp: [0, -22], ArrowDown: [0, 22] }[e.key];
  if (k) { e.preventDefault(); turn(...k); }
};
document.addEventListener('keydown', e => {
  if (e.ctrlKey || e.metaKey || e.altKey) return;
  const tag = document.activeElement?.tagName;
  if (tag === 'INPUT' || tag === 'TEXTAREA' || tag === 'SELECT') return;
  if (e.key === '+' || e.key === '=') { e.preventDefault(); zoom(1.35); }
  else if (e.key === '-' || e.key === '_') { e.preventDefault(); zoom(1 / 1.35); }
  else if (e.key === 'f' || e.key === 'F') { e.preventDefault(); focusSelected(false); }
  else if (e.key === 'r' || e.key === 'R') { e.preventDefault(); resetView(); }
  else if (e.key === '[') { e.preventDefault(); stepObject(-1); }
  else if (e.key === ']') { e.preventDefault(); stepObject(1); }
  else if (e.key === ' ' && mode === 'orbits' && tag !== 'A' && (tag !== 'BUTTON' || document.activeElement?.id === 'orbits')) { e.preventDefault(); playing = !playing; clock(); }
});

// Scalable object picker (compact pills for <=12, filterable scrollable grid for >12, plus Prev/Next everywhere).
const SAYS = {
  blink: S.planets ? 'Three visits, first plain and then with circles at the predicted places. The stars stay put.'
    : F.kind === 'periodic' ? 'Images of one night, in the order of the cycle. The line on the light curve marks the one on show.'
    : 'Images in time order. The ring on the light curve marks the one on show.',
  track: 'All visits along the path. The close-up follows the object, and the median beside it builds up the light that moves with it.',
  curve: F.kind === 'periodic' ? 'Brightness on every visit, laid over one cycle.' + (F.leveled ? ' The average level of each visit is fitted to the others, its shape and timing are not.' : '') : 'Brightness in every image.',
};

const manyObjects = S.objects.length > 12;
if (manyObjects) $('names').classList.add('many');
if (S.objects.length <= 6) $('filter').hidden = true;
if (S.objects.length < 2) $('picker').hidden = true;
$('filter').placeholder = `Filter ${S.objects.length} objects by name or note…`;

let filtered = [...S.objects];
function renderPickerList() {
  const list = $('names'); list.replaceChildren();
  for (const o of filtered) {
    const b = el('button');
    b.dataset.name = o.name;
    b.setAttribute('aria-pressed', String(o.name === chosen));
    if (o.orbit) { const d = el('span', '', 'orb-dot'); d.title = 'Has published orbit'; b.append(d); }
    b.append(o.name);
    b.onclick = () => selectObject(o.name, { updateHash: true, focus: true });
    list.append(b);
  }
  $('no-match').hidden = filtered.length > 0;
  updateCounts();
}
function updateCounts() {
  const idx = S.objects.findIndex(o => o.name === chosen);
  const total = S.objects.length;
  const q = $('filter').value.trim();
  $('obj-count').textContent = q
    ? `Showing ${filtered.length} of ${total} · selected #${idx + 1}`
    : `${idx + 1} of ${total}`;
  $('stage-name').textContent = chosen;
  $('stage-idx').textContent = `(${idx + 1}/${total})`;
  $('stage-cur').title = `${chosen} (${idx + 1} of ${total})`;
}
function stepObject(delta) {
  const pool = filtered.length ? filtered : S.objects;
  if (pool.length < 2) return;
  const i = pool.findIndex(o => o.name === chosen);
  const next = pool[(i < 0 ? 0 : i + delta + pool.length) % pool.length];
  selectObject(next.name, { updateHash: true, focus: true });
}
$('filter').oninput = () => {
  const q = $('filter').value.trim().toLowerCase();
  filtered = q ? S.objects.filter(o => o.name.toLowerCase().includes(q) || (o.note || '').toLowerCase().includes(q)) : [...S.objects];
  renderPickerList();
};
$('filter').onkeydown = e => { if (e.key === 'Escape' && $('filter').value) { $('filter').value = ''; $('filter').oninput(); } };
$('prev-obj').onclick = $('stage-prev').onclick = () => stepObject(-1);
$('next-obj').onclick = $('stage-next').onclick = () => stepObject(1);

function choose(name, opts = {}) {
  const o = S.objects.find(x => x.name === name);
  if (!o) return;
  chosen = name; years = 0;
  const list = $('names');
  for (const b of list.children) {
    const on = b.dataset.name === name;
    b.setAttribute('aria-pressed', String(on));
    if (on && manyObjects && opts.scrollPicker !== false) {
      // Scroll only the picker container itself so stepping objects never hijacks page scroll.
      const lr = list.getBoundingClientRect(), br = b.getBoundingClientRect();
      if (br.top < lr.top + 6) list.scrollTop -= (lr.top + 6 - br.top);
      else if (br.bottom > lr.bottom - 6) list.scrollTop += (br.bottom - (lr.bottom - 6));
    }
  }
  updateCounts();

  // Key facts for the selected object.
  const facts = $('facts'); facts.replaceChildren();
  const fact = (big, small) => { const d = el('div', '', 'fact'); d.append(el('b', big), small); facts.append(d); };
  if (o.err) fact(`${o.au.toFixed(1)} ± ${o.err.toFixed(1)} au`, 'from the Sun, with three times the formal error');
  else if (o.au) fact(o.certain ? `${o.au.toFixed(2)} ± ${o.certain.today.toFixed(3)} au` : `${o.au.toFixed(1)} au`, `from the Sun, as its orbit gives it. Roman images alone gave ${o.images_au.toFixed(1)} ± ${o.images_err.toFixed(1)} au`);
  fact(`${o.ra.toFixed(4)}°, ${o.dec.toFixed(4)}°`, 'right ascension, declination');
  if (o.reach) fact(`${o.reach[0].toFixed(0)} to ${o.reach[1].toFixed(0)} au`, `closest and farthest, one orbit in about ${(Math.round(o.reach[2] / 10) * 10).toLocaleString('en-US')} years${o.rough ? ', still rough' : ''}`);
  if (o.path) {
    const [p, q] = [o.path[0], o.path.at(-1)];
    const m = Math.hypot((q[0] - p[0]) * Math.cos(p[1] * rad), q[1] - p[1]) * 3600;
    fact(`${m.toFixed(0)} arcsec`, 'moved across the sky during the survey');
  }
  if (o.note) { const [big, ...rest] = o.note.split(': '); fact(big, rest.join(': ') || 'status'); }

  // Load media ONLY for the currently selected object (never eagerly load unselected objects).
  const shots = $('shots'); shots.replaceChildren();
  for (const k of ['blink', 'track', 'curve']) {
    const file = F.media[name]?.[k]; if (!file) continue;
    const fig = el('figure'), m = el(file.endsWith('mp4') ? 'video' : 'img');
    if (m.tagName === 'VIDEO') {
      Object.assign(m, { muted: true, loop: true, playsInline: true, autoplay: !still, controls: true });
      m.onerror = () => { const g = el('img'); g.alt = `${name}: ${SAYS[k]}`; g.src = file.replace('.mp4', '.gif'); m.replaceWith(g); };
    } else {
      m.alt = `${name}: ${SAYS[k]}`;
    }
    m.src = file; fig.append(m, el('figcaption', SAYS[k])); shots.append(fig);
  }

  window.dispatchEvent(new CustomEvent('finding:select', { detail: { name, object: o } }));

  if (mode === 'orbits' && !o.orbit) {
    playing = false; years = 0; mode = 'solar'; solarTarget = 'selected';
  }
  certain(o); updateToolbarState(); clock();

  if (opts.focus) {
    if (mode === 'solar') {
      turning = false; solarTarget = 'selected'; updateToolbarState();
      go3D(focusSolarTarget(o, !opts.strongFocus), Boolean(opts.instant));
    } else if (mode === 'orbits') {
      go3D(orbitFrameTarget(o), Boolean(opts.instant));
    } else {
      const wantZ = opts.strongFocus ? skyFocusZoom(o) : Math.max(camSky.z, skyFieldZoom());
      skyPreset = opts.strongFocus ? 'focus' : (wantZ > skyFieldZoom() * 1.4 ? 'focus' : 'field');
      updateToolbarState();
      goSky({ a: o.ra, h: o.dec, z: wantZ }, Boolean(opts.instant));
    }
  } else {
    draw();
  }
}

function selectObject(name, opts = {}) {
  if (opts.updateHash) history.replaceState(null, '', '#' + encodeURIComponent(name));
  choose(name, opts);
}

renderPickerList();

// Meaning, flow, and updates sections.
if (!F.meaning) { $('meaning').remove(); $('jump-meaning')?.remove(); }
else {
  const m = F.meaning, box = $('meaning');
  const list = (title, rows) => {
    if (!rows?.length) return;
    const dl = el('dl');
    for (const r of rows) { const dt = el('dt', r.what.replace(/\.$/, '')); if (r.verdict) dt.append(el('span', r.verdict)); dl.append(dt, el('dd', r.why)); }
    if (title) box.append(el('h3', title)); box.append(dl);
  };
  box.append(el('p', m.probably, 'main')); list('', m.groups);
  list('Other explanations', m.others); list('What would settle it', m.next);
  if (m.sources?.length) {
    const p = el('p', 'Sources: ', 'from-where');
    m.sources.forEach((s, i) => { const a = el('a', s.text); a.href = s.url; p.append(i ? ', ' : '', a); });
    box.append(p);
  }
}
if (!F.flow?.length) { $('flow').remove(); $('jump-flow')?.remove(); }
else for (const s of F.flow) {
  const li = el('li'), from = el('div'), step = el('div', '', 'step'), out = el('div');
  for (const x of s.from || []) from.append(el('div', x, 'from'));
  step.append(el('h3', s.step), el('p', s.text));
  if (s.tool) step.append(el('code', s.tool));
  if (s.methods?.length) {
    const p = el('p', 'How this works: ', 'methods');
    s.methods.forEach((m, i) => { const a = el('a', m.title); a.href = `${F.methods}#${m.id}`; p.append(i ? ', ' : '', a); });
    step.append(p);
  }
  if (s.count) { const d = el('div', '', 'left'); d.append(el('b', s.count), s.unit); step.append(d); }
  for (const x of s.out) out.append(el('div', `${x.count} ${x.why}`.trim(), 'out'));
  li.append(from, step, out); $('steps').append(li);
}
if (!F.log?.length) { $('updates').remove(); $('jump-updates')?.remove(); }
else {
  const day = d => new Date(d + 'Z').toLocaleDateString('en-US', { day: 'numeric', month: 'long', year: 'numeric', timeZone: 'UTC' });
  const log = [...F.log].sort((x, y) => y.when.localeCompare(x.when)), a = el('a', 'What changed');
  a.href = '#updates';
  $('updated').append(`Last updated ${day(log[0].when)}. `, a);
  for (const x of log) $('updates').querySelector('dl').append(el('dt', day(x.when)), el('dd', x.text));
}

// URL hash deep-linking (#NAME opens straight onto that object).
const asked = () => {
  try { const n = decodeURIComponent(location.hash.slice(1)); return S.objects.some(o => o.name === n) && n; }
  catch { return false; }
};
onhashchange = () => { const n = asked(); if (n) choose(n, { focus: true }); };

// Initial layout measurement, initial framing, and initial selection.
W = canvas.clientWidth || 800; H = canvas.clientHeight || 480;
const initialHash = asked();
const initialName = initialHash || chosen;
if (initialHash && S.planets) solarTarget = 'selected';
choose(initialName, { focus: false, scrollPicker: false });
show(mode, true);
if (initialHash) focusSelected(true);
requestAnimationFrame(tick);
document.fonts?.ready.then(draw);
}
