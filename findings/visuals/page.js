// The maps that turn, the images of the chosen object, and the steps. Data comes from finding.js and sky.js.
{
const F = window.FINDING, SKY = window.SKY, S = F.scene, $ = id => document.getElementById(id);
const FIND = '#ff7a52', KNOWN = '#5fa8e8', INK = '#f2f1ec', SOFT = '#a5a8b0';
const el = (tag, text, cls) => { const e = document.createElement(tag); if (text) e.textContent = text; if (cls) e.className = cls; return e; };
const rad = Math.PI / 180, dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const unit = (ra, dec) => [Math.cos(dec * rad) * Math.cos(ra * rad), Math.cos(dec * rad) * Math.sin(ra * rad), Math.sin(dec * rad)];
const canvas = $('view'), c = canvas.getContext('2d'), still = matchMedia('(prefers-reduced-motion: reduce)').matches;
const far = S.planets ? S.objects.reduce((a, o) => [a[0] + o.at[0], a[1] + o.at[1]], [0, 0]) : [1, 0];
const start = Math.atan2(far[1], far[0]) / rad - 90;
let chosen = F.lead, mode = S.planets ? 'solar' : 'sky', turning = !still, hits = [], W = 0, H = 0;
const at = { solar: { a: start, h: 30, z: 1 }, orbits: { a: start, h: 42, z: 1 }, sky: { a: S.center[0], h: S.center[1], z: 1 } };
const withOrbit = S.objects.filter(o => o.orbit);
let fit = 0, years = 0, playing = false;  // fit: 0 shows where the objects are today, 1 a whole orbit
$('summary').textContent = F.summary;
for (const x of F.links || []) { const a = el('a', x.text); a.href = x.url; $('links').append(a); }
$('how').textContent = F.flow_title;
if (!S.planets) $('solar').remove();
if (!withOrbit.length) $('orbits').remove(); else if (withOrbit.length > 1) $('orbits').textContent = 'Whole orbits';

function line(points, color, width, dash) {
  c.beginPath();
  let down = false;
  for (const p of points) { if (!p) { down = false; continue; } down ? c.lineTo(p[0], p[1]) : c.moveTo(p[0], p[1]); down = true; }
  c.strokeStyle = color; c.lineWidth = width; c.setLineDash(dash || []); c.stroke(); c.setLineDash([]);
}
function disc(p, r, color, edge) { c.beginPath(); c.arc(p[0], p[1], r, 0, 7); c.fillStyle = color; c.fill(); if (edge) { c.strokeStyle = edge; c.lineWidth = 2; c.stroke(); } }
function word(text, p, dx, dy, color, size = 13, weight = 400) { c.font = `${weight} ${size}px "Schibsted Grotesk",system-ui,sans-serif`; c.fillStyle = color; c.fillText(text, p[0] + dx, p[1] + dy); }

// How far the distance could be off: a line with a stop at each end.
function bar(p, q) {
  if (!p || !q) return;
  const x = q[0] - p[0], y = q[1] - p[1], n = Math.hypot(x, y) || 1, u = -y / n * 5, v = x / n * 5;
  line([p, q], FIND, 2);
  for (const e of [p, q]) line([[e[0] - u, e[1] - v], [e[0] + u, e[1] + v]], FIND, 2);
}
// Where a body is, so many years after the day of the images. Only the Sun pulls on it here.
function along([a, e, i, node, peri, mean], after) {
  const m = ((mean + after * 360 / a ** 1.5) % 360 + 360) % 360 * rad;
  let x = m + e * Math.sin(m);
  for (let n = 0; n < 30; n++) x -= (x - e * Math.sin(x) - m) / (1 - e * Math.cos(x));
  const p = a * (Math.cos(x) - e), q = a * Math.sqrt(1 - e * e) * Math.sin(x), w = peri * rad, o = node * rad, t = i * rad;
  const u = p * Math.cos(w) - q * Math.sin(w), s = p * Math.sin(w) + q * Math.cos(w);
  return [u * Math.cos(o) - s * Math.sin(o) * Math.cos(t), u * Math.sin(o) + s * Math.cos(o) * Math.cos(t), s * Math.sin(t)];
}
const cycle = o => o.elements ? o.elements[0] ** 1.5 : 1;  // years
// The middle and the size of an orbit, to fill the view with it.
function extent(o) {
  const mid = [0, 1, 2].map(i => { const x = o.orbit.map(p => p[i]); return (Math.min(...x) + Math.max(...x)) / 2; });
  return [mid, Math.max(...o.orbit.map(p => Math.hypot(p[0] - mid[0], p[1] - mid[1], p[2] - mid[2])))];
}

function solar() {
  const v = at[mode], a = v.a * rad, h = v.h * rad, near = Math.max(62, ...S.objects.map(o => o.au));
  const now = S.objects.find(o => o.name === chosen), [mid, size] = now.orbit ? extent(now) : [[0, 0, 0], near];
  const mix = (x, y) => x + (y - x) * fit, reach = mix(near, size), eye = mix(260, Math.max(260, size * 4));
  const k = Math.min(W / 2.3, H / mix(1.35, 2.1)) / reach * v.z, later = years > 0;
  const right = [-Math.sin(a), Math.cos(a), 0], back = [Math.cos(h) * Math.cos(a), Math.cos(h) * Math.sin(a), Math.sin(h)];
  const up = [back[1] * right[2] - back[2] * right[1], back[2] * right[0] - back[0] * right[2], back[0] * right[1] - back[1] * right[0]];
  const to = g => { const p = [g[0] - mid[0] * fit, g[1] - mid[1] * fit, g[2] - mid[2] * fit], d = dot(p, back); if (d > eye * 0.96) return null; const z = eye / (eye - d); return [W / 2 + dot(p, right) * z * k, H / 2 - dot(p, up) * z * k + fit * 14, d]; };
  if (!later) for (const b of S.bodies) { const p = to(b); if (p) { c.fillStyle = p[2] > 0 ? '#9ea4b2a0' : '#7c828f70'; c.fillRect(p[0], p[1], 1.6, 1.6); } }
  for (const p of S.planets) {
    line(p.orbit.map(to), '#6d7382', 1.2);
    // The inner planets go round too fast to follow while centuries pass.
    if (later && !['Uranus', 'Neptune'].includes(p.name)) continue;
    const q = to(later ? along(p.elements, years) : p.at); if (!q) continue;
    disc(q, 3.5, '#c3c7d1'); if ((fit > 0.5 ? p.name === 'Neptune' : !['Earth', 'Jupiter'].includes(p.name)) || v.z > 2.5) word(p.name, q, 7, 15, SOFT);
  }
  const sun = to([0, 0, 0]); disc(sun, 5, '#fff3cf'); word('Sun', sun, -30, -6, INK);
  const place = o => later ? o.elements && along(o.elements, years) : o.at;
  for (const o of S.objects) {
    const g = place(o), p = g && to(g); if (!p) continue;
    const on = o.name === chosen;
    if (!later) line([to(S.here), p], on ? '#ff7a52b0' : '#ff7a5238', on ? 1.6 : 1);
    line([p, to([g[0], g[1], 0])], '#5a5f6c', 1);
    if (o.orbit) line(o.orbit.map(to), on ? KNOWN : '#5fa8e870', on ? 2.2 : 1.3, o.rough && [7, 5]);
    if (!later && o.near) bar(to(o.near), to(o.far));
    if (on && o.orbit && fit > 0.6) for (const [i, text] of [[0, `Closest: ${o.reach[0].toFixed(0)} au`], [180, `Farthest: ${o.reach[1].toFixed(0)} au`]]) {
      const q = to(o.orbit[i]); if (!q) continue;
      disc(q, 3.5, '#0c0d10', KNOWN); c.font = '400 14px "Schibsted Grotesk",system-ui,sans-serif';
      const wide = c.measureText(text).width; word(text, q, q[0] + wide + 14 > W ? -wide - 10 : 10, i ? 20 : -10, '#a9d0f2', 14);
    }
  }
  spots(o => { const g = place(o); return g && to(g); }, later);
  const orbits = withOrbit;
  if (later) { $('says').textContent = 'Only the Sun pulls on them here, so centuries ahead is approximate.' + (orbits.length < S.objects.length ? ' Bodies without an orbit are left out.' : '') + ' The planets inside Uranus are too fast to show.'; return; }
  $('says').textContent = (orbits.length ? 'Blue: published orbits.' + (orbits.some(o => o.rough) ? ' Dashed: still rough, without a known error.' : '') + (orbits.length < S.objects.length ? ' For the others only direction and distance are known, the distance within the red bar.' : '') : 'No orbit is known yet, so none is drawn. Direction and distance are measured, the distance within the red bar.') + ' Gray dots: known distant bodies on the same day.';
}

function sky() {
  const v = at.sky, f = unit(v.a, v.h), east = [-Math.sin(v.a * rad), Math.cos(v.a * rad), 0], k = Math.min(W, H * 1.6) / 1.25 * v.z;
  const north = [f[1] * east[2] - f[2] * east[1], f[2] * east[0] - f[0] * east[2], f[0] * east[1] - f[1] * east[0]];
  const place = u => { const z = dot(u, f); if (z < -0.3) return null; const s = k / (1 + z); return [W / 2 - dot(u, east) * s, H / 2 - dot(u, north) * s]; };
  const to = p => place(unit(p[0], p[1]));
  for (const x of SKY.constellations) { for (const l of x.lines) line(l.map(to), '#4d5363', 1); const p = to(x.at); if (p) word(x.name, p, -20, 0, '#8990a0'); }
  for (const s of SKY.stars) { const p = to(s); if (p && p[0] > 0 && p[0] < W && p[1] > 0 && p[1] < H) disc(p, Math.max(0.5, (5.8 - s[2]) * 0.62), '#e9ebf2'); }
  const t = 23.4393 * rad, ring = [];
  for (let i = 0; i <= 360; i += 3) ring.push(place([Math.cos(i * rad), Math.sin(i * rad) * Math.cos(t), Math.sin(i * rad) * Math.sin(t)]));
  line(ring, '#c9b77ca0', 1.2);
  for (const s of S.field || []) line(s.map(to), FIND, 1.5);
  spots(o => to([o.ra, o.dec]));
  if (v.z < 6) { const p = to(S.center); if (p) { const r = Math.max(24, 0.05 * k); c.beginPath(); c.arc(p[0], p[1], r, 0, 7); c.strokeStyle = FIND; c.lineWidth = 2; c.stroke(); word(F.field, p, r + 8, -r * 0.6, INK, 16, 700); } }
  $('says').textContent = `In the constellation ${S.place}. Yellow line: the plane of the planets. Zoom in for the objects.`;
}

function spots(where, later) {
  hits = [];
  for (const o of S.objects) { const p = where(o); if (p) hits.push([o, p]); }
  const close = mode !== 'sky' || at.sky.z >= 6;
  for (const [o, p] of hits) if (o.name !== chosen) disc(p, close ? 5 : 1.8, FIND, close && '#0c0d10');
  for (const [o, p] of hits) if (o.name === chosen) {
    disc(p, close ? 7.5 : 3, FIND, close && INK); if (!close) continue;
    const text = o.name + (o.au && !later ? `, ${o.err ? `${o.au.toFixed(1)} ± ${o.err.toFixed(1)}` : o.au.toFixed(0)} au` : '');
    c.font = '700 16px "Schibsted Grotesk",system-ui,sans-serif';
    const wide = c.measureText(text).width, fits = p[0] + wide + 20 < W;
    word(text, p, fits ? 13 : Math.max(8 - p[0], -wide - 13), fits ? 5 : 26, INK, 16, 700);
  }
}

// Beside the map: how far off the distance could be in each year, for a body with an orbit. The axis fits the body, so its numbers matter.
function certain(o) {
  const box = $('certain'), g = o.certain; box.hidden = !g || mode === 'sky'; if (box.hidden) return;
  const svg = box.querySelector('svg'), L = 46, R = 304, T = 8, B = 128, most = Math.max(...g.au), last = g.from + g.au.length - 1;
  const step = [1, 2, 5].flatMap(n => [-4, -3, -2, -1, 0].map(p => n * 10 ** p)).sort((a, b) => a - b).find(s => s * 2 >= most) || most, top = Math.max(most * 1.05, step);
  const x = y => L + (y - g.from) / (last - g.from) * (R - L), y = v => (T + B) / 2 - v / top * (B - T) / 2, size = v => v.toFixed(Math.max(0, -Math.floor(Math.log10(v))));
  const add = (tag, at, text) => { const e = document.createElementNS('http://www.w3.org/2000/svg', tag); for (const k in at) e.setAttribute(k, at[k]); if (text) e.textContent = text; svg.append(e); return e; };
  const today = 2000 + (S.mjd - 51544.5) / 365.25, value = t => { const i = Math.min(Math.floor(t - g.from), g.au.length - 2), f = t - g.from - i; return g.au[i] * (1 - f) + g.au[i + 1] * f; };
  svg.replaceChildren();
  box.querySelector('h3').textContent = 'How far off its distance could be';
  for (let v = -Math.floor(top / step) * step; v <= top; v += step) {
    const zero = Math.abs(v) < step / 2;
    add('line', { x1: L, x2: R, y1: y(v), y2: y(v), stroke: '#2b2e37' });
    add('text', { x: L - 6, y: y(v) + 4, 'text-anchor': 'end' }, zero ? '0' : (v > 0 ? '+' : '−') + size(Math.abs(v)));
  }
  for (let t = Math.ceil(g.from / 20) * 20; t <= last; t += 20) add('text', { x: x(t), y: 164, 'text-anchor': t === last ? 'end' : 'middle' }, t);
  const line = s => g.au.map((v, i) => `${x(g.from + i).toFixed(1)},${y(s * v).toFixed(1)}`);
  add('polygon', { points: [...line(1), ...line(-1).reverse()].join(' '), fill: KNOWN, 'fill-opacity': 0.28 });
  for (const s of [1, -1]) add('polyline', { points: line(s).join(' '), fill: 'none', stroke: KNOWN, 'stroke-width': 1.5 });
  // The years with images, or the stretch of them if that is all the catalog tells.
  if (g.span) add('line', { x1: x(g.span[0]), x2: x(g.span[1]), y1: 141, y2: 141, stroke: INK, 'stroke-width': 4 });
  for (const t of g.images) add('line', { x1: x(t), x2: x(t), y1: 136, y2: 146, stroke: INK, 'stroke-width': 1.2, 'stroke-opacity': 0.8 });
  const first = g.span ? g.span[0] : g.images[0]; add('text', { x: x(first) - 6, y: 145, 'text-anchor': 'end' }, 'Images');
  add('circle', { cx: x(today), cy: y(0), r: 4.5, fill: FIND, stroke: '#0c0d10', 'stroke-width': 2 });
  const hair = add('line', { y1: T, y2: 132, stroke: SOFT, visibility: 'hidden' }), say = box.querySelector('p');
  const tell = t => {
    say.textContent = t ? `${t}: ± ${value(t).toFixed(3)} au, or ${Math.round(value(t) * 149.6)} million km` : `In au, at true size. December 2026: ± ${g.today.toFixed(3)} au, or ${g.today * 149.6 < 1 ? (g.today * 149.6).toFixed(1) : Math.round(g.today * 149.6)} million km. Orange: that day.`;
    hair.setAttribute('visibility', t ? 'visible' : 'hidden'); if (t) { hair.setAttribute('x1', x(t)); hair.setAttribute('x2', x(t)); }
  };
  let on = Math.round(today);
  svg.onpointermove = svg.onpointerdown = e => { const b = svg.getBoundingClientRect(); on = Math.round(Math.min(last, Math.max(g.from, g.from + ((e.clientX - b.left) / b.width * 312 - L) / (R - L) * (last - g.from)))); tell(on); };
  svg.onpointerleave = svg.onblur = () => tell();
  svg.onkeydown = e => { const d = { ArrowLeft: -1, ArrowRight: 1 }[e.key]; if (d) { e.preventDefault(); on = Math.min(last, Math.max(g.from, on + d)); tell(on); } };
  svg.setAttribute('aria-label', `Error of the distance from ${g.from} to ${last}: ± ${g.au[0].toFixed(3)} au in ${g.from}, ± ${g.today.toFixed(3)} au in December 2026, ± ${g.au.at(-1).toFixed(3)} au in ${last}.`);
  tell();
}
function draw() {
  const d = devicePixelRatio || 1; W = canvas.clientWidth; H = canvas.clientHeight;
  if (canvas.width !== Math.round(W * d) || canvas.height !== Math.round(H * d)) { canvas.width = Math.round(W * d); canvas.height = Math.round(H * d); }
  c.setTransform(d, 0, 0, d, 0, 0); c.clearRect(0, 0, W, H);
  mode === 'sky' ? sky() : solar();
}
function clock() {
  const o = S.objects.find(x => x.name === chosen);
  $('when').value = years / cycle(o) * 1000; $('year').textContent = years ? `Year ${Math.floor(2000 + (S.mjd - 51544) / 365.25 + years)}` : 'Today';
  $('play').textContent = playing ? 'Pause' : 'Play';
}
let seen = true, last = 0;
new IntersectionObserver(e => { seen = e[0].isIntersecting; }).observe(canvas);
function tick(t) {
  const past = Math.min(t - last, 50), want = mode === 'orbits' ? 1 : 0;
  let moved = false;
  if (turning && seen && mode === 'solar') { at.solar.a += past * 0.004; moved = true; }
  if (mode !== 'sky' && fit !== want) { fit = still || Math.abs(want - fit) < 0.004 ? want : fit + (want - fit) * Math.min(1, past / 160); moved = true; }
  // One whole orbit takes 24 seconds.
  if (playing && seen) { const whole = cycle(S.objects.find(o => o.name === chosen)); years = (years + whole * past / 24000) % whole; clock(); moved = true; }
  if (moved) draw();
  last = t; requestAnimationFrame(tick);
}
new ResizeObserver(draw).observe(canvas);
function show(m) {
  if (m === 'orbits' && !S.objects.find(o => o.name === chosen).orbit) choose(withOrbit[0].name);
  if (m !== 'orbits') { playing = false; years = 0; }
  mode = m; $('time').hidden = m !== 'orbits';
  for (const k of ['solar', 'orbits', 'sky']) if ($(k)) $(k).setAttribute('aria-pressed', k === m);
  certain(S.objects.find(o => o.name === chosen)); clock(); draw();
}
function zoom(f) { const v = at[mode]; v.z = Math.min(mode === 'sky' ? 60 : 12, Math.max(0.5, v.z * f)); draw(); }
function turn(dx, dy) {
  turning = false; const v = at[mode], s = mode !== 'sky' ? 0.35 : 70 / Math.min(W, H * 1.6) / v.z;
  v.a += (mode !== 'sky' ? -dx : dx / Math.max(0.2, Math.cos(v.h * rad))) * s; v.h = Math.min(89, Math.max(-89, v.h + dy * s)); draw();
}
if ($('solar')) $('solar').onclick = () => show('solar');
if ($('orbits')) $('orbits').onclick = () => show('orbits');
$('sky').onclick = () => show('sky');
$('play').onclick = () => { playing = !playing; clock(); };
$('when').oninput = e => { playing = false; years = e.target.value / 1000 * cycle(S.objects.find(o => o.name === chosen)); clock(); draw(); };
$('near').onclick = () => zoom(1.5); $('wide').onclick = () => zoom(1 / 1.5);
let held = null;
canvas.onpointerdown = e => { held = [e.clientX, e.clientY, 0]; canvas.setPointerCapture(e.pointerId); };
canvas.onpointermove = e => { if (!held) return; const dx = e.clientX - held[0], dy = e.clientY - held[1]; held = [e.clientX, e.clientY, held[2] + Math.abs(dx) + Math.abs(dy)]; turn(dx, dy); };
canvas.onpointerup = e => {
  const tap = held && held[2] < 6; held = null; if (!tap) return;
  const b = canvas.getBoundingClientRect(), near = hits.map(([o, p]) => [Math.hypot(p[0] - e.clientX + b.left, p[1] - e.clientY + b.top), o]).sort((x, y) => x[0] - y[0])[0];
  if (near && near[0] < 24) choose(near[1].name);
};
canvas.onpointercancel = () => { held = null; };
canvas.addEventListener('wheel', e => { if (!e.ctrlKey && !e.metaKey) return; e.preventDefault(); zoom(Math.exp(-e.deltaY / 200)); }, { passive: false });
canvas.onkeydown = e => { const k = { ArrowLeft: [-20, 0], ArrowRight: [20, 0], ArrowUp: [0, -20], ArrowDown: [0, 20] }[e.key]; if (k) { e.preventDefault(); turn(...k); } else if (e.key === '+' || e.key === '=') zoom(1.3); else if (e.key === '-') zoom(1 / 1.3); };

const SAYS = {
  blink: S.planets ? 'Three visits, first plain and then with circles at the predicted places. The stars stay put.'  : F.kind === 'periodic' ? 'Images of one night, in the order of the cycle. The line on the light curve marks the one on show.' : 'Images in time order. The ring on the light curve marks the one on show.',
  track: 'All visits along the path. The close-up follows the object, and the median beside it builds up the light that moves with it.',
  curve: F.kind === 'periodic' ? 'Brightness on every visit, laid over one cycle.' + (F.leveled ? ' The average level of each visit is fitted to the others, its shape and timing are not.' : '') : 'Brightness in every image.' };
function choose(name) {
  chosen = name; years = 0;
  for (const b of $('names').children) b.setAttribute('aria-pressed', b.textContent === name);
  const o = S.objects.find(x => x.name === name), facts = $('facts');
  facts.replaceChildren();
  const fact = (big, small) => { const d = el('div'); d.append(el('b', big), small); facts.append(d); };
  if (o.err) fact(`${o.au.toFixed(1)} ± ${o.err.toFixed(1)} au`, 'from the Sun, with three times the formal error');
  else if (o.au) fact(o.certain ? `${o.au.toFixed(2)} ± ${o.certain.today.toFixed(3)} au` : `${o.au.toFixed(1)} au`, `from the Sun, as its orbit gives it. The Roman images alone gave ${o.images_au.toFixed(1)} ± ${o.images_err.toFixed(1)}`);
  fact(`${o.ra.toFixed(4)}°, ${o.dec.toFixed(4)}°`, 'right ascension, declination');
  if (o.reach) fact(`${o.reach[0].toFixed(0)} to ${o.reach[1].toFixed(0)} au`, `closest and farthest, one orbit in about ${(Math.round(o.reach[2] / 10) * 10).toLocaleString('en-US')} years${o.rough ? ', still rough' : ''}`);
  if (o.path) { const [p, q] = [o.path[0], o.path.at(-1)], m = Math.hypot((q[0] - p[0]) * Math.cos(p[1] * rad), q[1] - p[1]) * 3600; fact(`${m.toFixed(0)} arcsec`, 'moved during the survey'); }
  if (o.note) { const [big, ...rest] = o.note.split(': '); fact(big, rest.join(': ') || 'status'); };
  const shots = $('shots'); shots.replaceChildren();
  for (const k of ['blink', 'track', 'curve']) {
    const file = F.media[name][k]; if (!file) continue;
    const f = el('figure'), m = el(file.endsWith('mp4') ? 'video' : 'img');
    if (m.tagName === 'VIDEO') Object.assign(m, { muted: true, loop: true, playsInline: true, autoplay: !still, controls: true }); else m.alt = `${name}: ${SAYS[k]}`;
    // A browser without this video format gets the GIF.
    if (m.tagName === 'VIDEO') m.onerror = () => { const g = el('img'); g.alt = `${name}: ${SAYS[k]}`; g.src = file.replace('.mp4', '.gif'); m.replaceWith(g); };
    m.src = file; f.append(m, el('figcaption', SAYS[k])); shots.append(f);
  }
  if (mode === 'orbits' && !o.orbit) return show('solar');
  certain(o); clock(); draw();
}
for (const o of S.objects) { const b = el('button', o.name); b.onclick = () => { choose(o.name); history.replaceState(null, '', '#' + encodeURIComponent(o.name)); }; $('names').append(b); }
if (S.objects.length < 2) $('names').hidden = true;
if (!F.meaning) $('meaning').remove();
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
  if (m.sources?.length) { const p = el('p', 'Sources: ', 'from-where'); m.sources.forEach((s, i) => { const a = el('a', s.text); a.href = s.url; p.append(i ? ', ' : '', a); }); box.append(p); }
}
if (!F.flow.length) $('flow').remove();
else for (const s of F.flow) {
  const li = el('li'), from = el('div'), step = el('div', '', 'step'), out = el('div');
  for (const x of s.from || []) from.append(el('div', x, 'from'));
  step.append(el('h3', s.step), el('p', s.text)); if (s.tool) step.append(el('code', s.tool));
  if (s.methods?.length) { const p = el('p', 'How this works: ', 'methods'); s.methods.forEach((m, i) => { const a = el('a', m.title); a.href = `${F.methods}#${m.id}`; p.append(i ? ', ' : '', a); }); step.append(p); }
  if (s.count) { const d = el('div', '', 'left'); d.append(el('b', s.count), s.unit); step.append(d); }
  for (const x of s.out) out.append(el('div', `${x.count} ${x.why}`.trim(), 'out'));
  li.append(from, step, out); $('steps').append(li);
}
if (!F.log?.length) $('updates').remove();
else {
  const day = d => new Date(d + 'Z').toLocaleDateString('en-US', { day: 'numeric', month: 'long', year: 'numeric', timeZone: 'UTC' });
  const log = [...F.log].sort((x, y) => y.when.localeCompare(x.when)), a = el('a', 'What changed'); a.href = '#updates';
  $('updated').append(`Last updated ${day(log[0].when)}. `, a);
  for (const x of log) $('updates').querySelector('dl').append(el('dt', day(x.when)), el('dd', x.text));
}
// A link can name the object to open with.
const asked = () => { const n = decodeURIComponent(location.hash.slice(1)); return S.objects.some(o => o.name === n) && n; };
onhashchange = () => { if (asked()) choose(asked()); };
show(mode); choose(asked() || chosen); requestAnimationFrame(tick);
document.fonts?.ready.then(draw);
}
