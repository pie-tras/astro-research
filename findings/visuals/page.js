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
const at = { solar: { a: start, h: 30, z: 1 }, sky: { a: S.centre[0], h: S.centre[1], z: 1 } };
$('summary').textContent = F.summary;
for (const x of F.links || []) { const a = el('a', x.text); a.href = x.url; $('links').append(a); }
$('how').textContent = F.flow_title;
if (!S.planets) $('solar').remove();

function line(points, colour, width, dash) {
  c.beginPath();
  let down = false;
  for (const p of points) { if (!p) { down = false; continue; } down ? c.lineTo(p[0], p[1]) : c.moveTo(p[0], p[1]); down = true; }
  c.strokeStyle = colour; c.lineWidth = width; c.setLineDash(dash || []); c.stroke(); c.setLineDash([]);
}
function disc(p, r, colour, edge) { c.beginPath(); c.arc(p[0], p[1], r, 0, 7); c.fillStyle = colour; c.fill(); if (edge) { c.strokeStyle = edge; c.lineWidth = 2; c.stroke(); } }
function word(text, p, dx, dy, colour, size = 13, weight = 400) { c.font = `${weight} ${size}px "Schibsted Grotesk",system-ui,sans-serif`; c.fillStyle = colour; c.fillText(text, p[0] + dx, p[1] + dy); }

function solar() {
  const v = at.solar, a = v.a * rad, h = v.h * rad, reach = Math.max(62, ...S.objects.map(o => o.au));
  const k = Math.min(W / 2.3, H / 1.35) / reach * v.z;
  const right = [-Math.sin(a), Math.cos(a), 0], back = [Math.cos(h) * Math.cos(a), Math.cos(h) * Math.sin(a), Math.sin(h)];
  const up = [back[1] * right[2] - back[2] * right[1], back[2] * right[0] - back[0] * right[2], back[0] * right[1] - back[1] * right[0]];
  const to = p => { const d = dot(p, back); if (d > 250) return null; const z = 260 / (260 - d); return [W / 2 + dot(p, right) * z * k, H / 2 - dot(p, up) * z * k, d]; };
  for (const b of S.bodies) { const p = to(b); if (p) { c.fillStyle = p[2] > 0 ? '#9ea4b2a0' : '#7c828f70'; c.fillRect(p[0], p[1], 1.6, 1.6); } }
  for (const p of S.planets) {
    line(p.orbit.map(to), '#6d7382', 1.2);
    const q = to(p.at); if (!q) continue;
    disc(q, 3.5, '#c3c7d1'); if (!['Earth', 'Jupiter'].includes(p.name) || v.z > 2.5) word(p.name, q, 7, 15, SOFT);
  }
  const sun = to([0, 0, 0]); disc(sun, 5, '#fff3cf'); word('Sun', sun, -30, -6, INK);
  for (const o of S.objects) {
    const p = to(o.at); if (!p) continue;
    const on = o.name === chosen;
    line([to(S.here), p], on ? '#ff7a52b0' : '#ff7a5238', on ? 1.6 : 1); line([p, to([o.at[0], o.at[1], 0])], '#5a5f6c', 1);
    if (o.orbit) line(o.orbit.map(to), on ? KNOWN : '#5fa8e870', on ? 2.2 : 1.3, o.rough && [7, 5]);
    line([to(o.near), to(o.far)], FIND, 3);
  }
  spots(o => to(o.at));
  const orbits = S.objects.filter(o => o.orbit);
  $('says').textContent = (orbits.length ? 'Blue: published orbits.' + (orbits.some(o => o.rough) ? ' Dashed: still rough.' : '') + (orbits.length < S.objects.length ? ' For the others only direction and distance are known.' : '') : 'No orbit is known yet, so none is drawn. Direction and distance are measured.') + ' Grey dots: known distant bodies on the same day.';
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
  if (v.z < 6) { const p = to(S.centre); if (p) { const r = Math.max(24, 0.05 * k); c.beginPath(); c.arc(p[0], p[1], r, 0, 7); c.strokeStyle = FIND; c.lineWidth = 2; c.stroke(); word(F.field, p, r + 8, -r * 0.6, INK, 16, 700); } }
  $('says').textContent = `In the constellation ${S.place}. Yellow line: the plane of the planets. Zoom in for the objects.`;
}

function spots(where) {
  hits = [];
  for (const o of S.objects) { const p = where(o); if (p) hits.push([o, p]); }
  const close = mode === 'solar' || at.sky.z >= 6;
  for (const [o, p] of hits) if (o.name !== chosen) disc(p, close ? 5 : 1.8, FIND, close && '#0c0d10');
  for (const [o, p] of hits) if (o.name === chosen) {
    disc(p, close ? 7.5 : 3, FIND, close && INK); if (!close) continue;
    const text = o.name + (o.au ? `, ${o.au.toFixed(0)} au` : '');
    c.font = '700 16px "Schibsted Grotesk",system-ui,sans-serif';
    const wide = c.measureText(text).width, fits = p[0] + wide + 20 < W;
    word(text, p, fits ? 13 : Math.max(8 - p[0], -wide - 13), fits ? 5 : 26, INK, 16, 700);
  }
}

function draw() {
  const d = devicePixelRatio || 1; W = canvas.clientWidth; H = canvas.clientHeight;
  if (canvas.width !== Math.round(W * d) || canvas.height !== Math.round(H * d)) { canvas.width = Math.round(W * d); canvas.height = Math.round(H * d); }
  c.setTransform(d, 0, 0, d, 0, 0); c.clearRect(0, 0, W, H);
  mode === 'solar' ? solar() : sky();
}
let seen = true, last = 0;
new IntersectionObserver(e => { seen = e[0].isIntersecting; }).observe(canvas);
function tick(t) { if (turning && seen && mode === 'solar') { at.solar.a += Math.min(t - last, 50) * 0.004; draw(); } last = t; requestAnimationFrame(tick); }
new ResizeObserver(draw).observe(canvas);
function show(m) { mode = m; for (const k of ['solar', 'sky']) if ($(k)) $(k).setAttribute('aria-pressed', k === m); draw(); }
function zoom(f) { const v = at[mode]; v.z = Math.min(mode === 'sky' ? 60 : 12, Math.max(0.5, v.z * f)); draw(); }
function turn(dx, dy) {
  turning = false; const v = at[mode], s = mode === 'solar' ? 0.35 : 70 / Math.min(W, H * 1.6) / v.z;
  v.a += (mode === 'solar' ? -dx : dx / Math.max(0.2, Math.cos(v.h * rad))) * s; v.h = Math.min(89, Math.max(-89, v.h + dy * s)); draw();
}
if ($('solar')) $('solar').onclick = () => show('solar');
$('sky').onclick = () => show('sky');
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
  curve: F.kind === 'periodic' ? 'Brightness on every visit, laid over one cycle.' : 'Brightness in every image.' };
function choose(name) {
  chosen = name;
  for (const b of $('names').children) b.setAttribute('aria-pressed', b.textContent === name);
  const o = S.objects.find(x => x.name === name), facts = $('facts');
  facts.replaceChildren();
  const fact = (big, small) => { const d = el('div'); d.append(el('b', big), small); facts.append(d); };
  if (o.au) fact(`${o.au.toFixed(1)} ± ${o.err < 0.1 ? o.err.toFixed(2) : o.err.toFixed(1)} au`, 'from the Sun, formal error');
  fact(`${o.ra.toFixed(4)}°, ${o.dec.toFixed(4)}°`, 'right ascension, declination');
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
  draw();
}
for (const o of S.objects) { const b = el('button', o.name); b.onclick = () => choose(o.name); $('names').append(b); }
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
show(mode); choose(chosen); requestAnimationFrame(tick);
document.fonts?.ready.then(draw);
}
