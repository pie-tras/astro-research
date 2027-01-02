// Interactive science-communication demos for How we search (methods.html).
// Zero external dependencies, fully offline, works over file:// and http://.
(function () {
  'use strict';

  const C = {
    bg: '#0c0d10',
    panel: '#171920',
    inset: '#111319',
    ink: '#f2f1ec',
    soft: '#a5a8b0',
    faint: '#3a3e48',
    grid: '#262932',
    find: '#ff7a52',
    known: '#5fa8e8',
    gold: '#e9cf8d',
    green: '#6fd19e',
    cyan: '#66d9e8'
  };
  const FONT = '"Schibsted Grotesk",system-ui,sans-serif';
  const REDUCED = window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches;

  function $(id) { return document.getElementById(id); }

  function setupCanvas(canvas, drawFn, heightFn) {
    if (!canvas) return null;
    const ctx = canvas.getContext('2d');
    function render() {
      const w = Math.max(260, Math.floor(canvas.clientWidth || canvas.parentElement.clientWidth || 600));
      const h = heightFn ? heightFn(w) : Math.max(200, Math.floor(canvas.clientHeight || 260));
      const dpr = Math.min(window.devicePixelRatio || 1, 2);
      canvas.style.height = h + 'px';
      if (canvas.width !== Math.round(w * dpr) || canvas.height !== Math.round(h * dpr)) {
        canvas.width = Math.round(w * dpr);
        canvas.height = Math.round(h * dpr);
      }
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.clearRect(0, 0, w, h);
      drawFn(ctx, w, h);
    }
    if (typeof ResizeObserver === 'function') {
      new ResizeObserver(render).observe(canvas);
    }
    window.addEventListener('resize', render, { passive: true });
    if (document.fonts && document.fonts.ready) document.fonts.ready.then(render);
    render();
    return render;
  }

  function seeded(seed) {
    let s = seed % 2147483647;
    if (s <= 0) s += 2147483646;
    return function () {
      s = (s * 16807) % 2147483647;
      return (s - 1) / 2147483646;
    };
  }

  function gauss(rng) {
    const u1 = Math.max(1e-7, rng());
    const u2 = rng();
    return Math.sqrt(-2 * Math.log(u1)) * Math.cos(2 * Math.PI * u2);
  }

  // ---------------------------------------------------------------------------
  // 1. Joining the dots (#linking) — polished existing interactive SVG toy
  // ---------------------------------------------------------------------------
  (function initLinkingToy() {
    const box = $('toy');
    if (!box) return;
    const NIGHTS = ['#34587c', '#42719f', '#5089bf', '#6ea7d8', '#9cc7ea', '#d6ebfb'];
    const NS = 'http://www.w3.org/2000/svg';
    const svg = box.querySelector('svg');
    const show = $('show');
    const mix = $('mix');
    const says = $('toysays');
    let on = false;
    let mixed = false;
    const rand = seeded(11);
    const add = (tag, at, text) => {
      const e = document.createElementNS(NS, tag);
      for (const k in at) e.setAttribute(k, at[k]);
      if (text !== undefined) e.textContent = text;
      svg.appendChild(e);
      return e;
    };
    const body = NIGHTS.map((_, i) => [92 + i * 46, 168 - i * 21 - i * i * 0.6, i]);
    const dots = [];
    while (dots.length < 84) {
      const x = 12 + rand() * 396;
      const y = 34 + rand() * 184;
      if ([...dots, ...body].every(d => Math.hypot(d[0] - x, d[1] - y) > 13)) {
        dots.push([x, y, Math.floor(rand() * 6)]);
      }
    }
    const order = [3, 0, 5, 1, 4, 2];

    function draw() {
      svg.replaceChildren();
      add('rect', { width: 420, height: 230, fill: C.inset, rx: 6 });
      add('text', { x: 12, y: 20, fill: C.soft, style: 'font-size:12px' }, 'Night 1');
      NIGHTS.forEach((col, i) => add('circle', { cx: 68 + i * 15, cy: 16, r: 4.5, fill: col }));
      add('text', { x: 162, y: 20, fill: C.soft, style: 'font-size:12px' }, 'Night 6');
      add('text', { x: 408, y: 20, 'text-anchor': 'end', fill: C.soft, style: 'font-size:11px' }, mixed ? 'Shuffled timestamps' : 'Real time order');

      const now = body.map(([x, y, n]) => [x, y, mixed ? order[n] : n]);
      const path = [...now].sort((a, b) => a[2] - b[2]);
      if (on) {
        add('polyline', {
          points: path.map(p => p[0].toFixed(1) + ',' + p[1].toFixed(1)).join(' '),
          fill: 'none', stroke: C.find, 'stroke-width': 2.2,
          'stroke-dasharray': mixed ? '5 4' : 'none'
        });
      }
      for (const [x, y, n] of dots) {
        add('circle', { cx: x, cy: y, r: 4.3, fill: NIGHTS[mixed ? (n * 5 + 2) % 6 : n], opacity: on ? 0.35 : 0.95 });
      }
      for (const [x, y, n] of now) {
        add('circle', {
          cx: x, cy: y, r: on ? 9.5 : 4.3,
          fill: NIGHTS[n], stroke: on ? C.find : 'none', 'stroke-width': 2
        });
        if (on) {
          add('text', {
            x, y: y + 4, 'text-anchor': 'middle',
            style: `font-size:11px;font-weight:700;fill:${n < 2 ? '#fff' : '#0c0d10'}`
          }, String(n + 1));
        }
      }
      show.setAttribute('aria-pressed', String(on));
      mix.setAttribute('aria-pressed', String(mixed));
      says.textContent = 'Simulation. ' + (on
        ? (mixed
          ? 'With the nights shuffled, the same six dots jump back and forth. No gravity-bound body moves like that, so the linker rejects it.'
          : 'Six dots lie along one smooth trajectory, one steady step further each night. The other 84 dots are random noise and single-night flaws.')
        : 'Each dot was seen on one night only. Six of them belong to one distant body. Click "Show the body" to reveal the track.');
    }

    show.addEventListener('click', () => { on = !on; draw(); });
    mix.addEventListener('click', () => { mixed = !mixed; on = true; draw(); });
    box.hidden = false;
    draw();
  })();

  // ---------------------------------------------------------------------------
  // 2. Parallax & Distance Simulator (#distance)
  // ---------------------------------------------------------------------------
  (function initParallax() {
    const canvas = $('par-canvas');
    if (!canvas) return;
    const distSlider = $('par-dist');
    const distOut = $('par-dist-out');
    const daySlider = $('par-day');
    const dayOut = $('par-day-out');
    const playBtn = $('par-play');
    const stats = $('par-stats');
    const presets = Array.from(document.querySelectorAll('#demo-parallax [data-par-au]'));

    const rand = seeded(42);
    const bgStars = Array.from({ length: 34 }, () => ({
      x: 0.06 + rand() * 0.88,
      y: 0.14 + rand() * 0.72,
      r: 0.9 + rand() * 1.5,
      a: 0.45 + rand() * 0.5
    }));

    let distAu = Number(distSlider.value) || 40;
    let day = Number(daySlider.value) || 5;
    let playing = false;
    let lastTs = 0;

    // Exact opposition reflex + orbital shift over dt days (arcsec).
    // Earth orbital motion: 0.017202 rad/day = 3548.2 arcsec/day at 1 au.
    function shiftArcsec(r, dtDays) {
      const omegaE = 0.01720209895; // au/day transverse
      const rel = omegaE * (1 - 1 / Math.sqrt(r)) * dtDays;
      return (rel / Math.max(0.5, r - 1)) * 206264.8;
    }

    function zoneLabel(r) {
      if (r < 6) return 'Main asteroid belt';
      if (r < 25) return 'Giant-planet region';
      if (r < 32) return 'Near Neptune (30 au)';
      if (r <= 52) return 'Main Kuiper Belt';
      return 'Outer scattered disk';
    }

    function updateStats() {
      const s5 = shiftArcsec(distAu, 5);
      const sDay = s5 / 5;
      const moons = s5 / 1900;
      distOut.textContent = distAu.toFixed(distAu < 10 ? 1 : 0) + ' au';
      for (const b of presets) {
        const v = Number(b.dataset.parAu);
        b.setAttribute('aria-pressed', Math.abs(v - distAu) < 0.6 ? 'true' : 'false');
      }
      stats.innerHTML =
        '<div><span>Region</span><b>' + zoneLabel(distAu) + '</b></div>' +
        '<div><span>5-day shift (opposition)</span><b>' + Math.round(s5).toLocaleString('en-US') + ' arcsec</b></div>' +
        '<div><span>Shift per day</span><b>' + Math.round(sDay).toLocaleString('en-US') + ' arcsec/day</b></div>' +
        '<div><span>Compared to full Moon</span><b>' + (moons >= 1 ? moons.toFixed(1) + '\u00d7' : moons.toFixed(2) + '\u00d7') + '</b></div>';
    }

    function updateDay() {
      dayOut.textContent = 'Day ' + day.toFixed(1) + ' of 5';
    }

    const render = setupCanvas(canvas, function (ctx, w, h) {
      const stacked = w < 540;
      const pad = 12;
      const p1 = stacked
        ? { x: pad, y: pad, w: w - pad * 2, h: Math.floor((h - pad * 3) * 0.52) }
        : { x: pad, y: pad, w: Math.floor((w - pad * 3) * 0.5), h: h - pad * 2 };
      const p2 = stacked
        ? { x: pad, y: p1.y + p1.h + pad, w: w - pad * 2, h: h - p1.h - pad * 3 }
        : { x: p1.x + p1.w + pad, y: pad, w: w - p1.w - pad * 3, h: h - pad * 2 };

      // Background panels
      for (const p of [p1, p2]) {
        ctx.fillStyle = C.inset;
        ctx.strokeStyle = C.grid;
        ctx.lineWidth = 1;
        ctx.beginPath();
        ctx.roundRect(p.x, p.y, p.w, p.h, 6);
        ctx.fill();
        ctx.stroke();
      }

      // --- Panel 1: Top-down schematic geometry ---
      ctx.font = '600 12px ' + FONT;
      ctx.fillStyle = C.ink;
      ctx.fillText('Top-down view (schematic scale)', p1.x + 10, p1.y + 18);

      const skyY = p1.y + 38;
      const sunY = p1.y + p1.h - 20;
      const earthY = sunY - 34;
      const midX = p1.x + p1.w * 0.5;

      // Distant background stars band at top of panel 1
      ctx.strokeStyle = C.faint;
      ctx.setLineDash([3, 4]);
      ctx.beginPath();
      ctx.moveTo(p1.x + 12, skyY);
      ctx.lineTo(p1.x + p1.w - 12, skyY);
      ctx.stroke();
      ctx.setLineDash([]);
      for (let i = 0; i < 11; i++) {
        const sx = p1.x + 20 + (p1.w - 40) * (i / 10);
        ctx.fillStyle = '#c8cdd8';
        ctx.beginPath();
        ctx.arc(sx, skyY, 1.5, 0, Math.PI * 2);
        ctx.fill();
      }
      ctx.font = '400 11px ' + FONT;
      ctx.fillStyle = C.soft;
      ctx.fillText('Distant fixed stars', p1.x + 12, skyY - 6);

      // Sun
      ctx.fillStyle = C.gold;
      ctx.beginPath();
      ctx.arc(midX, sunY, 6, 0, Math.PI * 2);
      ctx.fill();
      ctx.fillStyle = C.soft;
      ctx.fillText('Sun', midX + 10, sunY + 4);

      // Earth + Roman 5-day baseline arc (0 to 5 elapsed days = ~13 million km)
      const baseHalf = Math.min(54, p1.w * 0.22);
      const ex1 = midX - baseHalf;
      const exNow = ex1 + (2 * baseHalf) * (day / 5);
      ctx.strokeStyle = C.known;
      ctx.lineWidth = 2;
      ctx.beginPath();
      ctx.moveTo(ex1, earthY);
      ctx.lineTo(midX + baseHalf, earthY);
      ctx.stroke();

      // Object position mapped logarithmically between earthY and skyY
      const frac = Math.log(distAu / 2.2) / Math.log(95 / 2.2); // 0.1 .. 0.98
      const objY = earthY - 22 - frac * (earthY - skyY - 46);
      const objX = midX;

      // Sightlines projected onto background skyY
      function projectSky(ex) {
        const t = (skyY - earthY) / (objY - earthY);
        return ex + (objX - ex) * t;
      }
      const proj1 = Math.max(p1.x + 14, Math.min(p1.x + p1.w - 14, projectSky(ex1)));
      const projNow = Math.max(p1.x + 14, Math.min(p1.x + p1.w - 14, projectSky(exNow)));

      // Day 0 sightline
      ctx.strokeStyle = 'rgba(95,168,232,0.45)';
      ctx.lineWidth = 1.3;
      ctx.setLineDash([4, 4]);
      ctx.beginPath();
      ctx.moveTo(ex1, earthY);
      ctx.lineTo(proj1, skyY);
      ctx.stroke();

      // Current elapsed-day sightline
      ctx.strokeStyle = C.find;
      ctx.lineWidth = 1.6;
      ctx.setLineDash([]);
      ctx.beginPath();
      ctx.moveTo(exNow, earthY);
      ctx.lineTo(projNow, skyY);
      ctx.stroke();

      // Highlight apparent shift along distant star line
      ctx.strokeStyle = C.find;
      ctx.lineWidth = 3;
      ctx.beginPath();
      ctx.moveTo(proj1, skyY);
      ctx.lineTo(projNow, skyY);
      ctx.stroke();

      // Earth + Roman L2 dots
      ctx.fillStyle = '#5fa8e8';
      ctx.beginPath();
      ctx.arc(ex1, earthY, 3.5, 0, Math.PI * 2);
      ctx.fill();
      ctx.fillStyle = C.ink;
      ctx.beginPath();
      ctx.arc(exNow, earthY, 4.5, 0, Math.PI * 2);
      ctx.fill();
      ctx.strokeStyle = C.known;
      ctx.lineWidth = 1.6;
      ctx.stroke();
      ctx.font = '400 11px ' + FONT;
      ctx.fillStyle = C.soft;
      ctx.fillText('Day 0', ex1 - 14, earthY + 15);
      ctx.fillText('Day 5 (13M km)', midX + baseHalf - 34, earthY + 15);

      // Object dot
      ctx.fillStyle = C.find;
      ctx.beginPath();
      ctx.arc(objX, objY, 5.5, 0, Math.PI * 2);
      ctx.fill();
      ctx.strokeStyle = C.bg;
      ctx.lineWidth = 1.5;
      ctx.stroke();
      ctx.fillStyle = C.ink;
      ctx.font = '600 12px ' + FONT;
      ctx.fillText(distAu.toFixed(distAu < 10 ? 1 : 0) + ' au', objX + 9, objY + 4);

      // --- Panel 2: What Roman's camera sees ---
      ctx.font = '600 12px ' + FONT;
      ctx.fillStyle = C.ink;
      ctx.fillText("What Roman's camera sees (5 days)", p2.x + 10, p2.y + 18);

      // Fixed background stars
      for (const s of bgStars) {
        ctx.fillStyle = 'rgba(232,236,245,' + s.a.toFixed(2) + ')';
        ctx.beginPath();
        ctx.arc(p2.x + s.x * p2.w, p2.y + s.y * p2.h, s.r, 0, Math.PI * 2);
        ctx.fill();
      }

      // Camera field spans 900 arcsec (capped visually with an explicit indicator for 3 au asteroids)
      const fovArcsec = 900;
      const totalShift = shiftArcsec(distAu, 5);
      const pxPerArcsec = (p2.w - 48) / fovArcsec;
      const clampedTotalPx = Math.min(p2.w - 44, totalShift * pxPerArcsec);
      const startX = p2.x + p2.w * 0.5 + clampedTotalPx * 0.5;
      const cy = p2.y + p2.h * 0.54;
      const tiltDy = -clampedTotalPx * 0.16;

      // Dashed path
      ctx.strokeStyle = 'rgba(255,122,82,0.45)';
      ctx.lineWidth = 1.5;
      ctx.setLineDash([4, 4]);
      ctx.beginPath();
      ctx.moveTo(startX, cy - tiltDy * 0.5);
      ctx.lineTo(startX - clampedTotalPx, cy + tiltDy * 0.5);
      ctx.stroke();
      ctx.setLineDash([]);

      // 6 daily positions (Day 0 through Day 5: 5 full 24-hour intervals)
      for (let d = 0; d <= 5; d++) {
        const f = d / 5;
        const dx = startX - clampedTotalPx * f;
        const dy = cy - tiltDy * 0.5 + tiltDy * f;
        const reached = d <= day + 0.02;
        ctx.fillStyle = reached ? C.find : 'rgba(255,122,82,0.28)';
        ctx.beginPath();
        ctx.arc(dx, dy, reached ? 3.5 : 2.5, 0, Math.PI * 2);
        ctx.fill();
      }

      // Moving body at current elapsed day
      const fNow = day / 5;
      const bx = startX - clampedTotalPx * fNow;
      const by = cy - tiltDy * 0.5 + tiltDy * fNow;
      const glow = ctx.createRadialGradient(bx, by, 1, bx, by, 14);
      glow.addColorStop(0, 'rgba(255,122,82,0.95)');
      glow.addColorStop(1, 'rgba(255,122,82,0)');
      ctx.fillStyle = glow;
      ctx.beginPath();
      ctx.arc(bx, by, 14, 0, Math.PI * 2);
      ctx.fill();
      ctx.fillStyle = C.ink;
      ctx.beginPath();
      ctx.arc(bx, by, 3.8, 0, Math.PI * 2);
      ctx.fill();

      // Overflow indicator for close main-belt asteroids
      if (totalShift > fovArcsec) {
        ctx.font = '500 11px ' + FONT;
        ctx.fillStyle = C.gold;
        ctx.fillText('Moves ' + Math.round(totalShift).toLocaleString('en-US') + '" (exceeds 900" box!)', p2.x + 10, p2.y + 36);
      }

      // Scale bar at bottom of camera view (200 arcsec)
      const barPx = 200 * pxPerArcsec;
      const barX = p2.x + 14;
      const barY = p2.y + p2.h - 16;
      ctx.strokeStyle = C.soft;
      ctx.lineWidth = 1.5;
      ctx.beginPath();
      ctx.moveTo(barX, barY);
      ctx.lineTo(barX + barPx, barY);
      ctx.moveTo(barX, barY - 4);
      ctx.lineTo(barX, barY + 4);
      ctx.moveTo(barX + barPx, barY - 4);
      ctx.lineTo(barX + barPx, barY + 4);
      ctx.stroke();
      ctx.font = '400 11px ' + FONT;
      ctx.fillStyle = C.soft;
      ctx.fillText('200 arcsec', barX + barPx + 6, barY + 4);
    }, w => (w < 540 ? 410 : 250));

    let rafId = 0;
    function stopAnim() {
      playing = false;
      if (rafId) { cancelAnimationFrame(rafId); rafId = 0; }
      playBtn.textContent = 'Play 5 days';
      playBtn.setAttribute('aria-pressed', 'false');
    }

    function tick(ts) {
      if (!playing) { rafId = 0; return; }
      const dt = Math.min(0.05, (ts - lastTs) / 1000);
      lastTs = ts;
      day += dt * 1.25;
      if (day > 5) day = 0;
      daySlider.value = day.toFixed(2);
      updateDay();
      if (render) render();
      rafId = requestAnimationFrame(tick);
    }

    distSlider.addEventListener('input', () => {
      distAu = Number(distSlider.value);
      updateStats();
      if (render) render();
    });
    daySlider.addEventListener('input', () => {
      stopAnim();
      day = Number(daySlider.value);
      updateDay();
      if (render) render();
    });
    for (const b of presets) {
      b.addEventListener('click', () => {
        distAu = Number(b.dataset.parAu);
        distSlider.value = String(distAu);
        updateStats();
        if (render) render();
      });
    }
    playBtn.addEventListener('click', () => {
      if (playing) {
        stopAnim();
        return;
      }
      playing = true;
      playBtn.textContent = 'Pause';
      playBtn.setAttribute('aria-pressed', 'true');
      if (day >= 4.95) day = 0;
      lastTs = performance.now();
      rafId = requestAnimationFrame(tick);
    });

    updateStats();
    updateDay();
    if (render) render();
  })();

  // ---------------------------------------------------------------------------
  // 3. Difference Imaging Interactive Lab (#difference)
  // ---------------------------------------------------------------------------
  (function initDifferenceLab() {
    const canvas = $('diff-canvas');
    if (!canvas) return;
    const modeBtns = Array.from(document.querySelectorAll('#demo-diff [data-diff-mode]'));
    const blendSlider = $('diff-blend');
    const blendOut = $('diff-blend-out');
    const eventBtns = Array.from(document.querySelectorAll('#demo-diff [data-diff-event]'));
    const flawBtn = $('diff-flaw');
    const labelBtn = $('diff-labels');
    const says = $('diff-says');

    const W0 = 260, H0 = 160;
    const rand = seeded(1018);
    // Generate 230 synthetic crowded-field stars (LMC-like density)
    const stars = [];
    for (let i = 0; i < 230; i++) {
      const u = rand();
      const bright = u > 0.96 ? 2.4 + rand() * 1.8 : u > 0.82 ? 0.9 + rand() * 1.1 : 0.18 + rand() * 0.65;
      const x = 10 + rand() * (W0 - 20);
      const y = 10 + rand() * (H0 - 20);
      // Leave a tiny clean pocket right at the target star center so it is unambiguous
      if (Math.hypot(x - W0 * 0.5, y - H0 * 0.52) < 9) continue;
      stars.push({ x, y, flux: bright, sigma: bright > 2.2 ? 2.25 : 1.55 });
    }
    // Add 2 prominent bright stars in known positions so dipole artifacts are crystal clear
    stars.push({ x: W0 * 0.24, y: H0 * 0.34, flux: 3.9, sigma: 2.4, notable: true });
    stars.push({ x: W0 * 0.77, y: H0 * 0.68, flux: 3.5, sigma: 2.3, notable: true });
    const target = { x: W0 * 0.50, y: H0 * 0.52, baseFlux: 1.55, sigma: 1.65 };

    // Precompute deterministic sky noise grid for Single image (reference averages many frames -> 1/5 noise)
    const noiseSingle = new Float32Array(W0 * H0);
    const noiseRef = new Float32Array(W0 * H0);
    for (let i = 0; i < W0 * H0; i++) {
      noiseSingle[i] = gauss(rand) * 0.055;
      noiseRef[i] = gauss(rand) * 0.015;
    }

    const off = document.createElement('canvas');
    off.width = W0;
    off.height = H0;
    const octx = off.getContext('2d');
    const imgData = octx.createImageData(W0, H0);

    let mode = 'diff'; // 'single' | 'ref' | 'diff'
    let blend = 1.0;   // 0 = single, 1 = difference
    let deltaSign = -1; // -1 dimming (-45%), +1 brightening (+45%)
    let flaw = false;
    let showLabels = true;

    function buildField() {
      const refBuf = new Float32Array(W0 * H0);
      const sglBuf = new Float32Array(W0 * H0);

      function stamp(buf, cx, cy, flux, sig) {
        const r = Math.ceil(sig * 3.8);
        const x0 = Math.max(0, Math.floor(cx - r));
        const x1 = Math.min(W0 - 1, Math.ceil(cx + r));
        const y0 = Math.max(0, Math.floor(cy - r));
        const y1 = Math.min(H0 - 1, Math.ceil(cy + r));
        const inv = -0.5 / (sig * sig);
        for (let y = y0; y <= y1; y++) {
          const dy2 = (y - cy) * (y - cy);
          const row = y * W0;
          for (let x = x0; x <= x1; x++) {
            const dx = x - cx;
            buf[row + x] += flux * Math.exp((dx * dx + dy2) * inv);
          }
        }
      }

      const shiftX = flaw ? 0.55 : 0;
      const shiftY = flaw ? -0.35 : 0;
      const sigScale = flaw ? 1.06 : 1.0;

      for (const s of stars) {
        stamp(refBuf, s.x, s.y, s.flux, s.sigma);
        stamp(sglBuf, s.x + shiftX, s.y + shiftY, s.flux, s.sigma * sigScale);
      }
      stamp(refBuf, target.x, target.y, target.baseFlux, target.sigma);
      const targetSingleFlux = target.baseFlux * (1 + deltaSign * 0.45);
      stamp(sglBuf, target.x + shiftX * 0.3, target.y + shiftY * 0.3, targetSingleFlux, target.sigma);

      const d = imgData.data;
      for (let i = 0; i < W0 * H0; i++) {
        const rVal = refBuf[i] + noiseRef[i];
        const sVal = sglBuf[i] + noiseSingle[i];
        let v;
        if (mode === 'ref') {
          const mapped = Math.log1p(Math.max(0, rVal) * 5.2) / Math.log1p(18);
          v = 16 + mapped * 238;
        } else {
          // Smooth interpolation between single image (blend=0) and difference image (blend=1)
          const singleMapped = 16 + (Math.log1p(Math.max(0, sVal) * 5.2) / Math.log1p(18)) * 238;
          const diffVal = sVal - rVal;
          const diffMapped = 128 + Math.tanh(diffVal * 2.15) * 124;
          v = singleMapped * (1 - blend) + diffMapped * blend;
        }
        const c = Math.max(0, Math.min(255, Math.round(v)));
        const idx = i * 4;
        d[idx] = c;
        d[idx + 1] = c;
        d[idx + 2] = Math.min(255, Math.round(c * 1.02));
        d[idx + 3] = 255;
      }
      octx.putImageData(imgData, 0, 0);
    }

    const render = setupCanvas(canvas, function (ctx, w, h) {
      ctx.imageSmoothingEnabled = true;
      ctx.drawImage(off, 0, 0, w, h);

      const sx = w / W0;
      const sy = h / H0;

      if (showLabels) {
        // Circle around target star
        const tx = target.x * sx;
        const ty = target.y * sy;
        ctx.strokeStyle = C.find;
        ctx.lineWidth = 2;
        ctx.beginPath();
        ctx.arc(tx, ty, 15, 0, Math.PI * 2);
        ctx.stroke();

        const label = mode === 'ref'
          ? 'Target star in reference'
          : (blend > 0.6
            ? (deltaSign < 0 ? 'Variable star (−45%, dark dot)' : 'Variable star (+45%, white dot)')
            : 'Target star buried in 230 neighbors');
        ctx.font = '600 12px ' + FONT;
        const tw = ctx.measureText(label).width;
        const lx = Math.max(8, Math.min(w - tw - 16, tx - tw / 2));
        const ly = ty + 30;
        ctx.fillStyle = 'rgba(12,13,16,0.88)';
        ctx.beginPath();
        ctx.roundRect(lx - 6, ly - 13, tw + 12, 20, 4);
        ctx.fill();
        ctx.fillStyle = C.ink;
        ctx.fillText(label, lx, ly + 1);

        if (flaw && mode !== 'ref' && blend > 0.5) {
          const fx = W0 * 0.24 * sx;
          const fy = H0 * 0.34 * sy;
          ctx.strokeStyle = C.known;
          ctx.lineWidth = 1.8;
          ctx.setLineDash([4, 3]);
          ctx.beginPath();
          ctx.arc(fx, fy, 17, 0, Math.PI * 2);
          ctx.stroke();
          ctx.setLineDash([]);
          const flab = 'Dipole flaw (white + black)';
          const fw = ctx.measureText(flab).width;
          const flx = Math.max(8, Math.min(w - fw - 16, fx - fw * 0.3));
          const fly = Math.max(48, fy - 24);
          ctx.fillStyle = 'rgba(12,13,16,0.88)';
          ctx.beginPath();
          ctx.roundRect(flx - 6, fly - 13, fw + 12, 20, 4);
          ctx.fill();
          ctx.fillStyle = C.known;
          ctx.fillText(flab, flx, fly + 1);
        }
      }

      // Corner badge inside image
      const title = mode === 'ref'
        ? 'Reference image (average of many frames)'
        : blend < 0.05
          ? 'Single exposure (230+ crowded stars)'
          : blend > 0.95
            ? 'Difference image (Single − Reference)'
            : 'Subtracting reference (' + Math.round(blend * 100) + '%)';
      ctx.font = '600 12px ' + FONT;
      const bw = ctx.measureText(title).width;
      ctx.fillStyle = 'rgba(12,13,16,0.82)';
      ctx.beginPath();
      ctx.roundRect(10, 10, bw + 16, 24, 5);
      ctx.fill();
      ctx.fillStyle = C.ink;
      ctx.fillText(title, 18, 26);
    }, w => Math.round(Math.min(340, Math.max(210, w * 0.56))));

    function update() {
      for (const b of modeBtns) {
        b.setAttribute('aria-pressed', b.dataset.diffMode === mode ? 'true' : 'false');
      }
      for (const b of eventBtns) {
        b.setAttribute('aria-pressed', Number(b.dataset.diffEvent) === deltaSign ? 'true' : 'false');
      }
      flawBtn.setAttribute('aria-pressed', String(flaw));
      labelBtn.setAttribute('aria-pressed', String(showLabels));
      blendSlider.value = String(Math.round(blend * 100));
      blendOut.textContent = mode === 'ref' ? 'Reference' : Math.round(blend * 100) + '% subtracted';
      says.textContent = mode === 'ref'
        ? 'Simulation (230 stars). The reference averages many exposures together, showing every steady star with low noise.'
        : blend < 0.1
          ? 'Simulation (230 stars). In one raw exposure of a crowded field, spotting a single star dimming by 45% by eye is nearly impossible.'
          : flaw
            ? 'Simulation. A tiny 0.5-pixel alignment mismatch leaves half-white, half-black dipole artifacts around bright neighbors, while the true variable star stays one clean round spot.'
            : 'Simulation. Subtracting the reference cancels all 230 steady stars cleanly, leaving one unmistakable ' + (deltaSign < 0 ? 'dark' : 'white') + ' dot on the changing star.';
      buildField();
      if (render) render();
    }

    for (const b of modeBtns) {
      b.addEventListener('click', () => {
        mode = b.dataset.diffMode;
        if (mode === 'single') blend = 0;
        if (mode === 'diff') blend = 1;
        update();
      });
    }
    blendSlider.addEventListener('input', () => {
      blend = Number(blendSlider.value) / 100;
      mode = blend <= 0.02 ? 'single' : blend >= 0.98 ? 'diff' : 'blend';
      update();
    });
    for (const b of eventBtns) {
      b.addEventListener('click', () => {
        deltaSign = Number(b.dataset.diffEvent);
        update();
      });
    }
    flawBtn.addEventListener('click', () => { flaw = !flaw; update(); });
    labelBtn.addEventListener('click', () => { showLabels = !showLabels; update(); });
    update();
  })();

  // ---------------------------------------------------------------------------
  // 4. Period Folding & Multi-Visit Baseline Lab (#light-curves)
  // ---------------------------------------------------------------------------
  (function initPeriodFolding() {
    const canvas = $('fold-canvas');
    if (!canvas) return;
    const periodSlider = $('fold-period');
    const periodOut = $('fold-period-out');
    const presetBtns = Array.from(document.querySelectorAll('#demo-fold [data-fold-p]'));
    const visitBtns = Array.from(document.querySelectorAll('#demo-fold [data-fold-visits]'));
    const stats = $('fold-stats');
    const says = $('fold-says');

    const TRUE_P = 7.400; // hours
    const rand = seeded(2026);

    function trueCurve(phase) {
      // Unequal eclipsing binary: primary −38% at 0.25, secondary −22% at 0.75 + gentle ellipsoidal wave
      const d1 = Math.min(Math.abs(phase - 0.25), 1 - Math.abs(phase - 0.25));
      const d2 = Math.min(Math.abs(phase - 0.75), 1 - Math.abs(phase - 0.75));
      const p1 = -34 * Math.exp(-Math.pow(d1 / 0.085, 2.3));
      const p2 = -18 * Math.exp(-Math.pow(d2 / 0.085, 2.3));
      // Deepest end-on at eclipses (phase 0.25, 0.75), brightest broadside at quadrature (0.0, 0.5)
      const ell = -4 * (1 + Math.cos(4 * Math.PI * (phase - 0.25))) * 0.5;
      return p1 + p2 + ell;
    }

    // Modeled on our real Roman LMC cadence: Nov 9-10 (day 0), Nov 17 (day 8), Nov 29-30 (day 19.5..20.38)
    const VISITS = [
      { id: 0, label: 'Nov 9\u201310 (Visit 1)', color: C.green, t0: 0.0, spanH: 18.0, n: 22 },
      { id: 1, label: 'Nov 17 (Visit 2)', color: C.known, t0: 8.0 * 24, spanH: 8.5, n: 16 },
      { id: 2, label: 'Nov 29\u201330 (Visit 3)', color: C.find, t0: 19.5 * 24, spanH: 21.0, n: 34 }
    ];
    const points = [];
    for (const v of VISITS) {
      for (let i = 0; i < v.n; i++) {
        const t = v.t0 + (i + 0.15 + rand() * 0.7) * (v.spanH / v.n);
        const ph = ((t / TRUE_P) % 1 + 1) % 1;
        const y = trueCurve(ph) + gauss(rand) * 2.4;
        points.push({ t, y, visit: v.id, color: v.color });
      }
    }

    let trialP = 7.400;
    let mode = 'three'; // 'three' | 'one'

    function activePoints() {
      return mode === 'one' ? points.filter(p => p.visit === 2) : points;
    }

    function coherenceScore(pts, p) {
      const folded = pts.map(pt => ({ ph: ((pt.t / p) % 1 + 1) % 1, y: pt.y })).sort((a, b) => a.ph - b.ph);
      const mean = folded.reduce((s, a) => s + a.y, 0) / folded.length;
      const totVar = folded.reduce((s, a) => s + (a.y - mean) ** 2, 0);
      let diffVar = 0;
      for (let i = 0; i < folded.length; i++) {
        const nxt = folded[(i + 1) % folded.length];
        diffVar += (nxt.y - folded[i].y) ** 2;
      }
      // 1 - (neighbor variance / 2*total variance) -> near 1 when smooth, ~0 when random scatter
      return Math.max(0, Math.min(1, 1 - diffVar / (2 * Math.max(1e-6, totVar))));
    }

    const render = setupCanvas(canvas, function (ctx, w, h) {
      const padL = 46, padR = 16;
      const topH = 54;
      const mainTop = topH + 22;
      const mainBot = h - 34;
      const plotW = w - padL - padR;

      ctx.fillStyle = C.inset;
      ctx.beginPath();
      ctx.roundRect(0, 0, w, h, 6);
      ctx.fill();

      // --- Top strip: 20-day cadence timeline ---
      ctx.font = '600 11px ' + FONT;
      ctx.fillStyle = C.soft;
      ctx.fillText('Observations over 20 days (Roman LMC cadence)', padL, 16);
      const barY = 32;
      ctx.strokeStyle = C.faint;
      ctx.lineWidth = 2;
      ctx.beginPath();
      ctx.moveTo(padL, barY);
      ctx.lineTo(w - padR, barY);
      ctx.stroke();

      const totalH = 20.5 * 24;
      for (const v of VISITS) {
        const active = mode === 'three' || v.id === 2;
        const x1 = padL + (v.t0 / totalH) * plotW;
        const x2 = Math.max(x1 + 6, padL + ((v.t0 + v.spanH) / totalH) * plotW);
        ctx.fillStyle = active ? v.color : '#323642';
        ctx.beginPath();
        ctx.roundRect(x1, barY - 7, x2 - x1, 14, 3);
        ctx.fill();
        ctx.font = '500 10.5px ' + FONT;
        ctx.fillStyle = active ? C.ink : '#666b77';
        const tx = Math.min(w - padR - 64, Math.max(padL, x1));
        ctx.fillText(v.label.split(' (')[0], tx, barY + 20);
      }

      // --- Main plot: Phase-folded curve (0 to 1 cycle) ---
      const yMin = -48, yMax = 10;
      const xOf = ph => padL + ph * plotW;
      const yOf = val => mainTop + (yMax - val) / (yMax - yMin) * (mainBot - mainTop);

      ctx.font = '400 11px ' + FONT;
      for (const v of [0, -20, -40]) {
        const yy = yOf(v);
        ctx.strokeStyle = v === 0 ? C.faint : C.grid;
        ctx.lineWidth = 1;
        ctx.beginPath();
        ctx.moveTo(padL, yy);
        ctx.lineTo(w - padR, yy);
        ctx.stroke();
        ctx.fillStyle = C.soft;
        ctx.textAlign = 'right';
        ctx.fillText((v === 0 ? '0%' : v + '%'), padL - 6, yy + 4);
      }
      ctx.textAlign = 'center';
      for (const ph of [0, 0.25, 0.5, 0.75, 1.0]) {
        const xx = xOf(ph);
        ctx.strokeStyle = C.grid;
        ctx.beginPath();
        ctx.moveTo(xx, mainTop);
        ctx.lineTo(xx, mainBot);
        ctx.stroke();
        ctx.fillStyle = C.soft;
        ctx.fillText(ph.toFixed(2), xx, mainBot + 16);
      }
      ctx.fillStyle = C.soft;
      ctx.fillText('Phase in one trial cycle (0 to 1)', padL + plotW * 0.5, mainBot + 30);
      ctx.textAlign = 'left';

      // Draw folded points
      const pts = activePoints();
      for (const pt of pts) {
        const ph = ((pt.t / trialP) % 1 + 1) % 1;
        ctx.fillStyle = pt.color;
        ctx.globalAlpha = 0.88;
        ctx.beginPath();
        ctx.arc(xOf(ph), yOf(pt.y), 4, 0, Math.PI * 2);
        ctx.fill();
      }
      ctx.globalAlpha = 1;
    }, w => (w < 460 ? 290 : 300));

    function update() {
      const pts = activePoints();
      const coh = coherenceScore(pts, trialP);
      const spanH = mode === 'three' ? 20.38 * 24 : 21.0;
      const cycles = spanH / trialP;
      periodOut.textContent = trialP.toFixed(3) + ' hours';
      periodSlider.value = trialP.toFixed(3);
      for (const b of presetBtns) {
        b.setAttribute('aria-pressed', Math.abs(Number(b.dataset.foldP) - trialP) < 0.004 ? 'true' : 'false');
      }
      for (const b of visitBtns) {
        b.setAttribute('aria-pressed', b.dataset.foldVisits === mode ? 'true' : 'false');
      }
      stats.innerHTML =
        '<div><span>Trial period</span><b>' + trialP.toFixed(3) + ' h</b></div>' +
        '<div><span>Cycles spanned</span><b>' + cycles.toFixed(1) + ' orbits</b></div>' +
        '<div><span>Curve coherence</span><b>' + Math.round(coh * 100) + '%</b></div>';

      if (Math.abs(trialP - TRUE_P) < 0.008) {
        says.textContent = 'Simulation. Right on the true 7.400 h period: all visits lock into one clean double-dip light curve (deep primary dip and shallower secondary dip).';
      } else if (Math.abs(trialP - TRUE_P / 2) < 0.015) {
        says.textContent = 'Simulation. At half the orbital period (3.700 h), the deep and shallow dips stack on top of each other — splitting into two layers. When both stars are identical, those two layers overlap cleanly, which is why single-dip cycles can hide a 2\u00d7 longer orbit.';
      } else if (Math.abs(trialP - 7.360) < 0.015) {
        says.textContent = mode === 'one'
          ? 'Simulation. Off by 2.4 minutes (7.360 h), yet with 1 night only (' + cycles.toFixed(1) + ' orbits) the curve STILL looks almost clean! Switch to "All 3 visits (20 days)" to see why 20 days breaks the tie.'
          : 'Simulation. Off by just 2.4 minutes (7.360 h), ' + cycles.toFixed(1) + ' orbits over 20 days smear Visit 1 (green), Visit 2 (blue), and Visit 3 (orange) completely out of phase.';
      } else {
        says.textContent = 'Simulation. Off-period: folding at ' + trialP.toFixed(3) + ' h scrambles the dips across random phases. Slide toward 7.400 h to watch the curve snap into focus.';
      }
      if (render) render();
    }

    periodSlider.addEventListener('input', () => { trialP = Number(periodSlider.value); update(); });
    for (const b of presetBtns) {
      b.addEventListener('click', () => { trialP = Number(b.dataset.foldP); update(); });
    }
    for (const b of visitBtns) {
      b.addEventListener('click', () => { mode = b.dataset.foldVisits; update(); });
    }
    update();
  })();

  // ---------------------------------------------------------------------------
  // 5. Eclipsing Binary Star Simulator (#eclipsing-binaries)
  // ---------------------------------------------------------------------------
  (function initBinarySim() {
    const canvas = $('bin-canvas');
    if (!canvas) return;
    const sepSlider = $('bin-sep');
    const tempSlider = $('bin-temp');
    const incSlider = $('bin-inc');
    const phaseSlider = $('bin-phase');
    const playBtn = $('bin-play');
    const presetBtns = Array.from(document.querySelectorAll('#demo-binary [data-bin-preset]'));
    const sepOut = $('bin-sep-out');
    const tempOut = $('bin-temp-out');
    const incOut = $('bin-inc-out');
    const says = $('bin-says');

    const PRESETS = {
      contact: { sep: 1.08, temp: 0.96, inc: 77 },
      unequal: { sep: 1.75, temp: 0.65, inc: 86 },
      separated: { sep: 2.85, temp: 0.98, inc: 88 }
    };

    let sep = 1.08;
    let temp = 0.96;
    let inc = 77;
    let phase = 0.12;
    let playing = !REDUCED;
    let lastTs = 0;

    // Exact circle-circle intersection area
    function overlapArea(r1, r2, d) {
      if (d >= r1 + r2) return 0;
      if (d <= Math.abs(r1 - r2)) return Math.PI * Math.min(r1, r2) ** 2;
      const a1 = Math.acos((d * d + r1 * r1 - r2 * r2) / (2 * d * r1));
      const a2 = Math.acos((d * d + r2 * r2 - r1 * r1) / (2 * d * r2));
      return r1 * r1 * a1 + r2 * r2 * a2 - 0.5 * Math.sqrt(
        Math.max(0, (-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2))
      );
    }

    function fluxChangePct(ph, s, tr, incDeg) {
      const r1 = 1.0;
      const r2 = 0.72 + 0.28 * tr; // cooler companion is slightly smaller on main sequence
      const a = s * (r1 + r2);
      const theta = ph * 2 * Math.PI;
      const incRad = incDeg * Math.PI / 180;
      // Star 1 at (+a/2), Star 2 at (-a/2) projected onto sky plane
      const x = a * Math.sin(theta);
      const y = a * Math.cos(theta) * Math.cos(incRad);
      const z = a * Math.cos(theta) * Math.sin(incRad); // >0 => star 2 in front of star 1 (primary)
      const d = Math.hypot(x, y);

      const sb1 = 1.0;
      const sb2 = Math.pow(tr, 2.5); // near-IR surface brightness contrast
      const area1 = Math.PI * r1 * r1;
      const area2 = Math.PI * r2 * r2;
      const baseFlux = area1 * sb1 + area2 * sb2;

      const occ = overlapArea(r1, r2, d);
      // Primary eclipse (z > 0): cooler star 2 blocks hotter star 1
      const blocked = z >= 0 ? occ * sb1 : occ * sb2;

      // Ellipsoidal tidal distortion (strongest when s -> 1, vanishes rapidly as 1/s^3)
      const tidal = 0.14 * Math.pow(1.05 / s, 3.0) * Math.sin(incRad) ** 2;
      const ellFactor = 1 - tidal * (0.5 * (1 + Math.cos(2 * theta)));
      const flux = ((baseFlux - blocked) * ellFactor) / baseFlux;
      return (flux - 1) * 100;
    }

    function starColor(tRatio) {
      // 1.0 -> crisp blue-white, 0.55 -> warm orange-amber
      const f = Math.max(0, Math.min(1, (tRatio - 0.55) / 0.45));
      const r = 255;
      const g = Math.round(145 + f * 96);
      const b = Math.round(80 + f * 172);
      return `rgb(${r},${g},${b})`;
    }

    const render = setupCanvas(canvas, function (ctx, w, h) {
      const stacked = w < 540;
      const pad = 12;
      const left = stacked
        ? { x: pad, y: pad, w: w - pad * 2, h: Math.floor((h - pad * 3) * 0.46) }
        : { x: pad, y: pad, w: Math.floor((w - pad * 3) * 0.43), h: h - pad * 2 };
      const right = stacked
        ? { x: pad, y: left.y + left.h + pad, w: w - pad * 2, h: h - left.h - pad * 3 }
        : { x: left.x + left.w + pad, y: pad, w: w - left.w - pad * 3, h: h - pad * 2 };

      for (const box of [left, right]) {
        ctx.fillStyle = C.inset;
        ctx.strokeStyle = C.grid;
        ctx.lineWidth = 1;
        ctx.beginPath();
        ctx.roundRect(box.x, box.y, box.w, box.h, 6);
        ctx.fill();
        ctx.stroke();
      }

      // --- Left panel: Orbiting stars as seen by telescope ---
      ctx.font = '600 12px ' + FONT;
      ctx.fillStyle = C.ink;
      ctx.fillText('View from telescope', left.x + 10, left.y + 18);

      const cx = left.x + left.w * 0.5;
      const cy = left.y + left.h * 0.55;
      const r1 = 1.0, r2 = 0.72 + 0.28 * temp;
      const a = sep * (r1 + r2);
      const maxSpan = a + r1 + r2;
      const scale = Math.min((left.w - 36) / (maxSpan * 1.15), (left.h - 56) / 3.2);
      const incRad = inc * Math.PI / 180;
      const theta = phase * 2 * Math.PI;

      // Orbit ellipse track
      ctx.strokeStyle = 'rgba(165,168,176,0.25)';
      ctx.lineWidth = 1.2;
      ctx.setLineDash([4, 4]);
      ctx.beginPath();
      ctx.ellipse(cx, cy, (a * 0.5) * scale, Math.max(2, (a * 0.5) * Math.cos(incRad) * scale), 0, 0, Math.PI * 2);
      ctx.stroke();
      ctx.setLineDash([]);

      const dx = (a * 0.5) * Math.sin(theta) * scale;
      const dy = (a * 0.5) * Math.cos(theta) * Math.cos(incRad) * scale;
      const z2 = Math.cos(theta) * Math.sin(incRad); // >0 means star 2 closer to viewer

      // Tidal elongation along separation axis when close
      const stretch = 1 + 0.22 * Math.pow(1.05 / sep, 2.8) * Math.abs(Math.sin(theta));

      const s1 = { x: cx - dx, y: cy - dy, r: r1 * scale, col: starColor(1.0), z: -z2, label: 'Hotter' };
      const s2 = { x: cx + dx, y: cy + dy, r: r2 * scale, col: starColor(temp), z: z2, label: temp < 0.85 ? 'Cooler' : 'Twin' };
      const ordered = [s1, s2].sort((u, v) => u.z - v.z);

      for (const st of ordered) {
        ctx.save();
        ctx.translate(st.x, st.y);
        ctx.scale(stretch, 1 / Math.sqrt(stretch));
        const g = ctx.createRadialGradient(-st.r * 0.22, -st.r * 0.22, st.r * 0.1, 0, 0, st.r * 1.45);
        g.addColorStop(0, '#ffffff');
        g.addColorStop(0.55, st.col);
        g.addColorStop(0.75, 'rgba(255,170,110,0.35)');
        g.addColorStop(1, 'rgba(0,0,0,0)');
        ctx.fillStyle = g;
        ctx.beginPath();
        ctx.arc(0, 0, st.r * 1.45, 0, Math.PI * 2);
        ctx.fill();

        const core = ctx.createRadialGradient(-st.r * 0.25, -st.r * 0.25, st.r * 0.08, 0, 0, st.r);
        core.addColorStop(0, '#ffffff');
        core.addColorStop(0.65, st.col);
        core.addColorStop(1, 'rgba(120,70,40,0.9)');
        ctx.fillStyle = core;
        ctx.beginPath();
        ctx.arc(0, 0, st.r, 0, Math.PI * 2);
        ctx.fill();
        ctx.restore();
      }

      ctx.font = '400 11px ' + FONT;
      ctx.fillStyle = C.soft;
      ctx.fillText(sep < 1.25 ? 'Stars nearly touch (pulled into teardrops)' : 'Separated stars', left.x + 10, left.y + left.h - 10);

      // --- Right panel: Live Light Curve ---
      ctx.font = '600 12px ' + FONT;
      ctx.fillStyle = C.ink;
      ctx.fillText('Combined brightness over one orbit', right.x + 10, right.y + 18);

      const pL = right.x + 44, pR = right.x + right.w - 14;
      const pT = right.y + 34, pB = right.y + right.h - 32;
      const yMin = -62, yMax = 6;
      const xOf = ph => pL + ph * (pR - pL);
      const yOf = pct => pT + (yMax - pct) / (yMax - yMin) * (pB - pT);

      ctx.font = '400 11px ' + FONT;
      for (const v of [0, -20, -40, -60]) {
        const yy = yOf(v);
        ctx.strokeStyle = v === 0 ? C.faint : C.grid;
        ctx.lineWidth = 1;
        ctx.beginPath();
        ctx.moveTo(pL, yy);
        ctx.lineTo(pR, yy);
        ctx.stroke();
        ctx.fillStyle = C.soft;
        ctx.textAlign = 'right';
        ctx.fillText(v === 0 ? '0%' : v + '%', pL - 6, yy + 4);
      }
      ctx.textAlign = 'left';

      // Reference line: Jupiter-size planet (~1% dip)
      const jupY = yOf(-1.2);
      ctx.strokeStyle = 'rgba(95,168,232,0.55)';
      ctx.setLineDash([4, 4]);
      ctx.beginPath();
      ctx.moveTo(pL, jupY);
      ctx.lineTo(pR, jupY);
      ctx.stroke();
      ctx.setLineDash([]);
      ctx.fillStyle = C.known;
      ctx.font = '400 10.5px ' + FONT;
      ctx.fillText('Jupiter-size planet (~1%)', pL + 6, jupY + 13);

      // Compute full light curve (shift display phase by +0.25 so primary dip sits neatly at 0.25 and secondary at 0.75!)
      const N = 160;
      ctx.strokeStyle = C.find;
      ctx.lineWidth = 2.4;
      ctx.beginPath();
      for (let i = 0; i <= N; i++) {
        const disp = i / N;
        const orbPh = (disp - 0.25 + 1) % 1;
        const val = fluxChangePct(orbPh, sep, temp, inc);
        const xx = xOf(disp);
        const yy = yOf(val);
        if (i === 0) ctx.moveTo(xx, yy);
        else ctx.lineTo(xx, yy);
      }
      ctx.stroke();

      // Current phase dot
      const dispNow = (phase + 0.25) % 1;
      const curVal = fluxChangePct(phase, sep, temp, inc);
      ctx.strokeStyle = 'rgba(242,241,236,0.35)';
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(xOf(dispNow), pT);
      ctx.lineTo(xOf(dispNow), pB);
      ctx.stroke();
      ctx.fillStyle = C.ink;
      ctx.strokeStyle = C.find;
      ctx.lineWidth = 2.5;
      ctx.beginPath();
      ctx.arc(xOf(dispNow), yOf(curVal), 5.5, 0, Math.PI * 2);
      ctx.fill();
      ctx.stroke();

      ctx.font = '400 11px ' + FONT;
      ctx.fillStyle = C.soft;
      ctx.textAlign = 'center';
      ctx.fillText('Primary dip', xOf(0.25), pB + 16);
      ctx.fillText('Secondary dip', xOf(0.75), pB + 16);
      ctx.textAlign = 'left';
    }, w => (w < 540 ? 420 : 250));

    function updateText() {
      sepOut.textContent = sep < 1.25 ? 'Touching (' + sep.toFixed(2) + ')' : sep < 2.1 ? 'Close (' + sep.toFixed(2) + ')' : 'Separated (' + sep.toFixed(2) + ')';
      tempOut.textContent = Math.round(temp * 100) + '% of primary';
      incOut.textContent = Math.round(inc) + '\u00b0';
      const d1 = Math.round(Math.abs(fluxChangePct(0, sep, temp, inc)));
      const d2 = Math.round(Math.abs(fluxChangePct(0.5, sep, temp, inc)));
      const flat = Math.abs(fluxChangePct(0.25, sep, temp, inc)) < 1.5 && Math.abs(fluxChangePct(0.12, sep, temp, inc)) < 2.0;

      for (const b of presetBtns) {
        const pr = PRESETS[b.dataset.binPreset];
        const match = Math.abs(pr.sep - sep) < 0.08 && Math.abs(pr.temp - temp) < 0.05 && Math.abs(pr.inc - inc) < 2;
        b.setAttribute('aria-pressed', match ? 'true' : 'false');
      }

      if (d1 < 3 && d2 < 3) {
        says.textContent = 'Simulation. Orbit tilted too far from edge-on (' + Math.round(inc) + '\u00b0): the stars miss each other from our viewpoint, producing almost no eclipse dips.';
      } else if (sep < 1.28) {
        says.textContent = 'Simulation. Primary dip \u2212' + d1 + '%, secondary dip \u2212' + d2 + '%. Brightness changes continuously with no flat pause \u2014 matching the "very close pairs" that make up most of our LMC candidates.';
      } else if (d1 - d2 >= 8) {
        says.textContent = 'Simulation. Primary dip \u2212' + d1 + '% (cooler star blocking the hotter one) vs. shallower secondary dip \u2212' + d2 + '% \u2014 matching our "pairs with two unequal dips".';
      } else if (flat) {
        says.textContent = 'Simulation. Sharp \u2212' + d1 + '% dips with flat steady light in between \u2014 matching our "pairs with some room / narrow dips".';
      } else {
        says.textContent = 'Simulation. Primary dip \u2212' + d1 + '%, secondary dip \u2212' + d2 + '%. Adjust separation, temperature ratio, or tilt to explore how geometry shapes the curve.';
      }
      playBtn.textContent = playing ? 'Pause orbit' : 'Play orbit';
      playBtn.setAttribute('aria-pressed', String(playing));
    }

    function sync() {
      updateText();
      if (render) render();
    }

    let rafId = 0;
    let inView = false;

    function stopLoop() {
      if (rafId) { cancelAnimationFrame(rafId); rafId = 0; }
    }

    function startLoop() {
      if (!playing || !inView || rafId) return;
      lastTs = performance.now();
      rafId = requestAnimationFrame(tick);
    }

    function tick(ts) {
      if (!playing || !inView) { rafId = 0; return; }
      const dt = Math.min(0.05, (ts - lastTs) / 1000);
      lastTs = ts;
      phase = (phase + dt * 0.14) % 1;
      phaseSlider.value = phase.toFixed(3);
      if (render) render();
      rafId = requestAnimationFrame(tick);
    }

    sepSlider.addEventListener('input', () => { sep = Number(sepSlider.value); sync(); });
    tempSlider.addEventListener('input', () => { temp = Number(tempSlider.value); sync(); });
    incSlider.addEventListener('input', () => { inc = Number(incSlider.value); sync(); });
    phaseSlider.addEventListener('input', () => {
      playing = false;
      stopLoop();
      phase = Number(phaseSlider.value);
      sync();
    });
    playBtn.addEventListener('click', () => {
      playing = !playing;
      sync();
      if (playing) startLoop(); else stopLoop();
    });
    for (const b of presetBtns) {
      b.addEventListener('click', () => {
        const pr = PRESETS[b.dataset.binPreset];
        sep = pr.sep; temp = pr.temp; inc = pr.inc;
        sepSlider.value = String(sep);
        tempSlider.value = String(temp);
        incSlider.value = String(inc);
        sync();
      });
    }

    if (typeof IntersectionObserver === 'function') {
      new IntersectionObserver(entries => {
        inView = entries.some(e => e.isIntersecting);
        if (inView) startLoop(); else stopLoop();
      }, { threshold: 0.05 }).observe(canvas);
    } else {
      inView = true;
      startLoop();
    }
    sync();
  })();

  // ---------------------------------------------------------------------------
  // 6. Gravitational Microlensing vs. Stellar Flare Lab (#lensing)
  // ---------------------------------------------------------------------------
  (function initLensingLab() {
    const canvas = $('lens-canvas');
    if (!canvas) return;
    const u0Slider = $('lens-u0');
    const u0Out = $('lens-u0-out');
    const tSlider = $('lens-t');
    const tOut = $('lens-t-out');
    const playBtn = $('lens-play');
    const flareBtn = $('lens-flare');
    const paraBtn = $('lens-para');
    const stats = $('lens-stats');

    let u0 = Number(u0Slider.value) || 0.35;
    let tCur = Number(tSlider.value) || 0.0;
    let showFlare = true;
    let showPara = false;
    let playing = false;
    let lastTs = 0;

    function paczynski(u) {
      const uu = Math.max(0.03, u);
      return (uu * uu + 2) / (uu * Math.sqrt(uu * uu + 4));
    }

    // Davenport-style flare template: fast Gaussian rise + double-exponential slow fade, matched to peak height
    function flareCurve(t, peakExtra) {
      const shape = t < 0
        ? Math.exp(-Math.pow(t / 0.16, 2))
        : 0.58 * Math.exp(-t / 0.38) + 0.42 * Math.exp(-t / 1.45);
      return 1 + peakExtra * shape;
    }

    const render = setupCanvas(canvas, function (ctx, w, h) {
      const stacked = w < 540;
      const pad = 12;
      const left = stacked
        ? { x: pad, y: pad, w: w - pad * 2, h: Math.floor((h - pad * 3) * 0.46) }
        : { x: pad, y: pad, w: Math.floor((w - pad * 3) * 0.42), h: h - pad * 2 };
      const right = stacked
        ? { x: pad, y: left.y + left.h + pad, w: w - pad * 2, h: h - left.h - pad * 3 }
        : { x: left.x + left.w + pad, y: pad, w: w - left.w - pad * 3, h: h - pad * 2 };

      for (const box of [left, right]) {
        ctx.fillStyle = C.inset;
        ctx.strokeStyle = C.grid;
        ctx.lineWidth = 1;
        ctx.beginPath();
        ctx.roundRect(box.x, box.y, box.w, box.h, 6);
        ctx.fill();
        ctx.stroke();
      }

      // --- Left panel: Sky plane Einstein ring & split lensed images (clipped strictly inside panel) ---
      ctx.save();
      ctx.beginPath();
      ctx.roundRect(left.x + 1, left.y + 1, left.w - 2, left.h - 2, 5);
      ctx.clip();

      const cx = left.x + left.w * 0.5;
      const cy = left.y + left.h * 0.55;
      const rE = Math.min(left.w, left.h - 32) * 0.23;

      // In lens frame, planet sits at center, star passes at (x = tCur, y = -u0)
      const sx = tCur;
      const sy = -u0;
      const u = Math.max(0.05, Math.hypot(sx, sy));
      const ang = Math.atan2(sy, sx);

      // Star path (relative to lens)
      ctx.strokeStyle = 'rgba(255,122,82,0.35)';
      ctx.lineWidth = 1.4;
      ctx.setLineDash([4, 4]);
      ctx.beginPath();
      ctx.moveTo(cx - 2.4 * rE, cy + sy * rE);
      ctx.lineTo(cx + 2.4 * rE, cy + sy * rE);
      ctx.stroke();

      if (showPara) {
        ctx.strokeStyle = 'rgba(102,217,232,0.5)';
        ctx.beginPath();
        ctx.moveTo(cx - 2.4 * rE, cy + (sy - 0.24) * rE);
        ctx.lineTo(cx + 2.4 * rE, cy + (sy - 0.24) * rE);
        ctx.stroke();
      }
      ctx.setLineDash([]);

      // Einstein ring (dashed gold circle)
      ctx.strokeStyle = 'rgba(233,207,141,0.55)';
      ctx.lineWidth = 1.3;
      ctx.setLineDash([5, 4]);
      ctx.beginPath();
      ctx.arc(cx, cy, rE, 0, Math.PI * 2);
      ctx.stroke();
      ctx.setLineDash([]);

      // Exact radial positions of the two distorted lensed images: u+ > 1, u- < 0 (opposite side)
      const sq = Math.sqrt(u * u + 4);
      const uPlus = 0.5 * (u + sq);
      const uMinus = 0.5 * (u - sq); // negative
      const aPlus = 0.5 * (paczynski(u) + 1);
      const aMinus = 0.5 * (paczynski(u) - 1);

      // Tangential arc half-angle grows as alignment tightens
      const arcSpanPlus = Math.min(Math.PI * 0.48, 0.22 / Math.max(0.14, u));
      const arcSpanMinus = Math.min(Math.PI * 0.46, 0.18 / Math.max(0.16, u));

      // Draw major lensed arc (outside Einstein ring)
      ctx.strokeStyle = '#fff3cf';
      ctx.lineCap = 'round';
      ctx.lineWidth = Math.min(10, 3.2 + Math.sqrt(aPlus) * 2.0);
      ctx.beginPath();
      ctx.arc(cx, cy, uPlus * rE, ang - arcSpanPlus, ang + arcSpanPlus);
      ctx.stroke();

      // Draw minor lensed arc (inside Einstein ring, opposite side)
      if (aMinus > 0.03) {
        ctx.strokeStyle = 'rgba(255,243,207,' + Math.min(0.95, 0.35 + aMinus * 0.45).toFixed(2) + ')';
        ctx.lineWidth = Math.min(8.5, 2.2 + Math.sqrt(aMinus) * 1.9);
        ctx.beginPath();
        ctx.arc(cx, cy, Math.abs(uMinus) * rE, ang + Math.PI - arcSpanMinus, ang + Math.PI + arcSpanMinus);
        ctx.stroke();
      }

      // True unlensed star position (faint ring)
      ctx.strokeStyle = 'rgba(255,243,207,0.45)';
      ctx.lineWidth = 1.2;
      ctx.beginPath();
      ctx.arc(cx + sx * rE, cy + sy * rE, 3.5, 0, Math.PI * 2);
      ctx.stroke();

      // Dark planet lens at center
      ctx.fillStyle = C.find;
      ctx.beginPath();
      ctx.arc(cx, cy, 5, 0, Math.PI * 2);
      ctx.fill();

      ctx.font = '400 11px ' + FONT;
      ctx.fillStyle = C.gold;
      ctx.fillText('Einstein ring', cx + rE + 6, cy + 4);
      ctx.restore();

      ctx.font = '600 12px ' + FONT;
      ctx.fillStyle = C.ink;
      ctx.fillText('Lensed starlight around planet', left.x + 10, left.y + 18);
      ctx.font = '400 11px ' + FONT;
      ctx.fillStyle = C.soft;
      ctx.fillText('Planet (lens) at center', left.x + 10, left.y + left.h - 10);

      // --- Right panel: Magnification light curve ---
      ctx.font = '600 12px ' + FONT;
      ctx.fillStyle = C.ink;
      ctx.fillText('Exact Paczy\u0144ski curve vs. stellar flare', right.x + 10, right.y + 18);

      const pL = right.x + 42, pR = right.x + right.w - 14;
      const pT = right.y + 34, pB = right.y + right.h - 30;
      const peakA = paczynski(u0);
      const yMax = Math.max(2.4, peakA * 1.12);
      const yMin = 0.85;
      const xOf = t => pL + ((t + 2.5) / 5.0) * (pR - pL);
      const yOf = a => pT + (yMax - a) / (yMax - yMin) * (pB - pT);

      // Horizontal ticks
      const step = yMax > 5 ? 2 : yMax > 2.8 ? 1 : 0.5;
      ctx.font = '400 11px ' + FONT;
      for (let v = 1; v <= yMax; v += step) {
        const yy = yOf(v);
        ctx.strokeStyle = Math.abs(v - 1) < 0.01 ? C.faint : C.grid;
        ctx.lineWidth = 1;
        ctx.beginPath();
        ctx.moveTo(pL, yy);
        ctx.lineTo(pR, yy);
        ctx.stroke();
        ctx.fillStyle = C.soft;
        ctx.textAlign = 'right';
        ctx.fillText(v.toFixed(step < 1 ? 1 : 0) + '\u00d7', pL - 6, yy + 4);
      }
      ctx.textAlign = 'left';

      // Stellar flare curve (blue)
      if (showFlare) {
        ctx.strokeStyle = C.known;
        ctx.lineWidth = 2;
        ctx.beginPath();
        for (let i = 0; i <= 150; i++) {
          const t = -2.5 + (i / 150) * 5.0;
          const a = flareCurve(t, peakA - 1);
          const xx = xOf(t), yy = yOf(a);
          if (i === 0) ctx.moveTo(xx, yy); else ctx.lineTo(xx, yy);
        }
        ctx.stroke();
      }

      // 2nd telescope parallax curve (dashed cyan)
      if (showPara) {
        ctx.strokeStyle = C.cyan;
        ctx.lineWidth = 1.9;
        ctx.setLineDash([5, 4]);
        ctx.beginPath();
        for (let i = 0; i <= 150; i++) {
          const t = -2.5 + (i / 150) * 5.0;
          const u2 = Math.hypot(t - 0.35, u0 + 0.24);
          const xx = xOf(t), yy = yOf(paczynski(u2));
          if (i === 0) ctx.moveTo(xx, yy); else ctx.lineTo(xx, yy);
        }
        ctx.stroke();
        ctx.setLineDash([]);
      }

      // Exact Paczynski lensing curve (orange)
      ctx.strokeStyle = C.find;
      ctx.lineWidth = 2.5;
      ctx.beginPath();
      for (let i = 0; i <= 150; i++) {
        const t = -2.5 + (i / 150) * 5.0;
        const xx = xOf(t), yy = yOf(paczynski(Math.hypot(t, u0)));
        if (i === 0) ctx.moveTo(xx, yy); else ctx.lineTo(xx, yy);
      }
      ctx.stroke();

      // Current time marker
      const aNow = paczynski(Math.hypot(tCur, u0));
      ctx.strokeStyle = 'rgba(242,241,236,0.3)';
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(xOf(tCur), pT);
      ctx.lineTo(xOf(tCur), pB);
      ctx.stroke();
      ctx.fillStyle = C.ink;
      ctx.strokeStyle = C.find;
      ctx.lineWidth = 2.4;
      ctx.beginPath();
      ctx.arc(xOf(tCur), yOf(aNow), 5.2, 0, Math.PI * 2);
      ctx.fill();
      ctx.stroke();

      // Legend at top right
      ctx.font = '500 11px ' + FONT;
      let ly = pT + 10;
      const lx = pR - 118;
      ctx.fillStyle = C.find;
      ctx.fillText('\u2014 Microlens (even)', lx, ly);
      if (showFlare) {
        ly += 15;
        ctx.fillStyle = C.known;
        ctx.fillText('\u2014 Flare (fast/slow)', lx, ly);
      }
      if (showPara) {
        ly += 15;
        ctx.fillStyle = C.cyan;
        ctx.fillText('- - 2nd telescope', lx, ly);
      }

      ctx.fillStyle = C.soft;
      ctx.textAlign = 'center';
      ctx.fillText('Time around closest alignment (in Einstein times t\u2091)', pL + (pR - pL) * 0.5, pB + 18);
      ctx.textAlign = 'left';
    }, w => (w < 540 ? 430 : 260));

    // Build stats cells once and update persistent Text nodes so playback creates zero childList mutations.
    stats.innerHTML =
      '<div><span>Peak magnification</span><b id="lens-peak-a"></b></div>' +
      '<div><span>Peak magnitude jump</span><b id="lens-peak-m"></b></div>' +
      '<div><span>At current time</span><b id="lens-cur-a"></b></div>';
    const peakAText = document.createTextNode('');
    const peakMText = document.createTextNode('');
    const curAText = document.createTextNode('');
    $('lens-peak-a').appendChild(peakAText);
    $('lens-peak-m').appendChild(peakMText);
    $('lens-cur-a').appendChild(curAText);

    function updateTimeReadout() {
      const curA = paczynski(Math.hypot(tCur, u0));
      tOut.textContent = (tCur >= 0 ? '+' : '') + tCur.toFixed(2) + ' t\u2091';
      curAText.nodeValue = curA.toFixed(2) + '\u00d7 normal';
    }

    function update() {
      const peakA = paczynski(u0);
      const dMag = -2.5 * Math.log10(peakA);
      u0Out.textContent = 'u\u2080 = ' + u0.toFixed(2) + ' \u03b8\u2091';
      flareBtn.setAttribute('aria-pressed', String(showFlare));
      paraBtn.setAttribute('aria-pressed', String(showPara));
      playBtn.textContent = playing ? 'Pause pass' : 'Play pass';
      playBtn.setAttribute('aria-pressed', String(playing));
      stats.setAttribute('aria-live', playing ? 'off' : 'polite');
      peakAText.nodeValue = peakA.toFixed(2) + '\u00d7 brighter';
      peakMText.nodeValue = dMag.toFixed(2) + ' mag';
      updateTimeReadout();
      if (render) render();
    }

    let rafId = 0;
    function stopAnim() {
      playing = false;
      if (rafId) { cancelAnimationFrame(rafId); rafId = 0; }
      stats.setAttribute('aria-live', 'polite');
      playBtn.textContent = 'Play pass';
      playBtn.setAttribute('aria-pressed', 'false');
    }

    function tick(ts) {
      if (!playing) { rafId = 0; return; }
      const dt = Math.min(0.05, (ts - lastTs) / 1000);
      lastTs = ts;
      tCur += dt * 1.15;
      if (tCur > 2.5) tCur = -2.5;
      tSlider.value = tCur.toFixed(2);
      updateTimeReadout();
      if (render) render();
      rafId = requestAnimationFrame(tick);
    }

    u0Slider.addEventListener('input', () => { u0 = Number(u0Slider.value); update(); });
    tSlider.addEventListener('input', () => { stopAnim(); tCur = Number(tSlider.value); update(); });
    flareBtn.addEventListener('click', () => { showFlare = !showFlare; update(); });
    paraBtn.addEventListener('click', () => { showPara = !showPara; update(); });
    playBtn.addEventListener('click', () => {
      if (playing) {
        stopAnim();
        return;
      }
      playing = true;
      if (tCur >= 2.45) tCur = -2.5;
      lastTs = performance.now();
      update();
      rafId = requestAnimationFrame(tick);
    });

    update();
  })();

  // ---------------------------------------------------------------------------
  // 7. Magnitude & Brightness Scale Explorer (#magnitudes)
  // ---------------------------------------------------------------------------
  (function initMagnitudeExplorer() {
    const magSlider = $('mag-val');
    const dipSlider = $('dip-val');
    if (!magSlider || !dipSlider) return;

    const magOut = $('mag-val-out');
    const magStats = $('mag-stats');
    const magCanvas = $('mag-canvas');
    const magPresets = Array.from(document.querySelectorAll('#demo-mag [data-mag]'));

    const dipOut = $('dip-val-out');
    const dipStats = $('dip-stats');
    const dipStarNormal = $('dip-star-normal');
    const dipStarDim = $('dip-star-dim');
    const dipPresets = Array.from(document.querySelectorAll('#demo-mag [data-dip]'));

    const MARKS = [
      { m: -26.7, name: 'Sun' },
      { m: -12.7, name: 'Full Moon' },
      { m: -1.5, name: 'Sirius' },
      { m: 6.0, name: 'Naked eye' },
      { m: 14.0, name: 'Pluto' },
      { m: 25.0, name: 'DECam' },
      { m: 26.5, name: 'Roman' }
    ];

    let mag = Number(magSlider.value) || 26.0;
    let dip = Number(dipSlider.value) || 35;

    function formatFactor(f) {
      if (f >= 1e12) return (f / 1e12).toFixed(1) + ' trillion\u00d7';
      if (f >= 1e9) return (f / 1e9).toFixed(1) + ' billion\u00d7';
      if (f >= 1e6) return (f / 1e6).toFixed(1) + ' million\u00d7';
      if (f >= 1e4) return Math.round(f).toLocaleString('en-US') + '\u00d7';
      if (f >= 10) return f.toFixed(1) + '\u00d7';
      return f.toFixed(2) + '\u00d7';
    }

    const renderMag = setupCanvas(magCanvas, function (ctx, w, h) {
      ctx.fillStyle = C.inset;
      ctx.beginPath();
      ctx.roundRect(0, 0, w, h, 6);
      ctx.fill();

      const padL = 22, padR = 22;
      const barY = 52;
      const barW = w - padL - padR;
      const xOf = m => padL + ((m - (-28)) / (28 - (-28))) * barW;

      // Gradient bar: bright gold left -> deep faint right
      const grad = ctx.createLinearGradient(padL, 0, w - padR, 0);
      grad.addColorStop(0, '#fff3cf');
      grad.addColorStop(0.45, '#7cb4e4');
      grad.addColorStop(1, '#262b38');
      ctx.fillStyle = grad;
      ctx.beginPath();
      ctx.roundRect(padL, barY - 6, barW, 12, 6);
      ctx.fill();

      // Labels for direction (concise on narrow mobile screens so left & right never touch)
      ctx.font = '500 11px ' + FONT;
      ctx.fillStyle = C.gold;
      ctx.fillText(w < 460 ? '\u2190 Brighter (smaller)' : '\u2190 Brighter (smaller / negative numbers)', padL, 18);
      ctx.fillStyle = C.soft;
      ctx.textAlign = 'right';
      ctx.fillText(w < 460 ? 'Fainter (larger) \u2192' : 'Fainter (larger numbers) \u2192', w - padR, 18);
      ctx.textAlign = 'left';

      // Landmark ticks (clean staggered rows so DECam and Roman never touch)
      MARKS.forEach((mk, idx) => {
        const xx = xOf(mk.m);
        const low = idx % 2 === 1;
        ctx.strokeStyle = C.soft;
        ctx.lineWidth = 1.2;
        ctx.beginPath();
        ctx.moveTo(xx, barY + 6);
        ctx.lineTo(xx, barY + (low ? 32 : 15));
        ctx.stroke();
        ctx.fillStyle = C.soft;
        ctx.font = '400 10.5px ' + FONT;
        let tx = xx;
        if (idx === 0) ctx.textAlign = 'left';
        else if (idx === MARKS.length - 1) ctx.textAlign = 'right';
        else if (mk.name === 'DECam') { ctx.textAlign = 'right'; tx = xx - 3; }
        else ctx.textAlign = 'center';
        ctx.fillText(mk.name, tx, barY + (low ? 45 : 27));
      });
      ctx.textAlign = 'left';

      // Selected marker
      const mx = xOf(mag);
      ctx.fillStyle = C.find;
      ctx.strokeStyle = C.ink;
      ctx.lineWidth = 2;
      ctx.beginPath();
      ctx.arc(mx, barY, 7, 0, Math.PI * 2);
      ctx.fill();
      ctx.stroke();
      ctx.font = '700 12px ' + FONT;
      ctx.fillStyle = C.ink;
      ctx.textAlign = mx < padL + 45 ? 'left' : mx > w - padR - 45 ? 'right' : 'center';
      ctx.fillText('mag ' + (mag > 0 ? '+' : '') + mag.toFixed(1), mx, barY - 14);
      ctx.textAlign = 'left';
    }, () => 112);

    function updateMag() {
      magOut.textContent = (mag > 0 ? '+' : '') + mag.toFixed(1) + ' mag';
      const deltaEye = mag - 6.0;
      const ratioEye = Math.pow(10, Math.abs(deltaEye) / 2.5);
      const cmp = Math.abs(deltaEye) < 0.05
        ? 'Right at the faintest star visible by eye'
        : deltaEye > 0
          ? formatFactor(ratioEye) + ' fainter than naked-eye limit'
          : formatFactor(ratioEye) + ' brighter than naked-eye limit';
      const steps5 = Math.abs(deltaEye) / 5;
      magStats.innerHTML =
        '<div><span>Relative to naked eye (mag 6)</span><b>' + cmp + '</b></div>' +
        '<div><span>Steps of 5 mag (100\u00d7 each)</span><b>' + steps5.toFixed(1) + ' steps</b></div>';
      for (const b of magPresets) {
        b.setAttribute('aria-pressed', Math.abs(Number(b.dataset.mag) - mag) < 0.15 ? 'true' : 'false');
      }
      if (renderMag) renderMag();
    }

    function updateDip() {
      const rem = 1 - dip / 100;
      const dMag = -2.5 * Math.log10(rem);
      const factor = 1 / rem;
      const magStr = dMag < 0.1 ? dMag.toFixed(3) : dMag.toFixed(2);
      dipOut.textContent = dip + '% dip';
      dipStats.innerHTML =
        '<div><span>Light remaining</span><b>' + Math.round(rem * 100) + '%</b></div>' +
        '<div><span>Magnitude shift (\u0394m)</span><b>+' + magStr + ' mag</b></div>' +
        '<div><span>Brightness ratio</span><b>' + factor.toFixed(2) + '\u00d7 fainter</b></div>';
      if (dipStarNormal) dipStarNormal.style.opacity = '1';
      if (dipStarDim) dipStarDim.style.opacity = String(Math.max(0.18, rem));
      for (const b of dipPresets) {
        b.setAttribute('aria-pressed', Number(b.dataset.dip) === dip ? 'true' : 'false');
      }
    }

    magSlider.addEventListener('input', () => { mag = Number(magSlider.value); updateMag(); });
    for (const b of magPresets) {
      b.addEventListener('click', () => { mag = Number(b.dataset.mag); magSlider.value = String(mag); updateMag(); });
    }
    dipSlider.addEventListener('input', () => { dip = Number(dipSlider.value); updateDip(); });
    for (const b of dipPresets) {
      b.addEventListener('click', () => { dip = Number(b.dataset.dip); dipSlider.value = String(dip); updateDip(); });
    }
    updateMag();
    updateDip();
  })();

  // ---------------------------------------------------------------------------
  // 8. Real-Data Uncertainty Calibration & Orbit Fan (#uncertainty)
  // ---------------------------------------------------------------------------
  (function initUncertainty() {
    const calCanvas = $('unc-cal-canvas');
    const fanCanvas = $('unc-fan-canvas');
    const snrCanvas = $('unc-snr-canvas');

    // Part A: Real 7-object calibration from docs/visuals.md
    if (calCanvas) {
      const REAL7 = [
        { name: '2015 TP362', img: 40.80, err: 0.05, orb: 40.81, sigma: -0.1 },
        { name: '2017 RZ137', img: 38.81, err: 0.07, orb: 38.77, sigma: +0.6 },
        { name: '2025 WX46',  img: 46.13, err: 0.48, orb: 45.78, sigma: +0.7 },
        { name: 'RXL0158',    img: 56.20, err: 1.97, orb: 52.12, sigma: +2.1 },
        { name: 'RXL0182',    img: 39.74, err: 0.08, orb: 39.91, sigma: -2.2 },
        { name: '2025 VG39',  img: 39.80, err: 0.04, orb: 39.70, sigma: +2.4 },
        { name: 'RXL0204',    img: 38.91, err: 0.68, orb: 37.15, sigma: +2.6 }
      ];
      const multBtns = Array.from(document.querySelectorAll('#demo-uncertainty [data-unc-mult]'));
      const calSays = $('unc-cal-says');
      let mult = 1;

      const renderCal = setupCanvas(calCanvas, function (ctx, w, h) {
        ctx.fillStyle = C.inset;
        ctx.beginPath();
        ctx.roundRect(0, 0, w, h, 6);
        ctx.fill();

        const padL = 94, padR = 24, padT = 32, padB = 34;
        const plotW = w - padL - padR;
        const plotH = h - padT - padB;
        const xOf = s => padL + ((s + 3.4) / 6.8) * plotW;

        // Shaded coverage band [-mult, +mult]
        const bx1 = xOf(-mult), bx2 = xOf(mult);
        ctx.fillStyle = mult >= 3 ? 'rgba(111,209,158,0.16)' : 'rgba(95,168,232,0.16)';
        ctx.fillRect(bx1, padT, bx2 - bx1, plotH);
        ctx.strokeStyle = mult >= 3 ? C.green : C.known;
        ctx.lineWidth = 1.5;
        ctx.setLineDash([4, 4]);
        for (const bx of [bx1, bx2]) {
          ctx.beginPath(); ctx.moveTo(bx, padT); ctx.lineTo(bx, padT + plotH); ctx.stroke();
        }
        ctx.setLineDash([]);

        // Grid ticks (-3 to +3)
        ctx.font = '400 11px ' + FONT;
        for (const s of [-3, -2, -1, 0, 1, 2, 3]) {
          const xx = xOf(s);
          ctx.strokeStyle = s === 0 ? C.faint : C.grid;
          ctx.lineWidth = s === 0 ? 1.5 : 1;
          ctx.beginPath();
          ctx.moveTo(xx, padT);
          ctx.lineTo(xx, padT + plotH);
          ctx.stroke();
          ctx.fillStyle = C.soft;
          ctx.textAlign = 'center';
          ctx.fillText(s === 0 ? (w < 460 ? '0' : '0 (orbit)') : (s > 0 ? '+' : '\u2212') + Math.abs(s) + '\u03c3', xx, padT + plotH + 16);
        }
        ctx.fillStyle = C.soft;
        ctx.fillText(w < 460 ? 'Offset from orbit (in formal errors \u03c3)' : 'Short-arc offset from true orbit, in units of formal error (\u03c3)', padL + plotW * 0.5, h - 4);

        ctx.font = '600 12px ' + FONT;
        ctx.fillStyle = C.ink;
        ctx.textAlign = 'left';
        ctx.fillText(w < 460 ? 'Real data: 7 bodies (Roman vs. orbit)' : 'Real data: 7 bodies measured by Roman vs. multi-year orbits', 12, 20);

        // Rows
        REAL7.forEach((b, i) => {
          const yy = padT + (i + 0.5) * (plotH / REAL7.length);
          const inside = Math.abs(b.sigma) <= mult;
          ctx.font = '500 12px ' + FONT;
          ctx.fillStyle = C.ink;
          ctx.textAlign = 'right';
          ctx.fillText(b.name, padL - 10, yy + 4);

          // Stem from 0 to sigma
          ctx.strokeStyle = inside ? C.green : C.find;
          ctx.lineWidth = 2;
          ctx.beginPath();
          ctx.moveTo(xOf(0), yy);
          ctx.lineTo(xOf(b.sigma), yy);
          ctx.stroke();

          // Point
          ctx.fillStyle = inside ? C.green : C.find;
          ctx.beginPath();
          ctx.arc(xOf(b.sigma), yy, 5, 0, Math.PI * 2);
          ctx.fill();
          ctx.strokeStyle = C.bg;
          ctx.lineWidth = 1.5;
          ctx.stroke();

          // Value label
          ctx.font = '500 11px ' + FONT;
          ctx.fillStyle = inside ? C.green : C.find;
          ctx.textAlign = b.sigma >= 0 ? 'left' : 'right';
          const lbl = Math.abs(b.sigma).toFixed(1) + '\u03c3';
          ctx.fillText(lbl, xOf(b.sigma) + (b.sigma >= 0 ? 8 : -8), yy + 4);
        });
        ctx.textAlign = 'left';
      }, () => 255);

      function updateCal() {
        const covered = REAL7.filter(b => Math.abs(b.sigma) <= mult).length;
        for (const b of multBtns) {
          b.setAttribute('aria-pressed', Number(b.dataset.uncMult) === mult ? 'true' : 'false');
        }
        calSays.textContent = mult === 1
          ? 'Real data: 1\u00d7 formal error covers only ' + covered + ' of 7 bodies (4 real objects fall outside!). Overall scatter is ~1.8\u00d7 larger than formal errors alone.'
          : mult === 2
            ? 'Real data: 2\u00d7 formal error still misses 4 of the 7 real bodies (RXL0158, RXL0182, 2025 VG39, and RXL0204 sit between 2.1\u03c3 and 2.6\u03c3).'
            : 'Real data: 3\u00d7 formal error covers all 7 of 7 real bodies. That is why every short-arc distance on this site quotes three times the formal error — while noting that 7 bodies is still a small sample.';
        if (renderCal) renderCal();
      }
      for (const b of multBtns) {
        b.addEventListener('click', () => { mult = Number(b.dataset.uncMult); updateCal(); });
      }
      updateCal();
    }

    // Part B: Real 1980-2060 orbit bowtie fan from window.ORBIT_ERRORS_DEMO
    const ERR_DATA = window.ORBIT_ERRORS_DEMO || {};
    const names = Object.keys(ERR_DATA);
    if (fanCanvas && names.length) {
      const bodyBtns = Array.from(document.querySelectorAll('#demo-uncertainty [data-unc-body]'));
      const yearSlider = $('unc-year');
      const yearOut = $('unc-year-out');
      const fanSays = $('unc-fan-says');
      let body = names[0];
      let year = Number(yearSlider.value) || 2026;

      const renderFan = setupCanvas(fanCanvas, function (ctx, w, h) {
        const g = ERR_DATA[body];
        if (!g) return;
        ctx.fillStyle = C.inset;
        ctx.beginPath();
        ctx.roundRect(0, 0, w, h, 6);
        ctx.fill();

        const padL = 54, padR = 18, padT = 30, padB = 42;
        const plotW = w - padL - padR;
        const plotH = h - padT - padB;
        const last = g.from + g.au.length - 1;
        const maxV = Math.max(...g.au) * 1.12;
        const xOf = yr => padL + ((yr - g.from) / (last - g.from)) * plotW;
        const yOf = v => padT + plotH * 0.5 - (v / maxV) * (plotH * 0.48);

        ctx.font = '600 12px ' + FONT;
        ctx.fillStyle = C.ink;
        ctx.fillText(
          w < 460
            ? 'Real data: ' + body + ' (\u00b1 au, 3\u00d7, 1980\u20132060)'
            : 'Real data: ' + body + ' distance uncertainty (\u00b1 au, 3\u00d7 formal error, 1980\u20132060)',
          12, 19
        );

        // Zero line & outer ticks
        ctx.font = '400 11px ' + FONT;
        const tickV = maxV > 0.04 ? 0.05 : maxV > 0.015 ? 0.02 : 0.002;
        for (const v of [-tickV, 0, tickV]) {
          const yy = yOf(v);
          ctx.strokeStyle = v === 0 ? C.faint : C.grid;
          ctx.lineWidth = 1;
          ctx.beginPath(); ctx.moveTo(padL, yy); ctx.lineTo(w - padR, yy); ctx.stroke();
          ctx.fillStyle = C.soft;
          ctx.textAlign = 'right';
          ctx.fillText(v === 0 ? '0' : (v > 0 ? '+' : '\u2212') + Math.abs(v).toFixed(tickV < 0.01 ? 3 : 2), padL - 6, yy + 4);
        }

        // Filled bowtie envelope
        ctx.fillStyle = 'rgba(95,168,232,0.26)';
        ctx.beginPath();
        g.au.forEach((v, i) => {
          const xx = xOf(g.from + i), yy = yOf(v);
          if (i === 0) ctx.moveTo(xx, yy); else ctx.lineTo(xx, yy);
        });
        for (let i = g.au.length - 1; i >= 0; i--) {
          ctx.lineTo(xOf(g.from + i), yOf(-g.au[i]));
        }
        ctx.closePath();
        ctx.fill();

        ctx.strokeStyle = C.known;
        ctx.lineWidth = 1.8;
        for (const sign of [1, -1]) {
          ctx.beginPath();
          g.au.forEach((v, i) => {
            const xx = xOf(g.from + i), yy = yOf(sign * v);
            if (i === 0) ctx.moveTo(xx, yy); else ctx.lineTo(xx, yy);
          });
          ctx.stroke();
        }

        // Observed image ticks along bottom of plot
        const tickY = padT + plotH + 6;
        ctx.strokeStyle = C.ink;
        ctx.lineWidth = 1.4;
        for (const t of g.images) {
          const xx = xOf(t);
          ctx.beginPath(); ctx.moveTo(xx, tickY - 4); ctx.lineTo(xx, tickY + 4); ctx.stroke();
        }
        ctx.fillStyle = C.soft;
        ctx.textAlign = 'right';
        ctx.fillText('Images', xOf(g.images[0]) - 6, tickY + 4);

        // Year axis labels
        ctx.textAlign = 'center';
        for (const yr of [1980, 2000, 2020, 2040, 2060]) {
          ctx.fillText(String(yr), xOf(yr), h - 8);
        }

        // Selected year vertical cursor
        const idx = Math.max(0, Math.min(g.au.length - 1, Math.round(year - g.from)));
        const curV = g.au[idx];
        const cx = xOf(year);
        ctx.strokeStyle = C.find;
        ctx.lineWidth = 1.6;
        ctx.beginPath(); ctx.moveTo(cx, padT); ctx.lineTo(cx, padT + plotH); ctx.stroke();
        ctx.fillStyle = C.find;
        ctx.beginPath(); ctx.arc(cx, yOf(curV), 4, 0, Math.PI * 2); ctx.fill();
        ctx.beginPath(); ctx.arc(cx, yOf(-curV), 4, 0, Math.PI * 2); ctx.fill();
        ctx.textAlign = 'left';
      }, () => 210);

      function updateFan() {
        const g = ERR_DATA[body];
        const idx = Math.max(0, Math.min(g.au.length - 1, Math.round(year - g.from)));
        const v = g.au[idx];
        const mkm = v * 149.6;
        yearOut.textContent = String(year);
        for (const b of bodyBtns) {
          b.setAttribute('aria-pressed', b.dataset.uncBody === body ? 'true' : 'false');
        }
        fanSays.textContent = 'Real data (' + body + '): in ' + year + ', distance uncertainty is \u00b1' + v.toFixed(3) + ' au (about \u00b1' + (mkm < 1 ? mkm.toFixed(1) : Math.round(mkm)) + ' million km). Notice how the error pinches tight during the years with DECam and Roman images, then fans outward into the past and future.';
        if (renderFan) renderFan();
      }
      for (const b of bodyBtns) {
        b.addEventListener('click', () => { body = b.dataset.uncBody; updateFan(); });
      }
      yearSlider.addEventListener('input', () => { year = Number(yearSlider.value); updateFan(); });
      updateFan();
    }

    // Part C: Compact SNR visual strip (1.5, 3, 5, 10 sigma)
    if (snrCanvas) {
      const SNRS = [
        { s: 1.5, label: 'SNR 1.5', note: 'Buried in noise' },
        { s: 3.0, label: 'SNR 3', note: 'Hint only' },
        { s: 5.0, label: 'SNR 5', note: 'Stack threshold' },
        { s: 10.0, label: 'SNR 10', note: 'Clear detection' }
      ];
      const N = 36;
      const rand = seeded(77);
      const baseNoise = new Float32Array(N * N);
      for (let i = 0; i < N * N; i++) baseNoise[i] = gauss(rand);

      const stamps = SNRS.map(item => {
        const oc = document.createElement('canvas');
        oc.width = N; oc.height = N;
        const octx = oc.getContext('2d');
        const id = octx.createImageData(N, N);
        const cx = N / 2, cy = N / 2, sig = 2.0;
        // Peak amplitude corresponding to aperture SNR = item.s (aperture ~ sqrt(4*pi)*sig)
        const amp = item.s / (Math.sqrt(Math.PI) * sig);
        for (let y = 0; y < N; y++) {
          for (let x = 0; x < N; x++) {
            const r2 = (x - cx) ** 2 + (y - cy) ** 2;
            const val = baseNoise[y * N + x] + amp * Math.exp(-r2 / (2 * sig * sig));
            const g = Math.max(0, Math.min(255, Math.round(52 + val * 42)));
            const k = (y * N + x) * 4;
            id.data[k] = g; id.data[k + 1] = g; id.data[k + 2] = Math.min(255, Math.round(g * 1.04)); id.data[k + 3] = 255;
          }
        }
        octx.putImageData(id, 0, 0);
        return oc;
      });

      setupCanvas(snrCanvas, function (ctx, w, h) {
        ctx.fillStyle = C.inset;
        ctx.beginPath(); ctx.roundRect(0, 0, w, h, 6); ctx.fill();
        const gap = 10;
        const cols = w < 420 ? 2 : 4;
        const rows = cols === 2 ? 2 : 1;
        const cellW = (w - gap * (cols + 1)) / cols;
        const cellH = (h - gap * (rows + 1)) / rows;
        const imgSz = Math.min(cellW - 8, cellH - 36);

        SNRS.forEach((item, i) => {
          const col = i % cols;
          const row = Math.floor(i / cols);
          const x = gap + col * (cellW + gap);
          const y = gap + row * (cellH + gap);
          const ix = x + (cellW - imgSz) / 2;
          ctx.imageSmoothingEnabled = false;
          ctx.drawImage(stamps[i], ix, y + 2, imgSz, imgSz);
          ctx.strokeStyle = item.s >= 5 ? C.find : C.faint;
          ctx.lineWidth = 1.2;
          ctx.strokeRect(ix, y + 2, imgSz, imgSz);

          ctx.font = '600 12px ' + FONT;
          ctx.fillStyle = item.s >= 5 ? C.ink : C.soft;
          ctx.textAlign = 'center';
          ctx.fillText(item.label, x + cellW / 2, y + imgSz + 17);
          ctx.font = '400 11px ' + FONT;
          ctx.fillStyle = C.soft;
          ctx.fillText(item.note, x + cellW / 2, y + imgSz + 31);
        });
        ctx.textAlign = 'left';
      }, w => (w < 420 ? 260 : 148));
    }
  })();

  // ---------------------------------------------------------------------------
  // 9. Short-Arc Orbit Fan & Shift-and-Stack Precovery Lab (#older-images)
  // ---------------------------------------------------------------------------
  (function initPrecoveryLab() {
    const orbitCanvas = $('prec-orbit-canvas');
    const stackCanvas = $('prec-stack-canvas');

    // Part A: 4-day short-arc orbit fan vs. 2014 DECam precovery
    if (orbitCanvas) {
      const modeBtns = Array.from(document.querySelectorAll('#demo-precovery [data-prec-mode]'));
      const yearSlider = $('prec-year');
      const yearOut = $('prec-year-out');
      const says = $('prec-orbit-says');

      // Generate 21 realistic Keplerian orbits all passing through the SAME Dec 2026 position
      // (x0 = 39.9 au, y0 = 0), spanning unconstrained line-of-sight radial velocities (inbound to outbound).
      // Index 15 matches RXL0182 exactly: a = 89.2 au, e = 0.575 (perihelion 37.9 au, aphelion 140.5 au).
      const R0 = 39.9;
      const TRUE_IDX = 15;
      const aTrue = 89.2, eTrue = 0.575;
      const nuTrue = -Math.acos((aTrue * (1 - eTrue * eTrue) / R0 - 1) / eTrue);
      const exTrue = eTrue * Math.cos(nuTrue);
      const eyTrue = eTrue * Math.sin(nuTrue);
      const ORBITS = [];
      for (let k = 0; k < 21; k++) {
        const t = k / 20;
        let ex, ey;
        if (t <= 0.75) {
          const f = t / 0.75;
          ex = -0.18 + f * (exTrue - (-0.18));
          ey = 0.52 + f * (eyTrue - 0.52);
        } else {
          const f = (t - 0.75) / 0.25;
          ex = exTrue + f * (0.58 - exTrue);
          ey = eyTrue + f * (-0.36 - eyTrue);
        }
        const e = Math.hypot(ex, ey);
        const nu0 = Math.atan2(ey, ex);
        const a = R0 * (1 + ex) / (1 - e * e);
        const omega = -nu0; // orient so Dec 2026 lies at angle 0 (to the right of the Sun)
        const E0 = 2 * Math.atan2(Math.sqrt(1 - e) * Math.sin(nu0 / 2), Math.sqrt(1 + e) * Math.cos(nu0 / 2));
        const M0 = E0 - e * Math.sin(E0);
        const nRadYr = (2 * Math.PI) / Math.pow(a, 1.5);
        ORBITS.push({ a, e, omega, M0, nRadYr, isTrue: k === TRUE_IDX });
      }

      // Precompute exact world bounding box across all 21 ellipses so nothing clips at any viewport width.
      let minX = -35, maxX = 48, minY = -35, maxY = 35;
      for (const orb of ORBITS) {
        const c = Math.cos(orb.omega), s = Math.sin(orb.omega);
        for (let i = 0; i < 64; i++) {
          const E = (i / 64) * 2 * Math.PI;
          const xp = orb.a * (Math.cos(E) - orb.e);
          const yp = orb.a * Math.sqrt(1 - orb.e * orb.e) * Math.sin(E);
          const gx = xp * c - yp * s;
          const gy = xp * s + yp * c;
          if (gx < minX) minX = gx;
          if (gx > maxX) maxX = gx;
          if (gy < minY) minY = gy;
          if (gy > maxY) maxY = gy;
        }
      }

      function posAt(orb, yr) {
        const dt = yr - 2026.98;
        const M = orb.M0 + orb.nRadYr * dt;
        let E = M + orb.e * Math.sin(M);
        for (let i = 0; i < 14; i++) {
          E -= (E - orb.e * Math.sin(E) - M) / (1 - orb.e * Math.cos(E));
        }
        const xp = orb.a * (Math.cos(E) - orb.e);
        const yp = orb.a * Math.sqrt(1 - orb.e * orb.e) * Math.sin(E);
        const c = Math.cos(orb.omega), s = Math.sin(orb.omega);
        return [xp * c - yp * s, xp * s + yp * c];
      }

      function spreadAt(yearVal) {
        const pts = ORBITS.map(o => posAt(o, yearVal));
        let maxD = 0;
        for (let i = 0; i < pts.length; i++) {
          for (let j = i + 1; j < pts.length; j++) {
            const d = Math.hypot(pts[i][0] - pts[j][0], pts[i][1] - pts[j][1]);
            if (d > maxD) maxD = d;
          }
        }
        return maxD;
      }

      let precovered = false;
      let yr = Number(yearSlider.value) || 2014;

      const renderOrbit = setupCanvas(orbitCanvas, function (ctx, w, h) {
        ctx.fillStyle = C.inset;
        ctx.beginPath(); ctx.roundRect(0, 0, w, h, 6); ctx.fill();

        // Auto-fit world bounding box cleanly below the canvas header
        const padL = 16, padR = 16, padT = 44, padB = 18;
        const availW = w - padL - padR;
        const availH = h - padT - padB;
        const spanX = maxX - minX;
        const spanY = maxY - minY;
        const scale = Math.min(availW / spanX, availH / spanY);
        const offX = padL + (availW - spanX * scale) * 0.5 - minX * scale;
        const offY = padT + (availH - spanY * scale) * 0.5 + maxY * scale;
        const toPx = ([x, y]) => [offX + x * scale, offY - y * scale];
        const [sunX, sunY] = toPx([0, 0]);

        // Neptune's 30 au orbit
        ctx.strokeStyle = 'rgba(165,168,176,0.35)';
        ctx.lineWidth = 1.2;
        ctx.setLineDash([4, 4]);
        ctx.beginPath();
        ctx.arc(sunX, sunY, 30 * scale, 0, Math.PI * 2);
        ctx.stroke();
        ctx.setLineDash([]);
        ctx.font = '400 10.5px ' + FONT;
        ctx.fillStyle = C.soft;
        ctx.fillText('Neptune (30 au)', Math.min(w - 92, sunX - 28 * scale), Math.min(h - 6, sunY + 30 * scale + 13));

        // Draw all 21 candidate orbits
        for (const orb of ORBITS) {
          const keep = !precovered || orb.isTrue;
          ctx.strokeStyle = orb.isTrue && precovered
            ? C.known
            : keep
              ? 'rgba(255,122,82,0.34)'
              : 'rgba(165,168,176,0.08)';
          ctx.lineWidth = orb.isTrue && precovered ? 2.6 : 1.1;
          ctx.beginPath();
          const steps = 120;
          for (let i = 0; i <= steps; i++) {
            const E = (i / steps) * 2 * Math.PI;
            const xp = orb.a * (Math.cos(E) - orb.e);
            const yp = orb.a * Math.sqrt(1 - orb.e * orb.e) * Math.sin(E);
            const c = Math.cos(orb.omega), s = Math.sin(orb.omega);
            const [px, py] = toPx([xp * c - yp * s, xp * s + yp * c]);
            if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
          }
          ctx.stroke();
        }

        // Sun
        ctx.fillStyle = C.gold;
        ctx.beginPath(); ctx.arc(sunX, sunY, 4.5, 0, Math.PI * 2); ctx.fill();
        ctx.fillStyle = C.soft;
        ctx.fillText('Sun', sunX + 7, sunY + 4);

        // Dec 2026 Roman sighting (where ALL 21 orbits overlap)
        const p26 = toPx([R0, 0]);
        ctx.fillStyle = C.find;
        ctx.strokeStyle = C.ink;
        ctx.lineWidth = 1.6;
        ctx.beginPath(); ctx.arc(p26[0], p26[1], 5, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
        ctx.font = '600 11px ' + FONT;
        ctx.fillStyle = C.ink;
        const lbl26 = '2026 Roman (4 days)';
        const w26 = ctx.measureText(lbl26).width;
        ctx.fillText(lbl26, Math.max(10, Math.min(w - w26 - 10, p26[0] - w26 * 0.6)), Math.max(54, p26[1] - 10));

        // Positions at selected year on every active orbit
        for (const orb of ORBITS) {
          if (precovered && !orb.isTrue) continue;
          const [px, py] = toPx(posAt(orb, yr));
          ctx.fillStyle = orb.isTrue && precovered ? C.known : C.find;
          ctx.beginPath();
          ctx.arc(px, py, orb.isTrue && precovered ? 5.5 : 3.0, 0, Math.PI * 2);
          ctx.fill();
          if (orb.isTrue && precovered) {
            ctx.strokeStyle = C.ink;
            ctx.lineWidth = 1.5;
            ctx.stroke();
          }
        }

        // 2014 DECam precovery marker when enabled (clamped/left-aligned so it never clips on 390px mobile)
        if (precovered) {
          const p14 = toPx(posAt(ORBITS[TRUE_IDX], 2014.7));
          ctx.strokeStyle = C.green;
          ctx.lineWidth = 2;
          ctx.beginPath(); ctx.arc(p14[0], p14[1], 8.5, 0, Math.PI * 2); ctx.stroke();
          ctx.font = '600 11px ' + FONT;
          ctx.fillStyle = C.green;
          const lbl14 = '2014 DECam precovery';
          const w14 = ctx.measureText(lbl14).width;
          if (p14[0] + 12 + w14 <= w - 10) {
            ctx.fillText(lbl14, p14[0] + 12, p14[1] + 4);
          } else {
            ctx.fillText(lbl14, Math.max(10, p14[0] - 12 - w14), p14[1] + 4);
          }
        }

        // Header badge inside canvas
        ctx.font = '600 12px ' + FONT;
        ctx.fillStyle = C.ink;
        ctx.fillText(
          precovered
            ? (w < 460 ? '2014 precovery: 1 tight orbit (38\u2013140 au)' : 'With 2014 precovery: 1 tight orbit (38\u2013140 au)')
            : (w < 460 ? '4 days only: 21 different orbits all fit' : '4 days of Roman only: 21 wildly different orbits all fit'),
          12, 20
        );
        ctx.font = '400 11px ' + FONT;
        ctx.fillStyle = C.soft;
        ctx.fillText('Year shown: ' + yr, 12, 36);
      }, w => (w < 460 ? 255 : 285));

      function updateOrbit() {
        yearOut.textContent = String(yr);
        for (const b of modeBtns) {
          b.setAttribute('aria-pressed', (b.dataset.precMode === 'precovered') === precovered ? 'true' : 'false');
        }
        const dt = Math.abs(yr - 2026);
        const sp = spreadAt(yr);
        says.textContent = precovered
          ? 'Simulation modeled on RXL0182 (a = 89.2 au, e = 0.575). Pinning down the body in 2014 DECam images rules out every other path, collapsing the fan onto one 38\u2013140 au orbit.'
          : dt <= 1
            ? 'Simulation. Right near December 2026, all 21 orbits (reaching from ~45 to ~200 au around the Sun) overlap tightly. Drag the year slider back to 2014 or forward to 2040!'
            : 'Simulation. By ' + yr + ', the 21 orbits that looked identical over 4 days in 2026 separate by ~' + sp.toFixed(0) + ' au (while their full ellipses span ~45 to ~200 au). Toggle "+ 2014 DECam precovery" to collapse the fan.';
        if (renderOrbit) renderOrbit();
      }
      for (const b of modeBtns) {
        b.addEventListener('click', () => { precovered = b.dataset.precMode === 'precovered'; updateOrbit(); });
      }
      yearSlider.addEventListener('input', () => { yr = Number(yearSlider.value); updateOrbit(); });
      updateOrbit();
    }

    // Part B: Shift-and-Stack noise cancellation visual
    if (stackCanvas) {
      const framesSlider = $('prec-frames');
      const framesOut = $('prec-frames-out');
      const alignBtns = Array.from(document.querySelectorAll('#demo-precovery [data-prec-align]'));
      const stackSays = $('prec-stack-says');

      const S = 54;
      const MAX_F = 36;
      const rand = seeded(2014);
      // 7 fixed background stars
      const fixedStars = [
        [12, 14, 5.2], [41, 12, 4.4], [15, 42, 4.0], [43, 39, 5.8],
        [32, 18, 3.2], [20, 29, 2.8], [38, 28, 3.0]
      ];
      // Precompute 36 independent noise frames for deterministic crisp interaction
      const noiseFrames = [];
      for (let f = 0; f < MAX_F; f++) {
        const arr = new Float32Array(S * S);
        for (let i = 0; i < S * S; i++) arr[i] = gauss(rand);
        noiseFrames.push(arr);
      }

      let nFrames = Number(framesSlider.value) || 25;
      let align = 'orbit'; // 'orbit' | 'stars'

      function buildStamp(count, alignMode) {
        const oc = document.createElement('canvas');
        oc.width = S; oc.height = S;
        const octx = oc.getContext('2d');
        const img = octx.createImageData(S, S);
        const cx = S / 2, cy = S / 2;
        const sig = 1.9;
        // Single-frame SNR ~ 1.4 -> invisible in 1 frame, 8.4 in 36 frames!
        const objAmp = 1.4 / (Math.sqrt(Math.PI) * sig);
        const buf = new Float32Array(S * S);

        for (let f = 0; f < count; f++) {
          const nf = noiseFrames[f];
          // Frame shift along orbit: from -8 px to +8 px diagonally
          const frac = count === 1 ? 0 : (f / (MAX_F - 1) - 0.5);
          const dx = frac * 16;
          const dy = -frac * 7;

          for (let i = 0; i < S * S; i++) buf[i] += nf[i];

          // Moving object
          const ox = alignMode === 'orbit' ? cx : cx + dx;
          const oy = alignMode === 'orbit' ? cy : cy + dy;
          for (let y = Math.max(0, Math.floor(oy - 6)); y <= Math.min(S - 1, Math.ceil(oy + 6)); y++) {
            for (let x = Math.max(0, Math.floor(ox - 6)); x <= Math.min(S - 1, Math.ceil(ox + 6)); x++) {
              buf[y * S + x] += objAmp * Math.exp(-((x - ox) ** 2 + (y - oy) ** 2) / (2 * sig * sig));
            }
          }
          // Stationary background stars
          for (const [sx0, sy0, amp] of fixedStars) {
            const sx = alignMode === 'orbit' ? sx0 - dx : sx0;
            const sy = alignMode === 'orbit' ? sy0 - dy : sy0;
            for (let y = Math.max(0, Math.floor(sy - 5)); y <= Math.min(S - 1, Math.ceil(sy + 5)); y++) {
              for (let x = Math.max(0, Math.floor(sx - 5)); x <= Math.min(S - 1, Math.ceil(sx + 5)); x++) {
                buf[y * S + x] += amp * Math.exp(-((x - sx) ** 2 + (y - sy) ** 2) / (2 * 1.4 * 1.4));
              }
            }
          }
        }
        // Normalize by sqrt(count) so background noise stays visually constant while signal grows as sqrt(N)!
        const norm = 1 / Math.sqrt(count);
        for (let i = 0; i < S * S; i++) {
          const val = buf[i] * norm;
          const g = Math.max(0, Math.min(255, Math.round(52 + val * 44)));
          const k = i * 4;
          img.data[k] = g; img.data[k + 1] = g; img.data[k + 2] = Math.min(255, Math.round(g * 1.04)); img.data[k + 3] = 255;
        }
        octx.putImageData(img, 0, 0);
        return oc;
      }

      const singleStamp = buildStamp(1, 'orbit');
      let stackedStamp = buildStamp(nFrames, align);

      const renderStack = setupCanvas(stackCanvas, function (ctx, w, h) {
        ctx.fillStyle = C.inset;
        ctx.beginPath(); ctx.roundRect(0, 0, w, h, 6); ctx.fill();

        const pad = 14;
        const colW = (w - pad * 3) / 2;
        const boxSz = Math.min(colW, h - 54);
        const y0 = 28;
        const x1 = pad + (colW - boxSz) / 2;
        const x2 = pad * 2 + colW + (colW - boxSz) / 2;

        ctx.imageSmoothingEnabled = false;
        ctx.drawImage(singleStamp, x1, y0, boxSz, boxSz);
        ctx.drawImage(stackedStamp, x2, y0, boxSz, boxSz);

        // Reticles around center where the moving body sits
        for (const [xx, active] of [[x1, false], [x2, align === 'orbit' && nFrames >= 9]]) {
          ctx.strokeStyle = active ? C.find : 'rgba(255,122,82,0.5)';
          ctx.lineWidth = active ? 2 : 1.2;
          ctx.beginPath();
          ctx.arc(xx + boxSz / 2, y0 + boxSz / 2, boxSz * 0.14, 0, Math.PI * 2);
          ctx.stroke();
        }

        ctx.font = '600 12px ' + FONT;
        ctx.fillStyle = C.ink;
        ctx.textAlign = 'center';
        ctx.fillText('1 single frame', x1 + boxSz / 2, 19);
        ctx.fillText(nFrames + ' frame' + (nFrames > 1 ? 's' : '') + ' stacked', x2 + boxSz / 2, 19);

        const snrNow = align === 'orbit' ? (1.4 * Math.sqrt(nFrames)) : 1.4;
        ctx.font = '500 11px ' + FONT;
        ctx.fillStyle = C.soft;
        ctx.fillText('SNR 1.4\u03c3 (invisible)', x1 + boxSz / 2, y0 + boxSz + 18);
        ctx.fillStyle = align === 'orbit' && snrNow >= 5 ? C.find : C.soft;
        const rightLbl = nFrames === 1
          ? 'SNR 1.4\u03c3 (single frame)'
          : align === 'orbit'
            ? 'SNR ' + snrNow.toFixed(1) + '\u03c3 (' + (snrNow >= 5 ? 'clear detection!' : 'building up') + ')'
            : (w < 460 ? 'Stars crisp, mover smeared' : 'Stars crisp, mover smeared out');
        ctx.fillText(rightLbl, x2 + boxSz / 2, y0 + boxSz + 18);
        ctx.textAlign = 'left';
      }, w => (w < 460 ? 205 : 220));

      function updateStack() {
        framesOut.textContent = nFrames + ' frame' + (nFrames > 1 ? 's' : '');
        for (const b of alignBtns) {
          b.setAttribute('aria-pressed', b.dataset.precAlign === align ? 'true' : 'false');
        }
        const snrNow = 1.4 * Math.sqrt(nFrames);
        stackSays.textContent = nFrames === 1
          ? 'Simulation. With only 1 frame, the moving body sits at SNR 1.4\u03c3 — completely buried in random noise. Drag the slider right to stack more exposures.'
          : align === 'orbit'
            ? 'Simulation. Stacking ' + nFrames + ' frames shifted along the trial orbit multiplies signal-to-noise by \u221a' + nFrames + ' (from 1.4\u03c3 to ' + snrNow.toFixed(1) + '\u03c3), while stationary stars smear into streaks.'
            : 'Simulation. Stacking ' + nFrames + ' frames on the fixed stars makes the background stars sharp, but the faint moving body smears out and vanishes into the noise.';
        stackedStamp = buildStamp(nFrames, align);
        if (renderStack) renderStack();
      }
      framesSlider.addEventListener('input', () => { nFrames = Number(framesSlider.value); updateStack(); });
      for (const b of alignBtns) {
        b.addEventListener('click', () => { align = b.dataset.precAlign; updateStack(); });
      }
      updateStack();
    }
  })();
})();
