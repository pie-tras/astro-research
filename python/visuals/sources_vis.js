// Interactive zero-library SVG visuals for the Telescopes & data pages (findings/visuals/sources/).
// Reads window.SOURCE_DATA injected into each page so everything works offline over file:// without fetch().
(() => {
  const DATA = window.SOURCE_DATA;
  if (!DATA) return;

  const NS = 'http://www.w3.org/2000/svg';
  const RAD = Math.PI / 180;
  const DEG = 180 / Math.PI;
  const TILT = 23.4392911 * RAD;
  const FIND = '#ff7a52';
  const KNOWN = '#5fa8e8';
  const INK = '#f2f1ec';
  const SOFT = '#a5a8b0';
  const LINE = '#3a3e48';

  const el = (tag, attrs, text) => {
    const n = document.createElementNS(NS, tag);
    if (attrs) {
      for (const [k, v] of Object.entries(attrs)) {
        if (v !== undefined && v !== null) n.setAttribute(k, String(v));
      }
    }
    if (text !== undefined && text !== null) n.textContent = text;
    return n;
  };

  // --- Shared JPL approximate Earth orbit (matches python/visuals/space.py) ---
  function dateToMjd(year, month, day, hour = 12) {
    return Date.UTC(year, month - 1, day, hour, 0, 0) / 86400000 + 40587;
  }

  function dayOfYearToDate(year, doy) {
    const d = new Date(Date.UTC(year, 0, 1));
    d.setUTCDate(d.getUTCDate() + (doy - 1));
    return d;
  }

  function formatUtcDate(d) {
    const months = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec'];
    return `${months[d.getUTCMonth()]} ${d.getUTCDate()}, ${d.getUTCFullYear()}`;
  }

  function earthHelioEcl(mjd) {
    const a = 1.00000261;
    const e = 0.01671123;
    const L0 = 100.46457166;
    const peri = 102.93768193;
    const rate = 35999.37244981;
    const T = (mjd - 51544.5) / 36525;
    let mDeg = (L0 + rate * T - peri + 180) % 360;
    if (mDeg < 0) mDeg += 360;
    const M = (mDeg - 180) * RAD;
    let E = M;
    for (let k = 0; k < 6; k++) {
      E -= (E - e * Math.sin(E) - M) / (1 - e * Math.cos(E));
    }
    const xo = a * (Math.cos(E) - e);
    const yo = a * Math.sqrt(1 - e * e) * Math.sin(E);
    const w = peri * RAD;
    const cw = Math.cos(w);
    const sw = Math.sin(w);
    return [xo * cw - yo * sw, xo * sw + yo * cw, 0];
  }

  function raDecToEclUnit(raDeg, decDeg) {
    const ra = raDeg * RAD;
    const dec = decDeg * RAD;
    const ux = Math.cos(dec) * Math.cos(ra);
    const uy = Math.cos(dec) * Math.sin(ra);
    const uz = Math.sin(dec);
    const c = Math.cos(TILT);
    const s = Math.sin(TILT);
    return [ux, uy * c + uz * s, uz * c - uy * s];
  }

  function sunElongationDeg(earthPos, targetUnit) {
    const r = Math.hypot(earthPos[0], earthPos[1], earthPos[2]);
    const sx = -earthPos[0] / r;
    const sy = -earthPos[1] / r;
    const sz = -earthPos[2] / r;
    const dot = Math.max(-1, Math.min(1, sx * targetUnit[0] + sy * targetUnit[1] + sz * targetUnit[2]));
    return Math.acos(dot) * DEG;
  }

  function sectorPath(cx, cy, r, a0, a1) {
    const x0 = cx + r * Math.cos(a0);
    const y0 = cy - r * Math.sin(a0);
    const x1 = cx + r * Math.cos(a1);
    const y1 = cy - r * Math.sin(a1);
    const large = Math.abs(a1 - a0) > Math.PI ? 1 : 0;
    const sweep = a1 > a0 ? 0 : 1;
    return `M ${cx.toFixed(1)} ${cy.toFixed(1)} L ${x0.toFixed(1)} ${y0.toFixed(1)} A ${r} ${r} 0 ${large} ${sweep} ${x1.toFixed(1)} ${y1.toFixed(1)} Z`;
  }

  // =========================================================================
  // 1. ROMAN: WHERE ROMAN IS & WHERE IT CAN LOOK
  // =========================================================================
  function mountRomanOrbit() {
    const root = document.getElementById('roman-orbit-vis');
    if (!root) return;

    const svg = root.querySelector('svg');
    const slider = document.getElementById('orbit-day');
    const dateOut = document.getElementById('orbit-date-out');
    const readout = document.getElementById('orbit-readout');
    const scaleBtn = document.getElementById('orbit-scale-btn');
    const scaleBadge = document.getElementById('orbit-scale-badge');
    const jumpBtns = [...root.querySelectorAll('button[data-doy]')];

    const TARGETS = [
      {
        id: 'xmm',
        name: 'XMM-LSS (Program 1400)',
        short: 'XMM-LSS',
        ra: 35.28,
        dec: -5.29,
        unit: raDecToEclUnit(35.28, -5.29),
        color: FIND,
      },
      {
        id: 'lmc',
        name: 'Large Magellanic Cloud (Programs 1006 & 1018)',
        short: 'LMC',
        ra: 80.50,
        dec: -69.50,
        unit: raDecToEclUnit(80.50, -69.50),
        color: KNOWN,
      },
    ];
    for (const t of TARGETS) {
      t.lon = Math.atan2(t.unit[1], t.unit[0]);
      t.latDeg = Math.asin(t.unit[2]) * DEG;
    }

    const WINDOWS = [
      { doy: 313, span: 'Nov 9–10, 2026', label: 'Program 1006 imaged the LMC bar across all 8 WFI filters while Roman cruised toward L2.' },
      { doy: 321, span: 'Nov 17, 2026', label: 'Program 1018 (visit CAR-166.0) monitored the LMC bar in F146 for 6.9 hours at +13° roll.' },
      { doy: 334, span: 'Nov 29–30, 2026', label: 'Program 1018 (visit CAR-166.1) monitored the LMC bar for 21.1 hours — the discovery run for our 18, 19, 40, and 42 variable stars.' },
      { doy: 359, span: 'Dec 23–28, 2026', label: 'Program 1400 scanned 12 square degrees of XMM-LSS 12 times from Sun-Earth L2, finding 232 slow-moving solar-system bodies.' },
    ];

    let trueScale = false;
    let currentDoy = Number(slider.value) || 359;

    const CX = 246;
    const CY = 212;
    const AU_PX = 86;

    function draw() {
      const dt = dayOfYearToDate(2026, currentDoy);
      const mjd = Date.UTC(2026, dt.getUTCMonth(), dt.getUTCDate(), 12, 0, 0) / 86400000 + 40587;
      const ePos = earthHelioEcl(mjd);
      const eR = Math.hypot(ePos[0], ePos[1]);
      const eAng = Math.atan2(ePos[1], ePos[0]);

      const ex = CX + ePos[0] * AU_PX;
      const ey = CY - ePos[1] * AU_PX;
      const l2OffsetPx = trueScale ? Math.max(1, AU_PX * 0.01) : 25;
      const rx = ex + Math.cos(eAng) * l2OffsetPx;
      const ry = ey - Math.sin(eAng) * l2OffsetPx;

      svg.replaceChildren();
      const defs = el('defs');
      const clip = el('clipPath', { id: 'roman-orbit-left-clip' });
      clip.append(el('rect', { x: 6, y: 34, width: 492, height: 332 }));
      defs.append(clip);
      svg.append(defs);

      // Background panels
      svg.append(el('rect', { x: 0, y: 0, width: 760, height: 430, fill: '#0c0d10' }));
      svg.append(el('line', { x1: 505, y1: 18, x2: 505, y2: 412, stroke: '#232732', 'stroke-width': 1 }));

      // Panel headings inside SVG
      svg.append(el('text', { x: 18, y: 24, fill: INK, 'font-size': 13, 'font-weight': 700 }, 'Top-down view of Earth\'s orbital plane (from ecliptic north)'));
      svg.append(el('text', { x: 522, y: 24, fill: INK, 'font-size': 13, 'font-weight': 700 }, 'Side view (angle off plane)'));

      const leftPane = el('g', { 'clip-path': 'url(#roman-orbit-left-clip)' });
      const halo = 'paint-order:stroke;stroke:#0c0d10;stroke-width:3.5px;stroke-linejoin:round';

      // Month reference ticks neatly inside Earth's orbit ring (clear of Earth, Roman, and target rays)
      const marks = [
        [1, 'Jan'], [4, 'Apr'], [7, 'Jul'], [10, 'Oct'],
      ];
      leftPane.append(el('circle', { cx: CX, cy: CY, r: AU_PX, fill: 'none', stroke: '#2d3240', 'stroke-width': 1.5, 'stroke-dasharray': '4 4' }));
      for (const [m, name] of marks) {
        const mp = earthHelioEcl(dateToMjd(2026, m, 15));
        const mx = CX + mp[0] * AU_PX;
        const my = CY - mp[1] * AU_PX;
        const lx = CX + mp[0] * (AU_PX - 16);
        const ly = CY - mp[1] * (AU_PX - 16);
        leftPane.append(el('circle', { cx: mx, cy: my, r: 2.2, fill: '#4e5566' }));
        leftPane.append(el('text', { x: lx, y: ly + 4, fill: '#7f8594', 'font-size': 10.5, 'text-anchor': 'middle', style: halo }, name));
      }

      // Field of Regard cones centered on Roman (sunAngle points from Roman toward Sun)
      const sunAng = eAng + Math.PI;
      const coneR = 98;
      // Keep-out toward Sun (<54 deg)
      leftPane.append(el('path', {
        d: sectorPath(rx, ry, coneR * 0.72, sunAng - 54 * RAD, sunAng + 54 * RAD),
        fill: '#ff7a52',
        'fill-opacity': 0.11,
        stroke: '#ff7a52',
        'stroke-opacity': 0.30,
        'stroke-width': 1,
        'stroke-dasharray': '3 3',
      }));
      // Keep-out away from Sun (>126 deg)
      leftPane.append(el('path', {
        d: sectorPath(rx, ry, coneR * 0.65, eAng - 54 * RAD, eAng + 54 * RAD),
        fill: '#788092',
        'fill-opacity': 0.12,
        stroke: '#788092',
        'stroke-opacity': 0.28,
        'stroke-width': 1,
        'stroke-dasharray': '3 3',
      }));
      // Allowed Field of Regard cones (54 to 126 deg on both sides of Sun line)
      leftPane.append(el('path', {
        d: sectorPath(rx, ry, coneR, sunAng + 54 * RAD, sunAng + 126 * RAD),
        fill: KNOWN,
        'fill-opacity': 0.19,
        stroke: KNOWN,
        'stroke-opacity': 0.58,
        'stroke-width': 1.2,
      }));
      leftPane.append(el('path', {
        d: sectorPath(rx, ry, coneR, sunAng - 126 * RAD, sunAng - 54 * RAD),
        fill: KNOWN,
        'fill-opacity': 0.19,
        stroke: KNOWN,
        'stroke-opacity': 0.58,
        'stroke-width': 1.2,
      }));

      // Sun-Earth-L2 radial line
      leftPane.append(el('line', { x1: CX, y1: CY, x2: rx, y2: ry, stroke: '#555c6e', 'stroke-width': 1, 'stroke-dasharray': '2 3' }));

      // Target pointing rays in top-down view
      const targetStates = TARGETS.map(t => {
        const elong = sunElongationDeg(ePos, t.unit);
        const visible = elong >= 54 && elong <= 126;
        const cosLat = Math.cos(t.latDeg * RAD);
        const rayLen = t.id === 'lmc' ? 56 : 86;
        const tx = rx + Math.cos(t.lon) * rayLen;
        const ty = ry - Math.sin(t.lon) * rayLen;
        leftPane.append(el('line', {
          x1: rx,
          y1: ry,
          x2: tx,
          y2: ty,
          stroke: visible ? t.color : '#686e7d',
          'stroke-width': visible ? 2.4 : 1.6,
          'stroke-dasharray': t.id === 'lmc' ? '5 3' : (visible ? null : '4 4'),
        }));
        leftPane.append(el('circle', {
          cx: tx,
          cy: ty,
          r: 4,
          fill: visible ? t.color : '#686e7d',
        }));
        const labelOffX = Math.cos(t.lon) >= 0 ? 8 : -8;
        const labelAnchor = Math.cos(t.lon) >= 0 ? 'start' : 'end';
        const labelText = t.id === 'lmc' ? 'LMC (−85° south)' : 'XMM-LSS';
        let lx = Math.max(24, Math.min(486, tx + labelOffX));
        let ly = Math.max(50, Math.min(352, ty + 4));
        // Push target label clear of Sun disc & Sun caption when ray passes near the Sun (e.g., mid-April)
        if (Math.hypot(tx - CX, ty - CY) < 38 || (Math.abs(lx - CX) < 58 && Math.abs(ly - (CY + 8)) < 32)) {
          ly = ty <= CY ? Math.min(ly, CY - 24) : Math.max(ly, CY + 40);
        }
        leftPane.append(el('text', {
          x: lx,
          y: ly,
          fill: visible ? t.color : '#8b91a0',
          'font-size': 12,
          'font-weight': 700,
          'text-anchor': labelAnchor,
          style: halo,
        }, labelText));
        return { ...t, elong, visible, cosLat };
      });

      // Sun
      leftPane.append(el('circle', { cx: CX, cy: CY, r: 15, fill: '#fff1bf', 'fill-opacity': 0.16 }));
      leftPane.append(el('circle', { cx: CX, cy: CY, r: 8.5, fill: '#ffd97d' }));
      leftPane.append(el('text', { x: CX, y: CY + 23, fill: '#ffd97d', 'font-size': 12, 'font-weight': 700, 'text-anchor': 'middle', style: halo }, 'Sun'));

      // Earth & Roman markers (placed on opposite sides of the radial vector so labels never collide)
      leftPane.append(el('circle', { cx: ex, cy: ey, r: 5, fill: '#5fa8e8', stroke: '#0c0d10', 'stroke-width': 1.4 }));
      const eLabelAng = trueScale ? (eAng + Math.PI) : (eAng + Math.PI * 0.78);
      const eLabelDist = trueScale ? 18 : 16;
      leftPane.append(el('text', {
        x: ex + Math.cos(eLabelAng) * eLabelDist,
        y: ey - Math.sin(eLabelAng) * eLabelDist + 4,
        fill: '#9fd0ff',
        'font-size': 11,
        'text-anchor': 'middle',
        style: halo,
      }, 'Earth'));

      leftPane.append(el('circle', { cx: rx, cy: ry, r: 5.5, fill: FIND, stroke: INK, 'stroke-width': 1.5 }));
      const rLabAng = eAng + 0.35;
      const rLabX = rx + Math.cos(rLabAng) * 16;
      const rLabY = ry - Math.sin(rLabAng) * 16 + 4;
      leftPane.append(el('text', {
        x: Math.max(48, Math.min(450, rLabX)),
        y: Math.max(50, Math.min(354, rLabY)),
        fill: INK,
        'font-size': 12,
        'font-weight': 700,
        'text-anchor': Math.cos(rLabAng) >= 0 ? 'start' : 'end',
        style: halo,
      }, 'Roman (L2)'));
      svg.append(leftPane);

      // Legend at bottom left of top-down view
      svg.append(el('rect', { x: 16, y: 380, width: 12, height: 12, rx: 2, fill: KNOWN, 'fill-opacity': 0.35, stroke: KNOWN }));
      svg.append(el('text', { x: 34, y: 390, fill: SOFT, 'font-size': 11 }, 'Allowed viewing zone (54°–126° from Sun)'));
      svg.append(el('rect', { x: 274, y: 380, width: 12, height: 12, rx: 2, fill: FIND, 'fill-opacity': 0.25, stroke: FIND }));
      svg.append(el('text', { x: 292, y: 390, fill: SOFT, 'font-size': 11 }, 'Sun keep-out (<54°)'));
      svg.append(el('text', { x: 16, y: 412, fill: '#888e9d', 'font-size': 11 },
        trueScale
          ? 'True scale: L2 (1.5M km) sits 0.01 au beyond Earth.'
          : 'Schematic: L2 offset (1.5M km) enlarged ~29× for clarity.'
      ));

      // --- Right panel: Side elevation view (ecliptic latitude) ---
      const sx = 630;
      const sy = 212;
      const sr = 78;
      svg.append(el('circle', { cx: sx, cy: sy, r: sr, fill: 'none', stroke: '#292e3b', 'stroke-width': 1.2 }));
      // Continuous Viewing Zone caps (|lat| >= 54 deg, i.e., within 36 deg of ecliptic poles)
      svg.append(el('path', { d: sectorPath(sx, sy, sr, 54 * RAD, 126 * RAD), fill: KNOWN, 'fill-opacity': 0.17, stroke: KNOWN, 'stroke-opacity': 0.45 }));
      svg.append(el('path', { d: sectorPath(sx, sy, sr, -126 * RAD, -54 * RAD), fill: KNOWN, 'fill-opacity': 0.17, stroke: KNOWN, 'stroke-opacity': 0.45 }));
      // Ecliptic plane line
      svg.append(el('line', { x1: sx - sr - 14, y1: sy, x2: sx + sr + 14, y2: sy, stroke: '#555c6e', 'stroke-width': 1.4, 'stroke-dasharray': '4 3' }));
      svg.append(el('text', { x: sx + sr + 10, y: sy - 7, fill: SOFT, 'font-size': 10, 'text-anchor': 'end' }, 'Orbital plane (0°)'));
      svg.append(el('text', { x: sx, y: sy - sr - 10, fill: '#9fd0ff', 'font-size': 11, 'text-anchor': 'middle' }, 'North CVZ (+54° to +90°)'));
      svg.append(el('text', { x: sx, y: sy + sr + 18, fill: '#9fd0ff', 'font-size': 11, 'text-anchor': 'middle' }, 'South CVZ (−54° to −90°)'));

      // Draw XMM-LSS and LMC elevations in side view
      for (const t of targetStates) {
        const latR = t.latDeg * RAD;
        const dx = t.id === 'lmc' ? -Math.cos(latR) * sr : Math.cos(latR) * sr;
        const dy = -Math.sin(latR) * sr;
        svg.append(el('line', {
          x1: sx,
          y1: sy,
          x2: sx + dx,
          y2: sy + dy,
          stroke: t.visible ? t.color : '#686e7d',
          'stroke-width': 2.2,
        }));
        svg.append(el('circle', { cx: sx + dx, cy: sy + dy, r: 4, fill: t.visible ? t.color : '#686e7d' }));
        if (t.id === 'lmc') {
          svg.append(el('text', {
            x: sx + dx - 8,
            y: sy + dy - 5,
            fill: t.visible ? t.color : '#8b91a0',
            'font-size': 11,
            'font-weight': 700,
            'text-anchor': 'end',
          }, `LMC (${t.latDeg.toFixed(0)}°)`));
        } else {
          svg.append(el('text', {
            x: sx + dx + 6,
            y: sy + dy + 17,
            fill: t.visible ? t.color : '#8b91a0',
            'font-size': 11,
            'font-weight': 700,
            'text-anchor': 'end',
          }, `XMM-LSS (${t.latDeg.toFixed(0)}°)`));
        }
      }
      svg.append(el('circle', { cx: sx, cy: sy, r: 4.5, fill: FIND, stroke: INK, 'stroke-width': 1.2 }));
      svg.append(el('text', { x: 522, y: 390, fill: SOFT, 'font-size': 11 }, 'Fields within 36° of either pole'));
      svg.append(el('text', { x: 522, y: 406, fill: SOFT, 'font-size': 11 }, 'stay 54°–126° from the Sun all year.'));

      // Update controls & live readout
      dateOut.textContent = formatUtcDate(dt);
      slider.value = String(currentDoy);
      scaleBtn.setAttribute('aria-pressed', String(trueScale));
      scaleBtn.textContent = trueScale ? 'Switch to schematic L2 offset' : 'Switch to true scale (L2 = 0.01 au)';
      scaleBadge.textContent = trueScale ? 'True scale (1.5M km = 0.01 au)' : 'Schematic (L2 enlarged for clarity)';
      scaleBadge.className = trueScale ? 'scale-badge true' : 'scale-badge';

      for (const b of jumpBtns) {
        b.setAttribute('aria-pressed', String(Math.abs(Number(b.dataset.doy) - currentDoy) <= 2));
      }

      const xmm = targetStates[0];
      const lmc = targetStates[1];
      const xmmStatus = xmm.visible
        ? 'Visible (inside 54°–126°)'
        : (xmm.elong < 54 ? 'Blocked — too close to Sun' : 'Blocked — too far from Sun (solar array power limit)');
      const phaseNote = currentDoy < 242
        ? 'Before Roman\'s August 30, 2026 launch (showing where the L2 geometry falls on this calendar date).'
        : currentDoy < 342
          ? 'During commissioning transit toward Sun-Earth L2 (halo orbit insertion occurred December 8, 2026).'
          : 'In Sun-Earth L2 quasi-halo orbit (~1.5 million km beyond Earth).';
      const winMatch = WINDOWS.find(w => Math.abs(w.doy - currentDoy) <= 3);

      readout.replaceChildren();
      const statusRow = document.createElement('div');
      statusRow.className = 'status-row';
      const makePill = (cls, txt) => {
        const s = document.createElement('span');
        s.className = `status-pill ${cls}`;
        s.textContent = txt;
        return s;
      };
      statusRow.append(
        makePill(xmm.visible ? 'ok' : 'blocked', `XMM-LSS: ${xmm.elong.toFixed(1)}° from Sun — ${xmmStatus}`),
        makePill('ok', `LMC: ${lmc.elong.toFixed(1)}° from Sun — Visible year-round (CVZ)`)
      );
      readout.append(statusRow);

      const p1 = document.createElement('p');
      p1.textContent = `${formatUtcDate(dt)}: ${phaseNote} Earth is ${eR.toFixed(3)} au from the Sun.`;
      readout.append(p1);
      if (winMatch) {
        const p2 = document.createElement('p');
        const b = document.createElement('strong');
        b.textContent = `Observing window (${winMatch.span}): `;
        p2.append(b, document.createTextNode(winMatch.label));
        readout.append(p2);
      } else {
        const p2 = document.createElement('p');
        p2.textContent = 'Because the LMC lies 85° south of Earth\'s orbital plane, its angle from the Sun stays between 85° and 95° all year (365 days visible). XMM-LSS lies only 18° south of the plane, so Roman can observe it during two seasonal windows (~155 days per year: mid-June to early September, and mid-December to late February).';
        readout.append(p2);
      }
    }

    slider.addEventListener('input', () => {
      currentDoy = Number(slider.value);
      draw();
    });
    for (const b of jumpBtns) {
      b.addEventListener('click', () => {
        currentDoy = Number(b.dataset.doy);
        draw();
      });
    }
    scaleBtn.addEventListener('click', () => {
      trueScale = !trueScale;
      draw();
    });
    draw();
  }

  // =========================================================================
  // 2. ROMAN: WIDE FIELD INSTRUMENT (WFI) 18-DETECTOR MOSAIC
  // =========================================================================
  function mountRomanWfi() {
    const root = document.getElementById('roman-wfi-vis');
    if (!root) return;

    const svg = root.querySelector('svg');
    const detail = document.getElementById('wfi-detail');
    const findingBtns = [...root.querySelectorAll('button[data-finding]')];
    const overlayBtns = [...root.querySelectorAll('button[data-overlay]')];

    // Real arcsec focal-plane layout on the sky (North up, East left), verified from STScI PySIAF & flight LMC centers
    const COLS = [-1222, -733, -244, 244, 733, 1222];
    const RISE = [275, 95, 0, 0, 95, 275];
    const ROW_Y = [495, -31, -500]; // top, mid, bottom (north = +Y, flipped in SVG)
    const GRID = [
      ['WFI16', 'WFI13', 'WFI10', 'WFI01', 'WFI04', 'WFI07'],
      ['WFI17', 'WFI14', 'WFI11', 'WFI02', 'WFI05', 'WFI08'],
      ['WFI18', 'WFI15', 'WFI12', 'WFI03', 'WFI06', 'WFI09'],
    ];
    const SIZE = 450; // 450" x 450" active area (4088 x 4088 px at 0.11"/px)

    const findings = DATA.roman_findings || [];
    let activeFinding = 'all';
    let selectedSca = 'WFI01';
    const overlays = { moon: false, hubble: false, jwst: false };

    function scaUsage(sca) {
      const searched = [];
      const checked = [];
      for (const f of findings) {
        if (activeFinding !== 'all' && f.id !== activeFinding) continue;
        if ((f.search_detectors || []).includes(sca)) searched.push(f);
        else if ((f.check_detectors || []).includes(sca)) checked.push(f);
      }
      return { searched, checked };
    }

    function draw() {
      svg.replaceChildren();
      // ViewBox in arcseconds with generous top/bottom margins for legend & overlays
      svg.setAttribute('viewBox', '-1720 -1260 3440 2640');
      svg.append(el('rect', { x: -1720, y: -1260, width: 3440, height: 2640, fill: '#0c0d10' }));

      // Sky orientation indicator top-left & legend top-right
      svg.append(el('text', { x: -1560, y: -1118, fill: SOFT, 'font-size': 62 }, 'Sky view (North up, East left)'));
      svg.append(el('rect', { x: 240, y: -1160, width: 78, height: 48, rx: 10, fill: FIND, 'fill-opacity': 0.88 }));
      svg.append(el('text', { x: 340, y: -1118, fill: INK, 'font-size': 66 }, 'Searched'));
      svg.append(el('rect', { x: 740, y: -1160, width: 78, height: 48, rx: 10, fill: KNOWN, 'fill-opacity': 0.45, stroke: KNOWN, 'stroke-width': 10 }));
      svg.append(el('text', { x: 840, y: -1118, fill: INK, 'font-size': 66 }, 'Checked (other visit)'));

      // Scale bar (500 arcsec = 8.3 arcmin) at bottom left
      svg.append(el('line', { x1: -1540, y1: 1240, x2: -1040, y2: 1240, stroke: SOFT, 'stroke-width': 10 }));
      svg.append(el('line', { x1: -1540, y1: 1215, x2: -1540, y2: 1265, stroke: SOFT, 'stroke-width': 10 }));
      svg.append(el('line', { x1: -1040, y1: 1215, x2: -1040, y2: 1265, stroke: SOFT, 'stroke-width': 10 }));
      svg.append(el('text', { x: -1290, y: 1195, fill: SOFT, 'font-size': 68, 'text-anchor': 'middle' }, '500" (8.3 arcmin)'));

      // Draw all 18 detectors
      for (let r = 0; r < 3; r++) {
        for (let c = 0; c < 6; c++) {
          const name = GRID[r][c];
          const cx = COLS[c];
          const cy = -(ROW_Y[r] + RISE[c]); // invert so north/rise is up
          const { searched, checked } = scaUsage(name);
          const isSel = selectedSca === name;
          let fill = '#171920';
          let stroke = '#484e5e';
          let txtColor = SOFT;
          if (searched.length > 0) {
            fill = '#ff7a52';
            stroke = '#ffd4c5';
            txtColor = '#0c0d10';
          } else if (checked.length > 0) {
            fill = '#254463';
            stroke = KNOWN;
            txtColor = INK;
          }

          const g = el('g', {
            class: 'sca-cell',
            tabindex: '0',
            role: 'button',
            'aria-label': `${name}: ${searched.length} finding searched, ${checked.length} finding checked`,
          });
          g.append(el('rect', {
            x: cx - SIZE / 2,
            y: cy - SIZE / 2,
            width: SIZE,
            height: SIZE,
            rx: 18,
            fill,
            'fill-opacity': searched.length > 0 ? 0.88 : 1,
            stroke: isSel ? INK : stroke,
            'stroke-width': isSel ? 22 : 10,
          }));
          g.append(el('text', {
            x: cx,
            y: cy + 28,
            fill: txtColor,
            'font-size': 92,
            'font-weight': 700,
            'text-anchor': 'middle',
          }, name));
          if (searched.length > 0 || checked.length > 0) {
            const sub = searched.length > 0
              ? `${searched.length} search`
              : `${checked.length} check`;
            g.append(el('text', {
              x: cx,
              y: cy + 124,
              fill: searched.length > 0 ? '#1b1210' : '#c9e3fc',
              'font-size': 60,
              'text-anchor': 'middle',
            }, sub));
          }
          const activate = () => {
            selectedSca = name;
            draw();
          };
          g.addEventListener('click', activate);
          g.addEventListener('keydown', ev => {
            if (ev.key === 'Enter' || ev.key === ' ') {
              ev.preventDefault();
              activate();
            }
          });
          svg.append(g);
        }
      }

      // Scale comparison overlays (all strictly to scale in arcsec!)
      if (overlays.moon) {
        // Full Moon: ~0.5 deg = 1800 arcsec diameter (r = 900")
        svg.append(el('circle', {
          cx: 0,
          cy: 10,
          r: 900,
          fill: '#f2f1ec',
          'fill-opacity': 0.13,
          stroke: '#f2f1ec',
          'stroke-width': 14,
          'stroke-dasharray': '42 26',
          'pointer-events': 'none',
        }));
        svg.append(el('rect', { x: -690, y: -1020, width: 1380, height: 112, rx: 24, fill: '#0c0d10', 'fill-opacity': 0.85, 'pointer-events': 'none' }));
        svg.append(el('text', {
          x: 0,
          y: -942,
          fill: '#f2f1ec',
          'font-size': 74,
          'font-weight': 700,
          'text-anchor': 'middle',
          'pointer-events': 'none',
        }, 'Full Moon (0.5° across, ~0.20 deg²)'));
      }
      if (overlays.jwst) {
        // JWST NIRCam: two 132" x 132" modules separated by 44" gap (~0.0027 deg², ~1/100 of WFI)
        const jx = -1540;
        const jy = 945;
        svg.append(el('rect', { x: jx, y: jy, width: 132, height: 132, fill: '#94e2c2', 'fill-opacity': 0.85, stroke: INK, 'stroke-width': 10, 'pointer-events': 'none' }));
        svg.append(el('rect', { x: jx + 176, y: jy, width: 132, height: 132, fill: '#94e2c2', 'fill-opacity': 0.85, stroke: INK, 'stroke-width': 10, 'pointer-events': 'none' }));
        svg.append(el('line', { x1: jx + 308, y1: jy + 66, x2: jx + 390, y2: jy + 66, stroke: '#94e2c2', 'stroke-width': 10, 'pointer-events': 'none' }));
        svg.append(el('text', {
          x: jx + 412,
          y: jy + 88,
          fill: '#94e2c2',
          'font-size': 70,
          'font-weight': 700,
          'pointer-events': 'none',
        }, 'JWST NIRCam (~1/100 of WFI)'));
      }
      if (overlays.hubble) {
        // Hubble WFC3/IR: 136" x 123" (~0.00129 deg², ~1/218 of Roman WFI)
        const hx = 140;
        const hy = 950;
        svg.append(el('rect', {
          x: hx,
          y: hy,
          width: 136,
          height: 123,
          fill: '#f3d28c',
          'fill-opacity': 0.88,
          stroke: INK,
          'stroke-width': 10,
          'pointer-events': 'none',
        }));
        svg.append(el('line', { x1: hx + 136, y1: hy + 62, x2: hx + 215, y2: hy + 62, stroke: '#f3d28c', 'stroke-width': 10, 'pointer-events': 'none' }));
        svg.append(el('text', {
          x: hx + 235,
          y: hy + 86,
          fill: '#f3d28c',
          'font-size': 70,
          'font-weight': 700,
          'pointer-events': 'none',
        }, 'Hubble WFC3/IR (~1/218 of WFI)'));
      }

      // Update detail readout for selected detector
      const allSearched = findings.filter(f => (f.search_detectors || []).includes(selectedSca));
      const allChecked = findings.filter(f => !(f.search_detectors || []).includes(selectedSca) && (f.check_detectors || []).includes(selectedSca));
      detail.replaceChildren();
      const head = document.createElement('p');
      const strong = document.createElement('strong');
      strong.textContent = `${selectedSca} (SCA${selectedSca.slice(3)}): `;
      head.append(strong, document.createTextNode('4,088 × 4,088 active pixels (0.11"/pixel), covering 7.5 × 7.5 arcminutes on the sky.'));
      detail.append(head);

      const makeLinks = (label, list) => {
        if (!list.length) return;
        const p = document.createElement('p');
        p.append(document.createTextNode(label + ': '));
        list.forEach((f, idx) => {
          if (idx > 0) p.append(document.createTextNode(' · '));
          const a = document.createElement('a');
          a.href = `../${f.id}/index.html`;
          a.textContent = f.title;
          p.append(a);
        });
        detail.append(p);
      };
      makeLinks('Searched in', allSearched);
      makeLinks('Used for independent visit checks in', allChecked);
      if (!allSearched.length && !allChecked.length) {
        const p = document.createElement('p');
        p.textContent = 'Currently used in all-detector scans (Program 1400 XMM-LSS).';
        detail.append(p);
      }

      for (const b of findingBtns) b.setAttribute('aria-pressed', String(b.dataset.finding === activeFinding));
      for (const b of overlayBtns) b.setAttribute('aria-pressed', String(Boolean(overlays[b.dataset.overlay])));
    }

    for (const b of findingBtns) {
      b.addEventListener('click', () => {
        activeFinding = b.dataset.finding;
        draw();
      });
    }
    for (const b of overlayBtns) {
      b.addEventListener('click', () => {
        overlays[b.dataset.overlay] = !overlays[b.dataset.overlay];
        draw();
      });
    }
    draw();
  }

  // =========================================================================
  // 3. FILTER / WAVELENGTH CHART (ROMAN + ALL OTHER TELESCOPES WITH FILTERS)
  // =========================================================================
  function mountFilterChart(containerId, filters, dispersers, usedFilters) {
    const root = document.getElementById(containerId);
    if (!root || !filters || !filters.length) return;

    const svg = root.querySelector('svg');
    const detail = root.querySelector('.flt-detail');
    const dispBtn = root.querySelector('button[data-dispersers]');
    const usedSet = new Set(usedFilters || []);
    let showDispersers = false;
    let selected = filters.find(f => f.name === 'F146') || filters.find(f => usedSet.has(f.name)) || filters[0];

    const allItems = [...filters, ...(dispersers || [])];
    const minUmRaw = Math.min(0.32, ...allItems.map(f => f.min_um));
    const maxUmRaw = Math.max(0.85, ...allItems.map(f => f.max_um));
    const useLog = maxUmRaw > 4.0;
    const minUm = useLog ? Math.max(0.18, minUmRaw * 0.85) : Math.max(0.28, Math.floor(minUmRaw * 10) / 10);
    const maxUm = useLog ? maxUmRaw * 1.12 : Math.ceil((maxUmRaw + 0.08) * 10) / 10;

    const PAD_L = 56;
    const PAD_R = 24;
    const W = 760;
    const mapX = um => {
      const t = useLog
        ? (Math.log10(um) - Math.log10(minUm)) / (Math.log10(maxUm) - Math.log10(minUm))
        : (um - minUm) / (maxUm - minUm);
      return PAD_L + Math.max(0, Math.min(1, t)) * (W - PAD_L - PAD_R);
    };

    function assignLanes(list) {
      const regular = list.filter(f => !f.wide);
      const wide = list.filter(f => f.wide);
      const laneEnds = [];
      const placed = [];
      for (const f of [...regular].sort((a, b) => a.min_um - b.min_um)) {
        const x0 = mapX(f.min_um);
        const x1 = mapX(f.max_um);
        let lane = laneEnds.findIndex(end => end < x0 - 6);
        if (lane === -1) {
          lane = laneEnds.length;
          laneEnds.push(x1);
        } else {
          laneEnds[lane] = x1;
        }
        placed.push({ item: f, lane, kind: 'filter' });
      }
      let nextLane = Math.max(1, laneEnds.length);
      for (const f of wide) {
        placed.push({ item: f, lane: nextLane, kind: 'filter' });
        nextLane++;
      }
      if (showDispersers && dispersers && dispersers.length) {
        for (const d of dispersers) {
          placed.push({ item: d, lane: nextLane, kind: 'disperser' });
          nextLane++;
        }
      }
      return { placed, lanes: nextLane };
    }

    function draw() {
      const { placed, lanes } = assignLanes(filters);
      const TOP = 76;
      const LANE_H = 38;
      const H = TOP + lanes * LANE_H + 54;
      svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
      svg.replaceChildren();

      const defs = el('defs');
      const grad = el('linearGradient', { id: `${containerId}-vis`, x1: '0%', y1: '0%', x2: '100%', y2: '0%' });
      const stops = [
        ['0%', '#6b46c1'],
        ['22%', '#3b82f6'],
        ['45%', '#22c55e'],
        ['68%', '#eab308'],
        ['85%', '#f97316'],
        ['100%', '#ef4444'],
      ];
      for (const [off, col] of stops) grad.append(el('stop', { offset: off, 'stop-color': col }));
      defs.append(grad);
      svg.append(defs);

      svg.append(el('rect', { x: 0, y: 0, width: W, height: H, fill: '#0c0d10' }));

      const vx0 = mapX(0.38);
      const vx1 = mapX(0.75);
      svg.append(el('rect', { x: vx0, y: 34, width: Math.max(8, vx1 - vx0), height: 14, rx: 3, fill: `url(#${containerId}-vis)`, opacity: 0.9 }));
      svg.append(el('rect', { x: vx0, y: 48, width: Math.max(8, vx1 - vx0), height: H - 94, fill: '#ffffff', 'fill-opacity': 0.03 }));
      svg.append(el('text', { x: (vx0 + vx1) / 2, y: 24, fill: INK, 'font-size': 11, 'font-weight': 700, 'text-anchor': 'middle' }, 'Visible (human eyes)'));
      if (maxUm > 0.85) {
        const irStart = mapX(0.75);
        svg.append(el('text', { x: (irStart + (W - PAD_R)) / 2, y: 24, fill: SOFT, 'font-size': 11, 'text-anchor': 'middle' }, 'Infrared light (invisible to human eyes)'));
      }

      const ticks = useLog
        ? [0.2, 0.3, 0.5, 0.75, 1, 2, 5, 10, 20, 30].filter(v => v >= minUm && v <= maxUm)
        : (() => {
          const span = maxUm - minUm;
          const step = span > 1.5 ? 0.2 : 0.1;
          const out = [];
          for (let v = Math.ceil(minUm / step) * step; v <= maxUm + 1e-6; v += step) out.push(Number(v.toFixed(2)));
          return out;
        })();

      const axisY = H - 36;
      svg.append(el('line', { x1: PAD_L, y1: axisY, x2: W - PAD_R, y2: axisY, stroke: LINE, 'stroke-width': 1.2 }));
      for (const t of ticks) {
        const tx = mapX(t);
        svg.append(el('line', { x1: tx, y1: 50, x2: tx, y2: axisY, stroke: '#1f232e', 'stroke-width': 1 }));
        svg.append(el('line', { x1: tx, y1: axisY, x2: tx, y2: axisY + 5, stroke: SOFT, 'stroke-width': 1 }));
        svg.append(el('text', { x: tx, y: axisY + 18, fill: SOFT, 'font-size': 11, 'text-anchor': 'middle' }, `${t} μm`));
      }
      svg.append(el('text', { x: W / 2, y: H - 5, fill: '#7f8594', 'font-size': 11, 'text-anchor': 'middle' },
        useLog ? 'Wavelength in micrometers (log scale)' : 'Wavelength in micrometers (μm)'
      ));

      for (const { item, lane, kind } of placed) {
        const x0 = mapX(item.min_um);
        const x1 = mapX(item.max_um);
        const bw = Math.max(26, x1 - x0);
        const y = TOP + lane * LANE_H;
        const isUsed = usedSet.has(item.name);
        const isSel = selected && selected.name === item.name;
        const fill = kind === 'disperser' ? '#323a4c' : (isUsed ? FIND : KNOWN);
        const opacity = kind === 'disperser' ? 0.9 : (isUsed ? 0.86 : 0.42);
        const txtCol = isUsed && kind !== 'disperser' ? '#0c0d10' : INK;

        const g = el('g', {
          class: 'flt-bar',
          tabindex: '0',
          role: 'button',
          'aria-label': `${item.name}: ${item.min_um} to ${item.max_um} micrometers${isUsed ? ', used in our findings' : ''}`,
        });
        g.append(el('rect', {
          x: x0,
          y,
          width: bw,
          height: 26,
          rx: 5,
          fill,
          'fill-opacity': opacity,
          stroke: isSel ? INK : (kind === 'disperser' ? '#7b87a1' : fill),
          'stroke-width': isSel ? 2.2 : 1,
          'stroke-dasharray': kind === 'disperser' ? '4 2' : null,
        }));
        const cx = x0 + bw / 2;
        const shortLabel = bw < 46 ? item.name.split(' ')[0] : item.name;
        g.append(el('text', {
          x: cx,
          y: y + 17,
          fill: txtCol,
          'font-size': 12,
          'font-weight': 700,
          'text-anchor': 'middle',
        }, shortLabel));
        const activate = () => {
          selected = item;
          draw();
        };
        g.addEventListener('click', activate);
        g.addEventListener('keydown', ev => {
          if (ev.key === 'Enter' || ev.key === ' ') {
            ev.preventDefault();
            activate();
          }
        });
        svg.append(g);
      }

      if (usedSet.size > 0) {
        svg.append(el('rect', { x: PAD_L, y: 54, width: 11, height: 11, rx: 2, fill: FIND }));
        svg.append(el('text', { x: PAD_L + 16, y: 63, fill: SOFT, 'font-size': 11 }, 'Used in our findings'));
        const hasUnused = filters.some(f => !usedSet.has(f.name));
        if (hasUnused) {
          svg.append(el('rect', { x: PAD_L + 148, y: 54, width: 11, height: 11, rx: 2, fill: KNOWN, 'fill-opacity': 0.55 }));
          svg.append(el('text', { x: PAD_L + 164, y: 63, fill: SOFT, 'font-size': 11 }, 'Other available filter'));
        }
      }

      if (dispBtn) dispBtn.setAttribute('aria-pressed', String(showDispersers));

      if (detail && selected) {
        const parts = [`${selected.min_um}–${selected.max_um} μm`];
        if (selected.center_um) parts.push(`center ${selected.center_um} μm`);
        if (selected.depth_1h_ab) parts.push(`1-hour 5σ depth ~${selected.depth_1h_ab} AB mag`);
        if (selected.psf_fwhm_mas) parts.push(`sharpness ~${selected.psf_fwhm_mas} mas FWHM`);
        detail.replaceChildren();
        const p = document.createElement('p');
        const b = document.createElement('strong');
        b.textContent = `${selected.name} (${parts.join(' · ')}): `;
        p.append(b, document.createTextNode(selected.note || ''));
        detail.append(p);
      }
    }

    if (dispBtn) {
      dispBtn.addEventListener('click', () => {
        showDispersers = !showDispersers;
        draw();
      });
    }
    draw();
  }

  // =========================================================================
  // 4. ROMAN: 2026 OBSERVATIONS TIMELINE SVG
  // =========================================================================
  function mountRomanTimeline() {
    const root = document.getElementById('roman-timeline-vis');
    if (!root) return;
    const svg = root.querySelector('svg');
    if (!svg) return;

    const startMs = Date.UTC(2026, 7, 20); // Aug 20, 2026
    const endMs = Date.UTC(2027, 0, 5);    // Jan 5, 2027
    const PAD_L = 44;
    const PAD_R = 32;
    const W = 760;
    const H = 228;
    const AXIS_Y = 98;
    const mapX = ms => PAD_L + ((ms - startMs) / (endMs - startMs)) * (W - PAD_L - PAD_R);

    svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
    svg.replaceChildren();
    svg.append(el('rect', { x: 0, y: 0, width: W, height: H, fill: '#0c0d10' }));

    // Month dividers
    const months = [
      ['Sep 2026', Date.UTC(2026, 8, 1)],
      ['Oct 2026', Date.UTC(2026, 9, 1)],
      ['Nov 2026', Date.UTC(2026, 10, 1)],
      ['Dec 2026', Date.UTC(2026, 11, 1)],
      ['Jan 2027', Date.UTC(2027, 0, 1)],
    ];
    for (const [label, ms] of months) {
      const x = mapX(ms);
      svg.append(el('line', { x1: x, y1: 18, x2: x, y2: H - 22, stroke: '#1f232e', 'stroke-width': 1 }));
      svg.append(el('text', { x: x + 4, y: H - 8, fill: '#7f8594', 'font-size': 11 }, label));
    }

    // Main axis
    svg.append(el('line', { x1: PAD_L, y1: AXIS_Y, x2: W - PAD_R, y2: AXIS_Y, stroke: LINE, 'stroke-width': 2 }));

    // Mission milestones (above axis)
    const milestones = [
      { label: 'Aug 30 · Launch', ms: Date.UTC(2026, 7, 30), y: 38 },
      { label: 'Sep 22 · Guiding', ms: Date.UTC(2026, 8, 22), y: 64 },
      { label: 'Oct 23 · Commissioning', ms: Date.UTC(2026, 9, 23), y: 38 },
      { label: 'Dec 8 · L2 orbit', ms: Date.UTC(2026, 11, 8), y: 38 },
    ];
    for (const m of milestones) {
      const x = mapX(m.ms);
      svg.append(el('line', { x1: x, y1: m.y + 6, x2: x, y2: AXIS_Y - 5, stroke: KNOWN, 'stroke-width': 1.2, 'stroke-dasharray': '2 2' }));
      svg.append(el('circle', { cx: x, cy: AXIS_Y, r: 4.5, fill: KNOWN }));
      svg.append(el('text', { x, y: m.y, fill: '#9fd0ff', 'font-size': 11, 'font-weight': 500, 'text-anchor': 'middle' }, m.label));
    }

    // Observing windows staggered cleanly across 3 tiers (zero overlap!)
    const windows = [
      { label: 'P1083 (Ecliptic)', s: Date.UTC(2026, 8, 30), e: Date.UTC(2026, 9, 1, 12), y: 138, anchor: 'middle', active: false },
      { label: 'P1006 (Nov 9–10)', s: Date.UTC(2026, 10, 9), e: Date.UTC(2026, 10, 10, 12), y: 138, anchor: 'end', dx: 6, active: true },
      { label: 'P1018 (Nov 17)', s: Date.UTC(2026, 10, 17), e: Date.UTC(2026, 10, 17, 23), y: 168, anchor: 'middle', active: true },
      { label: 'P1018 (Nov 29–30)', s: Date.UTC(2026, 10, 29), e: Date.UTC(2026, 10, 30, 21), y: 196, anchor: 'middle', active: true },
      { label: 'P1400 (Dec 23–28)', s: Date.UTC(2026, 11, 23), e: Date.UTC(2026, 11, 28), y: 142, anchor: 'end', dx: 12, active: true },
    ];
    for (const w of windows) {
      const x0 = mapX(w.s);
      const x1 = Math.max(x0 + 6, mapX(w.e));
      const mid = (x0 + x1) / 2;
      const col = w.active ? FIND : SOFT;
      svg.append(el('rect', { x: x0, y: AXIS_Y - 5, width: x1 - x0, height: 10, rx: 3, fill: col }));
      svg.append(el('line', { x1: mid, y1: AXIS_Y + 6, x2: mid, y2: w.y - 12, stroke: col, 'stroke-width': 1.2 }));
      svg.append(el('text', {
        x: Math.min(W - PAD_R - 4, Math.max(PAD_L + 4, mid + (w.dx || 0))),
        y: w.y,
        fill: w.active ? INK : SOFT,
        'font-size': 11,
        'font-weight': w.active ? 700 : 400,
        'text-anchor': w.anchor,
      }, w.label));
    }
  }

  // Mount visuals based on which page we are on
  if (DATA.id === 'roman') {
    mountRomanOrbit();
    mountRomanWfi();
    mountFilterChart('roman-filter-vis', DATA.filters, DATA.dispersers, DATA.used_filters);
    mountRomanTimeline();
  } else if (DATA.filters && DATA.filters.length) {
    mountFilterChart('source-filter-vis', DATA.filters, DATA.dispersers, DATA.used_filters);
  }
})();
