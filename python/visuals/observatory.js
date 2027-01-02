// Where the telescope was and what it was doing when the data of a finding came in. Reads window.FINDING.observations
// and fills <section id="observed">. Without observations the section stays hidden. See docs/visuals.md.
(() => {
  const F = window.FINDING;
  const sec = document.getElementById('observed');
  if (!F || !sec || !Array.isArray(F.observations) || !F.observations.length) return;

  const NS = 'http://www.w3.org/2000/svg';
  const RAD = Math.PI / 180;
  const DEG = 180 / Math.PI;
  const TILT = 23.4392911 * RAD;
  const AU_KM = 149597870.7;
  const FIND = '#ff5c28';
  const KNOWN = '#4cc3ff';
  const INK = '#ffffff';
  const SOFT = '#929eb0';
  const REPO_BLOB = 'https://github.com/pie-tras/astro-research/blob/main/';

  const baseRoot = (F.methods || '../methods.html').replace(/methods\.html$/, '');
  const sourceHref = id => `${baseRoot}sources/${id}.html`;

  const SOURCE_NAMES = {
    decam: ['Dark Energy Camera (DECam)', 'DECam'],
    gaia: ['ESA Gaia', 'Gaia'],
    hubble: ['Hubble Space Telescope (HST)', 'Hubble'],
    jwst: ['James Webb Space Telescope (JWST)', 'JWST'],
    'mpc-jpl': ['Minor Planet Center & JPL Horizons / Small-Body Database', 'MPC & JPL'],
    ogle: ['Optical Gravitational Lensing Experiment (OGLE)', 'OGLE'],
    roman: ['Nancy Grace Roman Space Telescope', 'Roman'],
    rubin: ['Vera C. Rubin Observatory', 'Rubin'],
    skydex: ['Skydex', 'Skydex'],
    ztf: ['Zwicky Transient Facility (ZTF)', 'ZTF'],
  };
  const sourceFullName = id => (SOURCE_NAMES[id] ? SOURCE_NAMES[id][0] : id);
  const sourceShortName = id => (SOURCE_NAMES[id] ? SOURCE_NAMES[id][1] : id);

  const ROLE_LABELS = {
    search: 'Primary search',
    check: 'Independent check',
    'older-images': 'Older images',
    comparison: 'Catalog check',
  };

  // Inject scoped styles once (without modifying site.css or page.html)
  if (!document.getElementById('obs-styles')) {
    const st = document.createElement('style');
    st.id = 'obs-styles';
    st.textContent = `
#observed .obs-intro{color:var(--body);margin:0 0 18px;max-width:72ch}
#observed .obs-card{background:var(--bg-elev);border:1px solid var(--line);border-radius:var(--radius);padding:20px 22px;margin:0 0 22px}
#observed .obs-card-head{display:flex;flex-wrap:wrap;align-items:baseline;justify-content:space-between;gap:8px 16px;margin:0 0 14px;padding-bottom:11px;border-bottom:1px solid var(--line-subtle)}
#observed .obs-card-head h3{margin:0;font-size:18px;font-weight:600;letter-spacing:-.015em;line-height:1.25;color:var(--ink)}
#observed .obs-badge{display:inline-block;font-family:var(--mono);font-size:10.5px;font-weight:600;letter-spacing:.07em;text-transform:uppercase;padding:3px 8px;border-radius:var(--radius-sm);border:1px solid rgba(242,193,78,.45);color:#f5cf74;background:rgba(242,193,78,.1)}
#observed .obs-badge.true{color:#9be0ff;background:var(--known-soft);border-color:rgba(76,195,255,.42)}
#observed .obs-controls{display:flex;flex-wrap:wrap;gap:6px;margin:0 0 14px}
#observed .obs-controls button{font-family:var(--mono);font-size:12px;background:var(--bg);padding:0 12px;min-height:38px}
#observed .obs-controls button[aria-pressed=true]{background:var(--ink);color:var(--bg);border-color:var(--ink);font-weight:600}
#observed .obs-svg{display:block;width:100%;height:auto;border-radius:var(--radius-sm);background:#000000;border:1px solid var(--line)}
#observed .obs-svg text{font-family:var(--font)}
#observed .obs-readout{background:var(--inset);border:1px solid var(--line);border-radius:var(--radius-sm);padding:14px 16px;margin-top:14px;font-size:14px;line-height:1.52;color:var(--body)}
#observed .obs-readout p{margin:0 0 8px;font-size:14px;color:var(--body);max-width:none}
#observed .obs-readout p:last-child{margin-bottom:0}
#observed .obs-stats{display:flex;flex-wrap:wrap;gap:6px;margin:0 0 10px}
#observed .obs-pill{display:inline-flex;align-items:center;padding:3px 9px;border-radius:var(--radius-sm);font-family:var(--mono);font-size:11.5px;font-weight:500;border:1px solid var(--line);background:var(--bg-elev);color:var(--ink)}
#observed .obs-pill.ok{color:#8bf2be;border-color:rgba(56,224,141,.4);background:var(--ok-soft)}
#observed .obs-pill.warn{color:#ffa587;border-color:rgba(255,92,40,.45);background:var(--find-soft)}
#observed .obs-pill.info{color:#9be0ff;border-color:rgba(76,195,255,.42);background:var(--known-soft)}
#observed .obs-subhead{font-family:var(--mono);font-size:13px;font-weight:600;letter-spacing:.1em;text-transform:uppercase;line-height:1.25;margin:30px 0 14px;color:var(--ink)}
#observed .obs-list{display:grid;gap:12px}
#observed .obs-item{background:var(--bg-elev);border:1px solid var(--line);border-radius:var(--radius);padding:16px 18px}
#observed .obs-item.role-search{border-left:3px solid var(--find)}
#observed .obs-item.role-check,#observed .obs-item.role-older-images{border-left:3px solid var(--known)}
#observed .obs-item-head{display:flex;flex-wrap:wrap;align-items:center;justify-content:space-between;gap:8px 14px;margin:0 0 7px}
#observed .obs-item-title{display:flex;flex-wrap:wrap;align-items:baseline;gap:6px 10px}
#observed .obs-item-title a{font-size:17px;font-weight:600;color:var(--ink);text-decoration:none}
#observed .obs-item-title a:hover{color:var(--find);text-decoration:underline;text-underline-offset:4px}
#observed .obs-prog{font-family:var(--mono);font-size:12px;color:var(--muted)}
#observed .obs-role{display:inline-block;font-family:var(--mono);font-size:10.5px;font-weight:600;letter-spacing:.07em;text-transform:uppercase;padding:2px 8px;border-radius:var(--radius-sm);border:1px solid var(--line);color:var(--soft)}
#observed .obs-role.search{color:var(--bg);background:var(--find);border-color:var(--find)}
#observed .obs-role.check{color:#9be0ff;background:var(--known-soft);border-color:rgba(76,195,255,.42)}
#observed .obs-role.older-images{color:#f5cf74;background:rgba(242,193,78,.1);border-color:rgba(242,193,78,.42)}
#observed .obs-role.comparison{color:var(--body);background:var(--inset);border-color:var(--line)}
#observed .obs-what{margin:0 0 6px;font-size:15px;color:var(--body);max-width:74ch}
#observed .obs-note{margin:0 0 8px;font-size:14px;color:var(--soft);max-width:74ch}
#observed .obs-meta{display:flex;flex-wrap:wrap;gap:6px 8px;font-family:var(--mono);font-size:11.5px;color:var(--soft);margin-top:9px}
#observed .obs-meta span,#observed .obs-meta a{background:var(--inset);border:1px solid var(--line);border-radius:var(--radius-sm);padding:3px 8px}
#observed .obs-meta a{color:var(--known);text-decoration:none}
#observed .obs-meta a:hover{border-color:var(--known);text-decoration:underline}
#observed .obs-foot{display:flex;flex-wrap:wrap;align-items:center;gap:8px 14px;margin-top:18px;font-size:14px;color:var(--soft)}
#observed .obs-foot a{display:inline-flex;align-items:center;min-height:40px;padding:0 12px;border-radius:var(--radius-sm);background:var(--bg-elev);border:1px solid var(--line);color:var(--known);font-family:var(--mono);font-size:12px;text-decoration:none}
#observed .obs-foot a:hover{border-color:var(--known);color:var(--ink);text-decoration:underline}
@media(max-width:600px){#observed .obs-card{padding:15px}#observed .obs-item{padding:14px 15px}}
`;
    document.head.append(st);
  }

  const svgEl = (tag, attrs, text) => {
    const n = document.createElementNS(NS, tag);
    if (attrs) {
      for (const [k, v] of Object.entries(attrs)) {
        if (v !== undefined && v !== null) n.setAttribute(k, String(v));
      }
    }
    if (text !== undefined && text !== null) n.textContent = text;
    return n;
  };

  function parseIsoMs(iso) {
    if (!iso) return null;
    const s = iso.length === 10 ? `${iso}T12:00:00Z` : (iso.endsWith('Z') ? iso : `${iso}Z`);
    const ms = Date.parse(s);
    return Number.isNaN(ms) ? null : ms;
  }

  function msToMjd(ms) {
    return ms / 86400000 + 40587;
  }

  function formatDateSpan(start, end) {
    const sMs = parseIsoMs(start);
    if (sMs === null) return '';
    const months = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec'];
    const sd = new Date(sMs);
    const sStr = `${months[sd.getUTCMonth()]} ${sd.getUTCDate()}, ${sd.getUTCFullYear()}`;
    const eMs = parseIsoMs(end);
    if (eMs === null) return sStr;
    const ed = new Date(eMs);
    const eStr = `${months[ed.getUTCMonth()]} ${ed.getUTCDate()}, ${ed.getUTCFullYear()}`;
    if (sStr === eStr) return sStr;
    if (sd.getUTCFullYear() === ed.getUTCFullYear() && sd.getUTCMonth() === ed.getUTCMonth()) {
      return `${months[sd.getUTCMonth()]} ${sd.getUTCDate()}–${ed.getUTCDate()}, ${sd.getUTCFullYear()}`;
    }
    return `${sStr} – ${eStr}`;
  }

  function formatDuration(startMs, endMs) {
    if (startMs === null || endMs === null || endMs <= startMs) return '';
    const hours = (endMs - startMs) / 3600000;
    if (hours < 48) return `${hours.toFixed(1)} hours`;
    return `${(hours / 24).toFixed(1)} days`;
  }

  // JPL approximate Earth orbit (matches python/visuals/space.py)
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
    for (let k = 0; k < 6; k++) E -= (E - e * Math.sin(E) - M) / (1 - e * Math.cos(E));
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
    const dot = Math.max(-1, Math.min(1, (-earthPos[0] / r) * targetUnit[0] + (-earthPos[1] / r) * targetUnit[1]));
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

  // Build section DOM
  sec.replaceChildren();
  const h2 = document.createElement('h2');
  h2.textContent = 'Where the telescope was, and how this data was taken';
  sec.append(h2);

  const uniqueTelescopes = [];
  for (const o of F.observations) {
    if (!uniqueTelescopes.includes(o.telescope)) uniqueTelescopes.push(o.telescope);
  }
  const intro = document.createElement('p');
  intro.className = 'obs-intro';
  intro.textContent = 'This finding combines telescope exposures with archival checks and public catalogs. Below is where the space telescope sat in its orbit when the images arrived, followed by every dataset and catalog involved.';
  sec.append(intro);

  // Interactive orbital geometry diagram for dated Roman visits
  const romanVisits = F.observations.filter(o => o.telescope === 'roman' && o.start);
  if (romanVisits.length) {
    const card = document.createElement('div');
    card.className = 'obs-card';

    const head = document.createElement('div');
    head.className = 'obs-card-head';
    const h3 = document.createElement('h3');
    h3.textContent = 'Where Roman was when these images came in';
    const badge = document.createElement('span');
    badge.className = 'obs-badge';
    badge.textContent = 'Schematic (L2 enlarged for clarity)';
    head.append(h3, badge);
    card.append(head);

    const controls = document.createElement('div');
    controls.className = 'obs-controls';
    controls.setAttribute('role', 'group');
    controls.setAttribute('aria-label', 'Select observation visit and scale');

    let activeIdx = 0;
    let trueScale = false;
    const visitBtns = [];

    if (romanVisits.length > 1) {
      romanVisits.forEach((v, idx) => {
        const b = document.createElement('button');
        b.type = 'button';
        const span = formatDateSpan(v.start, v.end).replace(/, \d{4}$/, '');
        const prog = v.program ? ` · P${v.program}` : '';
        const roleTag = v.role === 'search' ? ' (Search)' : ' (Check)';
        b.textContent = `${span}${prog}${roleTag}`;
        b.setAttribute('aria-pressed', String(idx === 0));
        b.addEventListener('click', () => {
          activeIdx = idx;
          renderOrbit();
        });
        visitBtns.push(b);
        controls.append(b);
      });
    }

    const scaleBtn = document.createElement('button');
    scaleBtn.type = 'button';
    scaleBtn.setAttribute('aria-pressed', 'false');
    scaleBtn.textContent = 'Switch to true scale (L2 = 0.01 au)';
    scaleBtn.addEventListener('click', () => {
      trueScale = !trueScale;
      renderOrbit();
    });
    controls.append(scaleBtn);
    card.append(controls);

    const svg = svgEl('svg', {
      class: 'obs-svg',
      viewBox: '0 0 760 400',
      role: 'img',
      'aria-label': 'Top-down diagram of the Sun, Earth, and Roman at L2 during this observation, showing Roman\'s 54 to 126 degree viewing zone and the pointing direction toward the target.',
    });
    card.append(svg);

    const readout = document.createElement('div');
    readout.className = 'obs-readout';
    readout.setAttribute('aria-live', 'polite');
    card.append(readout);

    const CX = 242;
    const CY = 198;
    const AU_PX = 82;
    const l2InsertMs = Date.UTC(2026, 11, 8);

    function renderOrbit() {
      const obs = romanVisits[activeIdx];
      const sMs = parseIsoMs(obs.start);
      const eMs = parseIsoMs(obs.end) || sMs;
      const midMs = (sMs + eMs) / 2;
      const mjdS = msToMjd(sMs);
      const mjdE = msToMjd(eMs);
      const mjdMid = msToMjd(midMs);

      const eS = earthHelioEcl(mjdS);
      const eE = earthHelioEcl(mjdE);
      const eMid = earthHelioEcl(mjdMid);
      const travelKm = Math.hypot(eE[0] - eS[0], eE[1] - eS[1]) * AU_KM;

      const pt = obs.pointing || (F.scene && F.scene.center) || [0, 0];
      const targetUnit = raDecToEclUnit(pt[0], pt[1]);
      const targetLon = Math.atan2(targetUnit[1], targetUnit[0]);
      const targetLatDeg = Math.asin(targetUnit[2]) * DEG;
      const elongS = sunElongationDeg(eS, targetUnit);
      const elongE = sunElongationDeg(eE, targetUnit);
      const elongMid = sunElongationDeg(eMid, targetUnit);

      const eAng = Math.atan2(eMid[1], eMid[0]);
      const ex = CX + eMid[0] * AU_PX;
      const ey = CY - eMid[1] * AU_PX;
      const l2Offset = trueScale ? Math.max(1, AU_PX * 0.01) : 24;
      const rx = ex + Math.cos(eAng) * l2Offset;
      const ry = ey - Math.sin(eAng) * l2Offset;

      svg.replaceChildren();
      const defs = svgEl('defs');
      const clip = svgEl('clipPath', { id: 'obs-orbit-left-clip' });
      clip.append(svgEl('rect', { x: 6, y: 34, width: 488, height: 312 }));
      defs.append(clip);
      svg.append(defs);

      svg.append(svgEl('rect', { x: 0, y: 0, width: 760, height: 400, fill: '#030406' }));
      svg.append(svgEl('line', { x1: 500, y1: 16, x2: 500, y2: 384, stroke: '#232732', 'stroke-width': 1 }));

      svg.append(svgEl('text', { x: 18, y: 24, fill: INK, 'font-size': 13, 'font-weight': 700 }, 'Top-down view of Earth\'s orbit (from ecliptic north)'));
      svg.append(svgEl('text', { x: 518, y: 24, fill: INK, 'font-size': 13, 'font-weight': 700 }, 'Side view (angle off plane)'));

      const leftPane = svgEl('g', { 'clip-path': 'url(#obs-orbit-left-clip)' });
      const halo = 'paint-order:stroke;stroke:#030406;stroke-width:3.5px;stroke-linejoin:round';
      const fmtSigned = (v, d) => (v < 0 ? `−${Math.abs(v).toFixed(d)}` : `+${v.toFixed(d)}`);

      // Earth orbit ring and seasonal compass marks neatly inside the orbit ring (clear of Roman & target labels)
      leftPane.append(svgEl('circle', { cx: CX, cy: CY, r: AU_PX, fill: 'none', stroke: '#2d3240', 'stroke-width': 1.4, 'stroke-dasharray': '4 4' }));
      for (const [m, name] of [[0, 'Jan'], [3, 'Apr'], [6, 'Jul'], [9, 'Oct']]) {
        const mp = earthHelioEcl(msToMjd(Date.UTC(2026, m, 15)));
        leftPane.append(svgEl('circle', { cx: CX + mp[0] * AU_PX, cy: CY - mp[1] * AU_PX, r: 2.2, fill: '#4e5566' }));
        leftPane.append(svgEl('text', {
          x: CX + mp[0] * (AU_PX - 16),
          y: CY - mp[1] * (AU_PX - 16) + 4,
          fill: '#7f8594',
          'font-size': 10.5,
          'text-anchor': 'middle',
          style: halo,
        }, name));
      }

      // Highlight Earth's travel arc during this observation window
      if (eMs > sMs) {
        const pts = [];
        const steps = 16;
        for (let k = 0; k <= steps; k++) {
          const p = earthHelioEcl(mjdS + (mjdE - mjdS) * (k / steps));
          pts.push(`${(CX + p[0] * AU_PX).toFixed(1)},${(CY - p[1] * AU_PX).toFixed(1)}`);
        }
        leftPane.append(svgEl('polyline', {
          points: pts.join(' '),
          fill: 'none',
          stroke: '#f3d28c',
          'stroke-width': 4.5,
          'stroke-linecap': 'round',
        }));
      }

      // Field of Regard cones centered on Roman
      const sunAng = eAng + Math.PI;
      const coneR = 94;
      leftPane.append(svgEl('path', {
        d: sectorPath(rx, ry, coneR * 0.68, sunAng - 54 * RAD, sunAng + 54 * RAD),
        fill: FIND,
        'fill-opacity': 0.11,
        stroke: FIND,
        'stroke-opacity': 0.30,
        'stroke-width': 1,
        'stroke-dasharray': '3 3',
      }));
      leftPane.append(svgEl('path', {
        d: sectorPath(rx, ry, coneR * 0.62, eAng - 54 * RAD, eAng + 54 * RAD),
        fill: '#788092',
        'fill-opacity': 0.12,
        stroke: '#788092',
        'stroke-opacity': 0.28,
        'stroke-width': 1,
        'stroke-dasharray': '3 3',
      }));
      leftPane.append(svgEl('path', {
        d: sectorPath(rx, ry, coneR, sunAng + 54 * RAD, sunAng + 126 * RAD),
        fill: KNOWN,
        'fill-opacity': 0.19,
        stroke: KNOWN,
        'stroke-opacity': 0.58,
        'stroke-width': 1.2,
      }));
      leftPane.append(svgEl('path', {
        d: sectorPath(rx, ry, coneR, sunAng - 126 * RAD, sunAng - 54 * RAD),
        fill: KNOWN,
        'fill-opacity': 0.19,
        stroke: KNOWN,
        'stroke-opacity': 0.58,
        'stroke-width': 1.2,
      }));

      // Sun-Earth-Roman line
      leftPane.append(svgEl('line', { x1: CX, y1: CY, x2: rx, y2: ry, stroke: '#555c6e', 'stroke-width': 1, 'stroke-dasharray': '2 3' }));

      // Target pointing ray
      const inCvz = Math.abs(targetLatDeg) >= 54;
      const isNorth = targetLatDeg >= 0;
      const rayLen = inCvz ? 54 : 84;
      const tx = rx + Math.cos(targetLon) * rayLen;
      const ty = ry - Math.sin(targetLon) * rayLen;
      leftPane.append(svgEl('line', {
        x1: rx,
        y1: ry,
        x2: tx,
        y2: ty,
        stroke: FIND,
        'stroke-width': 2.5,
        'stroke-dasharray': inCvz ? '5 3' : null,
      }));
      leftPane.append(svgEl('circle', { cx: tx, cy: ty, r: 4.2, fill: FIND }));
      const isLmc = Math.abs(pt[0] - 80.5) < 5 && Math.abs(pt[1] + 69.5) < 5;
      const fieldLabel = isLmc
        ? 'LMC'
        : (F.field && F.field !== 'This star' && F.field !== 'These stars'
          ? F.field
          : (F.scene && F.scene.place ? `${F.scene.place} field` : 'Target field'));
      const labelDir = Math.cos(targetLon) >= 0 ? 1 : -1;
      let tLabX = Math.max(24, Math.min(480, tx + labelDir * 8));
      let tLabY = Math.max(50, Math.min(336, ty + 4));
      if (Math.hypot(tx - CX, ty - CY) < 38 || (Math.abs(tLabX - CX) < 58 && Math.abs(tLabY - (CY + 8)) < 32)) {
        tLabY = ty <= CY ? Math.min(tLabY, CY - 24) : Math.max(tLabY, CY + 40);
      }
      const cvzDir = isNorth ? 'north' : 'south';
      leftPane.append(svgEl('text', {
        x: tLabX,
        y: tLabY,
        fill: FIND,
        'font-size': 12,
        'font-weight': 700,
        'text-anchor': labelDir > 0 ? 'start' : 'end',
        style: halo,
      }, inCvz ? `${fieldLabel} (${fmtSigned(targetLatDeg, 0)}° ${cvzDir})` : fieldLabel));

      // Sun
      leftPane.append(svgEl('circle', { cx: CX, cy: CY, r: 14, fill: '#fff1bf', 'fill-opacity': 0.16 }));
      leftPane.append(svgEl('circle', { cx: CX, cy: CY, r: 8, fill: '#ffd97d' }));
      leftPane.append(svgEl('text', { x: CX, y: CY + 22, fill: '#ffd97d', 'font-size': 12, 'font-weight': 700, 'text-anchor': 'middle', style: halo }, 'Sun'));

      // Earth & Roman (kept clear of each other and the orbit-ring month markers)
      leftPane.append(svgEl('circle', { cx: ex, cy: ey, r: 4.8, fill: KNOWN, stroke: '#030406', 'stroke-width': 1.4 }));
      const eLabA = eAng + Math.PI;
      const eLabDist = trueScale ? 18 : 17;
      leftPane.append(svgEl('text', {
        x: ex + Math.cos(eLabA) * eLabDist,
        y: ey - Math.sin(eLabA) * eLabDist + 4,
        fill: '#9fd0ff',
        'font-size': 11,
        'text-anchor': 'middle',
        style: halo,
      }, 'Earth'));

      leftPane.append(svgEl('circle', { cx: rx, cy: ry, r: 5.2, fill: FIND, stroke: INK, 'stroke-width': 1.5 }));
      const rLabA = eAng + 0.35;
      leftPane.append(svgEl('text', {
        x: Math.max(46, Math.min(450, rx + Math.cos(rLabA) * 15)),
        y: Math.max(50, Math.min(336, ry - Math.sin(rLabA) * 15 + 4)),
        fill: INK,
        'font-size': 12,
        'font-weight': 700,
        'text-anchor': Math.cos(rLabA) >= 0 ? 'start' : 'end',
        style: halo,
      }, 'Roman'));
      svg.append(leftPane);

      // Legend
      svg.append(svgEl('rect', { x: 16, y: 356, width: 11, height: 11, rx: 2, fill: KNOWN, 'fill-opacity': 0.35, stroke: KNOWN }));
      svg.append(svgEl('text', { x: 32, y: 365, fill: SOFT, 'font-size': 11 }, 'Allowed viewing zone (54°–126° from Sun)'));
      svg.append(svgEl('rect', { x: 266, y: 356, width: 11, height: 11, rx: 2, fill: FIND, 'fill-opacity': 0.25, stroke: FIND }));
      svg.append(svgEl('text', { x: 282, y: 365, fill: SOFT, 'font-size': 11 }, 'Sun keep-out (<54°)'));
      svg.append(svgEl('text', { x: 16, y: 386, fill: '#888e9d', 'font-size': 11 },
        trueScale
          ? 'True scale: L2 (1.5M km) sits 0.01 au beyond Earth.'
          : 'Schematic: L2 offset (1.5M km) enlarged ~29× for clarity.'
      ));

      // Side elevation panel (shows ecliptic latitude clearly!)
      const sx = 630;
      const sy = 198;
      const sr = 76;
      svg.append(svgEl('circle', { cx: sx, cy: sy, r: sr, fill: 'none', stroke: '#292e3b', 'stroke-width': 1.2 }));
      svg.append(svgEl('path', { d: sectorPath(sx, sy, sr, 54 * RAD, 126 * RAD), fill: KNOWN, 'fill-opacity': 0.17, stroke: KNOWN, 'stroke-opacity': 0.45 }));
      svg.append(svgEl('path', { d: sectorPath(sx, sy, sr, -126 * RAD, -54 * RAD), fill: KNOWN, 'fill-opacity': 0.17, stroke: KNOWN, 'stroke-opacity': 0.45 }));
      svg.append(svgEl('line', { x1: sx - sr - 14, y1: sy, x2: sx + sr + 14, y2: sy, stroke: '#555c6e', 'stroke-width': 1.3, 'stroke-dasharray': '4 3' }));
      svg.append(svgEl('text', { x: sx + sr + 10, y: sy - 7, fill: SOFT, 'font-size': 10, 'text-anchor': 'end' }, 'Orbital plane (0°)'));
      svg.append(svgEl('text', { x: sx, y: sy - sr - 10, fill: '#9fd0ff', 'font-size': 11, 'text-anchor': 'middle' }, 'North CVZ (+54° to +90°)'));
      svg.append(svgEl('text', { x: sx, y: sy + sr + 18, fill: '#9fd0ff', 'font-size': 11, 'text-anchor': 'middle' }, 'South CVZ (−54° to −90°)'));

      const latR = targetLatDeg * RAD;
      const dx = (inCvz ? -1 : 1) * Math.cos(latR) * sr;
      const dy = -Math.sin(latR) * sr;
      svg.append(svgEl('line', { x1: sx, y1: sy, x2: sx + dx, y2: sy + dy, stroke: FIND, 'stroke-width': 2.5 }));
      svg.append(svgEl('circle', { cx: sx + dx, cy: sy + dy, r: 4.5, fill: FIND }));
      svg.append(svgEl('circle', { cx: sx, cy: sy, r: 4.2, fill: FIND, stroke: INK, 'stroke-width': 1.2 }));
      svg.append(svgEl('text', {
        x: inCvz ? sx + dx - 8 : sx + dx + 8,
        y: inCvz ? (isNorth ? sy + dy + 14 : sy + dy - 5) : (isNorth ? sy + dy - 8 : sy + dy + 17),
        fill: FIND,
        'font-size': 11,
        'font-weight': 700,
        'text-anchor': 'end',
        style: halo,
      }, `${fieldLabel} (${fmtSigned(targetLatDeg, 1)}°)`));

      svg.append(svgEl('text', { x: 518, y: 364, fill: SOFT, 'font-size': 11 },
        inCvz ? 'Inside Roman\'s Continuous Viewing' : 'Outside the Continuous Viewing Zone;'
      ));
      svg.append(svgEl('text', { x: 518, y: 380, fill: SOFT, 'font-size': 11 },
        inCvz ? 'Zone — visible all 365 days a year.' : 'visible only in two seasonal windows.'
      ));

      // Update controls & readout
      visitBtns.forEach((b, idx) => b.setAttribute('aria-pressed', String(idx === activeIdx)));
      scaleBtn.setAttribute('aria-pressed', String(trueScale));
      scaleBtn.textContent = trueScale ? 'Switch to schematic L2 offset' : 'Switch to true scale (L2 = 0.01 au)';
      badge.textContent = trueScale ? 'True scale (1.5M km = 0.01 au)' : 'Schematic (L2 enlarged for clarity)';
      badge.className = trueScale ? 'obs-badge true' : 'obs-badge';

      readout.replaceChildren();
      const stats = document.createElement('div');
      stats.className = 'obs-stats';
      const addPill = (cls, txt) => {
        const s = document.createElement('span');
        s.className = `obs-pill ${cls}`;
        s.textContent = txt;
        stats.append(s);
      };
      const elongStr = Math.abs(elongS - elongE) >= 0.3
        ? `${elongS.toFixed(1)}° → ${elongE.toFixed(1)}° from Sun`
        : `${elongMid.toFixed(1)}° from Sun`;
      const inFor = elongS >= 54 && elongS <= 126 && elongE >= 54 && elongE <= 126 && elongMid >= 54 && elongMid <= 126;
      addPill(
        inFor ? 'ok' : 'warn',
        `Sun angle: ${elongStr} (${inFor ? 'inside' : 'outside'} 54°–126° limit)`
      );
      const dur = formatDuration(sMs, eMs);
      if (dur) addPill('info', `Window: ${formatDateSpan(obs.start, obs.end)} (${dur})`);
      if (travelKm >= 100000) addPill('info', `Orbit travel: ${(travelKm / 1e6).toFixed(1)} million km`);
      if (obs.program) addPill('info', `Program ${obs.program}`);
      readout.append(stats);

      const durAdj = dur ? dur.replace(/ hours$/, '-hour').replace(/ days$/, '-day') : 'multi-day';
      const poleName = isNorth ? 'north' : 'south';
      const isMoverFinding = F.kind === 'movers' || F.topic === 'distant-bodies';
      const why = document.createElement('p');
      if (inCvz) {
        why.textContent = `This field sits at ecliptic latitude ${fmtSigned(targetLatDeg, 1)}° — just ${(90 - Math.abs(targetLatDeg)).toFixed(1)}° from the ${poleName} ecliptic pole. Because it lies inside Roman's Continuous Viewing Zone (within 36° of either pole), its angle from the Sun stays near 90° all year and Roman can revisit it in any month.`;
      } else if (isMoverFinding) {
        why.textContent = `This field lies at ecliptic latitude ${fmtSigned(targetLatDeg, 1)}°, close to Earth's orbital plane. Roman can only point there during two seasonal windows each year when the field sits between 54° and 126° from the Sun. During this ${durAdj} window, Earth and Roman moved ${(travelKm / 1e6).toFixed(1)} million km along orbit — creating the parallax shift that measures how far away the icy bodies are.`;
      } else {
        why.textContent = `This field lies at ecliptic latitude ${fmtSigned(targetLatDeg, 1)}°, outside Roman's polar Continuous Viewing Zones. Roman can only observe it during two seasonal windows each year when the field sits between 54° and 126° from the Sun. During this ${durAdj} window, Earth and Roman traveled ${(travelKm / 1e6).toFixed(1)} million km along orbit.`;
      }
      readout.append(why);

      const launchMs = Date.UTC(2026, 7, 30);
      if (midMs < l2InsertMs) {
        const midDate = new Date(midMs);
        const fullMonths = ['January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September', 'October', 'November', 'December'];
        const whenStr = `${fullMonths[midDate.getUTCMonth()]} ${midDate.getUTCFullYear()}`;
        const transit = document.createElement('p');
        transit.textContent = midMs < launchMs
          ? `Orbit note: ${whenStr} precedes Roman's August 30, 2026 launch; the diagram shows the nominal Sun-Earth L2 geometry for that date.`
          : `Orbit note: During ${whenStr} commissioning, Roman was still cruising outward toward Sun-Earth L2; it entered its L2 halo orbit on December 8, 2026.`;
        readout.append(transit);
      }

      const moreP = document.createElement('p');
      const a = document.createElement('a');
      a.href = sourceHref('roman');
      a.textContent = 'Explore Roman\'s orbit, 18-detector camera, and infrared filters →';
      moreP.append(a);
      readout.append(moreP);
    }

    renderOrbit();
    sec.append(card);
  }

  // Structured observations & data sources list
  const sub = document.createElement('h3');
  sub.className = 'obs-subhead';
  sub.textContent = 'Observations & data sources used';
  sec.append(sub);

  const list = document.createElement('div');
  list.className = 'obs-list';

  for (const obs of F.observations) {
    const role = obs.role || 'comparison';
    const item = document.createElement('article');
    item.className = `obs-item role-${role}`;

    const head = document.createElement('div');
    head.className = 'obs-item-head';
    const titleWrap = document.createElement('div');
    titleWrap.className = 'obs-item-title';
    const link = document.createElement('a');
    link.href = sourceHref(obs.telescope);
    link.textContent = sourceFullName(obs.telescope);
    titleWrap.append(link);

    const tags = [];
    if (obs.program) tags.push(`Program ${obs.program}`);
    const span = formatDateSpan(obs.start, obs.end);
    if (span) tags.push(span);
    if (tags.length) {
      const sp = document.createElement('span');
      sp.className = 'obs-prog';
      sp.textContent = tags.join(' · ');
      titleWrap.append(sp);
    }

    const chip = document.createElement('span');
    chip.className = `obs-role ${role}`;
    chip.textContent = ROLE_LABELS[role] || role;
    head.append(titleWrap, chip);
    item.append(head);

    if (obs.what) {
      const p = document.createElement('p');
      p.className = 'obs-what';
      p.textContent = obs.what;
      item.append(p);
    }
    if (obs.note) {
      const p = document.createElement('p');
      p.className = 'obs-note';
      p.textContent = obs.note;
      item.append(p);
    }

    const meta = document.createElement('div');
    meta.className = 'obs-meta';
    const addMeta = txt => {
      const s = document.createElement('span');
      s.textContent = txt;
      meta.append(s);
    };
    if (obs.exposures) addMeta(`${Number(obs.exposures).toLocaleString('en-US')} exposures`);
    if (Array.isArray(obs.filters) && obs.filters.length) addMeta(`Filters: ${obs.filters.join(', ')}`);
    if (Array.isArray(obs.detectors) && obs.detectors.length) {
      addMeta(obs.detectors.length === 18
        ? 'All 18 WFI detectors (WFI01–WFI18)'
        : obs.detectors.length <= 6
          ? `Detectors: ${obs.detectors.join(', ')}`
          : `${obs.detectors.length} detectors (${obs.detectors.slice(0, 4).join(', ')}…)`);
    }
    if (Array.isArray(obs.pointing) && obs.pointing.length === 2) {
      const [ra, dec] = obs.pointing;
      addMeta(`Pointing: RA ${ra.toFixed(2)}°, Dec ${dec >= 0 ? '+' : '−'}${Math.abs(dec).toFixed(2)}°`);
    }
    if (obs.source) {
      const srcLink = document.createElement('a');
      srcLink.href = `${REPO_BLOB}${obs.source}`;
      srcLink.textContent = `Repo notes: ${obs.source}`;
      meta.append(srcLink);
    }
    if (meta.childNodes.length) item.append(meta);
    list.append(item);
  }
  sec.append(list);

  // Quick links to each referenced telescope page + full catalog index
  const foot = document.createElement('div');
  foot.className = 'obs-foot';
  const lbl = document.createElement('span');
  lbl.textContent = 'Telescope & archive pages:';
  foot.append(lbl);
  for (const tid of uniqueTelescopes) {
    const a = document.createElement('a');
    a.href = sourceHref(tid);
    a.textContent = sourceShortName(tid);
    foot.append(a);
  }
  const allLink = document.createElement('a');
  allLink.href = `${baseRoot}sources/index.html`;
  allLink.textContent = 'All telescopes & data →';
  foot.append(allLink);
  sec.append(foot);

  sec.hidden = false;
})();
