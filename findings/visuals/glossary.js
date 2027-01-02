// Plain explanations of astronomy and statistics terms, shown inline where each term first appears.
// Generated from python/visuals/glossary.json + glossary_src.js by methods.py. Loaded by every page of the site.
(function () {
  'use strict';

  const GLOSSARY = [{"id":"right-ascension","term":"Right ascension (RA)","aliases":["right ascension"],"acronyms":["RA"],"category":"Coordinates & Sky","short":"The east-west coordinate on the sky, like longitude on Earth, measured from 0° to 360° (or 0 to 24 hours).","detail":"Together with declination, right ascension pins down the exact direction of a star or distant body on the celestial sphere. Because we look outward from inside the sphere, east increases to the left on sky maps.","method":"data"},{"id":"declination","term":"Declination (Dec)","aliases":["declination"],"category":"Coordinates & Sky","short":"The north-south coordinate on the sky, like latitude on Earth, running from +90° at the north celestial pole to −90° at the south pole.","detail":"Our XMM-LSS distant bodies sit near −4.5° (just south of the celestial equator), while our Large Magellanic Cloud variable stars sit near −69.3°, deep in the southern sky.","method":"data"},{"id":"arcsecond","term":"Arcsecond (arcsec)","aliases":["arcsecond","arcseconds","arcsec"],"category":"Coordinates & Sky","short":"A tiny angle on the sky: 1/3,600 of a degree. The full Moon is about 1,900 arcseconds across.","detail":"A Kuiper Belt object at 40 au shifts by only about 40 arcseconds per day in Roman's December images — roughly the width of Jupiter across a whole day. Roman's pixels are 0.11 arcseconds wide, so that slow creep stands out cleanly.","method":"distance"},{"id":"ecliptic","term":"Ecliptic (plane of the planets)","aliases":["ecliptic","plane of the planets"],"category":"Coordinates & Sky","short":"The flat plane of Earth's orbit around the Sun, near which all the major planets and most Kuiper Belt bodies travel.","detail":"On our night-sky maps, the yellow line marks the ecliptic. Bodies formed gently in the early solar system stay near this plane, while tilted orbits (such as RXL0158 at 23°) point to past gravitational scattering.","method":"distance"},{"id":"constellation","term":"Constellation","aliases":["constellation","constellations"],"category":"Coordinates & Sky","short":"One of 88 official regions dividing the entire sky into a standard map grid, named after traditional star patterns.","detail":"Saying a finding lies in Cetus or Dorado tells you which direction to look, not how far away it is — stars in the same constellation sit at wildly different distances, and solar system bodies sit far closer in the foreground."},{"id":"survey-field","term":"Survey field","aliases":["survey field","crowded field","XMM-LSS field","XMM-LSS"],"category":"Coordinates & Sky","short":"A chosen patch of sky that a telescope photographs repeatedly so astronomers can stack deep images or track changes over time.","detail":"XMM-LSS is a deep extragalactic patch with relatively sparse foreground stars, ideal for spotting faint distant solar system bodies. The Large Magellanic Cloud fields are crowded with hundreds of thousands of stars per detector.","method":"data"},{"id":"large-magellanic-cloud","term":"Large Magellanic Cloud (LMC)","aliases":["Large Magellanic Cloud"],"acronyms":["LMC"],"category":"Coordinates & Sky","short":"A nearby satellite galaxy of the Milky Way, about 160,000 light-years away, packed with millions of stars.","detail":"Because so many stars sit inside a single Roman camera footprint there (over 350,000 on one detector), repeated images of the LMC are rich hunting grounds for eclipsing binaries and other variable stars.","method":"difference"},{"id":"light-year","term":"Light-year","aliases":["light-year","light-years","light year","light years"],"category":"Coordinates & Sky","short":"The distance light travels in one year: about 9.46 trillion kilometers, or roughly 63,240 au.","detail":"Light from our distant Kuiper Belt bodies takes 4 to 10 hours to reach Earth; light from stars in the Large Magellanic Cloud left about 160,000 years ago."},{"id":"au","term":"Astronomical unit (au)","aliases":["astronomical unit","astronomical units","au"],"category":"Orbits & Solar System","short":"The average distance from Earth to the Sun, about 150 million kilometers (93 million miles).","detail":"Using au keeps solar system distances readable: Jupiter orbits near 5.2 au, Neptune at 30 au, and our Roman slow-mover candidates sit between 27 and 69 au today (with some swinging past 190 au at their farthest).","method":"distance"},{"id":"parallax","term":"Parallax","aliases":["parallax"],"category":"Orbits & Solar System","short":"The apparent shift of a foreground object against distant background stars when the observer moves to a different vantage point.","detail":"As Earth and Roman travel roughly 13 million kilometers around the Sun in five days, closer bodies shift further across the background stars than distant ones. That geometric shift measures distance to ~1% in just days — and with two separated telescopes, microlensing parallax helps measure a free-floating planet's mass.","method":"distance"},{"id":"kuiper-belt","term":"Kuiper Belt","aliases":["Kuiper Belt"],"category":"Orbits & Solar System","short":"A vast ring of icy leftovers from planet formation orbiting the Sun beyond Neptune, roughly 30 to 50 au away.","detail":"Pluto is the best-known member. Most of the faint slow movers in our Roman XMM-LSS search live in or pass through the Kuiper Belt, typically tens to a couple hundred kilometers wide.","method":"distance"},{"id":"scattered-disk","term":"Scattered disk","aliases":["scattered disk"],"category":"Orbits & Solar System","short":"Distant icy bodies on long, stretched orbits whose closest approach comes near Neptune, suggesting Neptune's gravity flung them outward long ago.","detail":"RXL0182 (38 to 140 au, ~840-year orbit) and RXL0204 (36 to 196 au, ~1,250-year orbit) are clear scattered-disk objects.","method":"older-images"},{"id":"hot-classical","term":"Hot classical orbit","aliases":["hot classical"],"category":"Orbits & Solar System","short":"A main Kuiper Belt body on a significantly tilted or stirred-up orbit that never comes close to Neptune. Here 'hot' means dynamically excited, not warm.","detail":"RXL0158 travels between 39 and 52 au on an orbit tilted 23° from the plane of the planets — a textbook hot classical Kuiper Belt body."},{"id":"short-arc","term":"Short-arc orbit degeneracy","aliases":["short arc","short-arc","few days of images","few days of pictures"],"category":"Orbits & Solar System","short":"Why a few days of sightings pin down an object's current distance tightly but leave its long-term orbit shape (circular vs. stretched) wide open.","detail":"Over 4 days, a Kuiper Belt body moves less than 0.01% of its orbit, so circular and highly elliptical paths overlap almost identically. You need sightings months or years apart to separate them.","method":"older-images"},{"id":"barycenter","term":"Barycenter","aliases":["barycenter","barycentric"],"category":"Orbits & Solar System","short":"The true balance point (center of mass) of the solar system, slightly offset from the Sun's center mainly by Jupiter's pull.","detail":"For distant bodies far beyond Neptune, orbits stay much cleaner when measured around the solar system barycenter rather than the wobbling Sun. For RXL0182, the semi-major axis is 89.2 au around the barycenter versus 89.8 au around the Sun.","method":"older-images"},{"id":"sun-earth-l2","term":"Sun-Earth L2","aliases":["Sun-Earth L2","Lagrange point"],"acronyms":["L2"],"category":"Orbits & Solar System","short":"A gravitational balance region about 1.5 million kilometers (0.01 au) beyond Earth on the night side, where Roman, JWST, and Gaia operate.","detail":"Because Roman sits 0.01 au away from Earth, a body at 40 au appears shifted by about 50 arcseconds compared to an Earth-based view — so orbit fitting must use Roman's exact spacecraft position, not Earth's.","method":"distance"},{"id":"precovery","term":"Precovery","aliases":["precovery","precoveries"],"category":"Orbits & Solar System","short":"Finding a newly spotted object in older archive images taken years earlier for completely different projects.","detail":"Short for 'pre-discovery recovery'. By tracing RXL0182 back to 2014 and RXL0158 back to 2013 in public Dark Energy Camera images, a 2- to 4-day sighting became a 12- to 13-year orbit without waiting a decade for new observations.","method":"older-images"},{"id":"shift-and-stack","term":"Shift-and-stack","aliases":["shift-and-stack","shift and stack"],"category":"Orbits & Solar System","short":"Aligning many faint exposures along a trial orbit and adding them together so a moving object's signal builds up while noise and stationary stars average away.","detail":"Stacking N images improves the signal-to-noise ratio by roughly √N. Because a short arc allows millions of possible orbits, we test all of them and compare against shifted empty-sky controls so random noise spikes cannot fool us.","method":"older-images"},{"id":"light-curve","term":"Light curve","aliases":["light curve","light curves"],"category":"Stars & Light Curves","short":"A graph of an object's brightness over time. Its shape reveals what physical process is happening.","detail":"Eclipsing star pairs produce repeating dips, pulsating stars swell in smooth rhythms, stellar flares jump up fast and fade slowly, and gravitational microlensing creates a smooth symmetric brightening.","method":"light-curves"},{"id":"variable-star","term":"Variable star","aliases":["variable star","variable stars"],"category":"Stars & Light Curves","short":"Any star whose measured brightness changes over time — either because the star itself pulses or flares, or because a companion blocks its light.","detail":"Most of the faint variable stars we found in Roman's Large Magellanic Cloud images are eclipsing binary candidates rather than single pulsating stars.","method":"light-curves"},{"id":"eclipsing-binary","term":"Eclipsing binary (eclipsing pair)","aliases":["eclipsing binary","eclipsing binaries","eclipsing pair","eclipsing pairs","eclipse each other"],"category":"Stars & Light Curves","short":"Two stars orbiting each other nearly edge-on to our line of sight so each star periodically passes in front of the other and blocks part of its light.","detail":"Unlike a Jupiter-size planet (which blocks only ~1% of a Sun-like star), two stars of comparable size can cause 15% to 65% dips. Unequal dip depths reveal a temperature difference: the deeper dip happens when the cooler star covers the hotter one.","method":"eclipsing-binaries"},{"id":"contact-binary","term":"Contact binary (very close pair)","aliases":["contact binary","contact binaries","contact pair","contact pairs","very close pair","very close pairs"],"category":"Stars & Light Curves","short":"Two stars orbiting so close that their outer layers touch and gravity stretches them into teardrop shapes, orbiting in just 5 to 10 hours.","detail":"Because their distorted sides show more glowing area face-on than end-on, their brightness rises and falls continuously with no flat pause between eclipses — producing the smooth W-shaped curves seen in most of our LMC pairs.","method":"eclipsing-binaries"},{"id":"period-folding","term":"Period folding (phase folding)","aliases":["period folding","phase folding","folded light curve","laid over one cycle"],"category":"Stars & Light Curves","short":"Wrapping measurements taken across different nights onto a single repeating cycle (0 to 1) at a trial period to reveal a clean pattern.","detail":"Spreading three visits across 20 days spans dozens of orbits, so even a tiny error in the trial period throws the visits out of step. When both dips of a symmetric pair look alike, the true orbital period is twice the single-dip spacing.","method":"light-curves"},{"id":"pulsating-star","term":"Pulsating star","aliases":["pulsating star","pulsating stars"],"category":"Stars & Light Curves","short":"A single star whose outer layers rhythmically trap heat, expand, cool, and contract, changing both brightness and color.","detail":"In infrared light (like Roman's F146 band), pulsating stars rarely swing by more than ~25%, and their color shifts over each cycle — helping distinguish them from deep-dipping eclipsing binaries.","method":"eclipsing-binaries"},{"id":"rr-lyrae","term":"RR Lyrae star","aliases":["RR Lyrae"],"category":"Stars & Light Curves","short":"An old, giant pulsating star that brightens and dims steadily every 5 to 24 hours, often used as a cosmic distance marker.","detail":"Because RR Lyrae stars have a narrow known luminosity, a smooth variable star that appears noticeably fainter than LMC RR Lyrae stars is more likely an eclipsing pair or background star."},{"id":"microlensing","term":"Gravitational microlensing","aliases":["gravitational microlensing","microlensing"],"category":"Stars & Light Curves","short":"A temporary brightening of a distant background star when a dark foreground object (such as a free-floating planet) passes closely along the line of sight and bends its light with gravity.","detail":"Unlike a stellar flare, a point-lens microlensing event follows the symmetric Paczyński curve determined by the closest approach u0 and Einstein crossing time tE. Observing the same event from two separated telescopes shifts the peak time and helps measure the lens mass.","method":"lensing"},{"id":"einstein-radius","term":"Einstein ring and radius","aliases":["Einstein ring","Einstein radius","Einstein time"],"category":"Stars & Light Curves","short":"The characteristic circular ring of lensed light formed when a foreground lens aligns directly with a background star; its angular size sets the scale of microlensing.","detail":"Impact parameter u0 is measured in units of the Einstein radius. Smaller u0 means tighter alignment and higher peak magnification; the Einstein time tE is how long the lens takes to cross one Einstein radius.","method":"lensing"},{"id":"stellar-flare","term":"Stellar flare","aliases":["stellar flare","stellar flares","flare up","flares up"],"category":"Stars & Light Curves","short":"A sudden magnetic explosion on a star's surface that shoots brightness up rapidly and then fades away more slowly.","detail":"Flares are the main look-alike when hunting for brief microlensing events from free-floating planets. Their sharp rise and slow exponential decay distinguish them from symmetric lensing curves.","method":"lensing"},{"id":"spectrum","term":"Spectrum (spectra)","aliases":["spectrum","spectra"],"category":"Stars & Light Curves","short":"Light spread out into its individual wavelengths (like a rainbow), revealing temperature, chemical makeup, and motion toward or away from us.","detail":"In an eclipsing binary, spectra show absorption lines shifting back and forth via the Doppler effect as the two stars orbit — direct physical proof that two stars are present, though very hard to obtain for faint crowded stars."},{"id":"difference-imaging","term":"Difference imaging","aliases":["difference imaging","difference image","difference images","subtract a reference","subtracting one picture"],"category":"Images & Data","short":"Subtracting a clean combined reference image from each individual exposure so all steady stars cancel out and only changing or moving light remains.","detail":"In crowded star fields like the Large Magellanic Cloud, difference imaging exposes subtle dips on faint stars buried among hundreds of thousands of steady neighbors. White indicates brightening; black indicates dimming.","method":"difference"},{"id":"dipole-artifact","term":"Dipole / glare artifact","aliases":["dipole artifact","dipole","neighbor's glare","glare"],"category":"Images & Data","short":"A false black-and-white leftover in a difference image caused by tiny alignment errors, focus shifts, or spilled light from a bright nearby star.","detail":"A real brightness change looks like a clean round spot (all white or all black) centered directly on the star. A side-by-side white-and-black dipole signals a registration flaw rather than a real astrophysical change, which is why we inspect cutouts and exclude glare-spoiled frames.","method":"difference"},{"id":"magnitude","term":"Apparent magnitude","aliases":["apparent magnitude","magnitude","magnitudes"],"category":"Images & Data","short":"Astronomy's backward logarithmic brightness scale: larger numbers mean fainter objects, and every step of 5 magnitudes is exactly 100× fainter.","detail":"One magnitude equals a factor of about 2.512 in brightness. The faintest star visible to the unaided eye is about magnitude 6; Roman's slow movers near magnitude 26 are 100 million times fainter.","method":"magnitudes"},{"id":"infrared-filter","term":"Infrared filter","aliases":["infrared filter","infrared filters","WFI filter","infrared light","infrared"],"acronyms":["F146","F213","F106","F087","F129"],"category":"Images & Data","short":"A piece of glass that lets only a specific slice of wavelengths reach the detector. Roman observes in near-infrared light, just redder than human eyes can see.","detail":"Roman's wide F146 filter collects light across a broad infrared range for maximum depth, while narrower filters (F087, F106, F129, F213) measure colors that tell apart icy surface compositions or stellar temperatures.","method":"data"},{"id":"detector","term":"Detector (WFI / SCA)","aliases":["detector","detectors"],"acronyms":["WFI","SCA"],"category":"Images & Data","short":"One of the light-sensing semiconductor chips inside a telescope camera. Roman's Wide Field Instrument (WFI) arranges 18 near-infrared detectors (SCAs) in a mosaic.","detail":"Because silicon cuts off near 1.1 µm, Roman's WFI uses H4RG-10 mercury-cadmium-telluride (HgCdTe) near-infrared arrays (bonded to a silicon readout circuit) to observe out to 2.3 µm. Seeing the same variable star repeat its dips on a different detector at a rotated telescope angle rules out pixel defects or stray-light glitches.","method":"data"},{"id":"source-list","term":"Source list","aliases":["source list","source lists"],"category":"Images & Data","short":"A compact table published alongside telescope images listing the position, brightness, and quality flags of every detected point of light.","detail":"Because source lists are roughly 70 to 100× smaller than raw pixel files (65 GB vs. 6.6 TB for Roman program 1400), we can screen 138 million detections in minutes before downloading pixels only for top candidates.","method":"source-lists"},{"id":"public-archive","term":"Public archive (MAST / NOIRLab)","aliases":["public archive","public archives"],"acronyms":["MAST","NOIRLab","DECam"],"category":"Images & Data","short":"Open online repositories where space and ground observatories release calibrated images and tables for anyone to analyze.","detail":"We draw Roman images from NASA's MAST archive and historical Dark Energy Camera (DECam) images from NOIRLab's archive so every finding on this site is independently reproducible.","method":"data"},{"id":"formal-error","term":"Formal error (and the 3× rule)","aliases":["three times the formal error","three times the formal one","formal error","formal errors"],"category":"Statistics & Verification","short":"The mathematical uncertainty estimated from measurement noise alone — which often underestimates real-world scatter, so we quote 3× the formal error for short-arc distances.","detail":"Comparing 7 bodies measured by Roman over a few days against their true multi-year orbits showed formal errors were ~1.8× too small (RMS); multiplying by 3 covered all 7 bodies.","method":"uncertainty"},{"id":"snr","term":"Signal-to-noise ratio (SNR)","aliases":["signal-to-noise ratio","signal-to-noise","signal to noise"],"acronyms":["SNR"],"category":"Statistics & Verification","short":"How strong a detection is compared to the random background scatter around it, often expressed in units of sigma (σ).","detail":"An SNR of 1–2 blends into background noise; 5σ is a standard discovery threshold for stacked detections (and 7σ is our threshold for showing single exposures without averaging frames).","method":"uncertainty"},{"id":"null-test","term":"Shuffled-data / shifted-sky null test","aliases":["shuffled data","shifted skies","shifted sky","null test"],"category":"Statistics & Verification","short":"Running the exact same search on scrambled timestamps or empty offset patches of sky where no real object can exist, to measure how often luck creates false alarms.","detail":"In our XMM-LSS search, real data yielded 232 slow movers while five shuffled runs yielded 0. In precovery, RXL0182 beat all 1,000 shifted-sky control searches.","method":"chance"},{"id":"injection-recovery","term":"Planted fakes (injection-recovery)","aliases":["planted fakes","artificial bodies","artificial stars","injection-recovery"],"category":"Statistics & Verification","short":"Inserting synthetic objects of known brightness into real telescope images and running the exact same pipeline to measure what fraction we detect.","detail":"This maps out our true sensitivity limits — for example, showing that our Roman mover search recovers 97–99% of objects brighter than magnitude 26.5, then drops sharply to 48% by 26.75 and 9% by 27.","method":"planted"},{"id":"candidate","term":"Candidate vs. confirmed discovery","aliases":["candidate","candidates","confirmed discovery"],"category":"Statistics & Verification","short":"A candidate is an object that passed our statistical and visual checks and was unlisted when checked, but still awaits independent confirmation (or a multi-year orbit).","detail":"Calling results candidates until verified by other observers or follow-up observations keeps the scientific record honest and invites outside teams to test and refine them.","method":"candidates"},{"id":"skydex","term":"Skydex","aliases":["Skydex"],"category":"Statistics & Verification","short":"An open public platform where astronomers and citizen researchers post timestamped sky candidates, data tables, and follow-up analyses.","detail":"Skydex provides open public timestamps and community cross-checks, but it is separate from official catalogs like the Minor Planet Center.","method":"published"},{"id":"minor-planet-center","term":"Minor Planet Center (MPC)","aliases":["Minor Planet Center"],"acronyms":["MPC"],"category":"Statistics & Verification","short":"The official worldwide clearinghouse operated under the International Astronomical Union for asteroid, comet, and Kuiper Belt orbits and designations.","detail":"We cross-check all moving candidates against both JPL and Minor Planet Center orbit and tracklet catalogs before calling any body unlisted.","method":"published"}];
  if (!Array.isArray(GLOSSARY) || !GLOSSARY.length) return;

  const CURRENT_SRC = document.currentScript ? (document.currentScript.getAttribute('src') || '') : '';
  const BY_ID = Object.create(null);
  for (const entry of GLOSSARY) BY_ID[entry.id] = entry;

  function resolveBase() {
    if (window.FINDING && typeof window.FINDING.methods === 'string' && /^https?:/.test(window.FINDING.methods)) {
      return window.FINDING.methods.replace(/[^/]*$/, '');
    }
    if (CURRENT_SRC) return CURRENT_SRC.replace(/[^/]*$/, '');
    return '';
  }

  function injectStyles() {
    if (document.getElementById('glossary-styles')) return;
    const style = document.createElement('style');
    style.id = 'glossary-styles';
    style.textContent = [
      'button.gloss-term{',
      '  display:inline;font:inherit;color:inherit;background:transparent;border:0;',
      '  border-bottom:1px dotted rgba(76,195,255,.72);border-radius:0;',
      '  padding:0 0 1px 0;margin:0;min-height:0;min-width:0;line-height:inherit;',
      '  cursor:help;text-align:inherit;vertical-align:baseline;',
      '  text-decoration:none;box-shadow:none;',
      '  transition:color .12s ease,border-color .12s ease,background-color .12s ease;',
      '}',
      '.gloss-wrap{white-space:nowrap;}',
      'button.gloss-term:hover,button.gloss-term[aria-expanded="true"]{',
      '  color:var(--ink,#ffffff);background:rgba(76,195,255,.14);',
      '  border-bottom-style:solid;border-bottom-color:var(--find,#ff5c28);',
      '}',
      'button.gloss-term:focus-visible{outline:2px solid var(--known,#4cc3ff);outline-offset:2px;border-radius:1px;}',
      '#gloss-popover{',
      '  position:fixed;z-index:9999;width:min(368px,calc(100vw - 24px));max-height:calc(100vh - 24px);',
      '  overflow-y:auto;background:#07090e;color:var(--ink,#ffffff);',
      '  border:1px solid rgba(255,255,255,.32);box-shadow:inset 0 2px 0 var(--find,#ff5c28),0 20px 48px rgba(0,0,0,.84);',
      '  border-radius:2px;padding:15px 17px 14px;',
      '  font:14.5px/1.52 var(--font,"Space Grotesk",system-ui,sans-serif);',
      '  box-sizing:border-box;',
      '}',
      '#gloss-popover[hidden]{display:none;}',
      '#gloss-popover .gp-head{display:flex;align-items:flex-start;justify-content:space-between;gap:10px;margin-bottom:7px;}',
      '#gloss-popover .gp-cat{',
      '  font-family:var(--mono,"IBM Plex Mono",ui-monospace,monospace);',
      '  font-size:10.5px;font-weight:600;letter-spacing:.1em;text-transform:uppercase;',
      '  color:var(--find,#ff5c28);margin:0 0 4px;',
      '}',
      '#gloss-popover h4{margin:0;font-size:18px;font-weight:600;letter-spacing:-.015em;line-height:1.2;color:var(--ink,#ffffff);}',
      '#gloss-popover button.gp-close{',
      '  flex:0 0 auto;display:grid;place-items:center;width:40px;height:40px;min-width:40px;min-height:40px;',
      '  margin:-8px -10px -8px 0;padding:0;background:transparent;border:1px solid transparent;',
      '  border-radius:2px;color:var(--soft,#929eb0);font-size:21px;line-height:1;cursor:pointer;',
      '}',
      '#gloss-popover button.gp-close:hover{color:var(--ink,#ffffff);background:rgba(255,255,255,.08);border-color:rgba(255,255,255,.24);}',
      '#gloss-popover button.gp-close:focus-visible{outline:2px solid var(--known,#4cc3ff);outline-offset:2px;}',
      '#gloss-popover p{margin:0 0 10px;max-width:none;font-size:14.5px;line-height:1.52;}',
      '#gloss-popover .gp-short{color:var(--ink,#ffffff);}',
      '#gloss-popover .gp-detail{color:var(--soft,#929eb0);font-size:13.5px;}',
      '#gloss-popover .gp-links{',
      '  display:flex;flex-wrap:wrap;gap:8px 16px;padding-top:10px;',
      '  border-top:1px solid rgba(255,255,255,.12);font-family:var(--mono,"IBM Plex Mono",ui-monospace,monospace);font-size:12px;',
      '}',
      '#gloss-popover .gp-links a{color:var(--known,#4cc3ff);text-decoration:none;font-weight:500;padding:4px 0;}',
      '#gloss-popover .gp-links a:hover{text-decoration:underline;color:var(--ink,#ffffff);}',
      '#gloss-popover .gp-links a:focus-visible{outline:2px solid var(--known,#4cc3ff);outline-offset:2px;}',
      '@media(prefers-reduced-motion:reduce){button.gloss-term{transition:none;}}'
    ].join('\n');
    document.head.appendChild(style);
  }

  function escapeRe(s) {
    return s.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');
  }

  // Build longest-first matching regexes: case-insensitive aliases and case-sensitive acronyms.
  const ciMap = Object.create(null);
  const csMap = Object.create(null);
  const ciList = [];
  const csList = [];

  for (const entry of GLOSSARY) {
    for (const a of (entry.aliases || [])) {
      const k = a.toLowerCase();
      if (!ciMap[k]) {
        ciMap[k] = entry.id;
        ciList.push(a);
      }
    }
    for (const ac of (entry.acronyms || [])) {
      if (!csMap[ac]) {
        csMap[ac] = entry.id;
        csList.push(ac);
      }
    }
  }
  ciList.sort((a, b) => b.length - a.length);
  csList.sort((a, b) => b.length - a.length);

  const CI_RE = ciList.length ? new RegExp('\\b(' + ciList.map(escapeRe).join('|') + ')\\b', 'gi') : null;
  const CS_RE = csList.length ? new RegExp('\\b(' + csList.map(escapeRe).join('|') + ')\\b', 'g') : null;

  function findNextMatch(text, startIdx, activeIds) {
    let best = null;
    if (CI_RE) {
      CI_RE.lastIndex = startIdx;
      let m;
      while ((m = CI_RE.exec(text)) !== null) {
        const id = ciMap[m[1].toLowerCase()];
        if (id && !activeIds.has(id)) {
          best = { index: m.index, length: m[1].length, text: m[1], id };
          break;
        }
      }
    }
    if (CS_RE) {
      CS_RE.lastIndex = startIdx;
      let m;
      while ((m = CS_RE.exec(text)) !== null) {
        const id = csMap[m[1]];
        if (id && !activeIds.has(id)) {
          if (!best || m.index < best.index || (m.index === best.index && m[1].length > best.length)) {
            best = { index: m.index, length: m[1].length, text: m[1], id };
          }
          break;
        }
      }
    }
    return best;
  }

  const EXCLUDED_SELECTOR = [
    'h1', 'h2', 'h3', 'h4', 'h5', 'h6', 'a', 'button', 'code', 'pre',
    'svg', 'canvas', 'script', 'style', 'nav', 'input', 'select', 'textarea',
    'option', 'label', '.gloss-term', '#gloss-popover', '#links', '#updated',
    '#names', '#says', '#stage', '#hud', '#certain', '.hero-meta', '#legend-bar',
    '.demo-title', '.demo-stats', '.eyebrow', '.kicker', '.stat-strip', '.card-meta', '.card-loc',
    '.card-date', '.start-here', '#sky-drawer', '#sky-tip', '#sky-stage',
    '.facet-group', '.site-footer', '.spot-stats', '.spec-card', '.vis-head',
    '.vis-controls', '.obs-card', '.obs-stats', '[aria-live]', '.more', '.methods',
    '.from-where', '[data-no-gloss]'
  ].join(',');

  const CONTAINER_SELECTOR = 'p, dd, figcaption, .step p, #summary, #facts';

  let popover = null;
  let activeTrigger = null;

  function ensurePopover() {
    if (popover) return popover;
    popover = document.createElement('div');
    popover.id = 'gloss-popover';
    popover.setAttribute('role', 'dialog');
    popover.setAttribute('aria-modal', 'false');
    popover.setAttribute('aria-label', 'Glossary definition');
    popover.hidden = true;
    popover.innerHTML =
      '<div class="gp-head">' +
        '<div><p class="gp-cat"></p><h4 id="gloss-pop-title"></h4></div>' +
        '<button type="button" class="gp-close" aria-label="Close definition">&times;</button>' +
      '</div>' +
      '<p class="gp-short"></p>' +
      '<p class="gp-detail"></p>' +
      '<div class="gp-links"></div>';
    popover.querySelector('.gp-close').addEventListener('click', function () {
      closePopover(true);
    });
    document.body.appendChild(popover);
    return popover;
  }

  function positionPopover() {
    if (!popover || popover.hidden || !activeTrigger) return;
    if (!document.body.contains(activeTrigger)) {
      closePopover(false);
      return;
    }
    const r = activeTrigger.getBoundingClientRect();
    const vw = window.innerWidth;
    const vh = window.innerHeight;
    if (r.bottom < -40 || r.top > vh + 40) {
      closePopover(false);
      return;
    }
    const pad = 12;
    const pw = popover.offsetWidth || Math.min(360, vw - 24);
    const ph = popover.offsetHeight || 200;
    let left = r.left + (r.width / 2) - (pw / 2);
    left = Math.max(pad, Math.min(left, vw - pw - pad));
    let top = r.bottom + 8;
    if (top + ph > vh - pad && r.top - ph - 8 >= pad) {
      top = r.top - ph - 8;
    } else if (top + ph > vh - pad) {
      top = Math.max(pad, vh - ph - pad);
    }
    popover.style.left = Math.round(left) + 'px';
    popover.style.top = Math.round(top) + 'px';
  }

  function closePopover(restoreFocus) {
    if (!popover || popover.hidden) return;
    popover.hidden = true;
    const prev = activeTrigger;
    activeTrigger = null;
    if (prev) {
      prev.setAttribute('aria-expanded', 'false');
      if (restoreFocus && document.body.contains(prev)) prev.focus();
    }
  }

  function openPopover(trigger) {
    const id = trigger.getAttribute('data-gloss');
    const entry = BY_ID[id];
    if (!entry) return;
    if (activeTrigger === trigger && popover && !popover.hidden) {
      closePopover(false);
      return;
    }
    if (activeTrigger && activeTrigger !== trigger) {
      activeTrigger.setAttribute('aria-expanded', 'false');
    }
    const pop = ensurePopover();
    pop.setAttribute('aria-label', entry.term + ' definition');
    pop.querySelector('.gp-cat').textContent = entry.category;
    pop.querySelector('#gloss-pop-title').textContent = entry.term;
    pop.querySelector('.gp-short').textContent = entry.short;
    const detailEl = pop.querySelector('.gp-detail');
    detailEl.textContent = entry.detail || '';
    detailEl.hidden = !entry.detail;

    const linksEl = pop.querySelector('.gp-links');
    linksEl.replaceChildren();
    const base = resolveBase();
    const glossLink = document.createElement('a');
    glossLink.href = base + 'glossary.html#' + encodeURIComponent(entry.id);
    glossLink.textContent = 'Full glossary entry \u2192';
    linksEl.appendChild(glossLink);

    if (entry.method) {
      const onMethods = /(?:^|\/)methods\.html$/i.test(location.pathname);
      const enclosingSection = trigger.closest('section[id]');
      const alreadyHere = onMethods && enclosingSection && enclosingSection.id === entry.method;
      if (!alreadyHere) {
        const methLink = document.createElement('a');
        methLink.href = onMethods ? ('#' + entry.method) : (base + 'methods.html#' + entry.method);
        methLink.textContent = 'See how it works \u2192';
        if (onMethods) {
          methLink.addEventListener('click', function () { closePopover(false); });
        }
        linksEl.appendChild(methLink);
      }
    }

    activeTrigger = trigger;
    trigger.setAttribute('aria-expanded', 'true');
    trigger.setAttribute('aria-controls', 'gloss-popover');
    pop.hidden = false;
    positionPopover();
  }

  function annotateTextNode(node, activeIds) {
    const text = node.nodeValue;
    if (!text || text.trim().length < 2) return;
    let cursor = 0;
    let frag = null;
    while (cursor < text.length) {
      const hit = findNextMatch(text, cursor, activeIds);
      if (!hit) break;
      if (!frag) frag = document.createDocumentFragment();
      if (hit.index > cursor) {
        frag.appendChild(document.createTextNode(text.slice(cursor, hit.index)));
      }
      const btn = document.createElement('button');
      btn.type = 'button';
      btn.className = 'gloss-term';
      btn.setAttribute('data-gloss', hit.id);
      btn.setAttribute('aria-expanded', 'false');
      btn.textContent = hit.text;
      activeIds.add(hit.id);
      cursor = hit.index + hit.length;
      if (cursor < text.length && /^[.,;:!?)\]]/.test(text[cursor])) {
        const wrap = document.createElement('span');
        wrap.className = 'gloss-wrap';
        wrap.appendChild(btn);
        wrap.appendChild(document.createTextNode(text[cursor]));
        frag.appendChild(wrap);
        cursor += 1;
      } else {
        frag.appendChild(btn);
      }
    }
    if (frag) {
      if (cursor < text.length) frag.appendChild(document.createTextNode(text.slice(cursor)));
      node.parentNode.replaceChild(frag, node);
    }
  }

  let observer = null;
  let timer = null;

  function annotatePage() {
    if (document.body.hasAttribute('data-glossary-page') || /(?:^|\/)glossary\.html$/i.test(location.pathname)) {
      return;
    }
    if (activeTrigger && !document.body.contains(activeTrigger)) {
      closePopover(false);
    }
    if (observer) observer.disconnect();
    try {
      const activeIds = new Set();
      document.querySelectorAll('button.gloss-term[data-gloss]').forEach(function (btn) {
        activeIds.add(btn.getAttribute('data-gloss'));
      });
      if (activeIds.size >= GLOSSARY.length) return;

      const containers = document.querySelectorAll(CONTAINER_SELECTOR);
      for (const el of containers) {
        if (el.closest(EXCLUDED_SELECTOR)) continue;
        const walker = document.createTreeWalker(el, NodeFilter.SHOW_TEXT, {
          acceptNode: function (n) {
            if (!n.nodeValue || n.nodeValue.trim().length < 2) return NodeFilter.FILTER_REJECT;
            const p = n.parentElement;
            if (!p || p.closest(EXCLUDED_SELECTOR)) return NodeFilter.FILTER_REJECT;
            return NodeFilter.FILTER_ACCEPT;
          }
        });
        const nodes = [];
        let cur;
        while ((cur = walker.nextNode())) nodes.push(cur);
        for (const tn of nodes) {
          annotateTextNode(tn, activeIds);
          if (activeIds.size >= GLOSSARY.length) break;
        }
        if (activeIds.size >= GLOSSARY.length) break;
      }
    } finally {
      if (observer) observer.observe(document.body, { childList: true, subtree: true });
    }
  }

  function scheduleAnnotate() {
    if (timer) return;
    timer = setTimeout(function () {
      timer = null;
      annotatePage();
    }, 60);
  }

  function init() {
    if (document.body.hasAttribute('data-glossary-page') || /(?:^|\/)glossary\.html$/i.test(location.pathname)) {
      return;
    }
    injectStyles();
    annotatePage();

    document.addEventListener('click', function (e) {
      const termBtn = e.target.closest && e.target.closest('button.gloss-term');
      if (termBtn) {
        e.preventDefault();
        openPopover(termBtn);
        return;
      }
      if (popover && !popover.hidden && !popover.contains(e.target)) {
        closePopover(false);
      }
    });

    document.addEventListener('keydown', function (e) {
      if (e.key === 'Escape' && popover && !popover.hidden) {
        e.preventDefault();
        closePopover(true);
      }
    });

    window.addEventListener('resize', positionPopover, { passive: true });
    window.addEventListener('scroll', positionPopover, { passive: true });

    if (typeof MutationObserver === 'function') {
      observer = new MutationObserver(function (mutations) {
        for (const m of mutations) {
          if (popover && (m.target === popover || popover.contains(m.target))) continue;
          const el = m.target && m.target.nodeType === 1 ? m.target : (m.target && m.target.parentElement);
          if (el && el.closest && el.closest(EXCLUDED_SELECTOR)) continue;
          if ((m.addedNodes && m.addedNodes.length) || (m.removedNodes && m.removedNodes.length)) {
            scheduleAnnotate();
            return;
          }
        }
      });
      observer.observe(document.body, { childList: true, subtree: true });
    }
  }

  if (document.readyState === 'loading') {
    document.addEventListener('DOMContentLoaded', init);
  } else {
    init();
  }
})();
