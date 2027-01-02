// Plain explanations of astronomy and statistics terms, shown inline where each term first appears.
// Generated from python/visuals/glossary.json + glossary_src.js by methods.py. Loaded by every page of the site.
(function () {
  'use strict';

  const GLOSSARY = __GLOSSARY_DATA__;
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
