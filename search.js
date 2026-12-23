/* Open Ultrasound Lab: client-side search. No dependencies. Index: search-index.json (built by build_site.py). */
(function () {
  'use strict';
  var me = document.currentScript, ROOT = (me && me.getAttribute('data-root')) || '';
  var TYPES = { mod: 'Module', sec: 'Section', demo: 'Demo', eq: 'Equation', rule: 'Rule', cheat: 'Cheat sheet', iv: 'Interview', chk: 'Self-check', gl: 'Glossary', xp: 'Explorer', es: 'Essentials' };
  var BASE = { mod: 1.3, sec: 1.2, demo: 1.1, eq: 0.6, rule: 0.62, cheat: 0.62, iv: 0.55, chk: 0.5, gl: 1.05, xp: 1.1, es: 1 };   /* weight of each kind of result */
  var GREEK = { 'α': 'alpha', 'β': 'beta', 'γ': 'gamma', 'δ': 'delta', 'ε': 'epsilon', 'ζ': 'zeta', 'η': 'eta', 'θ': 'theta', 'κ': 'kappa', 'λ': 'lambda', 'μ': 'mu', 'ν': 'nu',
    'ξ': 'xi', 'π': 'pi', 'ρ': 'rho', 'σ': 'sigma', 'ς': 'sigma', 'τ': 'tau', 'φ': 'phi', 'χ': 'chi', 'ψ': 'psi', 'ω': 'omega', 'Δ': 'delta', 'Γ': 'gamma', 'Σ': 'sigma', 'Ω': 'omega',
    'Φ': 'phi', 'Ψ': 'psi', 'Λ': 'lambda', 'Θ': 'theta', 'ϑ': 'theta', 'ϕ': 'phi', 'ϵ': 'epsilon', '×': 'x', '−': '-', '–': '-', '’': "'" };
  var data = null, loading = null, failed = false, items = [], active = -1, box = null, input = null, timer = 0;

  /* Greek letters become their Latin names; accents are stripped; case is folded. */
  function norm(s) {
    var out = '';
    for (var i = 0; i < s.length; i++) {
      var c = s.charAt(i), g = GREEK[c];
      if (g) { out += g; continue; }
      var d = c.normalize ? c.normalize('NFD').replace(/[̀-ͯ]/g, '') : c;
      out += d.toLowerCase();
    }
    return out;
  }
  /* normalised string plus a map from each normalised char back to the original index (for highlighting) */
  function normMap(s) {
    var out = '', map = [];
    for (var i = 0; i < s.length; i++) {
      var n = norm(s.charAt(i));
      for (var k = 0; k < n.length; k++) { out += n.charAt(k); map.push(i); }
    }
    return { s: out, map: map };
  }
  function esc(s) { return s.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;'); }

  function load() {
    if (data || loading) return loading;
    loading = fetch(ROOT + 'search-index.json').then(function (r) { if (!r.ok) throw new Error(r.status); return r.json(); }).then(function (j) {
      data = j;
    }).catch(function () { failed = true; });
    return loading;
  }

  /* Word search shared by Open Ultrasound Lab and Essentials. (c) 2026 M. Nguyen. Site design: all rights reserved.
     Any word order; plurals and word endings; common synonyms; small typing errors; best match first. */
  function oulEngine(docs, norm) {
    /* docs: [{ t: title text, x: extra text, k: weight }] */
    var STOP = {}, SYN = {}, V = {}, memo = {}, N = docs.length || 1;
    'a an the of in on at to for from by with and or is are was be do does did how what why when where which who can could should i my me it its this that these those as vs versus between about into than then use using explain meaning mean definition define work works go get ultrasound'.split(' ').forEach(function (w) { STOP[w] = 1; });
    function stem(w) {
      if (/\d/.test(w)) return w.replace(/^0+(?=\d)/, '');
      if (w.length > 4 && /ies$/.test(w)) w = w.slice(0, -3) + 'y';
      else if (w.length > 4 && /(ch|sh|x|ss)es$/.test(w)) w = w.slice(0, -2);
      else if (w.length > 3 && /s$/.test(w) && !/(ss|us|is|as)$/.test(w)) w = w.slice(0, -1);
      if (w.length > 5 && /ing$/.test(w)) w = w.slice(0, -3); else if (w.length > 4 && /ed$/.test(w)) w = w.slice(0, -2); else if (w.length > 5 && /er$/.test(w)) w = w.slice(0, -2);
      if (w.length > 3 && /([bdgmnprt])\1$/.test(w)) w = w.slice(0, -1);
      return w.length > 3 ? w.replace(/e$/, '') : w;
    }
    ['gray grey grayscale', 'color colour', 'probe transducer', 'speed velocity', 'pitch frequency', 'picture image', 'attenuation fading fade loss', 'stiffness elasticity elastography hardness', 'bubble microbubble contrast', 'blood flow',
     'ai learning neural network', 'narrowing stenosis', 'clot thrombosis dvt', 'baby fetal fetus pregnancy', 'security cybersecurity hacker', 'fda clearance regulatory', 'sharpness resolution', 'heating heat thermal warming', 'steer steering', 'echo reflection',
     'speckle grain texture', 'penetration depth deep', 'calibration calibrate', 'privacy anonymize anonymous deidentification', 'storage archive pacs', 'tomography ust', 'matlab octave script'].forEach(function (g) { g = g.split(' ').map(stem); g.forEach(function (w) { SYN[w] = (SYN[w] || []).concat(g.filter(function (z) { return z !== w; })); }); });
    var PHR = [['frame rate', 'pictures per second'], ['pulses per second', 'prf'], ['sound speed', 'speed of sound'], ['time gain compensation', 'tgc'], ['mechanical index', 'mi'], ['thermal index', 'ti'], ['shear wave', 'swe'], ['ultrasound localization microscopy', 'ulm'], ['super resolution', 'ulm'],
      ['contrast enhanced ultrasound', 'ceus'], ['quantitative ultrasound', 'qus'], ['ejection fraction', 'ef'], ['minimum variance', 'capon'], ['delay and sum', 'das'], ['point spread function', 'psf'], ['singular value decomposition', 'svd'], ['high intensity focused ultrasound', 'hifu'], ['side lobe', 'sidelobe'], ['plane wave', 'planewave'], ['gray map', 'grayscale display'], ['how deep', 'penetration depth'], ['cutoff', 'cut off'], ['cutoffs', 'cut off']];
    function words(s) { return s.match(/[a-z0-9]+(?:\.[0-9]+)*/g) || []; }
    docs.forEach(function (d, i) {
      var w = words(d.t), seen = {}; d.n = w.length || 1;
      w.forEach(function (z, p) { var s = stem(z); if (!seen[s]) { seen[s] = 1; (V[s] = V[s] || { a: [], f: z }).a.push(i, 1, p); } });
      words(d.x || '').forEach(function (z) { var s = stem(z); if (!seen[s]) { seen[s] = 1; (V[s] = V[s] || { a: [], f: z }).a.push(i, 0.5, 99); } });
    });
    var keys = Object.keys(V);
    function near(a, b, m) {   /* edit distance with swapped letters, stopped at m */
      if (Math.abs(a.length - b.length) > m) return 9;
      var p2, p = [], c, i, j; for (j = 0; j <= b.length; j++) p[j] = j;
      for (i = 1; i <= a.length; i++) { c = [i]; var lo = i; for (j = 1; j <= b.length; j++) { var k = a.charAt(i - 1) === b.charAt(j - 1) ? 0 : 1; c[j] = Math.min(p[j] + 1, c[j - 1] + 1, p[j - 1] + k); if (i > 1 && j > 1 && a.charAt(i - 1) === b.charAt(j - 2) && a.charAt(i - 2) === b.charAt(j - 1)) c[j] = Math.min(c[j], p2[j - 2] + 1); if (c[j] < lo) lo = c[j]; } if (lo > m) return 9; p2 = p; p = c; }
      return p[b.length];
    }
    function expand(q) {   /* query word -> [[index word, how good], ...] */
      if (memo[q]) return memo[q];
      var s = stem(q), out = [], got = {};
      function add(k, w) { if (V[k] && !(got[k] >= w)) { got[k] = w; } }
      add(s, 1);
      if (q.length > 2) keys.forEach(function (k) { if (k !== s && k.length > s.length && k.lastIndexOf(s, 0) === 0) add(k, s.length > 3 ? 0.6 + 0.3 * s.length / k.length : 0.45); else if (k !== s && k.length > 4 && s.lastIndexOf(k, 0) === 0 && s.length - k.length < 4) add(k, 0.6); else if (s.length > 4 && k.indexOf(s) > 0) add(k, 0.5); });
      (SYN[s] || []).forEach(function (k) { add(k, 0.62); });
      if (!Object.keys(got).length && s.length > 3 && !/\d/.test(s)) { var m = s.length > 6 ? 2 : 1, best = 9, L = []; keys.forEach(function (k) { if (/\d/.test(k)) return; var d = near(s, k, m); if (d < best) { best = d; L = [k]; } else if (d === best && d < 9) L.push(k); }); L.forEach(function (k) { add(k, 0.7 - 0.12 * best); }); }
      Object.keys(got).forEach(function (k) { out.push([k, got[k]]); });
      return (memo[q] = out);
    }
    function once(text, scale, hits) {
      var T = words(text), U = T.filter(function (w) { return !STOP[w]; }), seen = {}; if (U.length) T = U;
      T = T.filter(function (w) { var s = stem(w); if (seen[s]) return false; seen[s] = 1; return true; });
      if (!T.length) return;
      var S = {}, tot = 0;
      T.forEach(function (w, ti) {
        var b = {}, df = 0;
        expand(w).forEach(function (e) { var a = V[e[0]].a; for (var i = 0; i < a.length; i += 3) { var v = e[1] * a[i + 1], o = b[a[i]]; if (!o || v > o[0]) { if (!o && e[1] >= 0.9) df++; b[a[i]] = [v, a[i + 2], V[e[0]].f]; } } });
        var idf = Math.log(1 + N / (df + 1)); tot += idf;
        Object.keys(b).forEach(function (i) { var d = (S[i] = S[i] || { s: 0, c: 0, p: [], w: [], n: 0 }); d.s += idf * b[i][0]; d.c += idf; d.w.push(b[i][2]); if (b[i][1] < 99) { d.p.push(b[i][1]); d.n++; } });
      });
      var ph = T.join(' ');
      Object.keys(S).forEach(function (i) {
        var d = S[i], D = docs[i], cov = d.c / tot, r = d.s / tot;
        r *= 0.25 + 0.75 * cov * cov;                                   /* entries with more of the words win */
        r *= 1 + 0.35 * d.n / T.length * Math.min(1, 2.5 * d.n / D.n);  /* short titles made of these words win */
        if (d.p.length > 1) { var a = Math.min.apply(0, d.p), z = Math.max.apply(0, d.p); r *= 1 + 0.25 * d.p.length / (z - a + 1); }   /* words close together, in any order */
        if (d.p.length && Math.min.apply(0, d.p) < 3) r *= 1.05;
        if (T.length > 1 && D.t.indexOf(ph) >= 0) r *= 1.12;
        r *= (D.k || 1) * scale;
        if (!hits[i] || hits[i].sc < r) hits[i] = { i: +i, sc: r, cov: cov, w: d.w };
      });
    }
    return function (query) {
      var q = norm(query).replace(/[^a-z0-9.]+/g, ' ').trim(), H = {}; if (!q) return [];
      once(q, 1, H);
      PHR.forEach(function (p) { [[0, 1], [1, 0]].forEach(function (z) { var a = p[z[0]].split(' '), Q = q.split(' '), S = Q.map(stem); if (a.every(function (w) { return S.indexOf(stem(w)) >= 0; })) { var A = a.map(stem); once(Q.filter(function (w) { return A.indexOf(stem(w)) < 0; }).concat(p[z[1]]).join(' '), 0.93, H); } }); });
      var L = Object.keys(H).map(function (i) { return H[i]; }).sort(function (a, b) { return b.sc - a.sc || a.i - b.i; });
      var full = L.some(function (h) { return h.cov > 0.99; }), top = L.length ? L[0].sc : 0;
      L = L.filter(function (h) { return h.sc > top * 0.22 && (!full || h.cov > 0.6); });
      L.full = full; return L;
    };
  }

  function search(q) {
    if (!data.run) {
      data.run = oulEngine(data.e.map(function (e) {
        var t = e[1], x = e[4] || '', c;   /* title words count most: a module's introduction and a glossary definition are extra text */
        if (e[0] === 'mod' && (c = t.indexOf(' — ')) > 0) { x = t.slice(c); t = t.slice(0, c); }
        else if (e[0] === 'gl' && (c = t.indexOf('. ')) > 0) { x = t.slice(c); t = t.slice(0, c); }
        else if (e[0] !== 'mod' && data.mods[e[2]]) x += ' ' + data.mods[e[2]][0];
        return { t: norm(t), x: norm(x), k: (BASE[e[0]] || 0.6) * (e[0] === 'sec' && /Go deeper|Cheat sheet|Figures from the literature|Self-check|Check yourself|Visual summary|How experts think|MATLAB lab|Interview/.test(t) ? 0.35 : 1) };
      }), norm);
    }
    var hits = data.run(q), order = [], by = {};
    hits.slice(0, 120).forEach(function (h) {
      var e = data.e[h.i], n = e[2];
      if (!by[n]) { by[n] = { n: n, best: h.sc, list: [] }; order.push(by[n]); }
      if (by[n].list.length < 5) by[n].list.push({ e: e, sc: h.sc, w: h.w });
    });
    order.sort(function (a, b) { return b.best - a.best; });
    return { full: hits.full, groups: order.slice(0, 8) };
  }

  function snippet(text, terms) {
    var nm = normMap(text), first = -1, ranges = [];
    terms.forEach(function (t) {
      var from = 0, p, c = 0;
      while (c++ < 6 && (p = nm.s.indexOf(t, from)) >= 0) {
        if (first < 0 || p < first) first = p;
        ranges.push([nm.map[p], nm.map[p + t.length - 1] + 1]); from = p + t.length;
      }
    });
    var start = 0, end = text.length, W = 150;
    if (first >= 0 && text.length > W) {
      start = Math.max(0, nm.map[first] - 40); end = Math.min(text.length, start + W);
      var sp = text.indexOf(' ', start); if (start > 0 && sp >= 0 && sp < nm.map[first]) start = sp + 1;
    } else if (text.length > W) end = W;
    ranges = ranges.filter(function (r) { return r[0] >= start && r[1] <= end; }).sort(function (a, b) { return a[0] - b[0]; });
    var out = '', pos = start;
    ranges.forEach(function (r) { if (r[0] < pos) return; out += esc(text.slice(pos, r[0])) + '<mark>' + esc(text.slice(r[0], r[1])) + '</mark>'; pos = r[1]; });
    out += esc(text.slice(pos, end));
    return (start > 0 ? '… ' : '') + out + (end < text.length ? ' …' : '');
  }

  var list = document.createElement('div');
  list.id = 'os-list'; list.setAttribute('role', 'listbox'); list.setAttribute('aria-label', 'Search results'); list.hidden = true;
  function mount() { if (!list.parentNode) document.body.appendChild(list); }

  function place() {
    if (!input || list.hidden) return;
    var r = input.getBoundingClientRect(), vw = document.documentElement.clientWidth;
    var w = Math.min(Math.max(r.width, 420), vw - 16), left = Math.max(8, Math.min(r.left, vw - w - 8));
    list.style.left = left + 'px'; list.style.width = w + 'px'; list.style.top = (r.bottom + 4) + 'px';
    list.style.maxHeight = Math.max(160, window.innerHeight - r.bottom - 16) + 'px';
  }
  function setOpen(o) {
    list.hidden = !o;
    document.querySelectorAll('.os-q').forEach(function (i) { i.setAttribute('aria-expanded', o && i === input ? 'true' : 'false'); if (!o) i.removeAttribute('aria-activedescendant'); });
    if (o) place(); else active = -1;
  }
  function setActive(i) {
    var opts = list.querySelectorAll('a[role=option]');
    if (!opts.length) return;
    active = (i + opts.length) % opts.length;
    opts.forEach(function (o, k) { o.setAttribute('aria-selected', k === active ? 'true' : 'false'); });
    input.setAttribute('aria-activedescendant', opts[active].id);
    opts[active].scrollIntoView({ block: 'nearest' });
  }

  function render() {
    mount();
    var q = input.value.trim();
    box.classList.toggle('has-q', !!q);
    if (!q) { setOpen(false); return; }
    if (failed) { list.innerHTML = '<div class="os-none">Search index unavailable (serve the site over http, not file://).</div>'; setOpen(true); return; }
    if (!data) { list.innerHTML = '<div class="os-none">Loading index…</div>'; setOpen(true); return; }
    var res = search(q), html = '', id = 0;
    res.groups.forEach(function (g) {
      var m = data.mods[g.n], nn = /^\d+$/.test(String(g.n)) ? ('0' + g.n).slice(-2) : String(g.n).slice(0, 2) === 'e-' ? 'ES' : 'EX';
      html += '<div class="os-grp" role="presentation"><b>' + nn + '</b>' + esc(m[0]) + '</div>';
      g.list.forEach(function (h) {
        var e = h.e, href = ROOT + m[1] + (e[3] ? '#' + e[3] : '');
        html += '<a role="option" id="os-opt-' + (id++) + '" aria-selected="false" tabindex="-1" href="' + esc(href) + '"><span class="os-t t-' + e[0] + '">' + TYPES[e[0]] +
          '</span><span class="os-s">' + snippet(e[1], h.w) + '</span></a>';
      });
    });
    if (html && !res.full) html = '<div class="os-none">No single entry has all these words. Closest first:</div>' + html;
    if (!html) html = '<div class="os-none">No results for “' + esc(q) + '”.</div>';
    list.innerHTML = html;
    setOpen(true);
    if (id) setActive(0);
  }

  function activate(inp) { input = inp; box = inp.closest('.os-box'); }
  function init(inp) {
    inp.addEventListener('focus', function () { activate(inp); load().then(function () { if (input === inp) render(); }); if (inp.value.trim()) render(); });
    inp.addEventListener('input', function () { activate(inp); render(); if (!data) load().then(function () { if (input === inp) render(); }); });
    inp.addEventListener('keydown', function (ev) {
      var k = ev.key;
      if (k === 'ArrowDown' || k === 'ArrowUp') {
        if (list.hidden && inp.value.trim()) render();
        if (!list.hidden) { ev.preventDefault(); setActive(active + (k === 'ArrowDown' ? 1 : -1)); }
      } else if (k === 'Enter') {
        var a = list.querySelectorAll('a[role=option]')[active < 0 ? 0 : active];
        if (!list.hidden && a) { ev.preventDefault(); location.href = a.href; }
      } else if (k === 'Escape') {
        if (!list.hidden) { ev.preventDefault(); setOpen(false); } else if (inp.value) inp.value = ''; else inp.blur();
      }
    });
    inp.addEventListener('blur', function () { clearTimeout(timer); timer = setTimeout(function () { if (document.activeElement !== inp && !list.contains(document.activeElement)) setOpen(false); }, 120); });
  }
  function ready() {
    var inputs = document.querySelectorAll('.os-q');
    if (!inputs.length) return;
    inputs.forEach(init);
    list.addEventListener('mousedown', function (e) { e.preventDefault(); });
    window.addEventListener('resize', place);
    window.addEventListener('scroll', place, { passive: true });
    document.addEventListener('keydown', function (e) {
      if (e.key !== '/' || e.ctrlKey || e.metaKey || e.altKey) return;
      var t = e.target, tag = t && t.tagName;
      if (tag === 'INPUT' || tag === 'TEXTAREA' || tag === 'SELECT' || (t && t.isContentEditable)) return;
      var vis = Array.prototype.filter.call(document.querySelectorAll('.os-q'), function (i) { return i.offsetParent !== null; });
      if (!vis.length) return;
      e.preventDefault(); vis[0].focus(); vis[0].select();
    });
    document.addEventListener('click', function (e) { if (!list.hidden && !list.contains(e.target) && !e.target.closest('.os-box')) setOpen(false); });
  }
  /* arriving on a #anchor that is a closed <details> (interview / self-check question): open it */
  function openTarget() {
    var id = decodeURIComponent((location.hash || '').slice(1)), el = id && document.getElementById(id);
    if (el && el.tagName === 'DETAILS') { el.open = true; el.scrollIntoView(); }
  }
  window.addEventListener('hashchange', openTarget);
  window.addEventListener('load', openTarget);
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', ready); else ready();
})();
