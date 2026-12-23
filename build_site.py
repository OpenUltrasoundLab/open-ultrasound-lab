#!/usr/bin/env python3
"""Build the public static site for Open Ultrasound Lab into public/.

Usage: python3 build_site.py            -> public/ with MathJax from the jsDelivr CDN (for GitHub Pages)
       python3 build_site.py --local    -> same, but MathJax served from public/vendor/ (offline testing)

Reads at build time: shell.html, m1.html ... m33.html, rail1-5.html (short nav titles), home1-5.html
(part ledes, card subtitles), matlab/*.m, python/*.py, AUDIT_*.md (private) or audit_summary.json, errata.json, CITATION.cff, site.config.json and
the output of build_sheet.py. Never edits any of those. Re-run after any module edit.

Layout of public/:
  index.html                      landing (parts map, learning paths, citation)
  modules/NN-slug/index.html      one page per module
  interview/index.html            every module's interview questions
  formula-sheet/index.html        build_sheet.py output
  about.html disclaimer.html errata.html cite.html contribute.html
  matlab/*.m  python/*.py  CITATION.cff  .nojekyll  (vendor/ only with --local)
"""
import os, re, sys, json, shutil, html, posixpath, pathlib, subprocess, unicodedata

root = pathlib.Path(__file__).resolve().parent
PUB = root / 'public'
LOCAL = '--local' in sys.argv
MJ_FILE = 'mathjax-tex-svg-3.2.2.js'
MJ_CDN = 'https://cdn.jsdelivr.net/npm/mathjax@3.2.2/es5/tex-svg.js'

# ---------------------------------------------------------------- config
CFG = json.loads((root / 'site.config.json').read_text(encoding="utf-8"))
def cfg_expand(s):
    for _ in range(3):
        for k, v in CFG.items():
            if isinstance(v, str):
                s = s.replace('{{' + k + '}}', v)
    return s
for k in list(CFG):
    if isinstance(CFG[k], str):
        CFG[k] = cfg_expand(CFG[k])
VERSION, DATE = CFG['VERSION'], CFG['DATE']
HAS_DOI = bool(CFG.get('DOI')) and '0000000' not in CFG['DOI']   # placeholder DOI = cite by URL until Zenodo mints one
ARCH = f"Zenodo. https://doi.org/{CFG['DOI']}" if HAS_DOI else CFG['COURSE_URL']
REPO, AUTHOR = CFG['REPO_URL'], CFG['AUTHOR_URL']

# ---------------------------------------------------------------- course structure
PARTS = [  # (roman, name, first, last)
    ('I', 'Math & signal foundations', 1, 7),
    ('II', 'Ultrasound signal processing & estimation', 8, 14),
    ('III', 'Physics & hardware', 15, 22),
    ('IV', 'Image formation & quality', 23, 27),
    ('V', 'Imaging modes & capstones', 28, 33),
    ('VI', 'Systems & practice', 34, 38),
    ('VII', 'Therapy, brain, tomography & AI', 39, 45),
]
def part_of(n):
    return next(i + 1 for i, p in enumerate(PARTS) if p[2] <= n <= p[3])

PATHS = [
    ('ulm', 'Ultrasound localization microscopy',
     'From phasors and SVD clutter filtering (with matched-filter detection and ultrafast Doppler) to microbubble detection, localization, tracking and resolution metrics, and finally functional ULM in the brain.',
     [1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 12, 23, 25, 26, 28, 29, 31, 42]),
    ('sos', 'Sound speed and aberration',
     'Delay estimation, coherence, inverse problems and optimization, then k-space and the two capstones, the skull as the hard aberrator, and finally ultrasound tomography.',
     [1, 2, 3, 4, 5, 6, 7, 8, 11, 12, 13, 14, 23, 24, 25, 32, 33, 41, 43]),
    ('hw', 'Transducer and hardware engineer',
     'The signal basics (including IQ and matched filtering), then wave physics, piezoelectrics, stacks, CMUT/PMUT, arrays, front ends, characterization, acoustic output and the beam patterns the hardware makes, and finally the 510(k) test plan.',
     [1, 2, 3, 4, 8, 10] + list(range(15, 24)) + [36]),
    ('vol', '3D/4D imaging with 2D arrays',
     'How a matrix probe is built, wired and beamformed, what a volume costs in lines and volume rate, how unfocused waves and row-column arrays trade quality for speed, and how the volume reaches the display.',
     [17, 19, 20, 23, 34, 35],
     [('17.15', 'matrix probe build'), ('19.4', 'sparse and 2D grating lobes'), ('19.5', 'micro-beamforming'), ('19.6', 'row-column arrays'), ('20.6', 'where the beamformer lives'),
      ('23.8', 'volume rate, multiline, unfocused waves'), ('explorers/rtb/index.html', 'RTB explorer'), ('34.6', 'scan conversion'), ('35.7', 'voxels, MPR and rendering'), ('37.5', 'volumes in DICOM'), ('42.7', 'whole-brain 3D')]),
    ('ai', 'AI in ultrasound',
     'From matrices, covariance and estimation to optimization, beam patterns, adaptive beamforming and image-quality metrics, then learned image formation, and finally how an AI function is stored, validated, audited for bias, regulated and monitored.',
     [5, 7, 12, 13, 14, 23, 25, 26, 35, 36, 37, 44, 45]),
    ('ther', 'Therapeutic and transcranial ultrasound',
     'Wave physics and shocks, acoustic output and bioeffects, bubbles, then focused heating, cavitation therapies, the skull and the brain.',
     [15, 16, 19, 21, 22, 28, 39, 40, 41, 42]),
    ('prod', 'From prototype to product',
     'What a device must show and store: acoustic output, the display chain, clearance, DICOM, cybersecurity and the evidence for an AI function.',
     [21, 22, 34, 36, 37, 38, 45]),
    ('int', 'Interview preparation',
     'Every module’s interview and qualifying-exam questions with model answers, on one page, grouped by module.',
     None),
]


def esc(s):
    return html.escape(s, quote=False)


def attr(s):
    return html.escape(s, quote=True)


def slugify(t):
    t = unicodedata.normalize('NFKD', t).encode('ascii', 'ignore').decode()
    t = t.lower().replace('&', ' and ')
    words = re.findall(r'[a-z0-9]+', t)
    out = ''
    for w in words:
        if len(out) + len(w) + 1 > 60:
            break
        out = (out + '-' + w) if out else w
    return out


def plain(s):
    """HTML fragment -> plain one-line text (TeX delimiters dropped)."""
    s = re.sub(r'<[^>]+>', '', s)
    s = html.unescape(s)
    s = s.replace('\\(', '').replace('\\)', '')
    return re.sub(r'\s+', ' ', s).strip()


def clip(s, n=158):
    if len(s) <= n:
        return s
    s = s[:n].rsplit(' ', 1)[0].rstrip(',;:')
    return s + '…'


def balanced(s, start, tag):
    depth = 0
    for m in re.finditer(r'<%s\b|</%s>' % (tag, tag), s[start:]):
        depth += 1 if not m.group(0).startswith('</') else -1
        if depth == 0:
            return start + m.end()
    raise ValueError('unbalanced <%s> at %d' % (tag, start))


# ---------------------------------------------------------------- read modules
short = {}
for k in range(1, 8):
    f = root / f'rail{k}.html'
    if f.exists():
        for m in re.finditer(r'data-view="m(\d+)"><span class="num">\d+</span><span class="t">(.*?)</span>', f.read_text(encoding="utf-8")):
            short[int(m.group(1))] = html.unescape(m.group(2))
subs, part_lede = {}, {}
for k in range(1, 8):
    f = root / f'home{k}.html'
    if not f.exists():
        continue
    t = f.read_text(encoding="utf-8")
    for m in re.finditer(r'<p class="sub">(.*?)</p>.*?href="#m(\d+)"', t, re.S):
        subs[int(m.group(2))] = html.unescape(m.group(1))
    m = re.search(r'<p class="lede">(.*?)</p>', t, re.S)
    if m:
        part_lede[k] = plain(m.group(1))

MODS = {}
SKIP_MODS = {int(x) for x in os.environ.get('OUL_SKIP_MODS', '').split(',') if x.strip()}   # e.g. OUL_SKIP_MODS=43 while a module is unfinished
for n in range(1, 46):
    f = root / f'm{n}.html'
    if not f.exists() or n in SKIP_MODS:
        continue
    s = f.read_text(encoding="utf-8")
    title = html.unescape(re.search(r'data-title="([^"]*)"', s).group(1))
    lede_m = re.search(r'<p class="lede">(.*?)</p>', s, re.S)
    MODS[n] = dict(n=n, src=s, title=title, short=short.get(n, title), sub=subs.get(n, ''),
                   lede=plain(lede_m.group(1)) if lede_m else '', slug=f'{n:02d}-{slugify(title)}')
    MODS[n]['url'] = f"modules/{MODS[n]['slug']}/index.html"
if not MODS:
    sys.exit('no module files found')


# ---------------------------------------------------------------- link rewriting
def rel(target, from_dir):
    """target and from_dir are paths relative to public/; returns a relative URL."""
    r = posixpath.relpath(target, from_dir or '.')
    return r


def rewrite_links(t, from_dir, cur):
    """Rewrite <a href> in a module fragment. cur = module number whose content this is (for #home etc.);
    from_dir = directory of the output page relative to public/. Page of module `cur` is 'self' only
    when from_dir equals that module's directory."""
    self_dir = posixpath.dirname(MODS[cur]['url'])
    stats = {'n': 0}

    def modhref(n, frag=''):
        if n not in MODS:
            return None
        if posixpath.dirname(MODS[n]['url']) == from_dir:
            return frag or '#top'
        return rel(MODS[n]['url'], from_dir) + frag

    def fix_tag(m):
        tag, inner = m.group(1), m.group(2)
        hm = re.search(r'\bhref="([^"]*)"', tag)
        if not hm:
            return m.group(0)
        h = hm.group(1)
        new = None
        if h == '#home':
            new = rel('index.html', from_dir) + f'#part-{part_of(cur)}'
        elif re.fullmatch(r'#m\d+', h):
            new = modhref(int(h[2:]))
        elif re.fullmatch(r'#m\d+-[\w-]+', h):
            n = int(re.match(r'#m(\d+)', h).group(1))
            new = modhref(n, h)
        elif re.fullmatch(r'\{\{XP:[a-z0-9-]+\}\}', h) and h[5:-2] in {x['slug'] for x in EXPLORERS}:
            new = rel(f'explorers/{h[5:-2]}/index.html', from_dir)
        elif h.startswith('{{PART'):
            pm = re.match(r'\{\{PART(\d)_URL\}\}(#.*)?$', h)
            txt = plain(inner)
            mm = re.search(r'\bModules? (\d{1,2})\b', txt) or re.match(r'^(?:←\s*)?Part [IVX]+ · (\d{1,2})\b', txt)
            frag = pm.group(2) or '' if pm else ''
            if not mm:   # 17 Dec 2026 (F1): link text without "Module NN" (compacted Builds-on item, "Section 36.12"): take the module from the fragment
                mm = re.match(r'#m(\d{1,2})-', frag)
            if mm and int(mm.group(1)) in MODS:
                n = int(mm.group(1))
                new = modhref(n, frag if frag.startswith(f'#m{n}-') else '')
            elif pm:
                new = rel('index.html', from_dir) + f'#part-{pm.group(1)}'
        if new is None:
            return m.group(0)
        stats['n'] += 1
        tag = tag.replace(hm.group(0), f'href="{new}"')
        tag = re.sub(r'\s+target="_blank"', '', tag)
        tag = re.sub(r'\s+rel="noopener"', '', tag)
        return tag + inner

    t = re.sub(r'(<a\b[^>]*>)(.*?)(?=</a>)', fix_tag, t, flags=re.S)
    return t, stats['n']


def inline_code(t):
    def rep(m):
        p = root / m.group(1)
        src = p.read_text(encoding="utf-8") if p.exists() else f'% MISSING FILE: {m.group(1)}'
        return f'<code data-file="{m.group(1)}">' + esc(src.rstrip() + '\n') + '</code>'
    return re.sub(r'<code data-file="([^"]+)">\s*</code>', rep, t)


# ---------------------------------------------------------------- shared chrome
shell = (root / 'shell.html').read_text(encoding="utf-8")
HEAD_CSS = shell[shell.index('<link'):shell.index('</style>') + len('</style>')]
MJ_CFG = re.search(r'<script>\s*window\.MathJax = .*?</script>', shell, re.S).group(0)


def mj_tag(depth):
    if LOCAL:
        return f'<script async src="{"../" * depth}vendor/{MJ_FILE}"></script>'
    return f'<script async src="{MJ_CDN}"></script>'


SITE_CSS = r'''<style>
/* ---- Open Ultrasound Lab: site chrome (added by build_site.py; tokens from the shell) ---- */
.skip { position: absolute; left: -999px; } .skip:focus { left: 12px; top: 12px; z-index: 50; background: var(--panel); padding: 6px 10px; }
.site-rail .brand { text-transform: none; font-stretch: 82%; font-size: 1.12rem; }
.site-rail .part h4 { line-height: 1.3; }
.site-rail details.part > summary { cursor: pointer; list-style: none; font: 600 0.72rem/1.3 var(--f-display); letter-spacing: 0.12em; text-transform: uppercase; color: var(--muted); padding: 2px 0; }
.site-rail details.part > summary::-webkit-details-marker { display: none; }
.site-rail details.part > summary::before { content: "\25B8\00a0"; }
.site-rail details.part[open] > summary::before { content: "\25BE\00a0"; }
.site-rail details.part nav { margin-top: 6px; }
.site-rail .quick a { display: block; padding: 3px 8px; font: 500 0.88rem/1.4 var(--f-display); text-decoration: none; border-radius: var(--radius); }
.site-rail .quick a:hover { background: var(--grid); }
.site-rail .allmods { display: none; }
.page-meta { display: flex; justify-content: flex-end; gap: 16px; max-width: 980px; font: 500 0.8rem/1.3 var(--f-display); margin: -10px 0 8px; }
.page-meta a { color: var(--muted); }
.page-meta a:hover { color: var(--accent); }
.dl-bar { font: 400 0.86rem/1.6 var(--f-display); color: var(--muted); background: var(--panel); border: 1px solid var(--rule); border-radius: var(--radius); padding: 8px 12px; margin: 10px 0; }
.dl-bar a { font-family: var(--f-mono); font-size: 0.82rem; white-space: nowrap; }
.site-foot { max-width: 980px; margin-top: 64px; padding-top: 16px; border-top: 1px solid var(--rule); font: 400 0.84rem/1.6 var(--f-display); color: var(--muted); display: flex; flex-wrap: wrap; gap: 4px 18px; }
.site-foot a { color: var(--muted); } .site-foot a:hover { color: var(--accent); }
.site-foot .ver { color: var(--ink); font-weight: 600; }
@media (max-width: 860px) {
  .site-rail details.part, .site-rail .quick, .site-rail .part h4 { display: none; }
  .site-rail .part.cur { display: contents; }
  .site-rail .brand .bt { display: none; } .site-rail .brand .mark { width: 30px; height: 26px; }
  .site-rail .allmods { display: block; white-space: nowrap; font: 600 0.82rem var(--f-display); text-decoration: none; padding: 6px 8px; }
  .page-meta { margin-top: 0; }
}
.site-rail .rmenu { display: none; }
@media (max-width: 860px) {
  .site-rail .rmenu { display: block; position: sticky; right: 0; margin-left: auto; padding-left: 6px; background: var(--paper); z-index: 2; }
  .site-rail .rmenu > summary { list-style: none; width: 44px; height: 40px; display: flex; align-items: center; justify-content: center; border-radius: 8px; cursor: pointer; color: var(--ink); }
  .site-rail .rmenu > summary::-webkit-details-marker { display: none; }
  .site-rail .rmenu > summary:hover, .site-rail .rmenu[open] > summary { background: var(--grid); }
  .site-rail .rmenu-pop { position: fixed; right: max(8px, env(safe-area-inset-right, 0px)); top: calc(env(safe-area-inset-top, 0px) + 60px); width: min(300px, calc(100vw - 24px));
    max-height: calc(100vh - 80px); overflow-y: auto; overscroll-behavior: contain; padding: 10px 10px 12px; background: var(--panel); border: 1px solid var(--rule); border-radius: 12px; box-shadow: 0 12px 28px rgba(0,0,0,.25); z-index: 60; }
  .site-rail .rmenu-pop .os-menu { margin-bottom: 4px; }
  .site-rail .rmenu-pop .mh { margin: 10px 4px 4px; font: 600 0.7rem/1.3 var(--f-display); letter-spacing: .14em; text-transform: uppercase; color: var(--muted); }
  .site-rail .mpart > summary { list-style: none; cursor: pointer; padding: 8px 4px; font: 600 0.86rem/1.3 var(--f-display); color: var(--ink); border-left: 3px solid var(--pc, var(--accent)); padding-left: 8px; margin: 2px 0; }
  .site-rail .mpart > summary::-webkit-details-marker { display: none; }
  .site-rail .mpart a, .site-rail .msite a { display: block; padding: 8px 6px 8px 12px; border-radius: 6px; color: var(--ink); text-decoration: none; font: 500 0.9rem/1.3 var(--f-display); white-space: normal; }
  .site-rail .mpart a .num { font: 600 0.76rem var(--f-mono); color: var(--muted); margin-right: 8px; }
  .site-rail .mpart a[aria-current="page"] { background: var(--accent-wash); color: var(--accent); }
  .site-rail .mpart a:hover, .site-rail .msite a:hover { background: var(--grid); }
  .site-rail .msite { display: grid; grid-template-columns: 1fr 1fr; gap: 0 4px; } .site-rail .msite a { padding-left: 6px; }
}
/* ---- standalone pages (landing, about, ...) ---- */
.top { position: sticky; top: env(safe-area-inset-top, 0px); z-index: 40; display: flex; align-items: center; gap: 6px 22px; min-height: 60px; box-sizing: border-box;
  padding: 0 max(clamp(16px, 4vw, 56px), env(safe-area-inset-right, 0px)) 0 max(clamp(16px, 4vw, 56px), env(safe-area-inset-left, 0px));
  background: color-mix(in srgb, var(--paper) 92%, transparent); -webkit-backdrop-filter: blur(8px); backdrop-filter: blur(8px); border-bottom: 1px solid var(--rule); }
.top .brand { display: flex; align-items: center; gap: 10px; font: 700 1.08rem/1.15 var(--f-display); font-stretch: 82%; color: var(--ink); text-decoration: none; margin-right: auto; white-space: nowrap; text-transform: none; letter-spacing: 0; }
.mark .mk-w { fill: none; stroke: var(--sig4); stroke-width: 1.6; } .mark .mk-w2 { opacity: .6; } .mark .mk-e { fill: var(--accent); }
.top nav.main { display: flex; align-items: center; gap: 4px 20px; font: 500 0.92rem/1.4 var(--f-display); }
.top nav.main > a, .top .more > summary { color: var(--ink); text-decoration: none; padding: 19px 0 17px; border-bottom: 2px solid transparent; cursor: pointer; }
.top nav.main > a:hover, .top .more > summary:hover { color: var(--accent); }
.top nav.main > a[aria-current="page"], .top .more > summary.cur { border-bottom-color: var(--accent); }
.top details > summary { list-style: none; } .top details > summary::-webkit-details-marker { display: none; }
.top .more { position: relative; } .top .more > summary::after { content: " \25BE"; font-size: .8em; color: var(--muted); }
.top .more-pop { position: absolute; right: 0; top: calc(100% + 6px); min-width: 12rem; display: flex; flex-direction: column; padding: 6px; background: var(--panel); border: 1px solid var(--rule); border-radius: 10px; box-shadow: 0 10px 30px rgba(0,0,0,.18); }
.top .more-pop a { color: var(--ink); text-decoration: none; padding: 9px 10px; border-radius: 6px; } .top .more-pop a:hover, .top .more-pop a[aria-current="page"] { background: var(--grid); color: var(--accent); }
.top .ico { width: 44px; height: 44px; display: none; align-items: center; justify-content: center; color: var(--ink); background: none; border: 0; border-radius: 8px; cursor: pointer; padding: 0; }
.top .ico:hover { background: var(--grid); } .top .ico:focus-visible, .top summary:focus-visible { outline: 2px solid var(--accent); outline-offset: 2px; }
.top .menu { display: none; position: static; }
.top .menu-pop { position: absolute; right: max(8px, env(safe-area-inset-right, 0px)); top: calc(100% + 4px); width: min(250px, calc(100vw - 32px)); max-height: calc(100vh - 80px); overflow-y: auto; display: flex; flex-direction: column; gap: 4px;
  padding: 6px 10px 8px; background: var(--panel); border: 1px solid var(--rule); border-radius: 12px; box-shadow: 0 12px 28px rgba(0,0,0,.25); }
.top .mgrp { display: flex; flex-direction: column; } .top .mgrp p { margin: 6px 0 0; font: 600 0.72rem/1.3 var(--f-display); letter-spacing: .14em; text-transform: uppercase; color: var(--muted); }
.top .mgrp a { color: var(--ink); text-decoration: none; font: 500 0.98rem/1.3 var(--f-display); padding: 10px 4px; border-radius: 6px; } .top .mgrp a:hover { background: var(--grid); } .top .mgrp a:last-child { border-bottom: 0; }
.top .mgrp a[aria-current="page"] { color: var(--accent); }
@media (max-width: 860px) {
  .top { flex-wrap: wrap; gap: 0 2px; padding-right: max(8px, env(safe-area-inset-right, 0px)); min-height: 56px; }
  .top nav.main { display: none; } .top .ico { display: flex; } .top .menu { display: block; }
  .top .os-top { display: none; order: 9; width: 100% !important; flex-basis: 100%; padding: 0 8px 10px 0; } .top.searching .os-top { display: block; }
}
.page { max-width: 1060px; padding: 28px clamp(16px, 4vw, 56px) 64px; }
.page .prose { max-width: 72ch; }
.page pre.cite { font: 400 0.8rem/1.55 var(--f-mono); background: var(--code-bg); border: 1px solid var(--rule); border-radius: var(--radius); padding: 12px 14px; overflow-x: auto; white-space: pre; }
.page .site-foot { max-width: none; }
.errata-entry { background: var(--panel); border: 1px solid var(--rule); border-radius: 8px; padding: 12px 16px; margin: 14px 0; }
.errata-entry h3 { margin: 0 0 4px; }
.flag-list { font-size: 0.92rem; } .flag-list li { margin: 6px 0; max-width: 80ch; }
.flag-list .where { font: 600 0.78rem var(--f-mono); color: var(--muted); }
/* landing */
.hero { padding: 36px 0 6px; max-width: 980px; }
.hero h1 { font-size: clamp(2.6rem, 8vw, 5.2rem); font-stretch: 68%; line-height: 0.95; margin: 0 0 14px; }
.hero .lede { max-width: 58ch; }
.hero .free { font: 600 1.05rem/1.4 var(--f-display); color: var(--accent); margin: 14px 0 4px; }
.hero .by { color: var(--muted); font-size: 0.95rem; margin: 2px 0 0; }
.hero .cta { display: flex; flex-wrap: wrap; gap: 10px; margin-top: 18px; }
.hero .cta a { text-decoration: none; }
.hero2 { display: block; max-width: none; padding-top: 30px; }
.hero2 h1 { font-size: clamp(2.4rem, 5vw, 3.7rem); line-height: 1; }
.hero2 .lede { font-size: 1.12rem; }
.hero2 .statline { font: 400 0.84rem/1.5 var(--f-mono); color: var(--muted); margin: 16px 0 0; }
.hero-map { min-width: 0; margin-top: 30px; } .hero2 .hero-text { max-width: 760px; } .hero-map .aperture-cap { margin: 0 0 8px; } 
.hero-map .pathbar { margin: 12px 0 0; } .hero-map .pathbar .btn { font-size: .84rem; padding: 7px 11px; } .hero-map .paths { grid-template-columns: minmax(0, 1fr); margin-top: 10px; }
.beamfig { margin: 0; background: var(--panel); border: 1px solid var(--rule); border-radius: 12px; padding: 12px 14px 12px; min-width: 0; }
.beamfig .bf-head { display: flex; justify-content: space-between; align-items: center; gap: 8px; font: 600 0.86rem/1.3 var(--f-display); margin-bottom: 4px; }
.beamfig canvas { display: block; width: 100%; touch-action: pan-y; }
.bf-ctl { display: flex; flex-direction: column; gap: 8px; margin-top: 4px; }
.bf-ctl label { display: flex; justify-content: space-between; font: 500 0.86rem/1.3 var(--f-display); }
.bf-ctl output { font-family: var(--f-mono); color: var(--accent); }
.bf-ctl input[type=range] { width: 100%; accent-color: var(--accent); }
.bf-seg { display: flex; gap: 6px; flex-wrap: wrap; }
.bf-seg button { flex: 1 1 10rem; min-height: 40px; font: 500 0.82rem/1.2 var(--f-display); color: var(--ink); background: transparent; border: 1px solid var(--rule); border-radius: 8px; cursor: pointer; padding: 6px 8px; }
.bf-seg button[aria-pressed="true"] { border-color: var(--accent); background: color-mix(in srgb, var(--accent) 14%, transparent); }
.bf-read { margin: 0; font: 400 0.8rem/1.4 var(--f-mono); color: var(--muted); }
.beamfig figcaption { margin-top: 8px; font: 400 0.76rem/1.45 var(--f-display); color: var(--muted); }
.path details.pmods > summary { cursor: pointer; font: 500 0.88rem/1.3 var(--f-display); color: var(--accent); padding: 4px 0; }
.path details.pmods[open] > summary { margin-bottom: 6px; }
@media (max-width: 860px) { .hero2 { grid-template-columns: minmax(0, 1fr); padding-top: 18px; gap: 18px; } .hero2 .cta .btn { flex: 1 1 auto; text-align: center; } }
.aperture-wrap { margin: 34px 0 6px; }
.aperture-cap { font: 400 0.84rem/1.45 var(--f-display); color: var(--muted); margin: 0 0 8px; max-width: 72ch; }
.aperture { display: grid; grid-template-columns: repeat(var(--nmods, 34), minmax(0, 1fr)); gap: 3px; }
.aperture a.el { display: flex; align-items: flex-end; justify-content: center; height: 78px; border-radius: 3px 3px 1px 1px; text-decoration: none;
  background: color-mix(in srgb, var(--pc) 24%, var(--panel)); color: var(--ink); font: 600 0.7rem/1 var(--f-mono); padding-bottom: 6px; transition: background .25s, color .25s, transform .25s; }
.aperture a.el:hover, .aperture a.el:focus-visible { background: var(--pc); color: var(--panel); }
:root { --part1: #1F5FD1; --part2: #0F7A63; --part3: #A86E05; --part4: #C2366F; --part5: #6B48C8; --part6: #0E7C86; --part7: #C2410C; }
@media (prefers-color-scheme: dark) { :root:not([data-theme="light"]) { --part1: #7FA3FF; --part2: #4CCFAE; --part3: #E3B04B; --part4: #F07DAE; --part5: #B39CFF; --part6: #5FD3DC; --part7: #FF8F6B; } }
:root[data-theme="dark"] { --part1: #7FA3FF; --part2: #4CCFAE; --part3: #E3B04B; --part4: #F07DAE; --part5: #B39CFF; --part6: #5FD3DC; --part7: #FF8F6B; }
.p1 { --pc: var(--part1); } .p2 { --pc: var(--part2); } .p3 { --pc: var(--part3); } .p4 { --pc: var(--part4); } .p5 { --pc: var(--part5); } .p6 { --pc: var(--part6); } .p7 { --pc: var(--part7); }
.tier { border-left: 4px solid var(--pc, var(--accent)); padding: 2px 12px 6px 14px; background: color-mix(in srgb, var(--pc, var(--accent)) 6%, transparent); border-radius: 0 10px 10px 0; }
.tier h3 { color: var(--pc, inherit); }
.tier li .num, .site-rail .part .num { color: var(--pc, var(--muted)) !important; }
.site-rail .part h4, .site-rail .part summary { border-left: 3px solid var(--pc, transparent); padding-left: 7px; }
.hero .eyebrow { font: 600 0.85rem/1.2 var(--f-display); letter-spacing: 0.12em; text-transform: uppercase; color: var(--accent); margin: 0 0 10px; }
.hero .stats { list-style: none; display: flex; flex-wrap: wrap; gap: 10px; padding: 0; margin: 18px 0 16px; }
.hero .stats li { display: flex; flex-direction: column; min-width: 112px; padding: 10px 14px; border: 1px solid var(--rule); border-radius: 10px; background: var(--panel); }
.hero .stats b { font: 700 1.55rem/1.1 var(--f-display); font-variant-numeric: tabular-nums; }
.hero .stats span { color: var(--muted); font-size: 0.85rem; }
.note { position: relative; display: grid; grid-template-columns: 56px minmax(0, 1fr); gap: 4px 12px; max-width: 820px; margin: 32px 0 10px; padding: 22px 24px 20px 14px; border-radius: 14px; background: var(--panel); border: 1px solid var(--rule); border-left: 6px solid transparent; border-image: linear-gradient(180deg, var(--part1), var(--part2), var(--part3), var(--part4), var(--part5)) 1; }
.note-mark { font: 700 4.4rem/0.9 Georgia, serif; color: var(--accent); opacity: 0.35; text-align: center; }
.note-body h2 { margin: 0 0 6px; font-size: 1.3rem; }
.note-lead { font: 600 1.15rem/1.45 var(--f-display); margin: 0 0 8px; }
.note-body p { margin: 0 0 10px; max-width: 66ch; }
.note-points { list-style: none; display: flex; flex-wrap: wrap; gap: 8px; padding: 0; margin: 4px 0 12px; }
.note-points li { padding: 6px 12px; border-radius: 999px; background: color-mix(in srgb, var(--accent) 10%, transparent); font-size: 0.92rem; }
.note-sig { display: flex; flex-wrap: wrap; align-items: center; gap: 6px 12px; margin-top: 6px; padding-top: 10px; border-top: 1px dashed var(--rule); }
.note-sig .name { font: italic 600 1.1rem/1.2 Georgia, serif; }
.note-sig .role { color: var(--muted); font-size: 0.9rem; margin-right: auto; }
.btn.small { padding: 4px 12px; font-size: 0.85rem; text-decoration: none; }
@media (max-width: 560px) { .note { grid-template-columns: minmax(0, 1fr); padding: 18px 16px; } .note-mark { display: none; } .hero .stats { display: grid; grid-template-columns: 1fr 1fr; } .hero .stats li { min-width: 0; } }
.why { max-width: 760px; margin: 28px 0 6px; padding: 16px 20px; border: 1px solid var(--rule); border-radius: 12px; background: var(--panel); }
.why h2 { margin: 0 0 6px; font-size: 1.2rem; } .why p { margin: 0 0 8px; } .why .sig { color: var(--muted); font-style: italic; margin: 0; }
.aperture.has-path a.el { background: var(--grid); color: var(--muted); }
.aperture.has-path a.el.on { background: var(--pc); color: var(--panel); transform: translateY(-6px); }
.aperture .plab { grid-row: 2; font: 600 0.74rem/1.25 var(--f-display); color: var(--muted); border-top: 2px solid var(--pc); padding-top: 5px; min-width: 0; }

.pathbar { display: flex; flex-wrap: wrap; gap: 8px; margin: 16px 0 4px; }
.pathbar .btn[aria-pressed="true"] { background: var(--accent); color: var(--panel); }
.paths { display: grid; grid-template-columns: repeat(auto-fit, minmax(240px, 1fr)); gap: 14px; margin-top: 14px; }
.path { background: var(--panel); border: 1px solid var(--rule); border-radius: 10px; padding: 14px 16px; min-width: 0; }
.path h3 { margin: 0 0 4px; }
.path p { margin: 0 0 8px; font-size: 0.93rem; }
.path ol { margin: 0; padding-left: 0; list-style: none; font-size: 0.9rem; line-height: 1.5; columns: 2 12em; column-gap: 18px; }
.path ol li { break-inside: avoid; }
.path ol .num { font: 600 0.76rem var(--f-mono); color: var(--muted); margin-right: 6px; }
.paths.js .path[hidden] { display: none; }
.tier li .num { font: 600 0.78rem/1.6 var(--f-mono); color: var(--muted); }
.tier li small { display: block; color: var(--muted); font-size: 0.82rem; }
.diff { display: grid; grid-template-columns: repeat(auto-fit, minmax(260px, 1fr)); gap: 14px 28px; margin-top: 10px; }
.diff > div { min-width: 0; } .diff h3 { margin-top: 6px; } .diff p { margin: 0 0 8px; font-size: 0.95rem; }
.diff .prov { margin: 0 4px 4px 0; }
.iv-mod { border-top: 1px solid var(--rule); margin-top: 30px; }
.iv-mod h2 { font-size: var(--step-2); margin-top: 18px; }
.iv-mod h2 a { color: inherit; text-decoration-color: var(--accent); }
.iv-mod h2 .n { font: 600 0.9rem/1 var(--f-mono); color: var(--muted); margin-right: 10px; vertical-align: 0.2em; }
.iv-toc { columns: 3 15em; column-gap: 24px; font-size: 0.9rem; padding-left: 0; list-style: none; }
.iv-toc .num { font: 600 0.76rem var(--f-mono); color: var(--muted); margin-right: 6px; }
@media (max-width: 700px) {
  .aperture { grid-template-columns: repeat(12, minmax(0, 1fr)); row-gap: 5px; }
  .aperture a.el { height: 34px; font-size: .72rem; }
  .hero-map .pathbar { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 6px; }
  .hero-map .pathbar .btn { font-size: .78rem; padding: 7px 8px; line-height: 1.2; }
  .aperture.has-path a.el.on { transform: translateY(-3px); }
  .aperture .plab { display: none; }
}
@media (prefers-reduced-motion: reduce) { .aperture a.el { transition: none; } .aperture.has-path a.el.on { transform: none; } }
</style>'''


# ---------------------------------------------------------------- site search (index built from the module sources)
SEARCH_CSS = r"""
/* ---- site search (search.js) ---- */
.vh { position: absolute !important; width: 1px; height: 1px; overflow: hidden; clip: rect(0 0 0 0); white-space: nowrap; }
.os-box { position: relative; display: block; min-width: 0; }
.os-box input { width: 100%; box-sizing: border-box; font: 500 0.9rem/1.3 var(--f-display); color: var(--ink); background: var(--panel); border: 1px solid var(--rule);
  border-radius: var(--radius); padding: 7px 10px; -webkit-appearance: none; appearance: none; }
.os-box input::placeholder { color: var(--muted); opacity: 1; }
.os-box input:focus-visible, .os-box input:focus { outline: 2px solid var(--accent); outline-offset: 1px; border-color: var(--accent); }
.top .os-box { width: 15rem; }
.os-rail { margin: 8px 0 10px; }
.os-meta { display: none; margin-right: auto; flex: 1 1 12rem; max-width: 22rem; }
.os-hero { max-width: 34rem; margin: 18px 0 0; }
.os-hero input { font-size: 1.05rem; padding: 12px 14px; border-width: 2px; }
.os-kbd { position: absolute; right: 8px; top: 50%; transform: translateY(-50%); font: 600 0.72rem/1 var(--f-mono); color: var(--muted); border: 1px solid var(--rule); border-radius: 4px; padding: 2px 6px; pointer-events: none; }
.os-box input:focus + .os-kbd, .os-box.has-q .os-kbd { display: none; }
#os-list { position: fixed; z-index: 100; overflow-y: auto; overscroll-behavior: contain; background: var(--panel); color: var(--ink); border: 1px solid var(--rule);
  border-radius: 8px; box-shadow: 0 10px 30px rgba(0,0,0,.22); padding: 4px 0; font: 400 0.88rem/1.4 var(--f-display); }
#os-list[hidden] { display: none; }
#os-list .os-grp { padding: 8px 12px 3px; font: 700 0.74rem/1.3 var(--f-display); letter-spacing: .06em; text-transform: uppercase; color: var(--muted); }
#os-list .os-grp b { font-family: var(--f-mono); margin-right: 6px; color: var(--accent); }
#os-list a { display: block; padding: 6px 12px; color: var(--ink); text-decoration: none; border-left: 3px solid transparent; }
#os-list a[aria-selected="true"], #os-list a:hover { background: var(--grid); border-left-color: var(--accent); }
#os-list a:focus-visible { outline: 2px solid var(--accent); outline-offset: -2px; }
#os-list .os-t { display: inline-block; font: 700 0.66rem/1 var(--f-mono); text-transform: uppercase; letter-spacing: .04em; color: var(--panel); background: var(--muted);
  border-radius: 3px; padding: 2px 5px; margin-right: 7px; vertical-align: 1px; }
#os-list .os-t.t-mod { background: var(--accent); } #os-list .os-t.t-sec { background: var(--sig4); } #os-list .os-t.t-demo { background: var(--sig2); }
#os-list .os-t.t-eq { background: var(--sig3); } #os-list .os-t.t-iv, #os-list .os-t.t-chk { background: var(--ink); }
#os-list mark { background: color-mix(in srgb, var(--sig3) 38%, transparent); color: inherit; border-radius: 2px; padding: 0 1px; }
#os-list .os-s { overflow-wrap: anywhere; }
#os-list .os-none { padding: 10px 12px; color: var(--muted); }
:target { scroll-margin-top: 76px; }
.demo:target, .rule:target, .eqn:target, details.quiz:target, tr:target { outline: 2px solid var(--accent); outline-offset: 2px; }
@media (max-width: 860px) { .site-rail .os-rail { display: none; } .os-meta { display: block; } }
"""
SITE_CSS = SITE_CSS.replace('</style>', SEARCH_CSS + '</style>')
SITE_CSS = SITE_CSS.replace('</style>', '''.thm { width: 40px; height: 40px; flex: none; display: inline-flex; align-items: center; justify-content: center; color: var(--ink); background: none; border: 1px solid var(--rule); border-radius: 50%; cursor: pointer; padding: 0; }
.thm:hover { background: var(--grid); color: var(--accent); } .thm:focus-visible { outline: 2px solid var(--accent); outline-offset: 2px; }
.thm .i-sun { display: none; }
@media (prefers-color-scheme: dark) { :root:not([data-theme="light"]) .thm .i-sun { display: inline; } :root:not([data-theme="light"]) .thm .i-moon { display: none; } }
:root[data-theme="dark"] .thm .i-sun { display: inline; } :root[data-theme="dark"] .thm .i-moon { display: none; }
.top .thm { margin-left: 8px; }
.page-meta { align-items: center; } .page-meta .thm-dt { margin-left: 4px; } .site-rail > .thm-ph { display: none; }
@media (max-width: 860px) { .top .thm { margin-left: 0; border: 0; width: 40px; height: 44px; } .top .ico { width: 40px; } .site-rail > .thm-ph { display: inline-flex; position: sticky; right: 50px; margin-left: auto; border: 0; width: 40px; height: 40px; background: var(--paper); z-index: 2; } .site-rail .rmenu { margin-left: 0 !important; } .page-meta .thm-dt { display: none; } }
@media (max-width: 400px) { .top .brand span { font-size: 0.95rem; } }
</style>''')
SITE_CSS = SITE_CSS.replace('</style>', '''.rv-steps { padding-left: 1.2em; } .rv-steps li { margin: 6px 0; } .rv-d { display: inline-block; min-width: 6.5em; color: var(--muted); font-size: 0.9em; }
.rv-table { border-collapse: collapse; width: 100%; font-size: 0.9rem; } .rv-table th, .rv-table td { border-bottom: 1px solid var(--rule); padding: 6px 8px; text-align: left; vertical-align: top; }
.rv-table td.num { text-align: right; } .rv-table tr:target { background: var(--accent-wash); } .tablewrap { overflow-x: auto; }
.rv-badge { color: var(--good, #0F7A63) !important; font-weight: 600; }
.rv-table { table-layout: fixed; } .rv-table th, .rv-table td { overflow-wrap: anywhere; }
@media (max-width: 640px) { .rv-table th:nth-child(2), .rv-table td:nth-child(2), .rv-table th:nth-child(3), .rv-table td:nth-child(3), .rv-table th:nth-child(5), .rv-table td:nth-child(5) { display: none; } }
</style>''')

XP_CSS = '''<style>
.xp-intro { max-width: 72ch; }
.xp-grid { display: grid; grid-template-columns: repeat(auto-fill, minmax(min(300px, 100%), 1fr)); gap: 16px; margin: 22px 0 8px; }
.xp-card { display: flex; flex-direction: column; gap: 9px; min-width: 0; background: var(--panel); border: 1px solid var(--rule); border-radius: 10px; padding: 16px 18px 14px; }
.xp-card h2 { margin: 0; font: 650 1.12rem/1.25 var(--f-display); } .xp-card h2 a { color: var(--ink); text-decoration: none; } .xp-card h2 a:hover { color: var(--accent); }
.xp-card .xp-q { margin: 0; font-size: .95rem; line-height: 1.45; max-width: none; }
.xp-card .xp-meta { margin: 0; font: 400 .76rem/1.4 var(--f-mono); color: var(--muted); }
.xp-badge { align-self: flex-start; display: inline-block; font: 500 .76rem/1.35 var(--f-display); color: var(--good); border: 1px solid currentColor; border-radius: 999px; padding: 3px 10px; }
.xp-badge::before { content: "\\2713\\00a0"; }
.xp-act { margin-top: auto; padding-top: 4px; display: flex; flex-wrap: wrap; align-items: center; gap: 8px 16px; font: 500 .88rem/1.3 var(--f-display); }
.xp-act .btn { text-decoration: none; }
.page.xp-wide { max-width: 1340px; }
.xp-crumb { font: 500 .84rem/1.4 var(--f-display); color: var(--muted); margin: 0 0 12px; } .xp-crumb a { color: var(--muted); } .xp-crumb a:hover { color: var(--accent); }
.xp-crumb span[aria-hidden] { margin: 0 6px; }
.xp-frag .rtb-root { --rtb-top: 64px; }
.xp-about { max-width: 980px; margin: 30px 0 10px; padding: 14px 18px; background: var(--panel); border: 1px solid var(--rule); border-radius: 10px; }
.xp-about h2 { margin: 0 0 8px; font-size: var(--step-1, 1.2rem); }
.xp-about dl { display: grid; grid-template-columns: max-content minmax(0, 1fr); gap: 6px 16px; margin: 0; font-size: .92rem; line-height: 1.45; }
.xp-about dt { font: 600 .78rem/1.6 var(--f-display); letter-spacing: .06em; text-transform: uppercase; color: var(--muted); } .xp-about dd { margin: 0; }
.xp-about ul { margin: 0; padding-left: 1.1em; } .xp-about li { margin: 2px 0; }
@media (max-width: 560px) { .xp-about dl { grid-template-columns: minmax(0, 1fr); gap: 2px; } .xp-about dd { margin-bottom: 8px; } }
#os-list .os-t.t-xp { background: var(--accent); } #os-list .os-t.t-es { background: var(--sig4); }
.xp-entry { margin: 18px 0 0; font-size: .95rem; } .xp-entry .lbl { font: 600 .72rem/1 var(--f-display); letter-spacing: .12em; text-transform: uppercase; color: var(--accent); margin-right: 8px; }
</style>'''
SITE_CSS = SITE_CSS.replace('</style>', XP_CSS[len('<style>'):], 1)   # explorers index, explorer pages, home entry line


def search_box(kind, depth):
    ph = {'hero': 'Search the course: equations, demos, interview questions…'}.get(kind, 'Search (press /)')
    return (f'<div class="os-box os-{kind}" role="search"><label class="vh" for="os-q-{kind}">Search the course</label>'
            f'<input type="search" id="os-q-{kind}" class="os-q" placeholder="{attr(ph)}" autocomplete="off" spellcheck="false" '
            f'role="combobox" aria-expanded="false" aria-controls="os-list" aria-autocomplete="list" aria-haspopup="listbox">'
            + ('' if kind == 'hero' else '<kbd class="os-kbd" aria-hidden="true">/</kbd>') + '</div>')


def search_script(depth):
    up = '../' * depth
    return f'<script defer src="{up}search.js" data-root="{up}"></script>\n'


GREEK = {'alpha': 'α', 'beta': 'β', 'gamma': 'γ', 'delta': 'δ', 'epsilon': 'ε', 'varepsilon': 'ε', 'zeta': 'ζ', 'eta': 'η', 'theta': 'θ', 'vartheta': 'θ',
         'kappa': 'κ', 'lambda': 'λ', 'mu': 'μ', 'nu': 'ν', 'xi': 'ξ', 'pi': 'π', 'rho': 'ρ', 'sigma': 'σ', 'tau': 'τ', 'phi': 'φ', 'varphi': 'φ',
         'chi': 'χ', 'psi': 'ψ', 'omega': 'ω', 'Delta': 'Δ', 'Gamma': 'Γ', 'Sigma': 'Σ', 'Omega': 'Ω', 'Phi': 'Φ', 'Psi': 'Ψ', 'Lambda': 'Λ', 'Theta': 'Θ'}
SYM = {'le': '≤', 'leq': '≤', 'ge': '≥', 'geq': '≥', 'mp': '∓', 'pm': '±', 'circ': '°', 'cdot': '·', 'times': '×', 'approx': '≈', 'sim': '~', 'infty': '∞',
       'rightarrow': '→', 'Rightarrow': '⇒', 'to': '→', 'neq': '≠', 'ne': '≠', 'propto': '∝', 'sqrt': '√', 'sum': 'Σ', 'int': '∫', 'partial': '∂', 'nabla': '∇', 'll': '≪', 'gg': '≫'}
_TEX_DROP = r'mathbf|mathrm|mathcal|mathbb|boldsymbol|text|textbf|operatorname|left|right|hat|bar|tilde|widehat|vec|big|Big|displaystyle|lVert|rVert|quad|qquad'


def ptxt(s, limit=0):
    """HTML fragment -> plain text for the search index (TeX reduced to readable symbols)."""
    t = plain(s)
    t = t.replace('\\[', '').replace('\\]', '')
    if '\\' in t:
        t = re.sub(r'\\[lr]?[Vv]ert\b', '|', t)
        t = re.sub(r'\\(?:%s)(?![A-Za-z])' % _TEX_DROP, '', t)
        t = re.sub(r'\\([A-Za-z]+)', lambda m: GREEK.get(m.group(1), SYM.get(m.group(1), m.group(1))), t)
        t = re.sub(r'\\[,;:! ]', ' ', t)
    t = t.replace('{', '').replace('}', '').replace('\\', '')
    t = re.sub(r'\s+', ' ', t).strip()
    return t[:limit] if limit else t


SEARCH_INDEX = {'mods': {}, 'e': []}


# ---------- glossary (glossary.json): first use of a term per section gets a pop-up card ----------
GLOSS = json.loads((root / 'glossary.json').read_text(encoding="utf-8")) if (root / 'glossary.json').exists() else []
GL_BY = {g['t']: g for g in GLOSS}
GL_RX = re.compile(r'(?<![\w\-/.#&])(' + '|'.join(re.escape(t) for t in sorted(GL_BY, key=len, reverse=True)) + r')(?=s?(?![\w\-]))') if GLOSS else None
GL_SKIP = {'script', 'style', 'pre', 'code', 'a', 'h1', 'canvas', 'svg', 'button', 'select', 'option', 'textarea', 'label', 'abbr', 'title'}
GL_BLOCK = {'p', 'li', 'td', 'th', 'dd', 'dt', 'h2', 'h3', 'h4', 'summary', 'figcaption', 'blockquote', 'caption'}
GL_FIRST = {}   # term -> (module, section id) of first tagged use in its teaching module
GL_USED = {}    # term -> set of modules where it is tagged


def gl_id(t):
    return 'g-' + re.sub(r'[^A-Za-z0-9]+', '-', t).strip('-')


HEADER_V2 = set(range(1, 46))   # all modules (28 Oct 2026): compact header, contents, collapsed objectives, "↑ Contents" links


def header_v2(body, n):
    """Builds-on line, grouped linked contents and collapsed objectives in the header; collapsed badge legend; ↑ Contents after each h2."""
    m = re.search(r'<div class="objectives">\s*<div><h4>You will be able to</h4>(<ul>.*?</ul>)</div>\s*<div><h4>Assumes</h4><ul>(.*?)</ul></div>\s*</div>', body, re.S)
    if not m:
        return body
    obj_ul, ass = m.group(1), m.group(2)
    items = []
    for li in re.findall(r'<li>(.*?)</li>', ass, re.S):
        # Compact only the canonical form "<a>Module NN</a> · Title: hint"; keep any other phrasing verbatim
        # (31 Oct 2026: free-form items rendered as "Builds on );" in M16/M33 and lost module refs elsewhere).
        a = re.match(r'\s*(<a [^>]*>)Module (\d+)</a>\s*·\s*([^<]*?):\s*(.*)$', li, re.S)
        if a:
            # 17 Dec 2026 (F1): the compacted link text is only "NN", so a bare {{PARTn_URL}} href would lose its target module in rewrite_links();
            # write the same-module anchor instead (rewrite_links resolves #mNN to the module page).
            tag = re.sub(r'href="\{\{PART\d_URL\}\}"', 'href="#m%d"' % int(a.group(2)), a.group(1))
            items.append(tag + a.group(2) + '</a> ' + a.group(4).strip())
        else:
            items.append(li.strip())
    builds = (ess_line(n, 2) if ESS_L else '') + ('<p class="builds"><span class="lbl">Builds on</span> ' + ' · '.join(items) + '</p>' if items else '')
    heads = re.findall(r'<h2 id="(m%d-(?:s[^"]+|interview))">\s*<span class="sec">([\d.]+)</span>(.*?)</h2>' % n, body, re.S)
    kw = TOC_KW.get(str(n), {})
    theory, practice, in_p = [], [], False
    for i, num, t in heads:
        t = plain(t).strip()
        short = next((v for k, v in STD_SECS if t.startswith(k)), None)
        if short: in_p = True
        if in_p:
            practice.append(f'<a class="chip-s" href="#{i}">{esc(short or t)}</a>')
            continue
        if ':' in t:
            h1, h2 = t.split(':', 1); label = f'<b>{esc(h1.strip())}</b> <span class="det">· {esc(h2.strip())}</span>'
        elif kw.get(num) and kw[num] in t:
            k = kw[num]; j = t.index(k); label = esc(t[:j]) + f'<b>{esc(k)}</b>' + esc(t[j + len(k):])
        else:
            label = esc(t)
        theory.append(f'<li><a href="#{i}"><span class="tn">{num}</span>{label}</a></li>')
    contents = (f'<details class="mtoc" id="m{n}-toc"><summary>Contents <span class="muted">({len(heads)} sections)</span></summary>'
                f'<div class="grp-l">Theory</div><ol>{"".join(theory)}</ol>'
                + (f'<div class="grp-l">Review &amp; practice</div><div class="chips-s">{"".join(practice)}</div>' if practice else '') + '</details>'
                '<script>(function(){var d=document.currentScript.previousElementSibling;if(window.matchMedia("(min-width: 760px)").matches)d.open=true;})();</script>')
    nobj = obj_ul.count('<li>')
    objd = f'<details class="mobj"><summary>What you will be able to do <span class="muted">({nobj})</span></summary>{obj_ul}</details>'
    syms, seen_s = [], set()
    for dl in re.findall(r'<dl class="where">(.*?)</dl>', body, re.S):
        for dt, dd in re.findall(r'<dt>(.*?)</dt>\s*<dd>(.*?)</dd>', dl, re.S):
            key = re.sub(r'\s+', '', dt)
            if key in seen_s: continue
            seen_s.add(key); syms.append((dt, dd))
    symd = (f'<details class="msym"><summary>Symbols in this module <span class="muted">({len(syms)})</span></summary>'
            '<dl class="where">' + ''.join(f'<dt>{a}</dt><dd>{b}</dd>' for a, b in syms) + '</dl></details>') if syms else ''
    body = body[:m.start()] + builds + contents + objd + symd + body[m.end():]
    body = re.sub(r'<div class="prov-legend"([^>]*)>(.*?)</div>', r'<details class="provd"><summary>How to read the figure badges</summary><div class="prov-legend"\1>\2</div></details>', body, count=1, flags=re.S)
    body = re.sub(r'(<h2 id="m%d-(?:s[^"]+|interview)">\s*<span class="sec">[\d.]+</span>.*?</h2>)' % n, r'\1<a class="toc-up" href="#m%d-toc">↑ Contents</a>' % n, body, flags=re.S)
    return body

STD_SECS = [('Visual summary', 'Visual summary'), ('How experts think', 'How experts think'), ('Cheat sheet', 'Cheat sheet'),
            ('Interview', 'Interview'), ('MATLAB lab', 'MATLAB lab'), ('Practical exercises', 'Exercises'), ('Self-check', 'Self-check'),
            ('Check yourself', 'Self-check'), ('Figures from the literature', 'Literature'), ('Go deeper', 'Go deeper'), ('Primary documents', 'Primary documents')]
TOC_KW = json.loads((root / 'toc_keywords.json').read_text(encoding='utf-8')) if (root / 'toc_keywords.json').exists() else {}


def _div_block(s, i):
    d = 0
    for m in re.finditer(r'<(/?)div\b[^>]*>', s[i:]):
        d += -1 if m.group(1) else 1
        if d == 0:
            return i + m.end()
    return len(s)


def compact_rules(body):
    """Rule cards: expert line, key numbers and figure stay visible; 'why' text and 'breaks when' fold into <details> (28 Oct 2026)."""
    out, pos = [], 0
    for m in re.finditer(r'<div class="rule"(?: id="[^"]*")?>', body):
        if m.start() < pos:
            continue
        end = _div_block(body, m.start())
        card = body[m.start():end]
        opentag = m.group(0); inner = card[len(opentag):-len('</div>')]
        parts, figs, why, lim = [], [], '', ''
        j = 0
        for cm in re.finditer(r'<div class="(say|keynum|why|limits)"[^>]*>', inner):
            if cm.start() < j:
                continue
            e = _div_block(inner, cm.start()); blk = inner[cm.start():e]; j = e
            k = cm.group(1)
            if k == 'why':
                w = blk
                for fm in list(re.finditer(r'<div class="rule-fig"', w))[::-1]:
                    fe = _div_block(w, fm.start()); figs.insert(0, w[fm.start():fe]); w = w[:fm.start()] + w[fe:]
                why = w
            elif k == 'limits':
                lim = blk
            else:
                parts.append(blk)
        if not why and not lim:
            out.append(body[pos:end]); pos = end; continue
        det = '<details class="rdet"><summary>Why it holds · when it breaks</summary>' + why + lim + '</details>'
        out.append(body[pos:m.start()] + opentag + ''.join(parts) + ''.join(figs) + det + '</div>')
        pos = end
    out.append(body[pos:])
    return ''.join(out)


def tag_terms(body, n):
    """Wrap the first use of each glossary term in every block (paragraph, list item, cell, card, heading (text only; not math, code, links, headings)."""
    if not GL_RX:
        return body, set()
    out, used, seen, stack = [], set(), set(), []
    sec = 'top'
    in_math = False
    for m in re.finditer(r'(<[^>]+>)|([^<]+)', body):
        tag, txt = m.group(1), m.group(2)
        if tag:
            tm = re.match(r'<(/?)([a-zA-Z0-9]+)([^>]*?)(/?)>', tag)
            if tm:
                close, name, attrs, selfc = tm.group(1), tm.group(2).lower(), tm.group(3), tm.group(4)
                if name == 'h2' and not close:
                    hid = re.search(r'id="([^"]+)"', attrs); sec = hid.group(1) if hid else sec
                if not close and (name in GL_BLOCK or (name == 'div' and re.search(r'class="[^"]*\b(rule|say|why|limits|callout|takeaways|k60|rf-card|litfig|note)\b', attrs or ''))):
                    seen = set()
                skip = name in GL_SKIP or re.search(r'class="[^"]*\b(eqn-math|where|tag|sec|num|page-meta|dl-bar)\b', attrs or '')
                if not close and not selfc and name not in ('br', 'img', 'input', 'hr', 'meta', 'link', 'wbr', 'source', 'col'):
                    stack.append((name, bool(skip) or (stack[-1][1] if stack else False)))
                elif close:
                    for k in range(len(stack) - 1, -1, -1):
                        if stack[k][0] == name:
                            del stack[k:]; break
            out.append(tag); continue
        if stack and stack[-1][1]:
            out.append(txt); continue
        # split off TeX: \( \) \[ \] $$ ; state carries across nodes
        parts = re.split(r'(\\\(|\\\)|\\\[|\\\]|\$\$)', txt)
        res = []
        for part in parts:
            if part in ('\\(', '\\['): in_math = True; res.append(part); continue
            if part in ('\\)', '\\]'): in_math = False; res.append(part); continue
            if part == '$$': in_math = not in_math; res.append(part); continue
            if in_math or not part:
                res.append(part); continue
            def rep(mm):
                t = mm.group(1); g = GL_BY[t]
                if mm.string.startswith('s', mm.end()) and re.fullmatch(r'[A-Z][a-z]+', t):
                    return t   # a capitalized single word (a name) takes no plural: "Adams" is not "Adam"
                if 'only' in g and n not in g['only']:
                    return t
                GL_USED.setdefault(t, set()).add(n)
                if t in seen:
                    return t
                seen.add(t); used.add(t)
                if g['m'] == n and t not in GL_FIRST:
                    GL_FIRST[t] = (n, sec)
                return f'<abbr class="gl" tabindex="0" data-g="{t}">{t}</abbr>'
            res.append(GL_RX.sub(rep, part))
        out.append(''.join(res))
    return ''.join(out), used


def gl_link(t, depth):
    g = GL_BY[t]; up = '../' * depth
    n, sec = GL_FIRST.get(t, (g['m'], ''))
    return up + MODS[n]['url'].replace('index.html', '') + (('#' + sec) if sec else ''), n


GL_CSS = """<style>
abbr.gl { text-decoration: underline dotted; text-decoration-color: var(--muted); text-underline-offset: 3px; cursor: help; }
abbr.gl:hover, abbr.gl:focus { text-decoration-color: var(--accent); outline: none; }
.gl-card { position: absolute; z-index: 60; box-sizing: border-box; max-width: min(360px, calc(100vw - 32px)); background: var(--panel, #fff); color: var(--ink);
  border: 1px solid var(--rule); border-radius: 10px; box-shadow: 0 8px 28px rgba(0,0,0,.18); padding: 12px 14px; font: 400 0.9rem/1.45 var(--f-body); }
.gl-card b { font-family: var(--f-display); } .gl-card .f { color: var(--muted); }
.gl-card p { margin: 6px 0 8px; } .gl-card .l { display: flex; gap: 14px; font-size: 0.82rem; flex-wrap: wrap; }
.gl-card .x { position: absolute; top: 4px; right: 8px; border: 0; background: none; color: var(--muted); font-size: 1.1rem; cursor: pointer; }
.gl-list { list-style: none; padding: 0; margin: 0; } .gl-list li { padding: 10px 0; border-bottom: 1px solid var(--rule); scroll-margin-top: 80px; }
.gl-list li:target { background: var(--accent-wash); } .gl-list .t { font: 600 1rem var(--f-display); } .gl-list .f { color: var(--muted); }
.gl-list p { margin: 4px 0; } .gl-list .u { color: var(--muted); font-size: 0.9em; } .gl-letters { display: flex; flex-wrap: wrap; gap: 6px 10px; margin: 8px 0 16px; }
#gl-filter { width: 100%; max-width: 420px; padding: 8px 10px; border: 1px solid var(--rule); border-radius: 8px; background: var(--paper); color: var(--ink); font: inherit; }
</style>"""

GL_JS = """<script>
(function () {
  var D = window.GL_DATA || {}, card = null, cur = null;
  function close() { if (card) { card.remove(); card = null; } if (cur) { cur.setAttribute('aria-expanded', 'false'); cur = null; } }
  function open(el) {
    var g = D[el.dataset.g]; if (!g) return; if (cur === el) return; close(); cur = el;
    card = document.createElement('div'); card.className = 'gl-card'; card.setAttribute('role', 'dialog');
    card.innerHTML = '<button class="x" aria-label="Close">\\u00d7</button><b></b> <span class="f"></span><p></p><div class="l"><a class="m"></a><a class="a">All terms</a></div>';
    card.querySelector('b').textContent = el.dataset.g; card.querySelector('.f').textContent = g[0];
    card.querySelector('p').textContent = g[1];
    var m = card.querySelector('.m'); m.href = g[2]; m.textContent = 'Taught in Module ' + g[3];
    card.querySelector('.a').href = g[4];
    card.querySelector('.x').onclick = close;
    document.body.appendChild(card); el.setAttribute('aria-expanded', 'true');
    var r = el.getBoundingClientRect(), w = card.offsetWidth, x = Math.max(window.scrollX + 16, Math.min(r.left + window.scrollX, window.scrollX + document.documentElement.clientWidth - w - 16));
    var y = r.bottom + window.scrollY + 6; if (r.bottom + card.offsetHeight + 12 > window.innerHeight && r.top > card.offsetHeight + 12) y = r.top + window.scrollY - card.offsetHeight - 6;
    card.style.left = x + 'px'; card.style.top = y + 'px';
  }
  document.addEventListener('click', function (e) { var a = e.target.closest && e.target.closest('abbr.gl'); if (a) { e.preventDefault(); cur === a ? close() : open(a); } else if (card && !card.contains(e.target)) close(); });
  document.addEventListener('keydown', function (e) { var a = e.target.closest && e.target.closest('abbr.gl'); if (a && (e.key === 'Enter' || e.key === ' ')) { e.preventDefault(); open(a); } if (e.key === 'Escape') close(); });
  var keys = Object.keys(D).sort(function (a, b) { return b.length - a.length; });
  var RX = keys.length ? new RegExp('(^|[^\\\\w\\\\-/.#&])(' + keys.map(function (k) { return k.replace(/[.*+?^${}()|[\\]\\\\]/g, '\\\\$&'); }).join('|') + ')(?=s?(?![\\\\w\\\\-]))', 'g') : null;
  var SKIPT = /^(SCRIPT|STYLE|PRE|CODE|A|ABBR|CANVAS|SVG|BUTTON|SELECT|OPTION|TEXTAREA|LABEL|MJX-CONTAINER)$/;
  function tagBlock(el) {
    if (!RX) return; var seen = {}, inm = false, nodes = [], w = document.createTreeWalker(el, NodeFilter.SHOW_TEXT, null), t;
    while ((t = w.nextNode())) { var p = t.parentNode, skip = false; while (p && p !== el) { if (SKIPT.test(p.nodeName) || (p.classList && p.classList.contains('prov'))) { skip = true; break; } p = p.parentNode; } if (!skip) nodes.push(t); }
    nodes.forEach(function (n) {
      var parts = n.nodeValue.split(/(\\\\\\(|\\\\\\)|\\\\\\[|\\\\\\])/), html = '', hit = false;
      parts.forEach(function (q) {
        if (q === '\\\\(' || q === '\\\\[') { inm = true; html += esc(q); return; }
        if (q === '\\\\)' || q === '\\\\]') { inm = false; html += esc(q); return; }
        if (inm) { html += esc(q); return; }
        html += esc(q).replace(RX, function (m0, pre, k) { if (seen[k]) return m0; seen[k] = 1; hit = true; return pre + '<abbr class="gl" tabindex="0" data-g="' + k + '">' + k + '</abbr>'; });
      });
      if (hit) { var s = document.createElement('span'); s.innerHTML = html; while (s.firstChild) n.parentNode.insertBefore(s.firstChild, n); n.remove(); }
    });
  }
  function esc(x) { return x.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;'); }
  window.glTag = function (root) { (root || document).querySelectorAll('.rf-card h4, .rf-card p, [data-gltag]').forEach(function (b) { if (!b.querySelector('abbr.gl')) tagBlock(b); }); };
  window.glTag();
  var hov; document.addEventListener('mouseover', function (e) { if (!window.matchMedia('(hover: hover)').matches) return; var a = e.target.closest && e.target.closest('abbr.gl'); if (a) { clearTimeout(hov); hov = setTimeout(function () { open(a); }, 250); } });
  document.addEventListener('mouseout', function (e) { var a = e.target.closest && e.target.closest('abbr.gl'); if (a) clearTimeout(hov); });
})();
</script>"""


def gl_data(terms, depth):
    d = {}
    for t in sorted(terms):
        g = GL_BY[t]; href, mn = gl_link(t, depth)
        d[t] = [g['f'], g['d'], href, mn, ('../' * depth) + 'glossary.html#' + gl_id(t)]
    return '<script>window.GL_DATA=' + json.dumps(d, ensure_ascii=False).replace('</', '<\\/') + ';</script>'


def add_anchors(body, n):
    """Give sections, demos, rules, equations, cheat-sheet rows and quiz questions stable ids (built output only)."""
    used = set(re.findall(r'\bid="([^"]+)"', body))
    def uniq(i):
        base, k = i, 2
        while i in used:
            i = f'{base}-{k}'; k += 1
        used.add(i); return i
    def h2(m):
        if m.group(1):
            return m.group(0)
        sec = re.search(r'<span class="sec">([\w.]+)</span>', m.group(2))
        i = uniq(f'm{n}-s' + (sec.group(1).replace('.', '-') if sec else slugify(plain(m.group(2)))))
        return f'<h2 id="{i}">{m.group(2)}</h2>'
    body = re.sub(r'<h2( id="[^"]*")?>(.*?)</h2>', h2, body, flags=re.S)
    def demo(m):
        tag = re.search(r'<span class="tag">Demo ([\d.]+)</span>', body[m.end():m.end() + 400])
        return f'<div class="demo" id="{uniq(f"m{n}-demo-" + (tag.group(1).replace(".", "-") if tag else str(len(used))))}"{m.group(1) or ""}>'
    body = re.sub(r'<div class="demo"(?! id=)([^>]*)>', demo, body)
    k = [0]
    def rule(m):
        k[0] += 1
        return f'<div class="rule" id="{uniq(f"m{n}-rule-{k[0]}")}">'
    body = re.sub(r'<div class="rule">', rule, body)
    def eqn(m):
        return f'<div class="{m.group(1)}" id="{uniq(f"m{n}-eqx{len(used)}")}">'
    body = re.sub(r'<div class="(eqn(?: key)?)">', eqn, body)
    def quiz(m):
        q = re.match(r'<summary><span class="q">([^<]+)</span>', body[m.end():])
        return f'<details class="quiz" id="{uniq(f"m{n}-q-" + (q.group(1) if q else str(len(used))))}"{m.group(1)}>'
    body = re.sub(r'<details class="quiz"(?! id=)([^>]*)>', quiz, body)
    # cheat-sheet rows
    for cm in list(re.finditer(r'<h2[^>]*>(?:(?!</h2>).)*Cheat sheet</h2>', body, re.S)):
        a = cm.end(); b = body.find('<h2', a); b = len(body) if b < 0 else b
        seg = body[a:b]; j = [0]
        def tr(m):
            j[0] += 1
            return f'<tr id="{uniq(f"m{n}-cs-{j[0]}")}">'
        body = body[:a] + re.sub(r'<tr>(?=<td)', tr, seg) + body[b:]
        break
    return body


BAG_STOP = set('the of in on at to for from by with and or is are was were be been do does did how what why when where which who can could should may might will would it its this that these those as than then not no so if but one two you your they them their there here has have had more most less only also into over under out up down each every same other some many much very about between still too just like because while after before both all any see shows show means mean demo module section figure table equation use used using left right set value values'.split())


def word_bag(t, k=45):
    """The most frequent telling words of a section, so that the search finds it by content and not only by its title."""
    from collections import Counter
    t = re.sub(r'<(script|style|svg|pre)\b.*?</\1>', ' ', t, flags=re.S)
    t = re.sub(r'\\\(.*?\\\)|\\\[.*?\\\]', ' ', t, flags=re.S)
    c = Counter(w for w in re.findall(r'[a-zà-ÿ][a-zà-ÿ-]{2,}', plain(t).lower()) if w not in BAG_STOP)
    return ' '.join(w for w, _ in c.most_common(k))


def index_module(n, M, body):
    ents = SEARCH_INDEX['e']
    SEARCH_INDEX['mods'][str(n)] = [M['title'], M['url']]
    ents.append(['mod', ptxt(M['title'] + ' — ' + M['lede']), n, ''])
    heads = [(m.start(), m.group(1), ptxt(re.sub(r'(<span class="sec">[^<]*</span>)', r'\1 ', m.group(2), count=1))) for m in re.finditer(r'<h2 id="([^"]+)">(.*?)</h2>', body, re.S)]
    for k, (p, i, t) in enumerate(heads):
        ents.append(['sec', t, n, i, word_bag(body[p:heads[k + 1][0] if k + 1 < len(heads) else len(body)])])
    for m in re.finditer(r'<div class="demo" id="([^"]+)">.{0,600}?<h3>(.*?)</h3>', body, re.S):
        tag = re.search(r'<span class="tag">(.*?)</span>', m.group(0))
        ents.append(['demo', ptxt((tag.group(1) + ': ' if tag else '') + m.group(2)), n, m.group(1)])
    for m in re.finditer(r'<div class="eqn( key)?" id="([^"]+)">', body):
        seg = body[m.start():balanced(body, m.start(), 'div')]
        wh = re.search(r'<dl class="where">(.*?)</dl>', seg, re.S)
        if not (m.group(1) or wh):
            continue
        tex = re.search(r'<div class="eqn-math">(.*?)</div>', seg, re.S)
        no = re.search(r'<span class="eqn-no">(.*?)</span>', seg)
        note = re.search(r'<span class="note">(.*?)</span>\s*$', seg.rsplit('</div>', 1)[0] + '</span>', re.S) or re.search(r'<span class="note">(.*?)</span>', seg, re.S)
        wtxt = ''
        if wh:
            wtxt = '; '.join(f'{ptxt(a)}: {ptxt(b)}' for a, b in re.findall(r'<dt>(.*?)</dt><dd>(.*?)</dd>', wh.group(1), re.S))
        main = ptxt(note.group(1)) if note else wtxt
        extra = ptxt(tex.group(1), 260) if tex else ''
        if note and wtxt:
            extra += ' | ' + wtxt
        ents.append(['eq', ((ptxt(no.group(1)) + ' ') if no else '') + main[:420], n, m.group(2), extra[:600]])
    for m in re.finditer(r'<div class="rule" id="([^"]+)">\s*<div class="say">(.*?)</div>', body, re.S):
        ents.append(['rule', ptxt(m.group(2)), n, m.group(1)])
    for m in re.finditer(r'<tr id="([^"]+-cs-\d+)">(.*?)</tr>', body, re.S):
        cells = [ptxt(c) for c in re.findall(r'<td[^>]*>(.*?)</td>', m.group(2), re.S)]
        if cells:
            ents.append(['cheat', ' · '.join(cells)[:300], n, m.group(1)])
    for m in re.finditer(r'<details class="quiz" id="([^"]+)"[^>]*><summary><span class="q">([^<]+)</span><span>(.*?)</span></summary>', body, re.S):
        sec = [t for pos, i, t in heads if pos < m.start()]
        kind = 'iv' if sec and 'Interview' in sec[-1] else 'chk'
        q = re.sub(r'<span class="muted">.*?</span>', '', m.group(3), flags=re.S)
        ents.append([kind, ptxt(q), n, m.group(1)])


def write_search_index():
    out = json.dumps({'v': 1, 'mods': SEARCH_INDEX['mods'], 'e': SEARCH_INDEX['e']}, ensure_ascii=False, separators=(',', ':'))
    (PUB / 'search-index.json').write_text(out, encoding='utf-8')
    shutil.copy2(root / 'search.js', PUB / 'search.js')
    return len(out.encode('utf-8')), len(SEARCH_INDEX['e'])


def footer(depth):
    up = '../' * depth
    return (f'<footer class="site-foot" role="contentinfo">'
            f'<span class="ver">Open Ultrasound Lab v{esc(VERSION)} · last reviewed {esc(DATE)}</span>'
            f'<span>Content <a href="https://creativecommons.org/licenses/by/4.0/" rel="license">CC BY 4.0</a> · scripts MIT · site design © M. Nguyen</span>'
            f'<a href="{up}glossary.html">Glossary</a><a href="{up}disclaimer.html">Disclaimer</a><a href="{up}errata.html">Errata</a>'
            f'<a href="{up}cite.html">Cite</a><a href="{up}about.html">About</a>'
            f'<a href="{up}contribute.html">Contribute</a>'
            f'<span>By M. Nguyen (<a href="{attr(AUTHOR)}" rel="noopener">LinkedIn</a>), with Claude (Anthropic)</span>'
            f'</footer>')


SITE_URL = CFG['COURSE_URL'].rstrip('/') + '/'
REV = json.loads((root / 'review_record.json').read_text(encoding='utf-8')) if (root / 'review_record.json').exists() else None
SEO_T = json.loads((root / 'seo_titles.json').read_text(encoding="utf-8")) if (root / 'seo_titles.json').exists() else {}


def canon(path):
    return SITE_URL + (path[:-len('index.html')] if path.endswith('index.html') else path)


def seo_tags(title, desc, path, kind='website', image=None):
    if path is None:
        return ''
    u = canon(path)
    img = SITE_URL + (image or 'og-card.png')
    return (f'<link rel="canonical" href="{attr(u)}">\n<meta property="og:url" content="{attr(u)}">\n'
            f'<meta property="og:type" content="{kind}">\n<meta property="og:site_name" content="Open Ultrasound Lab">\n'
            f'<meta property="og:image" content="{attr(img)}">\n<meta property="og:image:width" content="1200">\n'
            f'<meta property="og:image:height" content="630">\n<meta property="og:image:alt" content="Open Ultrasound Lab: free interactive ultrasound course">\n'
            f'<meta name="twitter:card" content="summary_large_image">\n<meta name="author" content="M. Nguyen">\n')


def jsonld(obj):
    return '<script type="application/ld+json">' + json.dumps(obj, ensure_ascii=False).replace('</', '<\\/') + '</script>\n'


AUTHOR_LD = {'@type': 'Person', 'name': 'M. Nguyen', 'url': AUTHOR, 'sameAs': [AUTHOR, f"https://orcid.org/{CFG.get('ORCID', '')}"]}
COURSE_LD = {'@type': 'Course', 'name': 'Open Ultrasound Lab', '@id': SITE_URL + '#course', 'url': SITE_URL,
             'description': f'A free, open, interactive course on the mathematics, physics, hardware and signal processing of ultrasound imaging: {len(MODS)} modules with live demos and MATLAB/Octave labs.',
             'provider': {'@type': 'Person', 'name': 'M. Nguyen', 'url': AUTHOR}, 'author': AUTHOR_LD,
             'isAccessibleForFree': True, 'inLanguage': 'en', 'license': 'https://creativecommons.org/licenses/by/4.0/',
             'educationalLevel': 'Graduate / professional', 'teaches': 'Ultrasound signal processing, beamforming, transducers, Doppler, elastography, ULM, sound speed estimation, aberration correction',
             'offers': {'@type': 'Offer', 'category': 'Free', 'price': 0, 'priceCurrency': 'USD'},
             'hasCourseInstance': {'@type': 'CourseInstance', 'courseMode': 'Online', 'courseWorkload': 'PT60H'}}
if HAS_DOI:
    COURSE_LD['identifier'] = f"https://doi.org/{CFG['DOI']}"


def head(title, desc, depth, extra='', path=None, kind='website', image=None):
    return ('<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
            '<meta name="viewport" content="width=device-width,initial-scale=1,viewport-fit=cover">\n'
            f'<title>{esc(title)}</title>\n<meta name="description" content="{attr(desc)}">\n'
            f'<meta property="og:title" content="{attr(title)}">\n<meta property="og:description" content="{attr(desc)}">\n'
            + seo_tags(title, desc, path, kind, image)
            + f'<link rel="icon" href="{"../" * depth}favicon.svg" type="image/svg+xml">\n<link rel="icon" href="{"../" * depth}favicon-32.png" sizes="32x32" type="image/png">\n<link rel="apple-touch-icon" href="{"../" * depth}apple-touch-icon.png">\n'
            + THEME_JS + '\n' + HEAD_CSS + '\n' + SITE_CSS + '\n' + search_script(depth) + extra + '</head>\n')


MARK = '<svg class="mark" viewBox="0 0 26 22" width="26" height="22" aria-hidden="true"><path class="mk-w" d="M3 11 Q13 1 23 11"/><path class="mk-w mk-w2" d="M6 13 Q13 6 20 13"/><rect class="mk-e" x="2" y="17" width="3" height="4" rx=".5"/><rect class="mk-e" x="7" y="17" width="3" height="4" rx=".5"/><rect class="mk-e" x="12" y="17" width="3" height="4" rx=".5"/><rect class="mk-e" x="17" y="17" width="3" height="4" rx=".5"/><rect class="mk-e" x="22" y="17" width="3" height="4" rx=".5"/></svg>'
ICON_SEARCH = '<svg viewBox="0 0 20 20" width="20" height="20" aria-hidden="true"><circle cx="8.5" cy="8.5" r="6" fill="none" stroke="currentColor" stroke-width="1.8"/><path d="M13 13 L18 18" stroke="currentColor" stroke-width="1.8" stroke-linecap="round"/></svg>'
ICON_THEME = ('<button class="thm" type="button" onclick="oulToggleTheme()" aria-label="Switch between light and dark mode" title="Light / dark mode">'
              '<svg class="i-moon" viewBox="0 0 20 20" width="20" height="20" aria-hidden="true"><path d="M15.5 12.6A6.5 6.5 0 0 1 7.4 4.5a6.5 6.5 0 1 0 8.1 8.1z" fill="none" stroke="currentColor" stroke-width="1.7" stroke-linejoin="round"/></svg>'
              '<svg class="i-sun" viewBox="0 0 20 20" width="20" height="20" aria-hidden="true"><circle cx="10" cy="10" r="3.6" fill="none" stroke="currentColor" stroke-width="1.7"/><path d="M10 1.8v2.2M10 16v2.2M1.8 10h2.2M16 10h2.2M4.2 4.2l1.6 1.6M14.2 14.2l1.6 1.6M4.2 15.8l1.6-1.6M14.2 5.8l1.6-1.6" stroke="currentColor" stroke-width="1.7" stroke-linecap="round"/></svg></button>')
THEME_JS = ("<script>(function(){try{var t=localStorage.getItem('oul-theme');if(t==='light'||t==='dark')document.documentElement.setAttribute('data-theme',t);}catch(e){}"
            "window.oulToggleTheme=function(){var d=document.documentElement,c=d.getAttribute('data-theme')||(window.matchMedia&&matchMedia('(prefers-color-scheme: dark)').matches?'dark':'light'),n=c==='dark'?'light':'dark';"
            "d.setAttribute('data-theme',n);try{localStorage.setItem('oul-theme',n);}catch(e){}};"
            "var sync=function(){var v=null;try{v=localStorage.getItem('oul-theme');}catch(e){}var d=document.documentElement;if((v==='light'||v==='dark')&&d.getAttribute('data-theme')!==v)d.setAttribute('data-theme',v);};"
            "addEventListener('pageshow',function(e){if(e.persisted)sync();});addEventListener('storage',function(e){if(e.key==='oul-theme')sync();});})();</script>")
ICON_MENU = '<svg viewBox="0 0 22 22" width="22" height="22" aria-hidden="true"><path d="M3 6h16M3 11h16M3 16h16" stroke="currentColor" stroke-width="1.8" stroke-linecap="round"/></svg>'


# ---------------------------------------------------------------- Essentials (the short companion at /essentials/)
# essentials/ holds the ready-built pages; essentials/links.json maps every module here to the Essentials module that introduces it.
ESS = root / 'essentials'
ESS_L = json.loads((ESS / 'links.json').read_text(encoding='utf-8')) if (ESS / 'links.json').exists() else None


def ess_line(n, depth):
    """'New to this topic?' line in a module header."""
    k, slug, title = ESS_L['oul'][str(n)]
    return (f'<p class="builds ess-line"><span class="lbl">New to this topic?</span> Start with '
            f'<a href="{"../" * depth}essentials/{slug}/index.html">{esc(title)}</a> in Essentials, the short visual version.</p>')


def essentials_pages():
    if not ESS_L:
        return 0
    shutil.copytree(ESS, PUB / 'essentials', ignore=shutil.ignore_patterns('links.json'), dirs_exist_ok=True)
    nav = json.loads((ESS / 'nav.js').read_text(encoding='utf-8').split('window.NAV=', 1)[1])
    bags = {}
    if (ESS / 'find.js').exists():
        bags = {(a, b): w for a, b, w in json.loads((ESS / 'find.js').read_text(encoding='utf-8').split('window.FIND=', 1)[1].split(';window.oulEngine', 1)[0])}
    for slug, num, title, items in nav:
        key = 'e-' + slug
        SEARCH_INDEX['mods'][key] = [title + ' (Essentials)', f'essentials/{slug}/index.html']
        SEARCH_INDEX['e'].append(['es', title, key, ''])
        for kind, i, q, t, w in items:
            if i:
                SEARCH_INDEX['e'].append(['es', (('Demo ' if kind == 'd' else '') + q + ' ' + t).strip() + (f' · {w}' if w else ''), key, i, bags.get((slug, i), '')])
    for f in sorted((PUB / 'essentials').rglob('*.html')):
        written.append(str(f.relative_to(PUB)).replace('\\', '/'))
    return len(nav)


def topbar(depth, cur=''):
    up = '../' * depth
    def a(h, t, k):
        return f'<a href="{up}{h}"' + (' aria-current="page"' if k == cur else '') + f'>{t}</a>'
    main = ([('essentials/index.html', 'Essentials', 'essentials')] if ESS_L else []) + [('map.html', 'Modules', 'map'), ('index.html#paths', 'Learning paths', 'paths'),
            ('explorers/index.html', 'Explorers', 'explorers')]
    more = [('formula-sheet/index.html', 'Formula sheet', 'sheet'), ('interview/index.html', 'Interview prep', 'interview'), ('glossary.html', 'Glossary', 'glossary'), ('about.html', 'About', 'about'),
            ('errata.html', 'Review &amp; errata', 'errata')]
    groups = [('Learn', main), ('Reference', [more[0], more[2], more[1]]), ('About', [('about.html', 'About this lab', 'about'), more[4]])]
    nav = ''.join(a(*i) for i in main)
    nav += ('<details class="more"><summary' + (' class="cur"' if cur in ('sheet', 'interview', 'glossary', 'about', 'errata') else '') + '>More</summary><div class="more-pop">'
            + ''.join(a(*i) for i in more) + '</div></details>')
    menu = ''.join(f'<div class="mgrp"><p>{g}</p>' + ''.join(a(*i) for i in items) + '</div>' for g, items in groups)
    js = ("<script>(function(){var t=document.currentScript.parentNode,b=t.querySelector('.ico-srch'),q=t.querySelector('.os-top input');"
          "if(b&&q)b.addEventListener('click',function(){var on=t.classList.toggle('searching');b.setAttribute('aria-expanded',on?'true':'false');if(on)q.focus();});"
          "t.querySelectorAll('details').forEach(function(d){d.addEventListener('toggle',function(){if(d.open)t.querySelectorAll('details').forEach(function(o){if(o!==d)o.open=false;});});});"
          "t.querySelectorAll('details a').forEach(function(l){l.addEventListener('click',function(){t.querySelectorAll('details[open]').forEach(function(d){d.open=false;});});});document.addEventListener('keydown',function(e){if(e.key==='Escape')t.querySelectorAll('details[open]').forEach(function(d){d.open=false;});});document.addEventListener('click',function(e){if(!t.contains(e.target))t.querySelectorAll('details[open]').forEach(function(d){d.open=false;});});})();</script>")
    return (f'<a class="skip" href="#main">Skip to content</a><header class="top"><a class="brand" href="{up}index.html">{MARK}<span>Open Ultrasound Lab</span></a>'
            f'<nav class="main" aria-label="Site">{nav}</nav>{search_box("top", depth)}'
            f'<button class="ico ico-srch" type="button" aria-label="Search the course" aria-expanded="false">{ICON_SEARCH}</button>{ICON_THEME}'
            f'<details class="menu"><summary class="ico" aria-label="Menu">{ICON_MENU}</summary><nav class="menu-pop" aria-label="Site menu">{menu}</nav></details>'
            f'{js}</header>\n')


def static_page(path, title, desc, body, cur='', mathjax=False, ld=None):
    depth = path.count('/')
    extra = ''
    tail = ''
    if mathjax:
        cfg = re.sub(r'\nwindow\.Lab &&.*?\n', '\n', MJ_CFG)
        tail = cfg + '\n' + mj_tag(depth) + '\n'
    if ld:
        extra += jsonld(ld)
    out = (head(title, desc, depth, extra, path) + '<body>\n' + topbar(depth, cur)
           + f'<main id="main" class="page">\n{body}\n{footer(depth)}\n</main>\n' + tail + '</body>\n</html>\n')
    write(path, out)


written = []
def write(path, text):
    p = PUB / path
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")
    written.append(path)


# ---------------------------------------------------------------- module pages
def rail_html(cur):
    from_dir = posixpath.dirname(MODS[cur]['url'])
    up = rel('.', from_dir) if from_dir else '.'
    up = up + '/'
    h = [f'<aside class="rail site-rail" aria-label="Course modules">',
         f'<a class="brand" href="{up}index.html">{MARK}<span class="bt"> Open Ultrasound Lab</span><small>Math · physics · hardware · signal processing</small></a>',
         f'<div class="quick">' + (f'<a href="{up}essentials/index.html">Essentials</a>' if ESS_L else '') + f'<a href="{up}map.html">All sections and demos</a><a href="{up}index.html#paths">Learning paths</a><a href="{up}formula-sheet/index.html">Formula sheet</a>'
         f'<a href="{up}explorers/index.html">Explorers</a><a href="{up}interview/index.html">Interview prep</a></div>', search_box('rail', 2)]
    for i, (ro, name, a, z) in enumerate(PARTS, 1):
        links = []
        for n in range(a, z + 1):
            if n not in MODS:
                continue
            href = '#top' if n == cur else rel(MODS[n]['url'], from_dir)
            ac = ' aria-current="page"' if n == cur else ''
            links.append(f'<a class="nav" href="{href}" data-view="m{n}"{ac}><span class="num">{n:02d}</span><span class="t">{esc(MODS[n]["short"])}</span></a>')
        nav = '<nav>' + ''.join(links) + '</nav>'
        label = f'Part {ro} · {esc(name)}'
        if part_of(cur) == i:
            h.append(f'<div class="part cur p{i}"><h4>{label}</h4>{nav}</div>')
        else:
            h.append(f'<details class="part p{i}"><summary>{label}</summary>{nav}</details>')
    mparts = []
    for i, (ro, name, a, z) in enumerate(PARTS, 1):
        ml = ''.join(f'<a href="{"#top" if n == cur else rel(MODS[n]["url"], from_dir)}"' + (' aria-current="page"' if n == cur else '') + f'><span class="num">{n:02d}</span>{esc(MODS[n]["short"])}</a>'
                     for n in range(a, z + 1) if n in MODS)
        mparts.append(f'<details class="mpart p{i}"' + (' open' if part_of(cur) == i else '') + f'><summary>Part {ro} · {esc(name)}</summary>{ml}</details>')
    site = ''.join(f'<a href="{up}{hh}">{tt}</a>' for hh, tt in [('index.html', 'Home')] + ([('essentials/index.html', 'Essentials')] if ESS_L else []) + [('map.html', 'All sections and demos'), ('index.html#paths', 'Learning paths'), ('formula-sheet/index.html', 'Formula sheet'),
                                                                  ('explorers/index.html', 'Explorers'), ('glossary.html', 'Glossary'), ('interview/index.html', 'Interview prep'),
                                                                  ('errata.html', 'Review &amp; errata'), ('about.html', 'About')])
    h.append(ICON_THEME.replace('class="thm"', 'class="thm thm-ph"'))
    h.append(f'<details class="rmenu"><summary class="ico" aria-label="Menu">{ICON_MENU}</summary><div class="rmenu-pop">{search_box("menu", 2)}'
             f'<p class="mh">All modules</p>{"".join(mparts)}<p class="mh">Site</p><div class="msite">{site}</div></div></details>')
    h.append("<script>(function(){var d=document.currentScript.previousElementSibling;if(!d)return;var close=function(){d.open=false;};"
             "d.querySelectorAll('.rmenu-pop a').forEach(function(l){l.addEventListener('click',close);});"
             "document.addEventListener('keydown',function(e){if(e.key==='Escape')close();});"
             "document.addEventListener('click',function(e){if(!d.contains(e.target))close();});})();</script>")
    h.append('</aside>')
    return '\n'.join(h)


SHELL_FIXES = [
    ("function show(id) {", "const SINGLE = (document.body && document.body.dataset.single) || '';\n  function show(id) {"),
    ("try { localStorage.setItem('sp-lab-view', id); } catch (e) {}", "if (!SINGLE) { try { localStorage.setItem('sp-lab-view', id); } catch (e) {} }"),
    ("document.title = 'Signal Processing Lab';", ""),
    ("window.addEventListener('hashchange', () => { show(location.hash.slice(1) || 'home'); window.scrollTo(0, 0); });",
     "if (!SINGLE) window.addEventListener('hashchange', () => { show(location.hash.slice(1) || 'home'); window.scrollTo(0, 0); });"),
    ("let start = location.hash.slice(1); if (!start) {", "let start = SINGLE || location.hash.slice(1); if (!start) {"),
]
# keep a section anchor in view after fonts / MathJax change the layout
ANCHOR_JS = '''<style>
.oul-lk { display: inline-flex; align-items: center; justify-content: center; width: 32px; height: 32px; margin-left: 4px; vertical-align: middle; color: var(--muted); border-radius: 6px; } .oul-lk:hover { color: var(--accent); background: var(--grid); }
.oul-lk svg { width: 16px; height: 16px; } .demo-head .oul-lk { margin: -8px -8px -8px auto; }
#oul-toast { position: fixed; left: 50%; bottom: 24px; transform: translateX(-50%); background: var(--ink); color: var(--paper); font: 600 .92rem/1.3 var(--f-display); padding: 10px 16px; border-radius: 8px; z-index: 60; max-width: calc(100vw - 32px); }
@media print { .oul-lk { display: none; } }
</style>
<script>
/* share a link to any section or demo */
(function () {
  var S = '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" aria-hidden="true"><path d="M10 14a4 4 0 0 0 6 0l3-3a4 4 0 0 0-6-6l-1 1M14 10a4 4 0 0 0-6 0l-3 3a4 4 0 0 0 6 6l1-1"/></svg>', to;
  function toast(t) { var e = document.getElementById('oul-toast'); if (!e) { e = document.createElement('div'); e.id = 'oul-toast'; e.setAttribute('role', 'status'); document.body.appendChild(e); } e.textContent = t; e.hidden = false; clearTimeout(to); to = setTimeout(function () { e.hidden = true; }, 2200); }
  function add(host, id, what) {
    var a = document.createElement('a'); a.className = 'oul-lk'; a.href = '#' + id; a.setAttribute('aria-label', 'Copy a link to this ' + what); a.title = 'Copy link'; a.innerHTML = S;
    a.addEventListener('click', function (e) {
      e.preventDefault(); var u = location.href.split('#')[0] + '#' + id; history.replaceState(null, '', '#' + id);
      if (navigator.share && matchMedia('(pointer: coarse)').matches) { navigator.share({ title: document.title, url: u }).catch(function () {}); return; }
      if (navigator.clipboard && navigator.clipboard.writeText) navigator.clipboard.writeText(u).then(function () { toast('Link copied'); }, function () { toast(u); }); else toast(u);
    }); host.appendChild(a);
  }
  document.querySelectorAll('main h2[id^="m"]').forEach(function (h) { if (h.querySelector('.sec')) add(h, h.id, 'section'); });
  document.querySelectorAll('main .demo[id]').forEach(function (d) { var h = d.querySelector('.demo-head'); if (h) add(h, d.id, 'demo'); });
})();
</script>
<script>
(function () { if (!location.hash || location.hash === '#top') return;
  var go = function () { try { var el = document.getElementById(decodeURIComponent(location.hash.slice(1))); if (el) el.scrollIntoView(); } catch (e) {} };
  window.addEventListener('load', function () { go(); setTimeout(go, 600);
    var t = setInterval(function () { if (window.MathJax && MathJax.startup && MathJax.startup.promise) { clearInterval(t); MathJax.startup.promise.then(go); } }, 100);
    setTimeout(function () { clearInterval(t); }, 8000); });
})();
</script>'''

shell_body = shell[shell.index('<div class="app">'):]
for a, b in SHELL_FIXES:
    if a not in shell_body:
        sys.exit('shell.html changed; cannot apply fix: ' + a[:60])
    shell_body = shell_body.replace(a, b, 1)

# Explorers are loaded here, before the modules are linked, so that {{XP:slug}} links in module text can be checked against the EXPLORERS list.
# ---------------------------------------------------------------- explorers
# Standalone interactive demos at /explorers/<slug>/. Public sources live in explorers_src/:
#   explorers_src/registry.json          ordered list: {"slug", "badge", optional "dist", optional "changelog"}
#   explorers_src/<slug>/fragment.html   the explorer (style + markup + scripts; needs the shell's Lab helpers)
#   explorers_src/<slug>/meta.json       title, question, description, validation, module ("m23"), date, version
#   explorers_src/<slug>/og.png          optional share image (1200x630); default og-card.png
# A private build first syncs the newest fragment/meta from the registry's "dist" folder (a private working
# folder such as notes/<slug>/dist, absent in the public repo) into explorers_src/<slug>/, so the public repo
# can always rebuild from explorers_src/ alone.
XP_SRC = root / 'explorers_src'


def _xp_fallback_from_demo(demo):
    """Temporary stand-in: the explorer section, its own styles and page scripts from a standalone demo page."""
    s = demo.read_text(encoding='utf-8')
    body = s[s.index('<body'):]
    sec = re.search(r'<section class="view"[^>]*>(.*?)</section>\s*</main>', body, re.S)
    styles = [m for m in re.findall(r'<style>.*?</style>', body, re.S) if '.app {' not in m]
    scripts = [m for m in re.findall(r'<script\b[^>]*>.*?</script>', body, re.S)
               if m not in shell and 'window.MathJax' not in m and 'src=' not in m.split('>', 1)[0]]
    return '\n'.join(styles) + '\n' + (sec.group(1) if sec else '') + '\n' + '\n'.join(scripts)


def explorers_load():
    reg_f = XP_SRC / 'registry.json'
    if not reg_f.exists():
        return []
    out = []
    for ent in json.loads(reg_f.read_text(encoding='utf-8')):
        slug = ent['slug']
        d = XP_SRC / slug
        d.mkdir(parents=True, exist_ok=True)
        dist = root / ent['dist'] if ent.get('dist') else None
        if dist and (dist / f'{slug}_fragment.html').exists() and (dist / f'{slug}_meta.json').exists():
            for a, b in ((f'{slug}_fragment.html', 'fragment.html'), (f'{slug}_meta.json', 'meta.json')):
                if not (d / b).exists() or (d / b).read_bytes() != (dist / a).read_bytes():
                    shutil.copy2(dist / a, d / b)
                    print(f'explorers: synced {ent["dist"]}/{a} -> explorers_src/{slug}/{b}')
        if not (d / 'fragment.html').exists() and ent.get('fallback') and (root / ent['fallback']).exists():
            frag = _xp_fallback_from_demo(root / ent['fallback'])   # not written to explorers_src: stand-in only
        elif (d / 'fragment.html').exists():
            frag = (d / 'fragment.html').read_text(encoding='utf-8')
        else:
            print(f'explorers: {slug} has no fragment, skipped')
            continue
        meta = json.loads((d / 'meta.json').read_text(encoding='utf-8')) if (d / 'meta.json').exists() else {}
        meta = {**{k: v for k, v in ent.items() if k not in ('dist', 'fallback')}, **meta}
        meta.setdefault('title', slug); meta.setdefault('question', ''); meta.setdefault('description', meta['question'])
        mods = meta.get('modules') or [meta.get('module', '')]
        meta['mod_ns'] = [m for m in (int(re.sub(r'\D', '', str(v)) or 0) for v in mods) if m in MODS]
        meta['mod_n'] = meta['mod_ns'][0] if meta['mod_ns'] else None
        log = meta.get('changelog') or ent.get('changelog') or [{'version': meta.get('version', '1.0'), 'date': meta.get('date', DATE), 'note': 'First release.'}]
        meta['changelog'] = [c if isinstance(c, dict) else {'note': str(c)} for c in log]
        meta['badge'] = ent.get('badge') or clip(plain(meta.get('validation', '')).split(';')[0], 70)
        meta['slug'], meta['frag'], meta['url'] = slug, frag, f'explorers/{slug}/index.html'
        meta['og'] = (d / 'og.png') if (d / 'og.png').exists() else None
        out.append(meta)
    return out


EXPLORERS = explorers_load()


for _n, _M in MODS.items():   # glossary pre-pass: where each term is first used in its teaching module
    _b = re.sub(r'<script\b[^>]*>.*?</script>', '', _M['src'], flags=re.S)
    _b = re.sub(r'<h2>(<span class="sec">[\d.]+</span>Interview and qualifying-exam questions)</h2>', f'<h2 id="m{_n}-interview">\\1</h2>', _b, count=1)
    tag_terms(add_anchors(_b, _n), _n)


ROMAN = {i: p[0] for i, p in enumerate(PARTS, 1)}


def next_bar(n, body):
    """Previous/next bar at the end of a module, derived from the course structure so that Part boundaries are always right.
    A hand-written bar is kept only when both of its targets are the expected ones; otherwise it is regenerated."""
    pi = part_of(n)
    first = n == PARTS[pi - 1][2]
    exp_prev = '#home' if first else f'#m{n - 1}'
    nxt = n + 1 if (n + 1) in MODS else None
    m = re.search(r'<div class="next">(.*?)</div>', body, re.S)
    if m:
        hrefs = re.findall(r'<a\b[^>]*\bhref="([^"]*)"[^>]*>(.*?)</a>', m.group(1), re.S)
        ok = len(hrefs) == 2 and hrefs[0][0] == exp_prev
        if ok and nxt:
            h, t = hrefs[1]
            ok = h == f'#m{nxt}' or (h.startswith('{{PART') and re.match(r'^Part [IVX]+ · 0*%d\b' % nxt, plain(t)))
        elif ok:
            ok = hrefs[1][0] == '#home'
        if ok:
            return body
    prev = (f'<a href="#home">← Part {ROMAN[pi]} home</a>' if first
            else f'<a href="#m{n - 1}">← {n - 1:02d} {esc(MODS[n - 1]["short"])}</a>' if (n - 1) in MODS else '<a href="#home">← Home</a>')
    if nxt:
        lab = (f'Part {ROMAN[part_of(nxt)]} · ' if part_of(nxt) != pi else '') + f'{nxt:02d} {esc(MODS[nxt]["short"])}'
        nx = f'<a href="#m{nxt}">{lab} →</a>'
    else:
        nx = f'<a href="#home">Part {ROMAN[pi]} home →</a>'
    bar = f'<div class="next">{prev}{nx}</div>'
    if m:
        return body[:m.start()] + bar + body[m.end():]
    i = body.rindex('</section>')
    return body[:i] + '  ' + bar + '\n' + body[i:]

def map_items(body):
    """Sections and demos of one module in page order: (kind, id, number, title)."""
    out = []
    for m in re.finditer(r'<h2 id="([^"]+)">\s*<span class="sec">([\d.]+)</span>(.*?)</h2>', body, re.S):
        t = ptxt(m.group(3))
        if any(plain(m.group(3)).strip().startswith(k) for k, _ in STD_SECS):   # review and practice sections: listed in every module's own contents
            break
        out.append((m.start(), 's', m.group(1), m.group(2), t))
    for m in re.finditer(r'<div class="demo[^"]*" id="([^"]+)"[^>]*>(?:(?!<div class="demo[ "]).){0,2500}?<h3>(.*?)</h3>', body, re.S):
        tag = re.search(r'<span class="tag">Demo ([\d.]+)</span>', m.group(0))
        if tag:
            out.append((m.start(), 'd', m.group(1), tag.group(1), ptxt(m.group(2))))
    return [x[1:] for x in sorted(out)]


MAP_D = {}
link_count = 0
for n, M in MODS.items():
    from_dir = posixpath.dirname(M['url'])
    s = M['src']
    scripts = re.findall(r'<script\b[^>]*>.*?</script>', s, flags=re.S)
    body = re.sub(r'<script\b[^>]*>.*?</script>', '', s, flags=re.S).strip()
    # single-module page: section visible without a hash
    body = re.sub(r'(<section class="view" id="m%d"[^>]*?)\s+hidden(\s*>)' % n, r'\1\2', body, count=1)
    # stable anchor on the interview heading
    body = re.sub(r'<h2>(<span class="sec">[\d.]+</span>Interview and qualifying-exam questions)</h2>',
                  f'<h2 id="m{n}-interview">\\1</h2>', body, count=1)
    body = add_anchors(body, n)
    _ids = set(re.findall(r'\bid="([^"]+)"', body))
    def _fixref(mm):
        h = mm.group(1)
        if h in _ids: return mm.group(0)
        k = re.match(r'm(\d+)-s0*(\d+)-(\d+)$', h)
        if k:
            for cand in (f'm{k.group(1)}-s{int(k.group(2)):02d}-{k.group(3)}', f'm{k.group(1)}-s{int(k.group(2))}-{k.group(3)}', f'm{k.group(1)}-interview'):
                if cand in _ids and (cand != f'm{k.group(1)}-interview' or 'Interview' in body[body.find('id="' + cand + '"'):body.find('id="' + cand + '"') + 200]):
                    return f'href="#{cand}"'
        return mm.group(0)
    body = re.sub(r'href="#([^"]+)"', _fixref, body)
    if n in HEADER_V2:
        body = header_v2(body, n)
    body = compact_rules(body)
    body = next_bar(n, body)
    index_module(n, M, body)
    MAP_D[n] = map_items(body)
    body = inline_code(body)
    body, gl_used = tag_terms(body, n)
    files = re.findall(r'<code data-file="((?:matlab|python)/[^"]+)"', body)
    if files:
        seen = list(dict.fromkeys(files))
        links = ' · '.join(f'<a href="../../{f}" download>{esc(f.split("/")[-1])}</a>' for f in seen)
        bar = (f'<p class="dl-bar">Download the scripts: {links}. Base MATLAB R2019b+ or GNU Octave 8, no toolboxes; '
               f'<a href="{attr(REPO)}/tree/main/matlab">all scripts in the repository</a>'
               + (f'; Python labs need numpy and torch (<a href="{attr(REPO)}/tree/main/python">Python scripts in the repository</a>)' if any(f.startswith('python/') for f in seen) else '') + '.</p>')
        i = body.index('<details class="code"')
        body = body[:i] + bar + '\n' + body[i:]
    body, c1 = rewrite_links(body, from_dir, n)
    scripts_txt, c2 = rewrite_links('\n'.join(scripts), from_dir, n)
    link_count += c1 + c2
    title = (SEO_T[str(n)] if str(n) in SEO_T else f'{n:02d} · {M["title"]}') + ' | Open Ultrasound Lab'
    issue = f'{REPO}/issues/new?title=Module%20{n:02d}:%20'
    meta = (f'<div class="page-meta" id="top">{search_box("meta", 2)}<a href="{attr(issue)}">Report an error</a>'
            + (f'<a class="rv-badge" href="../../errata.html#review-m{n}" title="Review passes for this module">✓ Reviewed · {len(REV["modules"][str(n)]["passes"])} passes</a>' if REV and str(n) in REV['modules'] else f'<a href="../../errata.html">Errata</a>')
            + ICON_THEME.replace('class="thm"', 'class="thm thm-dt"') + '</div>')
    main = meta + '\n' + body + '\n' + footer(2)
    out = shell_body.replace('<!--RAIL-->', rail_html(n)).replace('<!--HOME-->', '').replace('<!--MODULES-->', main)
    js_terms = {t for t in set(GL_RX.findall('\n'.join(scripts))) if 'only' not in GL_BY[t] or n in GL_BY[t]['only']} if GL_RX else set()
    for t in js_terms - gl_used: GL_USED.setdefault(t, set()).add(n)
    out = out.replace('<!--MODULE-SCRIPTS-->', scripts_txt + '\n' + ANCHOR_JS + '\n' + gl_data(gl_used | js_terms, 2) + GL_JS)
    out = out.replace('<!--MATHJAX-->', mj_tag(2))
    secs = [re.sub(r'^\d+\.\d+\s*', '', ptxt(h)) for h in re.findall(r'<h2 id="m\d+-s[^"]*">(.*?)</h2>', body, re.S)]
    secs = [x for x in secs if x and not re.match(r'(Cheat sheet|Interview|Check yourself|References|Further reading|MATLAB|Summary)', x)]
    crumbs = {'@context': 'https://schema.org', '@type': 'BreadcrumbList', 'itemListElement': [
        {'@type': 'ListItem', 'position': 1, 'name': 'Open Ultrasound Lab', 'item': SITE_URL},
        {'@type': 'ListItem', 'position': 2, 'name': f'Module {n:02d}: {M["title"]}', 'item': canon(M['url'])}]}
    mld = {'@context': 'https://schema.org', '@type': 'LearningResource', 'teaches': secs[:20],
           'keywords': ', '.join(sorted(GL_BY[t]['f'] + f' ({t})' for t in gl_used)[:40]), 'name': f'Module {n:02d}: {M["title"]}', 'url': canon(M['url']),
           'description': clip(M['lede']), 'learningResourceType': 'Interactive course module', 'isAccessibleForFree': True,
           'inLanguage': 'en', 'license': 'https://creativecommons.org/licenses/by/4.0/', 'author': AUTHOR_LD,
           'isPartOf': {'@type': 'Course', '@id': SITE_URL + '#course', 'name': 'Open Ultrasound Lab', 'url': SITE_URL}}
    out = head(title, clip(M['lede']), 2, GL_CSS + jsonld(mld) + jsonld(crumbs), M['url'], 'article') + f'<body data-single="m{n}">\n' + out + '\n</body>\n</html>\n'
    leftover = re.findall(r'\{\{[A-Z][A-Z0-9_]+\}\}', out)
    if leftover:
        sys.exit(f'm{n}: unresolved placeholders {sorted(set(leftover))}')
    write(M['url'], out)


# ---------------------------------------------------------------- map of everything
def map_page():
    ns = sum(1 for v in MAP_D.values() for x in v if x[0] == 's')
    h = ['''<style>
.omap .find { margin-top: 12px; width: 100%; height: 46px; border: 1px solid var(--rule); border-radius: 8px; background: var(--panel); color: var(--ink); padding: 0 14px; font: 400 1rem var(--f-display); }
.omap .bar { display: flex; flex-wrap: wrap; gap: 8px; margin: 10px 0 4px; } .omap .cnt { color: var(--muted); min-height: 1.4em; margin: 4px 0 0; }
.omap h2 { margin: 26px 0 8px; font-size: 1.25rem; } .omap details { border: 1px solid var(--rule); border-radius: 8px; background: var(--panel); margin: 8px 0; padding: 0 14px; }
.omap summary { cursor: pointer; padding: 12px 0; font: 600 1.02rem/1.35 var(--f-display); } .omap summary b { color: var(--accent); margin-right: .35em; }
.omap .go { font: .95rem/1.5 var(--f-display); margin: 0 0 6px; } .omap ul { list-style: none; margin: 0; padding: 0 0 10px; } .omap li { margin: 0; break-inside: avoid; }
.omap li a { display: block; padding: 8px 0; border-top: 1px solid var(--grid); text-decoration: none; color: var(--ink); font: .97rem/1.35 var(--f-display); } .omap li a:hover { color: var(--accent); } .omap li span { color: var(--muted); margin-right: .35em; } .omap li.d span { color: var(--sig2); }
.omap [hidden] { display: none; } @media (min-width: 900px) { .omap ul { columns: 2; column-gap: 28px; } }
</style>''', f'<div class="omap"><h1>All modules, sections and demos</h1><p class="lede">{len(MAP_D)} modules, {ns} sections and every numbered demo, each with its own link.</p>'
         '<input class="find" id="omq" type="search" placeholder="Find a section or demo" aria-label="Find a section or demo">'
         '<div class="bar" role="group" aria-label="Show"><button class="btn" type="button" data-f="a" aria-pressed="true">Everything</button><button class="btn" type="button" data-f="s" aria-pressed="false">Sections</button><button class="btn" type="button" data-f="d" aria-pressed="false">Demos</button><button class="btn" type="button" id="omo">Open all</button></div><p class="cnt" id="omn" role="status"></p>']
    for i, (ro, name, a, z) in enumerate(PARTS, 1):
        h.append(f'<h2 id="part-{i}">Part {ro} · {esc(name)}</h2>')
        for n in range(a, z + 1):
            if n not in MODS:
                continue
            u = MODS[n]['url']
            simp = ''
            if ESS_L:
                k, slug, t = ESS_L['oul'][str(n)]
                simp = f' · Simpler: <a href="essentials/{slug}/index.html">{esc(t)}</a>'
            h.append(f'<details id="m-{n}"><summary><b>{n:02d}</b> {esc(MODS[n]["title"])}</summary><p class="go"><a href="{u}">Open the module</a>{simp}</p><ul>'
                     + ''.join(f'<li class="{k}"><a href="{u}#{i_}"><span>{"Demo " if k == "d" else ""}{q.lstrip("0")}</span> {esc(t)}</a></li>' for k, i_, q, t in MAP_D[n]) + '</ul></details>')
    h.append('''</div><script>(function () {
  var q = document.getElementById('omq'), M = [].slice.call(document.querySelectorAll('.omap details')), B = [].slice.call(document.querySelectorAll('.omap [data-f]')), o = document.getElementById('omo'), n = document.getElementById('omn'), f = 'a';
  function lab() { o.textContent = M.some(function (m) { return !m.hidden && !m.open; }) ? 'Open all' : 'Close all'; }
  function go() {
    var v = q.value.trim().toLowerCase().split(/\\s+/).filter(Boolean), on = v.length || f !== 'a', c = 0;
    var hit = function (t) { t = t.toLowerCase(); return v.every(function (w) { return t.indexOf(w) >= 0; }); };
    M.forEach(function (m) { var own = v.length && hit(m.querySelector('summary').textContent), k = 0;
      m.querySelectorAll('li').forEach(function (l) { var ok = (f === 'a' || l.className === f) && (!v.length || own || hit(l.textContent)); l.hidden = !ok; if (ok) k++; });
      c += k; m.hidden = !!on && !k; m.open = !!on && k > 0; });
    document.querySelectorAll('.omap h2').forEach(function (h) { var e = h.nextElementSibling, s = 0; while (e && e.tagName === 'DETAILS') { if (!e.hidden) s++; e = e.nextElementSibling; } h.hidden = !s; });
    n.textContent = on ? c + ' found' : ''; lab();
  }
  q.addEventListener('input', go); B.forEach(function (b) { b.addEventListener('click', function () { f = b.dataset.f; B.forEach(function (x) { x.setAttribute('aria-pressed', x === b ? 'true' : 'false'); }); go(); }); });
  o.addEventListener('click', function () { var op = M.some(function (m) { return !m.hidden && !m.open; }); M.forEach(function (m) { m.open = op; }); lab(); });
})();</script>''')
    static_page('map.html', 'All modules, sections and demos | Open Ultrasound Lab', f'Every module, section and live demo of Open Ultrasound Lab on one page, each with its own link.', '\n'.join(h), 'map')


map_page()


# ---------------------------------------------------------------- interview page
def interview_page():
    parts_html, toc, total = [], [], 0
    for n, M in MODS.items():
        s = M['src']
        i = s.find('Interview and qualifying-exam questions')
        if i < 0:
            continue
        j = s.find('<h2', i + 10)
        seg = s[i:j if j > 0 else len(s)]
        qs = []
        for m in re.finditer(r'<details class="quiz"', seg):
            qs.append(seg[m.start():balanced(seg, m.start(), 'details')])
        if not qs:
            continue
        total += len(qs)
        qhtml, _ = rewrite_links('\n'.join(qs), 'interview', n)
        href = '../' + M['url'] + f'#m{n}-interview'
        toc.append(f'<li><span class="num">{n:02d}</span><a href="#iv-m{n}">{esc(M["short"])}</a></li>')
        parts_html.append(f'<section class="iv-mod" id="iv-m{n}"><h2><span class="n">{n:02d}</span>'
                          f'<a href="../{M["url"]}">{esc(M["title"])}</a></h2>'
                          f'<p class="muted">{len(qs)} questions · <a href="{href}">open in the module</a></p>\n{qhtml}</section>')
    body = (f'<div class="hero"><h1>Interview preparation</h1><p class="lede">{total} interview and qualifying-exam questions '
            f'from all {len(MODS)} modules, each with a model answer and the follow-up an interviewer would ask next. '
            'Tags mark the level: screen, onsite or research. Click a question to reveal the answer.</p></div>'
            f'<h2>Modules</h2><ul class="iv-toc">{"".join(toc)}</ul>\n' + '\n'.join(parts_html))
    static_page('interview/index.html', 'Interview preparation — Open Ultrasound Lab',
                f'{total} ultrasound interview and qualifying-exam questions with model answers, grouped by module.',
                body, 'interview', mathjax=True)
    return total


n_questions = interview_page()


SHELL_TAIL = shell_body[shell_body.index('<script>'):]   # shell scripts (Lab helpers, MathJax config) after the app grid
XP_INTRO = ('Standalone interactive demos, each linked to the module that explains it; each says how it was checked (against an independent simulation, Field II or the governing equations). '
            'New ones are added regularly.')


def explorer_card(x, up):
    mod = (('Related: ' + ' · '.join(f'<a href="{up}{MODS[m]["url"]}">Module {m:02d}</a>' for m in x['mod_ns'])) if x['mod_ns'] else '')
    return (f'<article class="xp-card"><h2><a href="{up}explorers/{x["slug"]}/index.html">{esc(x["title"])}</a></h2>'
            f'<p class="xp-q">{esc(x["question"])}</p>'
            f'<span class="xp-badge" title="{attr(plain(x.get("validation", "")))}">{esc(x["badge"])}</span>'
            f'<p class="xp-meta">{esc(x.get("date", ""))} · v{esc(str(x.get("version", "1.0")))}</p>'
            f'<div class="xp-act"><a class="btn solid" href="{up}explorers/{x["slug"]}/index.html">Open</a>{mod}</div></article>')


def explorers_pages():
    if not EXPLORERS:
        static_page('explorers/index.html', 'Explorers — Open Ultrasound Lab', XP_INTRO,
                    f'<div class="hero"><h1>Explorers</h1><p class="lede xp-intro">{esc(XP_INTRO)}</p></div><p>None yet.</p>', 'explorers')
        return 0
    cards = ''.join(explorer_card(x, '../') for x in EXPLORERS)
    ld = {'@context': 'https://schema.org', '@type': 'ItemList', 'name': 'Open Ultrasound Lab Explorers',
          'itemListElement': [{'@type': 'ListItem', 'position': i + 1, 'url': canon(x['url']), 'name': x['title']} for i, x in enumerate(EXPLORERS)]}
    static_page('explorers/index.html', 'Explorers — Open Ultrasound Lab',
                'Standalone interactive ultrasound demos, each linked to the module that explains it and checked against an independent simulation, Field II or the governing equations.',
                f'<div class="hero"><h1>Explorers</h1><p class="lede xp-intro">{esc(XP_INTRO)}</p></div>\n<div class="xp-grid">{cards}</div>', 'explorers', ld=ld)
    SEARCH_INDEX['mods']['x'] = ['Explorers', 'explorers/index.html']
    SEARCH_INDEX['e'].append(['xp', 'Explorers: ' + XP_INTRO, 'x', ''])
    for x in EXPLORERS:
        path, depth, slug = x['url'], 2, x['slug']
        up = '../' * depth
        frag = x['frag']
        scripts = re.findall(r'<script\b[^>]*>.*?</script>', frag, flags=re.S)
        body = re.sub(r'<script\b[^>]*>.*?</script>', '', frag, flags=re.S).strip()
        vid = f'xp-{slug}'
        rel_mod = (' · '.join(f'<a href="{up}{MODS[m]["url"]}">Module {m:02d}: {esc(MODS[m]["title"])}</a>' for m in x['mod_ns']) or '—')
        log = ''.join(f'<li>' + ' · '.join(esc(str(v)) for v in ((('v' + str(c['version'])) if c.get('version') else ''), c.get('date', ''), c.get('note', '')) if v) + '</li>'
                      for c in x['changelog'])
        about = (f'<section class="xp-about" aria-labelledby="{vid}-about"><h2 id="{vid}-about">About this explorer</h2><dl>'
                 f'<dt>Related module{'s' if len(x['mod_ns']) > 1 else ''}</dt><dd>{rel_mod}</dd>'
                 + (f'<dt>Validation</dt><dd>{esc(plain(x["validation"]))}</dd>' if x.get('validation') else '')
                 + (f'<dt>Credit</dt><dd>{esc(plain(x["credit"]))}</dd>' if x.get('credit') else '')
                 + f'<dt>Changelog</dt><dd><ul>{log}</ul></dd></dl></section>')
        crumb = (f'<nav class="xp-crumb" aria-label="Breadcrumb"><a href="../index.html">Explorers</a><span aria-hidden="true">›</span>'
                 f'<span aria-current="page">{esc(x["title"])}</span></nav>')
        main = (f'<main id="main" class="page xp-wide">\n{crumb}\n<section class="view xp-frag" id="{vid}" data-title="{attr(x["title"])}">\n{body}\n</section>\n'
                f'{about}\n{footer(depth)}\n</main>\n')
        tail = SHELL_TAIL.replace('<!--MATHJAX-->', mj_tag(depth)).replace('<!--MODULE-SCRIPTS-->', '\n'.join(scripts))
        img = None
        if x['og']:
            (PUB / 'explorers' / slug).mkdir(parents=True, exist_ok=True)
            shutil.copy2(x['og'], PUB / 'explorers' / slug / 'og.png')
            img = f'explorers/{slug}/og.png'
        for f in sorted((XP_SRC / slug).iterdir()):   # media next to the page (video, poster, captions)
            if f.suffix.lower() in ('.mp4', '.webm', '.jpg', '.jpeg', '.vtt') or (f.suffix.lower() == '.png' and f.name != 'og.png'):
                (PUB / 'explorers' / slug).mkdir(parents=True, exist_ok=True)
                shutil.copy2(f, PUB / 'explorers' / slug / f.name)
        title = f'{x["title"]} — Explorer | Open Ultrasound Lab'
        desc = clip(plain(x['question'] + ' ' + x['description']))
        xld = {'@context': 'https://schema.org', '@type': 'LearningResource', 'name': x['title'], 'url': canon(path), 'description': desc,
               'learningResourceType': 'Interactive simulation', 'isAccessibleForFree': True, 'inLanguage': 'en',
               'license': 'https://creativecommons.org/licenses/by/4.0/', 'author': AUTHOR_LD, 'version': str(x.get('version', '')),
               'dateModified': x.get('date', DATE), 'isPartOf': {'@type': 'Course', '@id': SITE_URL + '#course', 'name': 'Open Ultrasound Lab', 'url': SITE_URL}}
        crumbs = {'@context': 'https://schema.org', '@type': 'BreadcrumbList', 'itemListElement': [
            {'@type': 'ListItem', 'position': 1, 'name': 'Open Ultrasound Lab', 'item': SITE_URL},
            {'@type': 'ListItem', 'position': 2, 'name': 'Explorers', 'item': canon('explorers/index.html')},
            {'@type': 'ListItem', 'position': 3, 'name': x['title'], 'item': canon(path)}]}
        out = (head(title, desc, depth, jsonld(xld) + jsonld(crumbs), path, 'article', img) + f'<body data-single="{vid}">\n'
               + topbar(depth, 'explorers') + main + tail + '\n</body>\n</html>\n')
        write(path, out)
        key = f'x-{slug}'
        SEARCH_INDEX['mods'][key] = [f'Explorer: {x["title"]}', path]
        SEARCH_INDEX['e'].append(['xp', ptxt(f'{x["title"]}: {x["question"]} {x["description"]}'), key, ''])
    return len(EXPLORERS)


n_explorers = explorers_pages()


# ---------------------------------------------------------------- landing page
def count(pat):
    return sum(len(re.findall(pat, M['src'])) for M in MODS.values())


n_demos = count(r'<div class="demo"')
n_eq = count(r'<div class="eqn(?: key)?" id=')
n_lit = count(r'<div class="litfig"')
n_scripts = len(list((root / 'matlab').glob('m*.m')))
# 17 Dec 2026 (F4): state the "From the field" coverage as it is (modules 39-45 do not have the block yet)
_fm = sorted(k for k, m_ in MODS.items() if 'class="field"' in m_['src'])
if len(_fm) == len(MODS):
    FIELD_PHRASE, FIELD_PHRASE2 = ' and practical lessons "From the field"', ' and with practical lessons from industry practice'
else:
    _rng = f'Modules {_fm[0]}–{_fm[-1]}' if _fm == list(range(_fm[0], _fm[-1] + 1)) else 'most modules'
    FIELD_PHRASE, FIELD_PHRASE2 = f' (and, in {_rng}, practical lessons "From the field")', f' (in {_rng}, also with practical lessons from industry practice)'




def landing():
    els, labs = [], []
    for i, (ro, name, a, z) in enumerate(PARTS, 1):
        for n in range(a, z + 1):
            if n in MODS:
                ttl = attr(f'{n:02d} {MODS[n]["title"]}')
                els.append(f'<a class="el p{i}" href="{MODS[n]["url"]}" data-n="{n}" title="{ttl}" aria-label="{ttl}">{n:02d}</a>')
        zz = max([n for n in MODS if a <= n <= z] or [a])
        if any(a <= n <= z for n in MODS):
            labs.append(f'<span class="plab p{i}" style="grid-column: {a} / {zz + 1}">Part {ro} · {esc(name)}</span>')
    aperture = (f'<div class="aperture" id="aperture" style="--nmods:{max(MODS)}">' + ''.join(els) + ''.join(labs) + '</div>')

    tiers = []
    for i, (ro, name, a, z) in enumerate(PARTS, 1):
        items = ''.join(
            f'<li><span class="num">{n:02d}</span><span><a href="{MODS[n]["url"]}">{esc(MODS[n]["title"])}</a>'
            + (f'<small>{esc(MODS[n]["sub"])}</small>' if MODS[n]['sub'] else '') + '</span></li>'
            for n in range(a, z + 1) if n in MODS)
        lede = part_lede.get(i, '')
        first = clip(lede.split('. ')[0] + '.', 220) if lede else ''
        have = [n for n in range(a, z + 1) if n in MODS]
        tiers.append(f'<div class="tier p{i}" id="part-{i}"><h3>Part {ro} · {esc(name)}</h3>'
                     + (f'<p class="sub">Modules {a:02d}–{z:02d}</p>' if all(n in MODS for n in range(a, z + 1))
                        else f'<p class="sub">Module{"s" if len(have) > 1 else ""} {", ".join(f"{n:02d}" for n in have)} · more in preparation</p>')
                     + (f'<p class="muted" style="font-size:.9rem;margin:0 0 10px">{esc(first)}</p>' if first else '')
                     + f'<ol>{items}</ol></div>')

    paths, btns = [], []
    for key, name, desc, mods, *extra in PATHS:
        if mods is None:
            body = (f'<p>{esc(desc)}</p><p><a class="btn solid" href="interview/index.html" style="text-decoration:none;display:inline-block">'
                    f'Open the {n_questions} questions</a></p>')
            data = ''
        else:
            lis = ''.join(f'<li><span class="num">{n:02d}</span><a href="{MODS[n]["url"]}">{esc(MODS[n]["short"])}</a></li>' for n in mods if n in MODS)
            body = f'<p>{esc(desc)}</p><details class="pmods" open><summary>The {len(mods)} modules, in order</summary><ol>{lis}</ol></details>'
            if extra:   # optional section-level route: [(section number or page path, label)]
                def sec_link(k, lab):
                    if '/' in k:
                        return f'<a href="{k}">{esc(lab)}</a>'
                    n = int(k.split('.')[0])
                    return f'<a href="{MODS[n]["url"]}#m{n}-s{n}-{k.split(".")[1]}">{k} {esc(lab)}</a>' if n in MODS else ''
                body += '<p class="pmods-secs">Route by section: ' + ' → '.join(x for x in (sec_link(k, lab) for k, lab in extra[0]) if x) + '</p>'
            data = ' data-mods="' + ','.join(str(n) for n in mods) + '"'
        paths.append(f'<div class="path" id="path-{key}"{data}><h3>{esc(name)}</h3>{body}</div>')
        btns.append(f'<button class="btn" type="button" data-path="{key}" aria-pressed="false" aria-controls="path-{key}">{esc(name)}</button>')

    js = '''<script>
(function () {
  var ap = document.getElementById('aperture'), wrap = document.getElementById('paths-list'), bar = document.getElementById('pathbar');
  if (!ap || !wrap || !bar) return;
  var cards = wrap.querySelectorAll('.path'), btns = bar.querySelectorAll('button');
  bar.hidden = false; wrap.classList.add('js');
  function pick(key) {
    var mods = [];
    btns.forEach(function (b) { var on = b.dataset.path === key; b.setAttribute('aria-pressed', on ? 'true' : 'false'); });
    cards.forEach(function (c) { var on = !!key && c.id === 'path-' + key; c.hidden = !on; if (key && on && c.dataset.mods) mods = c.dataset.mods.split(',').map(Number); });
    ap.classList.toggle('has-path', mods.length > 0);
    ap.querySelectorAll('a.el').forEach(function (a) { a.classList.toggle('on', mods.indexOf(+a.dataset.n) >= 0); });
  }
  btns.forEach(function (b) { b.addEventListener('click', function () { pick(b.getAttribute('aria-pressed') === 'true' ? '' : b.dataset.path); }); });
  pick('');
})();
</script>'''

    xp_entry = (f'<p class="xp-entry"><span class="lbl">Explorers</span>{len(EXPLORERS)} standalone interactive demo{"s" if len(EXPLORERS) != 1 else ""}, each checked against an independent simulation. '
                f'<a href="explorers/index.html">Browse the explorers</a></p>') if EXPLORERS else ''
    body = f'''<div class="hero hero2">
  <div class="hero-text">
  <p class="eyebrow">Free · open · interactive</p>
  <h1>Open Ultrasound Lab</h1>
  <p class="lede">The mathematics, physics and signal processing behind ultrasound imaging, from phasors to beamforming, Doppler and getting a device cleared. Every idea comes with a figure you can change.</p>
  <div class="cta"><a class="btn solid" href="{MODS[min(MODS)]["url"]}">Start with module 01</a><a class="btn" href="#paths">Choose a learning path</a>{'<a class="btn" href="essentials/index.html">New to ultrasound? Essentials</a>' if ESS_L else ''}</div>
  <p class="statline">{len(MODS)} modules · {n_demos} live demos · {n_eq} equations · {n_scripts} MATLAB/Octave labs · {n_questions} interview questions · {len(GLOSS)} glossary terms</p>
  </div>
</div>
<section class="note" aria-labelledby="note-h">
  <div class="note-mark" aria-hidden="true">&ldquo;</div>
  <div class="note-body">
    <h2 id="note-h">Why I built this</h2>
    <p class="note-lead">I am an ultrasound engineer, and I am still learning every day.</p>
    <p>For years I wished the fundamentals, from phasors and the FFT to transducers, beamforming, the newest imaging methods and regulatory planning, were gathered in one place and explained with figures you can change. This is my attempt, built with the help of AI and shared freely, especially for students and young engineers who are just getting started.</p>
    <ul class="note-points">
      <li><b>Free.</b> Not a product; nothing to buy.</li>
      <li><b>Checked.</b> Formulas are recomputed in code; sources are cited.</li>
      <li><b>Imperfect.</b> Please tell me or contribute.</li>
    </ul>
    <p>If you can explain a topic better, please contribute. I hope it saves you some of the time it would have saved me.</p>
    <div class="note-sig"><span class="name">M. Nguyen</span><span class="role">Ultrasound engineer</span>
      <a class="btn small" href="{attr(AUTHOR)}" rel="noopener">LinkedIn</a><a class="btn small" href="{attr(REPO)}">GitHub</a></div>
  </div>
</section>
<div class="hero-maps">
  <div class="hero-map" id="paths">
    <p class="aperture-cap">The course as a {len(MODS)}-element array, one element per module. Select an element to open it, or light up a learning path:</p>
    {aperture}
    <div class="pathbar" id="pathbar" hidden>{"".join(btns)}</div>
    <div class="paths" id="paths-list">{"".join(paths)}</div>
  </div>
</div>
{xp_entry}





<h2 id="map">The seven parts</h2>
<div class="prose"><p>{len(MODS)} modules, {n_demos} interactive demos, {n_eq} numbered equations and {n_scripts} MATLAB/Octave scripts. Each module follows the same arc: an "In 60 seconds" summary{FIELD_PHRASE}, derivations with live figures and key takeaways per section, a visual summary, how experts think about it, a cheat sheet, interview questions, a MATLAB lab, a self-check, figures from the literature and further reading.</p></div>
<p><a class="btn" href="map.html">Every section and demo, with search</a></p>
<div class="map">{"".join(tiers)}</div>

<h2 id="different">What makes it different</h2>
<div class="diff">
  <div><h3>Key messages first</h3><p>Every module opens with an "In 60 seconds" summary of the messages an expert wants you to keep{FIELD_PHRASE2}, and every section ends with its key takeaways. Tap any abbreviation for its definition; the glossary has {len(GLOSS)} terms.</p></div>
  <div><h3>Every figure says where it comes from</h3><p>Each plot carries one of four badges: <span class="prov exact">Exact formula</span><span class="prov sim">Simulation</span><span class="prov model">Approx. model</span><span class="prov schem">Schematic</span>. Simulations name the solver that actually ran; approximate models state their assumptions beside the figure.</p></div>
  <div><h3>Runnable MATLAB and Octave</h3><p>{n_scripts} scripts in base MATLAB with no toolboxes. Each runs unchanged in GNU Octave 8; all of them are run headless before a release (and on every change once the release workflow's checks are in place), and the numbers they print were matched to the page text when each script was written.</p></div>
  <div><h3>Literature you can check</h3><p>{n_lit} "Figures from the literature" entries point to a specific figure in a published paper, with citation and DOI, each looked up before it was included. Unverifiable details are removed or listed on the <a href="errata.html">errata page</a>.</p></div>
  <div><h3>Checked, and still learning</h3><p>Numbers on these pages were checked by recomputing them in code wherever a formula or simulation produces them; values taken from the literature are cited, and the few claims still awaiting a primary source are listed openly. The author and several reviewers from the ultrasound field reviewed modules in their areas, and every module was independently audited: key results re-derived, every claim and citation checked, every lab run. The full <a href="errata.html#review">review record</a> lists every pass, every correction and the few claims still open. The most valuable review of all comes from readers, so corrections are always welcome.</p></div>
</div>

<h2 id="sheet">Formula sheet</h2>
<div class="prose"><p>All the key equations of the course, with symbols defined, on one page: <a href="formula-sheet/index.html">open the formula sheet</a>.</p></div>

<h2 id="cite">How to cite</h2>
<div class="prose"><p>Nguyen, M. ({DATE[:4]}). <em>Open Ultrasound Lab</em> (Version {esc(VERSION)}) [Interactive educational resource]. {esc(ARCH)}</p>
<p>BibTeX and CITATION.cff are on the <a href="cite.html">citation page</a>. Found a mistake? <a href="{attr(REPO)}/issues/new">Open an issue</a> or read <a href="contribute.html">how to contribute</a>. Please read the <a href="disclaimer.html">disclaimer</a> before relying on anything here.</p></div>
'''
    static_page('index.html', 'Open Ultrasound Lab: free interactive course on ultrasound imaging, physics and signal processing',
                f'A free, open, interactive course: {len(MODS)} modules on the math, physics, hardware and signal processing of ultrasound imaging, with live figures and runnable MATLAB/Octave.',
                body + js, 'home', ld={'@context': 'https://schema.org', '@graph': [{'@type': 'WebSite', 'name': 'Open Ultrasound Lab', 'url': SITE_URL, 'author': AUTHOR_LD}, COURSE_LD]})


landing()


# ---------------------------------------------------------------- errata
AUDIT_JSON = root / 'audit_summary.json'   # public repo: the audit reports themselves stay private; this summary carries what the site shows


def audit_summary():
    """{'audited': [module numbers], 'flags': [...]} from AUDIT_*.md when present (private source; also refreshes
    audit_summary.json), otherwise from audit_summary.json (public repository)."""
    files = list(root.glob('AUDIT_m*.md'))
    if files:
        flags = audit_flags_md()
        rc = root / 'notes' / 'recheck_2026-10-26.json'   # private: pre-release recheck of the flagged claims
        stats = None
        if rc.exists():
            R = json.loads(rc.read_text(encoding="utf-8")); byc = {r['claim']: r for r in R}
            stats = {k: sum(1 for r in R if r['status'] == k) for k in ('confirmed', 'corrected', 'soften', 'unverifiable', 'open')}
            keep = []
            for fl in flags:
                r = byc.get(fl['claim'])
                if r is None or r['status'] in ('unverifiable', 'open'):
                    if r is not None:
                        fl['verdict'] = 'open'; fl['action'] = r.get('open_note') or 'no accessible source found in the 26 Oct 2026 recheck'
                        if r.get('display_claim'):
                            fl['claim'] = r['display_claim']
                    keep.append(fl)
            flags = keep
        d = {'audited': sorted({int(m.group(1)) for f in files for m in [re.search(r'm(\d+)', f.stem)] if m}), 'flags': flags, 'recheck': stats}
        AUDIT_JSON.write_text(json.dumps(d, ensure_ascii=False, indent=1), encoding="utf-8")
        return d
    if AUDIT_JSON.exists():
        return json.loads(AUDIT_JSON.read_text(encoding="utf-8"))
    return {'audited': [], 'flags': []}


def audit_flags_md():
    """Rows of AUDIT_*.md claim tables whose verdict is unverifiable or disputed."""
    out = []
    for f in sorted(root.glob('AUDIT_*.md'), key=lambda p: [int(x) if x.isdigit() else x for x in re.split(r'(\d+)', p.name)]):
        m = re.search(r'm(\d+)', f.stem)
        n = int(m.group(1)) if m else None
        for line in f.read_text(encoding="utf-8").splitlines():
            if not line.startswith('|') or set(line) <= set('|-: '):
                continue
            cells = [c.strip() for c in re.split(r'(?<!\\)\|', line.strip().strip('|'))]
            vi = next((i for i, c in enumerate(cells) if i >= 1 and re.match(r'(\*\*)?(unverifiable|disputed)\b', c, re.I)), None)
            if vi is None:
                continue
            ci = 1 if cells[0].isdigit() else 0
            if cells[ci].strip().lower() in ('module', 'claim', '#'):
                continue   # table header rows
            verdict = cells[vi].replace('**', '')
            out.append(dict(module=n, claim=cells[ci].replace('\\|', '|'), where=cells[ci + 1] if ci + 1 < vi else '',
                            verdict=verdict, action=cells[-1] if cells[-1] not in ('-', '–', '—') and len(cells) - 1 > vi else ''))
    return out



def glossary_page():
    if not GLOSS:
        return
    items, letters, first = [], [], {}
    for g in sorted(GLOSS, key=lambda g: g['t'].upper()):
        L = g['t'][0].upper()
        if L not in letters:
            letters.append(L); first[L] = gl_id(g['t'])
        href, mn = gl_link(g['t'], 0)
        items.append(f'<li id="{gl_id(g["t"])}" data-k="{attr((g["t"] + " " + g["f"]).lower())}"><span class="t">{esc(g["t"])}</span> '
                     f'<span class="f">{esc(g["f"])}</span><p>{esc(g["d"])}</p>'
                     f'<a href="{attr(href)}">Taught in Module {mn:02d} · {esc(MODS[mn]["short"])}</a>'
                     + (f'<span class="u"> · also used in ' + ', '.join(f'<a href="{attr(MODS[k]["url"])}">{k:02d}</a>' for k in sorted(GL_USED.get(g['t'], set()) - {mn})) + '</span>' if GL_USED.get(g['t'], set()) - {mn} else '')
                     + '</li>')
        SEARCH_INDEX['e'].append(['gl', f'{g["t"]}: {g["f"]}. {g["d"]}', mn, GL_FIRST.get(g['t'], (mn, ''))[1]])
    body = (f'<div class="hero"><h1>Glossary</h1><p class="lede">{len(GLOSS)} abbreviations used across the modules. '
            'In the modules, the first use of a term in each section is underlined with dots: hover, tap or press Enter on it to see the definition.</p></div>'
            '<p><input id="gl-filter" type="search" placeholder="Filter terms, e.g. SNR or coherence" aria-label="Filter glossary"></p>'
            '<p class="gl-letters">' + ' '.join(f'<a href="#{first[L]}">{L}</a>' for L in letters) + '</p>'
            '<ul class="gl-list">' + '\n'.join(items) + '</ul>'
            '<script>(function(){var f=document.getElementById("gl-filter"),li=[].slice.call(document.querySelectorAll(".gl-list li"));'
            'f.addEventListener("input",function(){var q=f.value.trim().toLowerCase();li.forEach(function(e){e.hidden=q&&e.dataset.k.indexOf(q)<0;});});})();</script>')
    dts = {'@context': 'https://schema.org', '@type': 'DefinedTermSet', '@id': SITE_URL + 'glossary.html', 'name': 'Open Ultrasound Lab glossary',
           'hasDefinedTerm': [{'@type': 'DefinedTerm', 'name': g['f'], 'termCode': g['t'], 'description': g['d'],
                               'url': SITE_URL + 'glossary.html#' + gl_id(g['t'])} for g in GLOSS]}
    static_page('glossary.html', f'Ultrasound glossary: {len(GLOSS)} abbreviations defined | Open Ultrasound Lab',
                f'Definitions of {len(GLOSS)} ultrasound and signal-processing abbreviations (SNR, PSF, DAS, CRLB, MI, TI, ULM, SWE and more), each linked to the module that teaches it.',
                GL_CSS + body, 'glossary', ld=dts)


# ---------- cross-reference links: plain "Module 07" / "Module 04, Section 04.1" text becomes a link ----------
XR_SKIP = {'a', 'script', 'style', 'h1', 'h2', 'h3', 'title', 'button', 'option', 'textarea', 'code', 'pre', 'summary', 'label', 'select'}
LIST_RX = re.compile(r'\b(Modules)(\s+)(\d{1,2}(?:\s*\([^()<]{1,90}\))?(?:\s*(?:,|,?\s+and|,?\s+or|;)\s*\d{1,2}(?:\s*\([^()<]{1,90}\))?)+)')
XR_RX = re.compile(r'\b(Modules?)(\s+)(\d{1,2})((?:(?:\s*,\s*|\s+and\s+|\s+or\s+|\s*[–-]\s*|\s+to\s+)\d{1,2}(?!\.\d))*)(?:(,\s+[Ss]ections?\s+)(\d{1,2}\.\d{1,2}))?')

SEC_RX = re.compile(r'(?<![\w.])(Sections?\s+|§\s?)(\d{1,2})\.(\d{1,2})(?![\d.])')


def autolink_xrefs():
    ids = {}
    for n, M in MODS.items():
        f = PUB / M['url']
        if f.exists():
            ids[n] = set(re.findall(r'\bid="(m\d+-s[^"]+)"', f.read_text(encoding="utf-8")))
    count = 0
    for path in sorted(set(written) | {'formula-sheet/index.html'}):
        if not path.endswith('.html') or path.startswith('essentials/'):   # 'Module 8' there means Essentials module 8
            continue
        f = PUB / path
        if not f.exists():
            continue
        depth = path.count('/'); up = '../' * depth
        selfn = next((n for n, M in MODS.items() if M['url'] == path), None)
        html_in = f.read_text(encoding="utf-8")
        out, stack = [], []
        def href(n, sec=None):
            # same link form as the module-to-module links written by rewrite_links(): '../NN-slug/index.html', or '#frag' inside the same page
            h = '' if n == selfn else rel(MODS[n]['url'], posixpath.dirname(path))
            if sec:
                for cand in (f'm{n}-s{sec.replace(".", "-")}', f'm{n}-s{int(sec.split(".")[0]):02d}-{sec.split(".")[1]}', f'm{n}-s{int(sec.split(".")[0])}-{sec.split(".")[1]}'):
                    if cand in ids.get(n, ()):
                        return h + '#' + cand
            return h or '#top'
        def rep(m):
            nonlocal count
            word, sp, first, rest, sec_lbl, sec = m.groups()
            def lk(numtxt, sec=None, label=None):
                nonlocal count
                k = int(numtxt)
                if k not in MODS or (k == selfn and not sec):
                    return label or numtxt
                count += 1
                return f'<a class="xref" href="{attr(href(k, sec))}">{label or numtxt}</a>'
            res = lk(first, None, f'{word}{sp}{first}') if not rest else f'{word}{sp}' + lk(first)
            if rest:
                res += re.sub(r'\d{1,2}', lambda mm: lk(mm.group(0)), rest)
            if sec:
                k = int(first)
                res += sec_lbl + (f'<a class="xref" href="{attr(href(k, sec))}">{sec}</a>' if k in MODS else sec)
            return res
        for m in re.finditer(r'(<[^>]+>)|([^<]+)', html_in):
            tag, txt = m.group(1), m.group(2)
            if tag:
                tm = re.match(r'<(/?)([a-zA-Z0-9]+)', tag)
                if tm:
                    name = tm.group(2).lower()
                    if name in XR_SKIP:
                        if tm.group(1):
                            if name in stack:
                                while stack and stack.pop() != name:
                                    pass
                        elif not tag.endswith('/>'):
                            stack.append(name)
                out.append(tag); continue
            if stack:
                out.append(txt); continue
            def srep(m):
                nonlocal count
                k = int(m.group(2)); sec = f'{m.group(2)}.{m.group(3)}'
                h = href(k, sec) if k in MODS else ''
                if '#' not in h:
                    return m.group(0)
                count += 1
                return f'{m.group(1)}<a class="xref" href="{attr(h)}">{sec}</a>'
            def lrep(m):
                nonlocal count
                word, sp, body = m.groups()
                res, depth = [], 0
                for tok in re.split(r'(\(|\)|\d{1,2})', body):
                    if tok == '(':
                        depth += 1
                    elif tok == ')':
                        depth -= 1
                    elif tok and tok.isdigit() and depth == 0 and int(tok) in MODS and int(tok) != selfn:
                        count += 1
                        tok = f'<a class="xref" href="{attr(href(int(tok)))}">{tok}</a>'
                    res.append(tok)
                return word + sp + ''.join(res)
            pieces, last = [], 0
            for mm in LIST_RX.finditer(txt):
                pieces.append(SEC_RX.sub(srep, XR_RX.sub(rep, txt[last:mm.start()])))
                pieces.append(lrep(mm)); last = mm.end()
            pieces.append(SEC_RX.sub(srep, XR_RX.sub(rep, txt[last:])))
            out.append(''.join(pieces))
        new = ''.join(out)
        if new != html_in:
            f.write_text(new, encoding="utf-8")
    return count

def errata_page():
    data = json.loads((root / 'errata.json').read_text(encoding="utf-8"))
    flags = AUD['flags']
    audited = AUD['audited']
    ents = []
    for e in data['entries']:
        h = (f'<div class="errata-entry" id="v{attr(e["version"])}"><h3>Version {esc(e["version"])} · {esc(e["date"])}</h3>'
             f'<p><strong>{esc(e["title"])}</strong></p><div class="prose"><p>{e["body"]}</p></div>')
        for it in e.get('items', []):
            h += f'<p>{it}</p>'
        if e.get('flagged') == 'from-audits':
            if audited:
                mods = ', '.join(f'<a href="{MODS[n]["url"]}">{n:02d}</a>' for n in audited if n in MODS)
                h += f'<p>Modules audited: {mods}.</p>'
            if flags:
                lis = []
                for fl in flags:
                    n = fl['module']
                    link = f'<a href="{MODS[n]["url"]}">Module {n:02d}</a>' if n in MODS else 'Module ?'
                    lis.append(f'<li><span class="where">{link}{" · " + esc(fl["where"]) if fl["where"] else ""}</span><br>{esc(fl["claim"])}'
                               f'<br><span class="muted">{esc(fl["verdict"])}{"; " + esc(fl["action"]) if fl["action"] else ""}</span></li>')
                h += (f'<h3 id="flagged">Open checks ({len(flags)})</h3><p class="muted">Claims still awaiting an accessible primary source. '
                      'They may well be correct; treat them with extra care, and if you can confirm or refute one, please tell us.</p>'
                      f'<ol class="flag-list">{"".join(lis)}</ol>')
            else:
                h += ('<h3 id="flagged">Flagged as unverified</h3><ol class="flag-list"><li class="muted">No audit reports are '
                      'present in this build.</li></ol>')
        ents.append(h + '</div>')
    rv = ''
    if REV:
        steps = ''.join(f'<li><span class="rv-d">{esc(x["date"])}</span><strong>{esc(x["title"])}.</strong> {esc(x["detail"])}</li>' for x in REV['passes'])
        trs = []
        for k, v in REV['modules'].items():
            n = int(k)
            if n not in MODS:
                continue
            op = ('; '.join(esc(o) for o in v['open'])) if v['open'] else '–'
            trs.append(f'<tr id="review-m{n}"><td><a href="{attr(MODS[n]["url"])}">{n:02d} · {esc(MODS[n]["short"])}</a></td>'
                       f'<td class="num">{v["claims"]}</td><td class="num">{v["fixed_first"]}</td><td class="num">{len(v["passes"])}</td>'
                       f'<td>{esc(", ".join(v["passes"][3:])) or "–"}</td><td>{op}</td></tr>')
        rv = ('<section id="review"><h2>How this course is checked</h2>'
              '<p>The author, a practicing ultrasound engineer, and several reviewers from the ultrasound field reviewed modules in their areas, and every module has been through independent audits that re-derive the key results, check every quantitative claim and citation, and run every lab script. '
              'Each round is listed below with what it found; every correction is listed under the versions further down, and anything not yet confirmed stays visible as an open check rather than being hidden.</p>'
              f'<ol class="rv-steps">{steps}</ol>'
              '<h3>Review record by module</h3><div class="tablewrap"><table class="rv-table"><thead><tr><th>Module</th><th>Claims checked (first audit)</th><th>Fixed (first audit)</th><th>Review passes</th><th>Extra passes</th><th>Still open</th></tr></thead><tbody>'
              + ''.join(trs) + '</tbody></table></div>'
              '<p class="muted">Every module had the claim-by-claim audit, the primary-source recheck and the reproducible external audit. Last updated ' + esc(REV['updated']) + '.</p></section>')
    body = (f'<div class="hero"><h1>Review record and errata</h1><p class="lede">How the course is checked, what each review changed, and what is still open. '
            f'To report an error, use the "Report an error" link on any module page or '
            f'<a href="{attr(REPO)}/issues/new">open an issue</a>.</p></div>' + rv + '<h2 id="errata">Errata, newest first</h2>' + ''.join(ents))
    static_page('errata.html', 'Review record and errata | Open Ultrasound Lab', 'How Open Ultrasound Lab is checked: review passes, per-module review record, corrections by version and claims still open.', body, 'errata')
    return len(flags)


AUD = audit_summary()
n_flags = errata_page()


# ---------------------------------------------------------------- about, disclaimer, cite, contribute
audited_list = AUD['audited']
aud_txt = (f'{len(audited_list)} of {len(MODS)}' if audited_list else 'none yet')

static_page('about.html', 'About — Open Ultrasound Lab', 'What Open Ultrasound Lab is, how it was built with an AI model, and how it is checked.', f'''
<div class="hero"><h1>About</h1><p class="lede">Open Ultrasound Lab is a free course on the mathematics, physics, hardware and signal processing of ultrasound imaging, written for engineers and researchers who build, evaluate or bring ultrasound systems to market, and for those who want to read, and then extend, current research in localization microscopy, sound-speed estimation and aberration correction.</p></div>
<div class="prose">
<h2>The project</h2>
<p>The course has {len(MODS)} modules in seven parts: (1) math and signal foundations, (2) ultrasound signal processing and estimation, (3) physics and hardware, (4) image formation and quality, (5) imaging modes and the three research capstones, and (6) systems and practice: the display chain, image enhancement, and taking a device from prototype to an FDA 510(k) clearance and CE marking, and (7) therapy, brain, tomography and AI, beginning with focused ultrasound heating and thermal ablation. Each module opens with an "In 60 seconds" summary and practical lessons "From the field", derives its results with {n_demos // len(MODS)}-odd interactive demos next to the equations, ends each section with key takeaways, collects the rules of thumb experts quote, and closes with interview questions, a MATLAB lab and a self-check. Every abbreviation links to the {len(GLOSS)}-term glossary, and modules link to each other by number, so you can start anywhere and follow the prerequisites back.</p>
<h2>How it was built</h2>
<p>M. Nguyen, an ultrasound engineer, planned the course, set its scope and accuracy rules, and reviewed modules together with several reviewers from the ultrasound field. Most of the text, demos and scripts were drafted with an AI model (Claude, by Anthropic) working to the author's written accuracy and style rules. Because a language model can state wrong things fluently, the build relies on checks rather than trust:</p>
<ul>
<li><strong>Provenance badges.</strong> Every figure is labeled <span class="prov exact">Exact formula</span>, <span class="prov sim">Simulation</span>, <span class="prov model">Approx. model</span> or <span class="prov schem">Schematic</span>. A simulation badge is allowed only for solvers that actually run in the page or in Octave, and approximate models must state their assumptions.</li>
<li><strong>Render tests.</strong> A headless browser opens every page at desktop and phone width in light and dark themes and fails the build on JavaScript errors, horizontal overflow, canvases that stay blank, MathJax errors or unrendered TeX.</li>
<li><strong>Octave tests.</strong> All {n_scripts} MATLAB scripts run headless in GNU Octave; a script that errors fails the build. The printed numbers were compared with the page text when each script was written.</li>
<li><strong>Independent audit.</strong> An independent audit re-derives each module's key results, extracts every quantitative claim and citation into a table, and marks each correct, wrong, imprecise, unverifiable or disputed. Wrong and imprecise items are fixed and the fixes re-verified; every module ({aud_txt}) was audited before release. Claims the audit could not confirm were then rechecked against primary sources; the full <a href="errata.html#review">review record</a> lists every pass and the few claims still open. External audits then ran all 159 labs, 609 numerical checks and resolved 127 DOIs.</li>
<li><strong>Verified literature.</strong> References and figure numbers in "Figures from the literature" were looked up before inclusion; ones that could not be confirmed were dropped.</li>
</ul>
<p>Last reviewed {esc(DATE)} (version {esc(VERSION)}). None of this makes the course error-free. Every correction and every claim still open is listed in the <a href="errata.html#review">review record</a>. Read the <a href="disclaimer.html">disclaimer</a>, and please report what you find.</p>
<h2>Who made it</h2>
<p>M. Nguyen, with Claude (Anthropic). More about the author on <a href="{attr(AUTHOR)}">LinkedIn</a>. This is a personal project and does not represent any employer.</p>
<h2 id="license">License</h2>
<p>Text, equations, figures and the glossary: <a href="https://creativecommons.org/licenses/by/4.0/" rel="license">Creative Commons Attribution 4.0 International</a>. MATLAB/Octave scripts and the demo code in the module pages: MIT. The site design, templates and build tools are © M. Nguyen, all rights reserved: they are public so the site can be built and checked openly, but they are not licensed for reuse. See LICENSE-CONTENT, LICENSE and LICENSE-SITE in the <a href="{attr(REPO)}">repository</a>.</p>
</div>''', 'about')

static_page('disclaimer.html', 'Disclaimer — Open Ultrasound Lab', 'Open Ultrasound Lab is an educational resource, reviewed in part by experts and independently audited, developed with an AI model; not for clinical, regulatory or safety decisions.', f'''
<div class="hero"><h1>Disclaimer</h1></div>
<div class="prose">
<p>This is a free educational resource developed by M. Nguyen with substantial help from an AI model (Claude, by Anthropic), reviewed in part by the author and several reviewers, and independently audited. It may still contain errors. Every figure is labeled as exact formula, in-browser simulation, approximate model, or schematic; none is measured data unless a cited source says so. Not for clinical, regulatory or safety decisions; not a substitute for IEC/FDA/AIUM standards. Personal project; does not represent the views, products or confidential information of any employer or collaborator. Trademarks belong to their owners.</p>
<p class="muted">Claims still awaiting an accessible source are listed on the <a href="errata.html">errata page</a>. The material is provided "as is", without warranty, under the licenses on the <a href="about.html#license">about page</a>.</p>
</div>''')

cff_src = (root / 'CITATION.cff').read_text(encoding="utf-8")
cff_pub = cff_src.replace('GH_USER', CFG.get('GH_USER', 'GH_USER')).replace('10.5281/zenodo.0000000', CFG['DOI'])
_doi_lines = (f"  publisher    = {{Zenodo}},\n  doi          = {{{CFG['DOI']}}},\n" if HAS_DOI else '')
bib = (f"@misc{{nguyen{DATE[:4]}openultrasoundlab,\n"
       f"  author       = {{Nguyen, M.}},\n"
       f"  title        = {{Open Ultrasound Lab: an interactive course on ultrasound signal processing, physics and imaging}},\n"
       f"  year         = {{{DATE[:4]}}},\n"
       f"  version      = {{{VERSION}}},\n" + _doi_lines +
       f"  url          = {{{CFG['COURSE_URL']}}},\n"
       f"  note         = {{Developed with Claude (Anthropic). Text CC BY 4.0, scripts MIT}}\n}}")
static_page('cite.html', 'Cite — Open Ultrasound Lab', 'How to cite Open Ultrasound Lab: APA, BibTeX and CITATION.cff.', f'''
<div class="hero"><h1>How to cite</h1><p class="lede">If the course helped your work or teaching, cite it as below{'' if HAS_DOI else '. An archived version with a DOI will be added here'}.</p></div>
<div class="prose"><p>Author: M. Nguyen, ORCID <a href="https://orcid.org/{CFG.get("ORCID","")}">{CFG.get("ORCID","")}</a></p></div>
<h2>APA</h2>
<pre class="cite">Nguyen, M. ({DATE[:4]}). Open Ultrasound Lab: An interactive course on ultrasound signal
    processing, physics and imaging (Version {esc(VERSION)}) [Interactive educational resource].
    {esc(ARCH)}</pre>
<h2>BibTeX</h2>
<pre class="cite">{esc(bib)}</pre>
<h2>CITATION.cff</h2>
<p class="prose">The repository carries this file, so GitHub shows a "Cite this repository" button. <a href="CITATION.cff" download>Download CITATION.cff</a>.</p>
<pre class="cite">{esc(cff_pub)}</pre>
<h2>Citing a single module</h2>
<pre class="cite">Nguyen, M. ({DATE[:4]}). Module 31: ULM end to end. In Open Ultrasound Lab (Version {esc(VERSION)}).
    {esc(ARCH)}</pre>
<p class="prose">Figures you reuse are CC BY 4.0: credit "Open Ultrasound Lab, M. Nguyen" with a link. Figures redrawn from published papers also need the original citation given beside them.</p>''')

static_page('contribute.html', 'Contribute — Open Ultrasound Lab', 'How to report errors and contribute to Open Ultrasound Lab.', f'''
<div class="hero"><h1>Contribute</h1><p class="lede">The most useful contribution is a precise error report: which module, which equation or sentence, what is wrong, and a source or a derivation that shows it.</p></div>
<div class="prose">
<h2>Report an error</h2>
<p>Every module page has a "Report an error" link that opens a GitHub issue titled with the module number. Quote the equation number, for example (15.4), or the section number, and say whether the problem is a wrong number, a sign or factor-of-two, a misattributed citation, a figure that misleads, or a script that fails. Confirmed errors are fixed and listed on the <a href="errata.html">errata page</a>.</p>
<h2>Suggest or write content</h2>
<p>Open an issue first for anything larger than a fix. New or changed module content follows the rules in CONTRIBUTING.md: structure, accuracy rules, provenance badges, MathJax markup and the MATLAB rules (base MATLAB only, runs unchanged in Octave 8).</p>
<h2>Quality gates</h2>
<p>Every pull request runs two checks: the render check opens every page in headless Chromium at 1280 px light and 400 px dark and fails on JavaScript errors, overflow, blank canvases, MathJax errors or raw TeX; the Octave job runs every MATLAB script with a time limit. Both must pass. Details are in CONTRIBUTING.md.</p>
<h2>Reuse, forks and translations</h2>
<p>You are welcome to reuse, adapt, translate or host the course content: text and figures are CC BY 4.0 and the MATLAB scripts and demo code are MIT. The site design and build tools are not licensed for reuse; please present the content in your own design. Please credit "Open Ultrasound Lab, M. Nguyen" with a link to <a href="https://openultrasoundlab.org/">openultrasoundlab.org</a> and say what you changed. A modified copy should use a different name and should not suggest that it is the original or endorsed by it. Translations are especially welcome: tell us and we will link to them.</p>
<h2>Where</h2>
<p><a href="{attr(REPO)}">Repository</a> · <a href="{attr(REPO)}/issues">Issues</a> · <a href="{attr(REPO)}/pulls">Pull requests</a></p>
</div>''')


# ---------------------------------------------------------------- formula sheet
def formula_sheet():
    cmd = [sys.executable, str(root / 'build_sheet.py')] + (['--local'] if LOCAL else [])
    subprocess.run(cmd, check=True, capture_output=True, env={**os.environ, 'PYTHONUTF8': '1'})
    s = (root / 'build' / 'formula-sheet.html').read_text(encoding="utf-8")
    if LOCAL:  # serve the shared copy instead of the embedded 2 MB script
        s = re.sub(r'<script>[^<]{100000,}?</script>', f'<script async src="../vendor/{MJ_FILE}"></script>', s, count=1, flags=re.S)

    def kmod(m):
        n = int(m.group(1))
        return f'<h3 class="kmod" id="k-m{n}"><a href="../{MODS[n]["url"]}">' if n in MODS else m.group(0)
    s = re.sub(r'<h3 class="kmod" id="k-m(\d+)"><a href="[^"]*"(?: target="_blank")?(?: rel="noopener")?>', kmod, s)
    s = s.replace('<title>Ultrasound Formula Sheet</title>',
                  '<title>Formula sheet — Open Ultrasound Lab</title>\n<meta name="description" content="Key equations of all Open Ultrasound Lab modules on one page, organized by part.">', 1)
    s = s.replace('</head>', seo_tags('Formula sheet', '', 'formula-sheet/index.html') + THEME_JS + '\n' + SITE_CSS + '\n' + search_script(1) + '</head>', 1)
    s = s.replace('<body>', '<body>\n' + topbar(1, 'sheet') + '<span id="main"></span>', 1)
    s = s.replace('</body>', f'<div class="page" style="padding-top:0">{footer(1)}</div>\n</body>', 1)
    write('formula-sheet/index.html', s)


# ---------------------------------------------------------------- assets
def assets():
    d = PUB / 'matlab'
    d.mkdir(parents=True, exist_ok=True)
    for f in sorted((root / 'matlab').glob('*.m')):
        shutil.copy2(f, d / f.name)
    dp = PUB / 'python'
    dp.mkdir(parents=True, exist_ok=True)
    for f in sorted((root / 'python').glob('*.py')):
        shutil.copy2(f, dp / f.name)
    (PUB / '.nojekyll').write_text('', encoding="utf-8")
    for fn in ('og-card.png', 'favicon.svg', 'favicon-32.png', 'apple-touch-icon.png'):
        if (root / fn).exists():
            shutil.copy2(root / fn, PUB / fn)
    (PUB / 'robots.txt').write_text(f'User-agent: *\nAllow: /\n\nSitemap: {SITE_URL}sitemap.xml\n', encoding="utf-8")
    (PUB / 'CITATION.cff').write_text(cff_pub, encoding="utf-8")
    if not LOCAL:
        shutil.rmtree(PUB / 'vendor', ignore_errors=True)
    if LOCAL:
        (PUB / 'vendor').mkdir(exist_ok=True)
        shutil.copy2(root / 'vendor' / MJ_FILE, PUB / 'vendor' / MJ_FILE)


if __name__ == '__main__':
    pass
formula_sheet()
assets()
glossary_page()
n_ess = essentials_pages()
idx_bytes, idx_n = write_search_index()
xref_n = autolink_xrefs()
print(f'cross-reference links added: {xref_n}')
pages = sorted(set(w for w in written if w.endswith('.html')) | {'formula-sheet/index.html'})
XP_DATES = {x['url']: x.get('date', DATE) for x in EXPLORERS}
(PUB / 'sitemap.xml').write_text('<?xml version="1.0" encoding="UTF-8"?>\n<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n'
    + ''.join(f'<url><loc>{esc(canon(w))}</loc><lastmod>{esc(XP_DATES.get(w, DATE))}</lastmod><priority>{"1.0" if w == "index.html" else "0.8" if w.startswith(("modules/", "essentials/")) else "0.5"}</priority></url>\n' for w in pages)
    + '</urlset>\n', encoding='utf-8')
_xp_left = sorted(str(f.relative_to(PUB)) for f in PUB.rglob('*.html') if '{{XP:' in f.read_text(encoding='utf-8', errors='ignore'))
if _xp_left:
    sys.exit('unresolved {{XP:slug}} link (no such explorer in EXPLORERS, or malformed) in: ' + ', '.join(_xp_left))
total = sum(f.stat().st_size for f in PUB.rglob('*') if f.is_file())
print(f'public/: {len(written)} pages, {len(MODS)} modules, {n_questions} interview questions, {n_explorers} explorers, {n_flags} flagged audit items, '
      f'{link_count} module links rewritten, {total / 1e6:.1f} MB, MathJax {"local" if LOCAL else "CDN"}, search index {idx_n} entries / {idx_bytes / 1e3:.0f} kB')
