// FT Age Calculator front end. The maths and figures live in ftcalc.py (run by Pyodide);
// this file handles the controls, file loading, the results/table and the clickable figure.

const PY_VERSION = 16;              // bump with ?v= in index.html when ftcalc.py changes
const LS_KEY = 'ftac-settings-v1';
const LS_META = 'ftac-meta-defaults';
const $ = (id) => document.getElementById(id);
const esc = (s) => String(s ?? '').replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));

let py = null, F = null;
let book = null;            // { name, bytes, sheets: [{name, ok, n}] }
let sample = null;          // select_sample() result
let res = null;             // compute() result
let excl = {};              // sheet -> [grain ids] user-excluded
let lexcl = {};             // sheet -> [length keys] user-removed track lengths
let metaEdits = {};         // sheet -> {key: value}
let kind = 'summary';
let last = null;            // last render { points, w, h }
let renderTimer = null, computeTimer = null;

const VARS = [['eU', '[eU] (ppm)'], ['U', '[U] (ppm)'], ['Th', '[Th] (ppm)'], ['Dpar', 'Dpar (µm)'], ['eCl', 'eCl (apfu)'],
  ['Cl', 'Cl (wt%)'], ['rmr0', 'rmr0'], ['rmr0D', 'rmr0 from Dpar'], ['Ns', 'Ns (tracks)'], ['ps', 'ρs (cm⁻²)'], ['age', 'Age (Ma)']];
const CMAPS = ['coolwarm', 'PiYG', 'RdYlBu_r', 'Spectral_r', 'viridis', 'plasma', 'magma', 'cividis', 'turbo', 'Greys'];
const META_KEYS = ['Sample', 'IGSN', 'Analyst', 'Collector', 'Rock', 'Country', 'Region', 'Lat', 'Long', 'Elevation',
  'Primary Std.', 'Sec. Std.', 'Mean Sec. Std.', 'Sec. Std. Error', 'Spot Size', 'Lab', 'Etchant', 'Etch Time', 'Etch Temp', 'Date', 'Software'];
const MINERALS = { Apatite: { R: 7.17, q: 0.93, d: 3.21 }, Zircon: { R: 5.4, q: 0.93, d: 4.7 }, Monazite: { R: 5.39, q: 0.93, d: 5.15 } };   // R in µm
const CONST_DEF = { R: 7.17, q: 0.93, d: 3.21, M: 238.051, ld: '1.55125e-10', lf: '8.52e-17', No: '6.0221409e23' };
const KIND_HINT = {
  summary: 'The four-panel figure from the original notebook: single-grain ages coloured by a variable, with that variable alongside.',
  radial: 'Galbraith radial plot: precision (t/σ) against standardised estimate; read ages off the arc. The band is ±2 about the central age.',
  kde: 'Age distribution as in detrital geochronology: adaptive KDE with labelled peaks, optional mixture components, a rug coloured by a grain variable and the cumulative age distribution; or every sample stacked.',
  scatter: 'Any two grain variables against each other, e.g. age against eU, Dpar or eCl.',
  lengths: 'Confined track lengths (MTL ± SD) and length against angle to the c-axis; second row: c-axis projected lengths (Ketcham et al. 2007).',
};

// ------------------------------------------------------------------ status / errors
function status(text, cls = '') { const el = $('status'); el.textContent = text; el.className = 'status ' + cls; }
function showError(e) {
  const msg = String(e?.message ?? e);
  $('err').textContent = msg.split('\n').filter(Boolean).slice(-3).join('\n');
  console.error(e);
}

// ------------------------------------------------------------------ Python
async function boot() {
  try {
    py = await loadPyodide();
    status('Loading numpy, pandas, matplotlib…');
    await py.loadPackage(['numpy', 'pandas', 'matplotlib', 'micropip']);
    status('Installing openpyxl, xlsxwriter…');
    await py.pyimport('micropip').install(['openpyxl', 'xlsxwriter']);
    const src = await (await fetch(`ftcalc.py?v=${PY_VERSION}`)).text();
    py.FS.mkdirTree('/home/pyodide/app');
    py.FS.writeFile('/home/pyodide/app/ftcalc.py', src);
    py.runPython("import sys; sys.path.insert(0, '/home/pyodide/app'); import ftcalc");
    F = py.pyimport('ftcalc');
    status('Ready', 'ok');
    if (book) openBook();
  } catch (e) { status('Python failed to load', 'fail'); showError(e); }
}
const call = (fn, ...args) => JSON.parse(F[fn](...args));

// ------------------------------------------------------------------ settings
function cfgEls() { return [...document.querySelectorAll('[data-cfg]')]; }
function plotEls() { return [...document.querySelectorAll('[data-plot]')]; }
function val(el) {
  if (el.type === 'checkbox') return el.checked;
  if (el.type === 'number') return el.value === '' ? null : +el.value;
  return el.value;
}
function setVal(el, v) {
  if (v === undefined || v === null) return;
  if (el.type === 'checkbox') el.checked = !!v; else el.value = v;
}
function numOr(s, d) { const v = parseFloat(String(s).replace(/×10\^?/, 'e')); return Number.isFinite(v) ? v : d; }
function getCfg() {
  const c = {};
  cfgEls().forEach((el) => { c[el.id] = val(el); });
  ['ld', 'lf', 'No'].forEach((k) => { c[k] = numOr(c[k], +CONST_DEF[k]); });
  c.xi_cal = c.xi_cal ? +c.xi_cal : null;
  ['R', 'q', 'd', 'M'].forEach((k) => { c[k] = numOr(c[k], +CONST_DEF[k]); });
  c.R = c.R * 1e-4;                       // UI is µm, ftcalc.py works in cm
  c.decimals = +c.decimals;
  c.xi_err = +c.xi_err || 0;
  c.mineral = document.querySelector('#mineralSeg .on')?.dataset.min || 'Apatite';
  c.excluded = sample ? (excl[sample.sheet] || []) : [];
  c.lexcluded = sample ? (lexcl[sample.sheet] || []) : [];
  return c;
}
function getPlot() {
  const p = { kind };
  plotEls().forEach((el) => { p[el.id] = val(el); });
  if (kind === 'radial') p.textbox = p.textbox_r;
  if (kind === 'kde') p.hist = p.hist_k;
  p.decimals = +$('decimals').value;
  if (!p.width) delete p.width;
  if (!p.height) delete p.height;
  return p;
}
function saveSettings() {
  try {
    const s = { cmapv2: true, capv3: true, kind, tab: curTab(), cfg: {}, plot: {}, mineral: document.querySelector('#mineralSeg .on')?.dataset.min };
    cfgEls().forEach((el) => { s.cfg[el.id] = val(el); });
    plotEls().forEach((el) => { s.plot[el.id] = val(el); });
    localStorage.setItem(LS_KEY, JSON.stringify(s));
  } catch (e) { /* storage may be unavailable */ }
}
let DEFAULTS = null;
function loadSettings() {
  DEFAULTS = { cfg: {}, plot: {} };
  cfgEls().forEach((el) => { DEFAULTS.cfg[el.id] = val(el); });
  plotEls().forEach((el) => { DEFAULTS.plot[el.id] = val(el); });
  let s = null;
  try { s = JSON.parse(localStorage.getItem(LS_KEY) || 'null'); } catch (e) { s = null; }
  if (!s) return;
  if (!s.capv3 && s.cfg) s.cfg.cap084 = false;   // cap no longer default (not in Ketcham 1999/2007)
  Object.entries(s.cfg || {}).forEach(([k, v]) => { const el = $(k); if (el) setVal(el, v); });
  if (!s.cmapv2) { if (s.plot) { s.plot.cmap = 'coolwarm'; s.plot.cmap2 = 'coolwarm'; s.plot.lcmap = 'coolwarm'; } }   // coolwarm is now the default everywhere
  Object.entries(s.plot || {}).forEach(([k, v]) => { const el = $(k); if (el) setVal(el, v); });
  if (+$('R').value > 0 && +$('R').value < 0.05) $('R').value = +(+$('R').value * 1e4).toFixed(4);  // old cm setting → µm
  if (s.mineral) setMineralBtn(s.mineral);
  if (s.kind) setKind(s.kind, false);
  if (s.tab) setTab(s.tab);
}

// ------------------------------------------------------------------ tabs & kinds
function curTab() { return document.querySelector('#tabs button.on')?.dataset.tt || 'data'; }
function setTab(t) {
  document.querySelectorAll('#tabs button').forEach((b) => b.classList.toggle('on', b.dataset.tt === t));
  document.querySelectorAll('.ttpane').forEach((p) => { p.hidden = p.dataset.tt !== t; });
}
$('tabs').addEventListener('click', (e) => { const b = e.target.closest('button'); if (b) { setTab(b.dataset.tt); saveSettings(); } });

function setKind(k, rerender = true) {
  kind = k;
  document.querySelectorAll('#kindSeg button').forEach((b) => b.classList.toggle('on', b.dataset.kind === k));
  document.querySelectorAll('[data-for]').forEach((el) => { el.hidden = !el.dataset.for.split(' ').includes(k); });
  $('kindHint').textContent = KIND_HINT[k];
  $('figHint').textContent = k === 'lengths' ? 'Hover a track in an angle panel; click to remove it or add it back.' : 'Hover a point for the grain; click to include or exclude it.';
  if (rerender) { saveSettings(); scheduleRender(0); }
}
$('kindSeg').addEventListener('click', (e) => { const b = e.target.closest('button'); if (b) setKind(b.dataset.kind); });

function fillSelects() {
  document.querySelectorAll('select.varsel').forEach((s) => {
    const opts = [];
    if (s.dataset.none) opts.push(['none', '(none)']);
    if (s.dataset.auto) opts.push(['auto', 'auto (eCl if present, else Dpar)']);
    s.innerHTML = opts.concat(VARS).map(([v, l]) => `<option value="${v}">${esc(l)}</option>`).join('');
  });
  ['cmap', 'cmap2'].forEach((id) => { $(id).innerHTML = CMAPS.map((c) => `<option>${c}</option>`).join(''); });
  $('cvar1').value = 'eU'; $('cvar2').value = 'auto'; $('dcvar').value = 'eU'; $('rvar1').value = 'eU'; $('rvar2').value = 'auto';
  $('xvar').value = 'eU'; $('yvar').value = 'age'; $('cmap').value = 'coolwarm'; $('cmap2').value = 'coolwarm'; $('lcmap').value = 'coolwarm';
}

// ------------------------------------------------------------------ constants / mineral
function setMineralBtn(m) { document.querySelectorAll('#mineralSeg button').forEach((b) => b.classList.toggle('on', b.dataset.min === m)); }
$('mineralSeg').addEventListener('click', (e) => {
  const b = e.target.closest('button'); if (!b) return;
  setMineralBtn(b.dataset.min);
  const m = MINERALS[b.dataset.min];
  $('R').value = m.R; $('q').value = m.q; $('d').value = m.d;
  onCfg();
});
$('Rpreset').addEventListener('change', (e) => { if (e.target.value) { $('R').value = e.target.value; e.target.value = ''; onCfg(); } });
$('constReset').addEventListener('click', () => {
  Object.entries(CONST_DEF).forEach(([k, v]) => { $(k).value = v; });
  setMineralBtn('Apatite'); onCfg();
});
function xiText(c) {
  const M = c.u_total ? 238.02891 * (1 + 137.818) / 137.818 : c.M;
  const xi = M / (c.lf * c.No * c.d * c.R * c.q * 1e-6);
  return { xi, html: `ξ = ${xi.toExponential(4)} yr cm² ppm<br>IsoplotR ζ (ppm, µm², Ma) = ${(200 * xi).toExponential(4)}<br><span class="hint">enter U errors as 2σ (ierr = 2)</span>` };
}

// ------------------------------------------------------------------ loading
async function setBook(name, bytes) {
  book = { name, bytes };
  excl = {}; lexcl = {}; metaEdits = {};
  $('fname').textContent = name;
  $('expname').value = '';
  if (F) openBook(); else status('Starting Python… (your file will load when ready)');
}
async function openBook() {
  $('err').textContent = ''; $('loadWarn').textContent = '';
  try {
    if (/\.xls$/i.test(book.name)) { status('Installing xlrd for .xls…'); await loadXlsDeps(); status('Ready', 'ok'); }
    const path = '/tmp/' + book.name.replace(/[^\w.\-]/g, '_');
    py.FS.writeFile(path, book.bytes);
    const r = call('open_workbook', path);
    book.sheets = r.sheets;
    const ok = r.sheets.filter((s) => s.ok);
    $('sheet').innerHTML = r.sheets.map((s) => `<option value="${esc(s.name)}" ${s.ok ? '' : 'disabled'}>${esc(s.name)}${s.ok ? ` (${s.n} grains)` : ' – not a template sheet'}</option>`).join('');
    $('sheetRow').hidden = false;
    if (!ok.length) { $('loadWarn').textContent = 'No sheet with a “Grain/Mica ID” header row was found.'; return; }
    $('sheet').value = ok[0].name;
    selectSheet(ok[0].name);
    ['xSummary', 'xAges', 'xLengths', 'xPooled', 'xBatch', 'xIsoJson', 'xIsoCsv', 'xHeftyAge', 'xHeftyLen', 'xQtqtAge', 'xQtqtLen', 'xEarthBank'].forEach((id) => { $(id).disabled = false; });
    document.querySelectorAll('[data-exp]').forEach((b) => { b.disabled = false; });
    if (curTab() === 'data') setTab('grains');
  } catch (e) { showError(e); }
}
async function loadXlsDeps() { try { await py.pyimport('micropip').install('xlrd'); } catch (e) { /* ignore */ } }

function selectSheet(name) {
  try {
    sample = call('select_sample', name);
    if (!(name in excl)) excl[name] = sample.grains.filter((g) => g.bad).map((g) => g.id);
    $('loadWarn').textContent = (sample.warnings || []).join('\n');
    // metadata
    const et = String(sample.meta.Etchant || '');
    if (/5\.5/.test(et)) $('etchant').value = '5.5M HNO3';
    else if (/5\s*M|5M|5\.0/.test(et)) $('etchant').value = '5M HNO3';
    fillMeta();
    renderChips();
    renderNotes();
    compute();
  } catch (e) { showError(e); }
}
$('sheet').addEventListener('change', (e) => selectSheet(e.target.value));

$('file').addEventListener('change', async (e) => {
  const f = e.target.files[0]; if (!f) return;
  setBook(f.name, new Uint8Array(await f.arrayBuffer()));
  e.target.value = '';
});
const drop = $('drop');
drop.addEventListener('click', () => $('file').click());
drop.addEventListener('keydown', (e) => { if (e.key === 'Enter' || e.key === ' ') $('file').click(); });
['dragenter', 'dragover'].forEach((t) => drop.addEventListener(t, (e) => { e.preventDefault(); drop.classList.add('over'); }));
['dragleave', 'drop'].forEach((t) => drop.addEventListener(t, (e) => { e.preventDefault(); drop.classList.remove('over'); }));
drop.addEventListener('drop', async (e) => {
  const f = e.dataTransfer.files[0]; if (!f) return;
  setBook(f.name, new Uint8Array(await f.arrayBuffer()));
});
document.addEventListener('dragover', (e) => e.preventDefault());
document.addEventListener('drop', async (e) => {
  if (e.target.closest('#drop')) return;
  e.preventDefault();
  const f = e.dataTransfer?.files?.[0];
  if (f && /\.xls[xm]?$/i.test(f.name)) setBook(f.name, new Uint8Array(await f.arrayBuffer()));
});
$('example').addEventListener('change', async (e) => {
  const url = e.target.value; if (!url) return;
  try {
    const r = await fetch(encodeURI(url));
    setBook(url.split('/').pop(), new Uint8Array(await r.arrayBuffer()));
  } catch (err) { showError(err); }
  e.target.value = '';
});

// ------------------------------------------------------------------ metadata
function metaValue(k) {
  const ed = metaEdits[sample.sheet] || {};
  if (k in ed) return ed[k];
  const v = sample.meta[k];
  return v === null || v === undefined ? '' : v;
}
function fillMeta() {
  $('metaFields').innerHTML = META_KEYS.map((k) =>
    `<div class="row"><label>${esc(k)}</label><input type="text" data-meta="${esc(k)}" value="${esc(metaValue(k))}" spellcheck="false"></div>`).join('');
  $('b-meta').textContent = [metaValue('Sample'), metaValue('Lab')].filter(Boolean).join(' · ');
  $('title').placeholder = metaValue('Sample') || sample.sheet;
  $('expname').placeholder = metaValue('Sample') || sample.sheet;
}
$('metaFields').addEventListener('input', (e) => {
  const k = e.target.dataset.meta; if (!k || !sample) return;
  (metaEdits[sample.sheet] ||= {})[k] = e.target.value;
  if (k === 'Sample') { $('title').placeholder = e.target.value || sample.sheet; $('expname').placeholder = e.target.value || sample.sheet; }
});
function metaJSON() {
  const o = {};
  META_KEYS.forEach((k) => { const v = metaValue(k); if (v !== '') o[k] = v; });
  return JSON.stringify(o);
}
$('metaSaveDef').addEventListener('click', () => {
  const keep = ['Analyst', 'Collector', 'Primary Std.', 'Sec. Std.', 'Spot Size', 'Lab', 'Etchant', 'Etch Time', 'Etch Temp', 'Software'];
  const o = {}; keep.forEach((k) => { const v = metaValue(k); if (v !== '') o[k] = v; });
  try { localStorage.setItem(LS_META, JSON.stringify(o)); status('Defaults saved', 'ok'); } catch (e) { /* */ }
});
$('metaApplyDef').addEventListener('click', () => {
  if (!sample) return;
  let o = {}; try { o = JSON.parse(localStorage.getItem(LS_META) || '{}'); } catch (e) { o = {}; }
  const ed = (metaEdits[sample.sheet] ||= {});
  Object.entries(o).forEach(([k, v]) => { if (metaValue(k) === '') ed[k] = v; });
  fillMeta();
});
$('metaReset').addEventListener('click', () => { if (sample) { delete metaEdits[sample.sheet]; fillMeta(); } });

// ------------------------------------------------------------------ grains
function autoReason(id) { return res?.grains.find((g) => g.id === id && g.reason && !g.reason.startsWith('User'))?.reason || ''; }
function renderChips() {
  if (!sample) return;
  const ex = new Set(excl[sample.sheet] || []);
  $('chips').innerHTML = sample.grains.map((g) => {
    const ar = autoReason(g.id);
    const cls = ar ? 'auto' : (ex.has(g.id) ? 'off' : '');
    const flag = g.bad || g.note ? ' flag' : '';
    const t = [g.id, ar, g.note, g.bad ? 'Bad? = Yes' : ''].filter(Boolean).join(' · ');
    return `<button type="button" class="gchip ${cls}${flag}" data-g="${esc(g.id)}" title="${esc(t)}">${esc(g.label)}</button>`;
  }).join('');
  const n = sample.grains.length - ex.size;
  $('b-grains').textContent = res ? `${res.summary.n} of ${sample.grains.length}` : `${n} of ${sample.grains.length}`;
}
function renderNotes() {
  const rows = sample.grains.filter((g) => g.note || g.bad);
  $('notes').innerHTML = rows.length
    ? `<table><tr><th class="txt">Grain</th><th>Ns</th><th>U</th><th class="txt">Bad?</th><th class="txt">Note</th></tr>${rows.map((g) =>
      `<tr><td class="txt">${esc(g.label)}</td><td>${g.ns ?? ''}</td><td>${g.U == null ? '–' : (+g.U).toFixed(1)}</td><td class="txt">${g.bad ? 'Yes' : ''}</td><td class="txt">${esc(g.note)}</td></tr>`).join('')}</table>`
    : '<p class="hint">No grains have notes or are marked bad.</p>';
}
function toggleGrain(id) {
  if (!sample || autoReason(id)) return;
  const list = excl[sample.sheet] || (excl[sample.sheet] = []);
  const i = list.indexOf(id);
  if (i >= 0) list.splice(i, 1); else list.push(id);
  compute();
}
function toggleLength(key) {
  if (!sample) return;
  const list = lexcl[sample.sheet] || (lexcl[sample.sheet] = []);
  const i = list.indexOf(key);
  if (i >= 0) list.splice(i, 1); else list.push(key);
  compute();
}
$('lexReset').addEventListener('click', () => { if (sample) { lexcl[sample.sheet] = []; compute(); } });
$('chips').addEventListener('click', (e) => { const b = e.target.closest('.gchip'); if (b) toggleGrain(b.dataset.g); });
$('gAll').addEventListener('click', () => { if (sample) { excl[sample.sheet] = []; compute(); } });
$('gBad').addEventListener('click', () => {
  if (!sample) return;
  const s = new Set(excl[sample.sheet]); sample.grains.filter((g) => g.bad).forEach((g) => s.add(g.id));
  excl[sample.sheet] = [...s]; compute();
});
$('gInvert').addEventListener('click', () => {
  if (!sample) return;
  const s = new Set(excl[sample.sheet]);
  excl[sample.sheet] = sample.grains.filter((g) => !autoReason(g.id) && !s.has(g.id)).map((g) => g.id);
  compute();
});

// ------------------------------------------------------------------ compute & results
function onCfg() { saveSettings(); clearTimeout(computeTimer); computeTimer = setTimeout(compute, 150); }
function compute() {
  const c = getCfg();
  const x = xiText(c);
  const cal = c.xi_mode === 'calibrated';
  const rDp = !cal && c.r_mode !== 'fixed';
  $('calBox').hidden = !cal; $('labL0').hidden = c.r_mode !== 'dpar_lab' || cal;
  ['R', 'Rpreset', 'r_mode', 'q', 'd', 'M', 'lf', 'No'].forEach((id) => { $(id).disabled = cal || (rDp && (id === 'R' || id === 'Rpreset')); });
  $('rHint').hidden = !rDp;
  $('xiOut').innerHTML = cal ? (c.xi_cal ? `ξ = ${(+c.xi_cal).toFixed(2)} yr cm² ppm (calibrated)<br>IsoplotR ζ = ${(200 * c.xi_cal).toExponential(4)}` : 'Calibrate on a standard first') :
    (rDp ? 'ξ varies with R from Dpar – see below once calculated' : x.html);
  $('b-xi').textContent = `ξ ${x.xi.toFixed(1)}`;
  $('b-kin').textContent = `${c.etchant}, ${c.rmr0model}`;
  if (!F || !sample) return;
  $('err').textContent = '';
  try {
    res = call('compute', JSON.stringify(c));
    stackDirty = true;
    if (c.xi_mode !== 'calibrated' && c.r_mode !== 'fixed' && res.summary.n) {
      $('xiOut').innerHTML = `${esc(res.summary.r_note)}<br>mean ξ = ${res.summary.xi.toExponential(4)} yr cm² ppm<br>IsoplotR ζ (mean) = ${res.summary.zeta_isoplotr.toExponential(4)}`;
      $('b-xi').textContent = `R ${res.summary.R_mean.toFixed(2)} µm`;
    }
    renderChips();
    setTimeout(updateQQ, 0);
    const nl = res.summary.l_user_removed || 0;
    $('lexInfo').textContent = nl ? `${nl} removed by hand.` : '';
    $('lexReset').hidden = !nl;
    showResults();
    showTable();
    scheduleRender(0);
  } catch (e) { showError(e); }
}
const f = (v, d = 1) => (v === null || v === undefined || !Number.isFinite(+v) ? '–' : (+v).toFixed(d));
function showResults() {
  const S = res.summary, d = +$('decimals').value, c = getCfg();
  $('results').hidden = false;
  if (!S.n) { $('tiles').innerHTML = '<div class="tile"><div class="k">No grains</div><div class="v">–</div></div>'; return; }
  const legacy = c.ca_method === 'legacy';
  const tiles = [
    ['main', `Central age${legacy ? ' (original method)' : ''}`, `${f(S.central, d)} ± ${f(S.central_se, d)} Ma`, `1σ${c.xi_err ? `, incl. ${c.xi_err}% ξ` : ''}`],
    ['', 'Pooled age', `${f(S.pooled, d)} ± ${f(S.pooled_se, d)} Ma`, c.pooled_err === 'poisson' ? '1σ, Poisson + U' : '1σ, original (weighted scatter)'],
    ['', 'P(χ²)', `<span class="${S.chi_pass ? 'pass' : 'fail'}">${f(S.p, 1)}%</span>`, `χ² = ${f(S.chi2, 1)}, ${S.n - 1} d.o.f. · ${S.chi_pass ? 'pass' : 'fail'}`],
    ['', 'Dispersion', `${f(S.disp, 1)}%`, Number.isFinite(S.disp_se) ? `± ${f(S.disp_se, 1)}%` : ''],
    ['', 'Grains', `${S.n} <span class="s">of ${S.n_total}</span>`, `ΣNs = ${S.ns_tot ?? '–'}${S.nzero ? ` · ${S.nzero} zero-track` : ''}`],
  ];
  if (S.l_n) tiles.push(['', 'MTL', `${f(S.mtl, 2)} ± ${f(S.mtl_se, 2)} µm`, `SD ${f(S.mtl_sd, 2)} µm · n = ${S.l_n}${S.l_excluded ? ` (${S.l_excluded} left out)` : ''}`]);
  if (S.lc_n) tiles.push(['', 'MTL, c-axis projected', `${f(S.lc_mean, 2)} ± ${f(S.lc_se, 2)} µm`, `SD ${f(S.lc_sd, 2)} µm · n = ${S.lc_n} · ${esc(S.cproj)}`]);
  tiles.push(['', 'Mean Dpar / eU', `${f(S.dpar_mean, 2)} µm`, `[eU] ${f(S.eU_mean, 1)} ± ${f(S.eU_sd, 1)} ppm`]);
  $('tiles').innerHTML = tiles.map(([cls, k, v, s]) => `<div class="tile ${cls}"><div class="k">${k}</div><div class="v">${v}</div><div class="s">${s}</div></div>`).join('');
  const notes = [];
  if (S.chi_pass === false) notes.push('P(χ²) < 5%: the grains are over-dispersed, so report the central age; the pooled age is not appropriate.');
  if (S.nzero) notes.push(`${S.nzero} zero-track grain(s) use the EDM-equivalent induced count (Vermeesch 2017).`);
  if (S.n < 20) notes.push(`Only ${S.n} grains: dispersion and χ² have limited power.`);
  $('resNote').textContent = notes.join(' ');
  // comparison with the original sheet's methods
  const g = S.central_galbraith, l = S.central_legacy;
  const dif = Math.abs(g[0] - l[0]) / g[0] > 1e-4 || Math.abs(g[2] - l[2]) > 0.05 || !Number.isFinite(l[0]);
  $('cmpBox').innerHTML = `<b>Galbraith (2005)</b>: ${f(g[0], d)} ± ${f(g[1], d)} Ma, disp. ${f(g[2], 1)}%<br>` +
    `<b>Original sheet</b>: <span class="${dif ? 'diff' : ''}">${f(l[0], d)} ± ${f(l[1], d)} Ma, disp. ${f(l[2], 1)}%</span>${dif ? ' (differs)' : ' (same)'}<br>` +
    `<b>Pooled 1σ</b>: Poisson + U ${f(S.pooled_se_poisson, d)} Ma · original ${f(S.pooled_se_legacy, d)} Ma`;
}

function showTable() {
  const showRm = $('showRemoved').checked;
  const d = +$('decimals').value;
  const rows = res.grains.filter((g) => showRm || g.incl);
  const nf = (v, k) => (v === null || v === undefined ? '' : (+v).toFixed(k));
  const sci = (v) => (v === null || v === undefined ? '' : (+v).toExponential(3));
  const rcol = res.summary.r_mode && res.summary.r_mode !== 'fixed';
  $('gtable').innerHTML = `<thead><tr><th class="chk">In</th><th class="txt">Grain</th><th>Ns</th><th>Area (cm²)</th><th>ρs (cm⁻²)</th>
    <th>[U] ± 1σ</th><th title="[eU] = [U] + 0.238·[Th] + 0.0012·[Sm]">[eU]</th><th>Age ± 1σ (Ma)</th><th>Dpar</th>${rcol ? '<th>R (µm)</th>' : ''}<th>Cl</th><th>rmr0</th><th>rmr0ᴰ</th><th>eCl</th><th class="txt">Status</th></tr></thead><tbody>` +
    rows.map((g) => {
      const auto = g.reason && !g.reason.startsWith('User');
      return `<tr class="${g.incl ? '' : 'rm'}${g.bad || g.note ? ' flag' : ''}" data-g="${esc(g.id)}" title="${esc(g.note)}">
      <td class="chk"><input type="checkbox" ${g.incl ? 'checked' : ''} ${auto ? 'disabled' : ''}></td>
      <td class="txt id">${esc(g.label)}</td><td>${g.ns ?? ''}</td><td>${sci(g.area)}</td><td>${sci(g.ps)}</td>
      <td>${nf(g.u, 2)}${g.sU != null ? ' ± ' + nf(g.sU, 2) : ''}</td><td>${nf(g.eU, 1)}</td>
      <td>${g.age != null ? nf(g.age, d) + ' ± ' + nf(g.age_se, d) : ''}</td><td>${nf(g.dpar, 2)}</td>${rcol ? `<td>${nf(g.R_um, 3)}</td>` : ''}<td>${nf(g.cl, 3)}</td>
      <td>${nf(g.rmr0, 3)}</td><td>${nf(g.rmr0D, 3)}</td><td>${nf(g.eCl, 3)}</td><td class="txt reason">${esc(g.reason || (g.bad ? 'flagged Bad? but included' : ''))}</td></tr>`;
    }).join('') + '</tbody>';
  $('tableHint').textContent = `${res.summary.n} in the age · ${res.grains.length - res.summary.n} removed · click a row to toggle`;
}
$('gtable').addEventListener('click', (e) => { const tr = e.target.closest('tbody tr'); if (tr) { e.preventDefault(); toggleGrain(tr.dataset.g); } });
$('showRemoved').addEventListener('change', () => res && showTable());

// ------------------------------------------------------------------ figure
function scheduleRender(delay = 200) { clearTimeout(renderTimer); renderTimer = setTimeout(renderFig, delay); }
let stackDirty = true;
function renderFig() {
  if (!F || !res || !res.summary.n) return;
  const p = getPlot();
  if (kind === 'kde' && p.dlayout === 'stack' && stackDirty) {
    try { F.prepare_stack(JSON.stringify({ ...getCfg() }), JSON.stringify(excl)); stackDirty = false; } catch (e) { showError(e); }
  }
  const sizes = { summary: 15, radial: 8, kde: 9, scatter: 8, lengths: 10 };
  const w = p.width || sizes[kind];
  const dpi = Math.max(55, Math.min(140, Math.round(1500 / w)));
  status('Rendering…');
  setTimeout(() => {
    try {
      const r = call('render', JSON.stringify(p), dpi);
      last = r;
      $('readout').textContent = '';
      const img = $('figimg');
      img.onload = () => { sizeOverlay(); status('Ready', 'ok'); };
      img.src = 'data:image/png;base64,' + r.data;
      $('placeholder').hidden = true;
      $('stage').classList.add('show');
      $('err').textContent = '';
    } catch (e) { status('Ready', 'ok'); showError(e); }
  }, 10);
}
plotEls().forEach((el) => el.addEventListener(el.type === 'text' || el.type === 'number' ? 'input' : 'change', () => { saveSettings(); scheduleRender(el.type === 'text' || el.type === 'number' ? 450 : 50); }));
cfgEls().forEach((el) => el.addEventListener(el.type === 'text' || el.type === 'number' ? 'input' : 'change', onCfg));
$('decimals').addEventListener('change', () => res && showTable());
$('plotReset').addEventListener('click', () => {
  Object.entries(DEFAULTS.plot).forEach(([k, v]) => { const el = $(k); if (el) setVal(el, v); });
  fillSelects(); saveSettings(); scheduleRender(0);
});

// clickable overlay
const canvas = $('overlay'), tip = $('tip');
function sizeOverlay() {
  const img = $('figimg');
  canvas.width = img.clientWidth; canvas.height = img.clientHeight;
  drawHover(null);
}
window.addEventListener('resize', () => { if (last) sizeOverlay(); });
function nearest(ev) {
  if (!last?.points?.length) return null;
  const rect = canvas.getBoundingClientRect();
  const mx = ev.clientX - rect.left, my = ev.clientY - rect.top;
  let best = null, bd = 14 * 14;
  for (const p of last.points) {
    const x = p.px * rect.width, y = p.py * rect.height;
    const d2 = (x - mx) ** 2 + (y - my) ** 2;
    if (d2 < bd) { bd = d2; best = { ...p, x, y }; }
  }
  return best;
}
function drawHover(pt) {
  const ctx = canvas.getContext('2d');
  ctx.clearRect(0, 0, canvas.width, canvas.height);
  if (!pt) return;
  const same = last.points.filter((p) => p.gid === pt.gid);
  const o = last.origin;
  if (o && pt.rx !== undefined) {                  // radial plot: project the grain's age onto the arc
    const W = canvas.width, H = canvas.height;
    ctx.save();
    ctx.strokeStyle = 'rgba(224,122,46,0.95)'; ctx.lineWidth = 1.6; ctx.setLineDash([6, 4]);
    ctx.beginPath(); ctx.moveTo(o.px * W, o.py * H); ctx.lineTo(pt.rx * W, pt.ry * H); ctx.stroke();
    ctx.setLineDash([]);
    ctx.fillStyle = '#E07A2E'; ctx.beginPath(); ctx.arc(pt.rx * W, pt.ry * H, 3.5, 0, 2 * Math.PI); ctx.fill();
    const lab = `${(+pt.age).toFixed(+$('decimals').value)} Ma`;
    ctx.font = '600 12px system-ui, sans-serif';
    const tw = ctx.measureText(lab).width, lx = Math.min(pt.rx * W + 8, W - tw - 6), ly = pt.ry * H - 8;
    ctx.fillStyle = 'rgba(255,255,255,0.92)'; ctx.fillRect(lx - 3, ly - 12, tw + 6, 16);
    ctx.fillStyle = '#B85A12'; ctx.fillText(lab, lx, ly);
    ctx.restore();
  }
  ctx.strokeStyle = '#E07A2E'; ctx.lineWidth = 2;
  for (const p of same) {
    ctx.beginPath(); ctx.arc(p.px * canvas.width, p.py * canvas.height, 9, 0, 2 * Math.PI); ctx.stroke();
  }
}
canvas.addEventListener('mousemove', (ev) => {
  const pt = nearest(ev);
  $('stage').classList.toggle('hot', !!pt);
  drawHover(pt);
  if (!pt) { tip.hidden = true; $('readout').textContent = ''; return; }
  const d = +$('decimals').value;
  if (pt.tag === 'l') {
    const L = (res.lengths || []).find((x) => x.key === pt.gid); if (!L) return;
    tip.innerHTML = `<b>${esc(L.lid)}</b>${L.lreason ? ` <span class="out">${esc(L.lreason)}</span>` : ''}<br>length ${f(L.true, 2)} µm at ${f(L.cang, 1)}°<br>lc,mod ${f(L.lc, 2)} µm · Dpar ${f(L.ldpar, 2)} µm${L.lnote ? '<br>' + esc(L.lnote) : ''}<br><span class="hint">click to ${L.lreason ? 'add back' : 'remove'}</span>`;
    tip.style.left = pt.x + 'px'; tip.style.top = pt.y + 'px';
    tip.style.transform = pt.x > canvas.width * 0.7 ? 'translate(calc(-100% - 12px), -50%)' : '';
    tip.hidden = false;
    $('readout').textContent = `${L.lid}: ${f(L.true, 2)} µm`;
    return;
  }
  const g = res.grains.find((x) => x.id === pt.gid); if (!g) return;
  tip.innerHTML = `<b>${esc(g.id)}</b>${g.incl ? '' : ' <span class="out">removed</span>'}<br>Age ${f(g.age, d)} ± ${f(g.age_se, d)} Ma<br>Ns ${g.ns} · [U] ${f(g.u, 2)} ppm · [eU] ${f(g.eU, 1)}<br>Dpar ${f(g.dpar, 2)} µm${g.eCl != null ? ` · eCl ${f(g.eCl, 3)}` : ''}${g.note ? '<br>' + esc(g.note) : ''}${g.reason ? '<br><i>' + esc(g.reason) + '</i>' : ''}<br><span class="hint">click to ${g.incl ? 'exclude' : 'include'}</span>`;
  tip.style.left = pt.x + 'px'; tip.style.top = pt.y + 'px';
  if (pt.x > canvas.width * 0.7) tip.style.transform = 'translate(calc(-100% - 12px), -50%)'; else tip.style.transform = '';
  tip.hidden = false;
  $('readout').textContent = `${g.label}: ${f(g.age, d)} Ma`;
});
canvas.addEventListener('mouseleave', () => { tip.hidden = true; drawHover(null); });
canvas.addEventListener('click', (ev) => {
  const pt = nearest(ev); if (!pt) return;
  tip.hidden = true;
  if (pt.tag === 'l') { if (!(res.lengths || []).find((x) => x.key === pt.gid && x.lreason === 'Bad? = Yes')) toggleLength(pt.gid); }
  else toggleGrain(pt.gid);
});

// ------------------------------------------------------------------ exports
function fileBase() { return ($('expname').value.trim() || $('expname').placeholder || 'ft-age').replace(/[^\w.\-]+/g, '_'); }
function download(name, b64OrText, mime, isB64 = true) {
  let blob;
  if (isB64) {
    const bin = atob(b64OrText); const u = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) u[i] = bin.charCodeAt(i);
    blob = new Blob([u], { type: mime });
  } else blob = new Blob([b64OrText], { type: mime });
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob); a.download = name;
  document.body.appendChild(a); a.click(); a.remove();
  setTimeout(() => URL.revokeObjectURL(a.href), 4000);
}
function busy(fn) {
  status('Working…');
  setTimeout(() => { try { fn(); status('Ready', 'ok'); } catch (e) { status('Ready', 'ok'); showError(e); } }, 10);
}
document.querySelectorAll('[data-exp]').forEach((b) => b.addEventListener('click', () => busy(() => {
  const fmt = b.dataset.exp;
  const p = getPlot(); p.transparent = $('transparent').checked;
  const data = F.export_figure(JSON.stringify(p), fmt, +$('dpi').value);
  const mime = { pdf: 'application/pdf', svg: 'image/svg+xml', png: 'image/png' }[fmt];
  download(`${fileBase()}_${kind}.${fmt}`, data, mime);
})));
$('xSummary').addEventListener('click', () => busy(() => download(`${fileBase()}_Summary.xlsx`, F.summary_xlsx(metaJSON()), 'application/vnd.openxmlformats-officedocument.spreadsheetml.sheet')));
$('xAges').addEventListener('click', () => busy(() => download(`${fileBase()}_age_summary.csv`, F.age_summary_csv(metaJSON()), 'text/csv', false)));
$('xLengths').addEventListener('click', () => busy(() => {
  const t = F.lengths_csv();
  if (!t) throw new Error('No track lengths in this sample.');
  download(`${fileBase()}_lengths_summary.csv`, t, 'text/csv', false);
}));
function rowsToCsv(rows) {
  const keys = Object.keys(rows[0]);
  const q = (v) => { if (v === null || v === undefined) return ''; const s = String(v); return /[",\n]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s; };
  return [keys.join(',')].concat(rows.map((r) => keys.map((k) => q(r[k])).join(','))).join('\n') + '\n';
}
$('xPooled').addEventListener('click', () => busy(() => download(`${fileBase()}_pooled_row.csv`, rowsToCsv([JSON.parse(F.pooled_row(metaJSON()))]), 'text/csv', false)));
$('xBatch').addEventListener('click', () => busy(() => {
  const r = JSON.parse(F.batch(JSON.stringify({ ...getCfg(), lex_by_sheet: lexcl }), JSON.stringify(excl)));
  if (!r.n) throw new Error('No samples could be calculated. ' + r.errors.join('; '));
  download(`${(book.name || 'workbook').replace(/\.\w+$/, '')}_pooled_age_summary.csv`, r.csv, 'text/csv', false);
  if (r.errors.length) showError('Skipped: ' + r.errors.join('; '));
  res = call('compute', JSON.stringify(getCfg()));   // batch leaves the current sheet re-selected
}));

// ------------------------------------------------------------------ EarthBank
function ebOpts() { const o = {}; document.querySelectorAll('[data-eb]').forEach((el) => { o[el.id.replace(/^eb_/, '')] = val(el); }); return o; }
document.querySelectorAll('[data-eb]').forEach((el) => el.addEventListener('change', () => { try { localStorage.setItem('ftac-earthbank', JSON.stringify(ebOpts())); } catch (e) { /* */ } }));
(function loadEB() {
  let o = null; try { o = JSON.parse(localStorage.getItem('ftac-earthbank') || 'null'); } catch (e) { o = null; }
  if (o) Object.entries(o).forEach(([k, v]) => { const el = $('eb_' + k); if (el) setVal(el, el.type === 'checkbox' ? !!v : v); });
})();
let ebTemplate = null;
$('xEarthBank').addEventListener('click', async () => {
  try {
    if (!ebTemplate) {
      status('Fetching EarthBank template…');
      ebTemplate = new Uint8Array(await (await fetch('templates/EarthBank_FTDatapoint_template.xlsx')).arrayBuffer());
      py.FS.writeFile('/home/pyodide/app/eb_template.xlsx', ebTemplate);
      status('Ready', 'ok');
    }
  } catch (e) { status('Ready', 'ok'); showError(e); return; }
  busy(() => {
    const r = JSON.parse(F.earthbank_xlsx(JSON.stringify({ ...getCfg(), lex_by_sheet: lexcl, meta_by_sheet: metaEdits }), JSON.stringify(excl), JSON.stringify(ebOpts()), '/home/pyodide/app/eb_template.xlsx'));
    download(`${(book.name || 'workbook').replace(/\.\w+$/, '')}_EarthBank_FTDatapoint.xlsx`, r.xlsx, 'application/vnd.openxmlformats-officedocument.spreadsheetml.sheet');
    res = call('compute', JSON.stringify(getCfg()));
    const msg = [];
    if (r.errors.length) msg.push('Skipped: ' + r.errors.join('; '));
    if (r.warnings.length) msg.push('EarthBank precision check – ' + r.warnings.join('; '));
    if (msg.length) showError(msg.join('\n'));
    status(`EarthBank: ${r.samples.length} samples, ${r.counts.FTSingleGrain || 0} grains, ${r.counts.FTLengthData || 0} lengths`, 'ok');
  });
});

// ------------------------------------------------------------------ IsoplotR export
function isoplotr(kind) {
  busy(() => {
    const r = JSON.parse(F.isoplotr_session(metaJSON()));
    if (kind === 'json') download(`${fileBase()}_IsoplotR.json`, r.session, 'application/json', false);
    else download(`${fileBase()}_IsoplotR.csv`, r.csv, 'text/csv', false);
  });
}
$('xIsoJson').addEventListener('click', () => isoplotr('json'));
$('xIsoCsv').addEventListener('click', () => isoplotr('csv'));

// ------------------------------------------------------------------ ξ calibration on a standard
$('calBtn').addEventListener('click', () => {
  if (!F || !res?.summary.n) { $('calOut').textContent = 'Load the standard sheet first.'; return; }
  busy(() => {
    // calibrate with the absolute ξ settings so the grain selection is the current one
    const r = JSON.parse(F.calibrate_xi(+$('stdAge').value, +$('stdErr').value));
    $('xi_cal').value = r.xi.toFixed(2);
    $('xi_err').value = r.xi_rel.toFixed(2);
    $('calOut').innerHTML = `${esc(r.sheet)}: ξ = ${r.xi.toFixed(2)} ± ${r.xi_se.toFixed(2)} (${r.xi_rel.toFixed(1)}%, n = ${r.n}, disp. ${r.disp.toFixed(1)}%); equivalent R = ${r.R_equiv_um.toFixed(3)} µm with your q, d, λf. The ξ uncertainty was copied to “ξ syst. error”.`;
    onCfg();
  });
});

// ------------------------------------------------------------------ HeFTy / QTQt
$('xHeftyAge').addEventListener('click', () => busy(() => download(`${fileBase()}_HeFTy_age.txt`, JSON.parse(F.hefty_files(metaJSON())).age, 'text/plain', false)));
$('xHeftyLen').addEventListener('click', () => busy(() => {
  const t = JSON.parse(F.hefty_files(metaJSON())).lengths;
  if (!t) throw new Error('No track lengths in this sample.');
  download(`${fileBase()}_HeFTy_lengths.txt`, t, 'text/plain', false);
}));
$('xQtqtAge').addEventListener('click', () => busy(() => download(`${fileBase()}_QTQt_ages.txt`, JSON.parse(F.qtqt_paste(metaJSON())).ages, 'text/plain', false)));
$('xQtqtLen').addEventListener('click', () => busy(() => {
  const t = JSON.parse(F.qtqt_paste(metaJSON())).lengths;
  if (!t) throw new Error('No track lengths in this sample.');
  download(`${fileBase()}_QTQt_lengths.txt`, t, 'text/plain', false);
}));

// ------------------------------------------------------------------ tTHist: QTQt input file
function qqOpts() {
  const o = {};
  document.querySelectorAll('[data-qq]').forEach((el) => { o[el.id.replace(/^qq_/, '')] = val(el); });
  ['anneal', 'l0_code', 'proj'].forEach((k) => { o[k] = +o[k]; });
  o.cf = o.cf ? 1 : 0;
  return o;
}
function updateQQ() {
  if (!F || !res?.summary.n || curTab() !== 'tthist') return;
  try {
    const r = JSON.parse(F.qtqt_file(JSON.stringify(qqOpts()), metaJSON()));
    const d = r.diag;
    $('qqDiag').innerHTML = `${esc(d.name)}: ${d.n} grains, ${d.nl} lengths · etchant code ${d.etch_code} · composition code ${d.comp_code} = ${d.comp_value.toFixed(3)}<br>` +
      `ζ = ${d.zeta.toFixed(1)}, ρd = ${d.rho_d.toExponential(4)}, Nd = ${d.nd.toExponential(1)}<br>` +
      `ages reproduced to ${d.age_check_maxdev_pct < 1e-6 ? '< 1e-6' : d.age_check_maxdev_pct.toExponential(1)} %; single-grain errors within ${d.err_dev_median_pct.toFixed(1)}% (median), ${d.err_dev_max_pct.toFixed(1)}% (max)` +
      (d.proj_note ? `<br><b>Note:</b> ${esc(d.proj_note)}` : '') + (d.n_no_angle ? `<br><b>Note:</b> ${d.n_no_angle} length(s) have no c-axis angle and are written with angle 0` : '');
    $('qqPreview').textContent = r.text;
    $('qqDl').disabled = false; $('qqZip').disabled = false;
  } catch (e) { $('qqDiag').textContent = String(e.message || e).split('\n').slice(-2).join(' '); }
}
document.querySelectorAll('[data-qq]').forEach((el) => el.addEventListener(el.tagName === 'TEXTAREA' || el.type === 'text' || el.type === 'number' ? 'input' : 'change', () => { saveQQ(); updateQQ(); }));
function saveQQ() { try { localStorage.setItem('ftac-qtqt', JSON.stringify(qqOpts())); } catch (e) { /* */ } }
(function loadQQ() {
  let o = null; try { o = JSON.parse(localStorage.getItem('ftac-qtqt') || 'null'); } catch (e) { o = null; }
  if (!o) return;
  Object.entries(o).forEach(([k, v]) => { const el = $('qq_' + k); if (el) setVal(el, el.type === 'checkbox' ? !!v : v); });
})();
$('tabs').addEventListener('click', () => setTimeout(updateQQ, 0));
$('qqDl').addEventListener('click', () => busy(() => {
  const r = JSON.parse(F.qtqt_file(JSON.stringify(qqOpts()), metaJSON()));
  download(`${r.diag.name}_QTQt.txt`, r.text, 'text/plain', false);
}));
$('qqZip').addEventListener('click', () => busy(() => {
  const r = JSON.parse(F.qtqt_zip(JSON.stringify({ ...getCfg(), lex_by_sheet: lexcl, meta_by_sheet: metaEdits }), JSON.stringify(excl), JSON.stringify(qqOpts())));
  if (!r.files.length) throw new Error('No samples could be written. ' + r.errors.join('; '));
  download(`${(book.name || 'workbook').replace(/\.\w+$/, '')}_QTQt.zip`, r.zip, 'application/zip');
  res = call('compute', JSON.stringify(getCfg()));
  if (r.errors.length) showError('Skipped: ' + r.errors.join('; '));
}));

// ------------------------------------------------------------------ start
fillSelects();
loadSettings();
setKind(kind, false);
if (!document.querySelector('#tabs button.on')) setTab('data');
compute();
boot();
