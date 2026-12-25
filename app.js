/* Site wiring: pages (home, figure workspace, multi-panel figure, how it works),
   data entry, controls, saved state and downloads. Figure types live in MODES. */
{
const $ = id => document.getElementById(id);

/* Figure types grouped by what the person wants to show. */
const GOALS = [
  ['Compare groups', 'Treated versus control, several conditions, or two factors at once.', ['compare', 'twoway', 'counts']],
  ['Relationships between measurements', 'Whether two or more variables move together, or where a response peaks.', ['corr', 'rsm']],
  ['Survival, diagnostics and meta-analysis', 'Time-to-event data, how well a marker classifies, and pooled effects.', ['km', 'roc', 'forest']],
  ['Lab assays', 'Routine bench measurements, from raw readings to a finished figure.', ['qpcr', 'wb', 'elisa', 'dose', 'mm', 'growth']],
  ['Genes and omics', 'Results tables from RNA-seq, proteomics, single-cell or GWAS.', ['volcano', 'ma', 'heatmap', 'pca', 'umap', 'enrich', 'manhattan']],
  ['Sequences, genomes and trees', 'Gene maps, phylogenies and sequence motifs.', ['island', 'phylo', 'logo']],
  ['Overlapping sets', 'How lists of genes or samples overlap.', ['venn']]
];
/* Which controls are analysis choices; text inputs are labels; the rest is appearance. */
const ANALYSIS = new Set(['test', 'comp', 'within', 'inter', 'kind', 'method', 'model', 'alpha', 'fc', 'by', 'pool', 'yates', 'corr', 'pos', 'link', 'dist', 'crow', 'ccol', 'pre', 'pcs', 'fixed', 'gw', 'bg', 'case', 'win', 'best', 'orient', 'bl']);

const KEY = 'resfig2';
let state = { mode: 'compare', modes: {} };
try { const s = JSON.parse(localStorage.getItem(KEY) || 'null'); if (s && s.modes) state = s; } catch (e) { }
const save = () => { try { localStorage.setItem(KEY, JSON.stringify(state)); } catch (e) { } };

/* ---------- downloads ---------- */
let dl = {
  async save({ filename, data }) {
    const blob = data instanceof Blob ? data : new Blob([data], { type: 'image/svg+xml' });
    const u = URL.createObjectURL(blob), a = document.createElement('a');
    a.href = u; a.download = filename; document.body.append(a); a.click(); a.remove();
    setTimeout(() => URL.revokeObjectURL(u), 60000);
  }
};
if (window.claude) (async () => {
  let d = null; try { d = await window.claude.use?.('downloads'); } catch (e) { }
  if (d) dl = d; else for (const id of ['dSvg', 'dPng', 'mpSvg', 'mpPng', 'pbDl']) $(id).hidden = true;
})();
async function pngBlob(svg, sc) {
  const u = URL.createObjectURL(new Blob([svg], { type: 'image/svg+xml' })); const im = new Image(); await new Promise((a, b) => { im.onload = a; im.onerror = b; im.src = u; });
  const m = svg.match(/viewBox="0 0 ([\d.]+) ([\d.]+)"/), c = document.createElement('canvas'); c.width = m[1] * sc; c.height = m[2] * sc; const g = c.getContext('2d'); g.fillStyle = '#fff'; g.fillRect(0, 0, c.width, c.height); g.drawImage(im, 0, 0, c.width, c.height); URL.revokeObjectURL(u);
  return new Promise(r => c.toBlob(r, 'image/png'));
}
const scopeIds = (svg, pre) => svg.replace(/id="([^"]+)"/g, `id="${pre}$1"`).replace(/url\(#([^)]+)\)/g, `url(#${pre}$1)`);
const exampleText = (m, i = 0) => { const e = m.examples[i]; return typeof e.data === 'function' ? e.data() : e.data; };

/* ---------- thumbnails (drawn from each type's first example, on demand) ---------- */
const thumbCache = {};
function thumb(k) {
  if (thumbCache[k] != null) return thumbCache[k];
  let svg = '';
  try { const m = MODES[k], e = m.examples[0]; const base = {}; for (const c of m.controls) base[c.id] = c.type === 'check' ? false : c.type === 'text' ? '' : c.options[0][0];
    svg = m.render(exampleText(m), { ...base, ...(m.defaults || {}), ...(e.set || {}) }, () => { }).svg || ''; } catch (err) { console.error(k, err); }
  return (thumbCache[k] = scopeIds(svg, 'th_' + k + '_').replace(/ width="\d+" height="\d+"/, ''));
}

/* ---------- home ---------- */
let homeBuilt = false;
function buildHome() {
  if (!homeBuilt) {
    homeBuilt = true;
    $('goals').innerHTML = GOALS.map(([g, d, ks], gi) => `<section class="goal" data-goal="${gi}"><h3>${esc(g)}</h3><p>${esc(d)}</p><div class="tiles">${ks.filter(k => MODES[k]).map(k => `<a class="tile" href="#/make/${k}" data-k="${k}"><span class="thumb" data-thumb="${k}"></span><span class="tt"><span class="tn">${esc(MODES[k].name)}</span><span class="td">${esc(MODES[k].about || '')}</span></span></a>`).join('')}</div></section>`).join('') + '<p class="none" id="noneFound" hidden>No figure matches that. Try a test name, an assay, or a word such as “survival”.</p>';
    const io = 'IntersectionObserver' in window ? new IntersectionObserver(es => es.forEach(en => { if (en.isIntersecting) { io.unobserve(en.target); fillThumb(en.target); } }), { rootMargin: '300px' }) : null;
    document.querySelectorAll('[data-thumb]').forEach(el => io ? io.observe(el) : fillThumb(el));
    // hero plate: three real figures from the examples
    $('heroPlate').innerHTML = ['twoway', 'dose', 'km'].map((k, i) => `<figure><span class="pl">${'ABC'[i]}</span>${thumb(k)}</figure>`).join('');
  }
}
const fillThumb = el => setTimeout(() => { el.innerHTML = thumb(el.dataset.thumb); }, 0);
$('goChoose').addEventListener('click', e => { e.preventDefault(); $('choose').scrollIntoView({ behavior: 'smooth' }); });
$('q').addEventListener('input', () => {
  const q = $('q').value.trim().toLowerCase(), words = q.split(/\s+/).filter(Boolean); let any = false;
  document.querySelectorAll('.goal').forEach(sec => {
    let shown = 0;
    sec.querySelectorAll('.tile').forEach(t => { const m = MODES[t.dataset.k], hay = (m.name + ' ' + (m.about || '') + ' ' + (m.words || '')).toLowerCase(), ok = words.every(w => hay.includes(w)); t.hidden = !ok; if (ok) shown++; });
    sec.hidden = !shown; if (shown) any = true;
  });
  $('noneFound').hidden = any;
});

/* ---------- workspace ---------- */
let mode = null, cur = '', fnameBase = 'figure';
const ctrlEl = id => $('c_' + id);
function readOpts() { const o = {}; for (const c of mode.controls) { const el = ctrlEl(c.id); if (el) o[c.id] = c.type === 'check' ? el.checked : el.value; } return o; }
function writeOpts(o) {
  for (const c of mode.controls) { const el = ctrlEl(c.id); if (!el || !(c.id in o)) continue; if (c.type === 'check') el.checked = !!o[c.id]; else if (c.type === 'text' || [...el.options].some(op => op.value === o[c.id])) el.value = o[c.id]; }
}
const ctrlHtml = c => {
  const id = 'c_' + c.id, cls = c.full || c.type === 'text' ? ' class="full"' : '';
  if (c.type === 'check') return `<label class="chk full"><input type="checkbox" id="${id}"> ${esc(c.label)}</label>`;
  if (c.type === 'text') return `<div${cls}><label class="l" for="${id}">${esc(c.label)}</label><input type="text" id="${id}" autocomplete="off"${c.ph ? ` placeholder="${esc(c.ph)}"` : ''}></div>`;
  return `<div${cls}><label class="l" for="${id}">${esc(c.label)}</label><select id="${id}">${c.options.map(([v, l]) => `<option value="${v}">${esc(l)}</option>`).join('')}</select></div>`;
};
/* small table showing the expected layout, from the first example */
function formatGuide(m) {
  const t = exampleText(m);
  if (/^\s*[>(]/.test(t)) return `<pre>${esc(t.split('\n').slice(0, 4).map(l => l.length > 60 ? l.slice(0, 60) + '…' : l).join('\n'))}</pre>`;
  const { head, rows } = parseTable(t), nc = Math.min(5, Math.max(head.length, ...rows.slice(0, 3).map(r => r.length)));
  const cell = v => esc(String(v ?? '').slice(0, 18));
  return `<table>${head.length ? `<tr>${head.slice(0, nc).map(h => `<th>${cell(h)}</th>`).join('')}${head.length > nc ? '<th>…</th>' : ''}</tr>` : ''}${rows.slice(0, 3).map(r => `<tr>${[...Array(nc).keys()].map(j => `<td>${cell(r[j])}</td>`).join('')}${head.length > nc ? '<td></td>' : ''}</tr>`).join('')}<tr><td colspan="${nc + (head.length > nc ? 1 : 0)}">… one row per ${rows.length > 30 ? 'item' : 'measurement'}</td></tr></table>`;
}
function build(key) {
  mode = MODES[key]; state.mode = key;
  document.title = `${mode.name} · Benchplot`;
  $('wName').textContent = mode.name; $('wAbout').textContent = mode.about || '';
  $('hint').textContent = mode.hint;
  $('fmt').innerHTML = formatGuide(mode); $('fmtd').open = innerWidth > 900;
  $('exs').innerHTML = 'Try example data: ' + mode.examples.map((e, i) => `<button type="button" class="btn small" data-ex="${i}">${esc(e.label)}</button>`).join('');
  const an = mode.controls.filter(c => ANALYSIS.has(c.id) && c.type !== 'text'), look = mode.controls.filter(c => !an.includes(c));
  $('ctlAn').innerHTML = an.map(ctrlHtml).join(''); $('stAn').hidden = !an.length;
  $('ctlLook').innerHTML = look.map(ctrlHtml).join('');
  $('lookH').innerHTML = `<b>${an.length ? 3 : 2}</b>Labels and appearance`;
  for (const c of mode.controls) ctrlEl(c.id).addEventListener(c.type === 'text' ? 'input' : 'change', run);
  writeOpts(mode.defaults || {});
  const st = state.modes[key];
  if (st && st.data != null && st.data.trim()) { $('data').value = st.data; writeOpts(st.o || {}); run(); } else load(0);
  $('sheetWrap').hidden = true;
}
function load(i) {
  $('data').value = exampleText(mode, i);
  for (const c of mode.controls) if (c.type === 'text') ctrlEl(c.id).value = '';
  writeOpts(mode.defaults || {}); writeOpts(mode.examples[i].set || {}); run();
}
const setCtl = (id, v, dis) => { const el = ctrlEl(id); if (!el) return; if (v !== undefined && el.value !== v) el.value = v; if (dis !== undefined) el.disabled = dis; };
const isExample = () => mode.examples.some((e, i) => exampleText(mode, i).trim() === $('data').value.trim());
function readout(text, out) {
  const t = text.trim();
  if (!t) return ['', ''];
  if (!out.svg) return ['bad', out.warn ? 'The data couldn’t be drawn yet. See the note under the figure.' : 'Nothing could be read yet. Compare your columns with the example layout above.'];
  if (/^\s*[>(]/.test(t)) return ['ok', 'Read your sequence or tree.'];
  const { head, rows } = parseTable(t), nc = Math.max(head.length, ...rows.map(r => r.length));
  return ['ok', `Read ${rows.length} row${rows.length === 1 ? '' : 's'} and ${nc} column${nc === 1 ? '' : 's'}${head.length ? `: ${head.slice(0, 4).map(h => '“' + h + '”').join(', ')}${head.length > 4 ? ', …' : ''}` : ''}.`];
}
function run() {
  let out;
  try { out = mode.render($('data').value, readOpts(), setCtl); }
  catch (e) { console.error(e); out = { warn: 'Something in this data couldn’t be read. Check that your columns match the example layout in step 1.' }; }
  cur = out.svg || '';
  $('fig').innerHTML = cur || `<div class="empty">${$('data').value.trim() ? 'Nothing to draw yet. See the note below.' : 'Paste your data in step 1, open a file, or try the example data.'}</div>`;
  const sv = $('fig').querySelector('svg'), vw = sv ? +sv.getAttribute('viewBox').split(' ')[2] : 0;
  if (sv) sv.style.minWidth = vw > 640 ? Math.min(vw, 760) * .78 + 'px' : '';
  requestAnimationFrame(() => { $('wide').hidden = !(sv && $('fig').scrollWidth > $('fig').clientWidth + 4); });
  $('warn').textContent = out.warn || '';
  $('testName').textContent = out.head || '';
  $('tables').innerHTML = (out.html || '').split('</table>').filter(x => x.trim()).map(t => `<div class="scroll">${t}</table></div>`).join('') || '<p class="muted">Results appear here once the figure is drawn.</p>';
  $('methods').textContent = out.methods || 'The legend and methods text appear here once the figure is drawn.';
  $('exBadge').hidden = !(cur && isExample());
  const [cls, txt] = readout($('data').value, out); $('read').className = 'read ' + cls; $('read').textContent = txt;
  for (const id of ['dSvg', 'dPng', 'addPanel', 'cSvg']) $(id).disabled = !cur;
  fnameBase = out.fname || mode.name;
  state.modes[state.mode] = { data: $('data').value, o: readOpts() }; save();
}
let mt; const msg = t => { $('msg').textContent = t; clearTimeout(mt); mt = setTimeout(() => $('msg').textContent = '', 4000); };
$('exs').addEventListener('click', e => { const b = e.target.closest('[data-ex]'); if (b) load(+b.dataset.ex); });
let deb; $('data').addEventListener('input', () => { clearTimeout(deb); deb = setTimeout(run, $('data').value.length > 20000 ? 350 : 60); });
$('clear').addEventListener('click', () => { $('data').value = ''; run(); $('data').focus(); });
$('exReplace').addEventListener('click', () => { $('data').value = ''; run(); $('data').scrollIntoView({ block: 'center' }); $('data').focus({ preventScroll: true }); });
$('open').addEventListener('click', () => $('file').click());
$('file').addEventListener('change', async () => {
  const f = $('file').files[0]; if (!f) return; $('sheetWrap').hidden = true;
  if (/\.xls$/i.test(f.name)) { msg('Old .xls files can’t be read here. Save as .xlsx or CSV, or copy and paste the cells.'); $('file').value = ''; return; }
  if (/\.xlsx$/i.test(f.name) || f.type.includes('spreadsheetml')) {
    try {
      const sheets = (await readXlsx(await f.arrayBuffer())).filter(sh => sh.tsv.trim());
      if (!sheets.length) { msg('That workbook has no data.'); return; }
      const numCells = sh => sh.tsv.split(/[\t\n]/).filter(isNum).length, best = sheets.reduce((bi, sh, i) => numCells(sh) > numCells(sheets[bi]) ? i : bi, 0);
      $('data').value = sheets[best].tsv; run();
      if (sheets.length > 1) { $('sheet').innerHTML = sheets.map((sh, i) => `<option value="${i}"${i === best ? ' selected' : ''}>${esc(sh.name)}</option>`).join(''); $('sheet').onchange = () => { $('data').value = sheets[+$('sheet').value].tsv; run(); }; $('sheetWrap').hidden = false; }
      msg(`Opened ${f.name}${sheets.length > 1 ? `, sheet “${sheets[best].name}”` : ''}.`);
    } catch (err) { msg('This Excel file couldn’t be read. Copy the cells and paste them instead.'); }
    $('file').value = ''; return;
  }
  $('data').value = await f.text(); run(); msg(`Opened ${f.name}.`); $('file').value = '';
});
const fname = ext => (String(fnameBase).toLowerCase().replace(/[^a-z0-9]+/g, '-').replace(/^-|-$/g, '') || 'figure') + '.' + ext;
const err = (e, m = msg) => m(e && e.code === 'declined' ? 'Download cancelled.' : 'Couldn’t save here. Use “Copy SVG code” instead.');
$('dSvg').addEventListener('click', async () => { if (!cur) return; try { await dl.save({ filename: fname('svg'), data: '<?xml version="1.0" encoding="UTF-8"?>\n' + cur }); msg('SVG downloaded. Text and lines stay editable.'); } catch (e) { err(e); } });
$('dPng').addEventListener('click', async () => { if (!cur) return; try { await dl.save({ filename: fname('png'), data: await pngBlob(cur, 4) }); msg('PNG downloaded at 4× size, about 600 dpi at 8 cm wide.'); } catch (e) { err(e); } });
$('pbDl').addEventListener('click', () => $('dSvg').click());
$('cSvg').addEventListener('click', async () => { try { await navigator.clipboard.writeText(cur); msg('SVG code copied.'); } catch (e) { msg('Copying was blocked by the browser.'); } });
$('cMeth').addEventListener('click', async () => { try { await navigator.clipboard.writeText($('methods').textContent); msg('Legend and methods text copied.'); } catch (e) { msg('Copying was blocked by the browser.'); } });
$('pbFig').addEventListener('click', e => { e.preventDefault(); $('figCol').scrollIntoView({ behavior: 'smooth', block: 'start' }); });

/* ---------- multi-panel figure ---------- */
const PKEY = 'resfig2_panels';
let panels = []; try { panels = JSON.parse(localStorage.getItem(PKEY) || '[]') || []; } catch (e) { }
let mpo = { cols: '2', lab: 'A' }; try { Object.assign(mpo, JSON.parse(localStorage.getItem(PKEY + '_o') || '{}')); } catch (e) { }
$('mpCols').value = mpo.cols; $('mpLab').value = mpo.lab;
let editing = -1;
const letter = i => { const L = $('mpLab').value, c = String.fromCharCode(65 + (i % 26)); return L === 'A' ? c : L === 'a' ? c.toLowerCase() : L === '(a)' ? `(${c.toLowerCase()})` : ''; };
const mpMsg = t => { $('mpMsg').textContent = t; setTimeout(() => { if ($('mpMsg').textContent === t) $('mpMsg').textContent = ''; }, 4000); };
function savePanels() {
  try { localStorage.setItem(PKEY, JSON.stringify(panels)); localStorage.setItem(PKEY + '_o', JSON.stringify({ cols: $('mpCols').value, lab: $('mpLab').value })); }
  catch (e) { mpMsg('These panels are too large to keep after you close the page. Download the figure before leaving.'); }
}
const inner = svg => svg.replace(/^<svg[^>]*>/, '').replace(/<\/svg>\s*$/, '');
const dims = svg => { const m = svg.match(/viewBox="0 0 ([\d.]+) ([\d.]+)"/); return m ? [+m[1], +m[2]] : [600, 400]; };
function compose() {
  if (!panels.length) return '';
  // panels keep their own scale so text is the same size in every panel
  const cols = Math.min(+$('mpCols').value || 2, panels.length), gap = 36, lh = $('mpLab').value ? 44 : 8;
  const sized = panels.map(p => { const [w, h] = dims(p.svg); return { p, w, h }; });
  const CWs = [...Array(cols).keys()].map(k => Math.max(...sized.filter((_, i) => i % cols === k).map(c => c.w)));
  const XS = CWs.map((_, k) => CWs.slice(0, k).reduce((a, b) => a + b + gap, 0));
  const W = XS[cols - 1] + CWs[cols - 1]; let y = 0, body = '';
  for (let r = 0; r * cols < sized.length; r++) {
    const row = sized.slice(r * cols, r * cols + cols), rh = Math.max(...row.map(c => c.h));
    row.forEach((c, k) => {
      const i = r * cols + k, x = XS[k];
      body += `<svg x="${x}" y="${y + lh}" width="${c.w}" height="${c.h}" viewBox="0 0 ${c.w} ${c.h}">${scopeIds(inner(c.p.svg), 'p' + i + '_')}</svg>`;
      if (lh > 8) body += `<text x="${x + 2}" y="${y + 30}" font-family="${FONT}" font-size="30" font-weight="700" fill="${INK}">${esc(letter(i))}</text>`;
    });
    y += lh + rh + gap;
  }
  return svgWrap(Math.round(W), y - gap + 4, body, 'Multi-panel figure');
}
let mpCur = '';
function renderPanels() {
  const n = panels.length;
  $('navCount').hidden = !n; $('navCount').textContent = n;
  $('mpBlank').hidden = !!n; $('mpBody').hidden = !n;
  $('addPanel').textContent = editing >= 0 ? `Update panel ${letter(editing) || editing + 1}` : 'Add to multi-panel figure';
  $('cancelEdit').hidden = editing < 0;
  $('plist').innerHTML = panels.map((p, i) => `<li><div class="th">${scopeIds(p.svg, 't' + i + '_').replace(/ width="\d+" height="\d+"/, '')}</div><div class="pt"><b>${esc(letter(i) || String(i + 1))}</b><span>${esc(p.title)}</span></div><div class="pb"><button type="button" class="btn small" data-pa="up" data-i="${i}"${i ? '' : ' disabled'} aria-label="Move panel earlier">↑</button><button type="button" class="btn small" data-pa="down" data-i="${i}"${i < n - 1 ? '' : ' disabled'} aria-label="Move panel later">↓</button><button type="button" class="btn small" data-pa="edit" data-i="${i}">Edit</button><button type="button" class="btn small" data-pa="del" data-i="${i}">Remove</button></div></li>`).join('');
  mpCur = compose(); $('mpFig').innerHTML = mpCur;
}
$('addPanel').addEventListener('click', () => {
  if (!cur) return;
  const o = readOpts(), snap = { mode: state.mode, title: (mode.name + (o.ylab ? ', ' + o.ylab : '')).slice(0, 80), data: $('data').value, o, svg: cur };
  if (editing >= 0) { panels[editing] = snap; msg(`Panel ${letter(editing) || editing + 1} updated.`); editing = -1; }
  else { panels.push(snap); msg(`Added as panel ${letter(panels.length - 1) || panels.length}. Open “Multi-panel figure” at the top to arrange and download.`); }
  savePanels(); renderPanels();
});
$('cancelEdit').addEventListener('click', () => { editing = -1; renderPanels(); });
$('plist').addEventListener('click', e => {
  const b = e.target.closest('[data-pa]'); if (!b) return; const i = +b.dataset.i, a = b.dataset.pa;
  if (a === 'up' || a === 'down') { const j = a === 'up' ? i - 1 : i + 1; [panels[i], panels[j]] = [panels[j], panels[i]]; if (editing === i) editing = j; else if (editing === j) editing = i; }
  if (a === 'del') { panels.splice(i, 1); if (editing === i) editing = -1; else if (editing > i) editing--; }
  if (a === 'edit') { const p = panels[i]; editing = i; state.modes[p.mode] = { data: p.data, o: p.o }; save(); location.hash = '#/make/' + p.mode; }
  savePanels(); renderPanels();
});
$('mpCols').addEventListener('change', () => { savePanels(); renderPanels(); });
$('mpLab').addEventListener('change', () => { savePanels(); renderPanels(); });
$('mpClear').addEventListener('click', () => { if (!confirm('Remove all panels from the multi-panel figure?')) return; panels = []; editing = -1; savePanels(); renderPanels(); });
$('mpSvg').addEventListener('click', async () => { if (!mpCur) return; try { await dl.save({ filename: 'multi-panel-figure.svg', data: '<?xml version="1.0" encoding="UTF-8"?>\n' + mpCur }); mpMsg('SVG downloaded.'); } catch (e) { err(e, mpMsg); } });
$('mpPng').addEventListener('click', async () => { if (!mpCur) return; try { const w = dims(mpCur)[0]; await dl.save({ filename: 'multi-panel-figure.png', data: await pngBlob(mpCur, Math.max(1, Math.min(4, 7000 / w))) }); mpMsg('PNG downloaded at print resolution.'); } catch (e) { err(e, mpMsg); } });

/* ---------- pages ---------- */
function route() {
  const h = location.hash.replace(/^#\/?/, ''), [page, key] = h.split('/');
  const view = page === 'make' && MODES[key] ? 'make' : page === 'figure' ? 'figure' : page === 'about' ? 'about' : 'home';
  for (const v of ['home', 'make', 'figure', 'about']) $('v-' + v).hidden = v !== view;
  document.querySelectorAll('[data-nav]').forEach(a => a.toggleAttribute('aria-current', a.dataset.nav === (view === 'make' ? 'home' : view)));
  document.querySelectorAll('[data-nav]').forEach(a => { if (a.hasAttribute('aria-current')) a.setAttribute('aria-current', 'page'); });
  if (view === 'home') { document.title = 'Benchplot: journal figures from your lab data'; buildHome(); }
  if (view === 'make') build(key);
  if (view === 'figure') { document.title = 'Multi-panel figure · Benchplot'; renderPanels(); }
  if (view === 'about') document.title = 'How it works · Benchplot';
  window.scrollTo(0, 0);
}
window.addEventListener('hashchange', route);
window.setFigureType = k => { location.hash = '#/make/' + k; };
renderPanels(); route();
}
