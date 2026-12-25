/* Site wiring: start screen, figure page (data sheet, analysis, format, figure with legend),
   panels page, help page; saved state and downloads. Figure types live in MODES. */
{
const $ = id => document.getElementById(id);

/* Figure types grouped by what the person wants to show. */
const GOALS = [
  ['Compare groups', ['compare', 'twoway', 'counts']],
  ['Relationships', ['corr', 'rsm']],
  ['Survival, diagnostics, meta-analysis', ['km', 'roc', 'forest']],
  ['Lab assays', ['qpcr', 'wb', 'elisa', 'dose', 'mm', 'growth']],
  ['Genes and omics', ['volcano', 'ma', 'heatmap', 'pca', 'umap', 'enrich', 'manhattan']],
  ['Sequences, genomes, trees', ['island', 'phylo', 'logo']],
  ['Sets', ['venn']]
];
/* Which select/check controls are analysis choices. Text inputs are labels; the rest is appearance. */
const ANALYSIS = new Set(['test', 'comp', 'within', 'inter', 'kind', 'method', 'model', 'alpha', 'fc', 'by', 'pool', 'yates', 'corr', 'pos', 'link', 'dist', 'crow', 'ccol', 'pre', 'pcs', 'fixed', 'gw', 'bg', 'case', 'win', 'best', 'orient', 'bl', 'err']);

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
  if (d) dl = d; else for (const id of ['dSvg', 'dPng', 'mpSvg', 'mpPng']) $(id).hidden = true;
})();
async function pngBlob(svg, sc) {
  const u = URL.createObjectURL(new Blob([svg], { type: 'image/svg+xml' })); const im = new Image(); await new Promise((a, b) => { im.onload = a; im.onerror = b; im.src = u; });
  const m = svg.match(/viewBox="0 0 ([\d.]+) ([\d.]+)"/), c = document.createElement('canvas'); c.width = m[1] * sc; c.height = m[2] * sc; const g = c.getContext('2d'); g.fillStyle = '#fff'; g.fillRect(0, 0, c.width, c.height); g.drawImage(im, 0, 0, c.width, c.height); URL.revokeObjectURL(u);
  return new Promise(r => c.toBlob(r, 'image/png'));
}
const scopeIds = (svg, pre) => svg.replace(/id="([^"]+)"/g, `id="${pre}$1"`).replace(/url\(#([^)]+)\)/g, `url(#${pre}$1)`);
const exampleText = (m, i = 0) => { const e = m.examples[i]; return typeof e.data === 'function' ? e.data() : e.data; };
const isRawText = t => /^\s*[>(]/.test(t);
const baseOpts = m => { const o = {}; for (const c of m.controls) o[c.id] = c.type === 'check' ? false : c.type === 'text' ? '' : c.options[0][0]; return { ...o, ...(m.defaults || {}) }; };

/* example render for the start screen, cached */
const exCache = {};
function exampleOut(k) {
  if (exCache[k]) return exCache[k];
  let out = {};
  try { const m = MODES[k], e = m.examples[0]; out = m.render(exampleText(m), { ...baseOpts(m), ...(e.set || {}) }, () => { }); } catch (err) { console.error(k, err); }
  return (exCache[k] = { svg: scopeIds(out.svg || '', 'ex_' + k + '_'), methods: out.methods || '' });
}
/* small table of the layout a figure type expects */
function layoutTable(m) {
  const t = exampleText(m);
  if (isRawText(t)) return `<pre>${esc(t.split('\n').slice(0, 3).map(l => l.length > 56 ? l.slice(0, 56) + '…' : l).join('\n'))}</pre>`;
  const { head, rows } = parseTable(t), nc = Math.min(5, Math.max(head.length, ...rows.slice(0, 3).map(r => r.length))), more = Math.max(head.length, ...rows.map(r => r.length)) > nc;
  const cell = v => esc(String(v ?? '').slice(0, 16));
  return `<table>${head.length ? `<tr>${head.slice(0, nc).map(h => `<th>${cell(h)}</th>`).join('')}${more ? '<th>…</th>' : ''}</tr>` : ''}${rows.slice(0, 3).map(r => `<tr>${[...Array(nc).keys()].map(j => `<td>${cell(r[j])}</td>`).join('')}${more ? '<td>…</td>' : ''}</tr>`).join('')}</table>`;
}

/* ---------- start screen ---------- */
let sel = null;
function buildHome() {
  $('catList').innerHTML = GOALS.map(([g, ks]) => `<div class="cat-grp"><div class="cat-g">${esc(g)}</div>${ks.filter(k => MODES[k]).map(k => `<button type="button" class="cat-i" role="option" data-k="${k}">${esc(MODES[k].name)}<small>${esc(MODES[k].about || '')}</small></button>`).join('')}</div>`).join('') + '<p class="cat-none" id="catNone" hidden>No figure matches. Try a test, an assay or a word such as “survival”.</p>';
  $('q').value = '';
  select(MODES[state.mode] ? state.mode : 'compare');
  const st = state.modes[state.mode], m = MODES[state.mode];
  const mine = m && st && st.data && st.data.trim() && !m.examples.some((e, i) => exampleText(m, i).trim() === st.data.trim());
  $('resume').hidden = !mine;
  if (mine) $('resume').innerHTML = `Continue where you left off: <a href="#/make/${state.mode}">${esc(m.name)}, with your data</a>`;
}
function select(k) {
  sel = k; const m = MODES[k];
  document.querySelectorAll('.cat-i').forEach(b => b.setAttribute('aria-selected', b.dataset.k === k));
  if (innerWidth <= 860) return;
  const ex = exampleOut(k);
  $('pvName').textContent = m.name; $('pvAbout').textContent = m.about || '';
  $('pvFig').innerHTML = ex.svg; $('pvLegend').innerHTML = `<b>Example.</b> ${esc(ex.methods)}`;
  $('pvLayout').innerHTML = `<p style="margin:0 0 6px">${esc(m.hint)}</p>${layoutTable(m)}`;
  const an = m.controls.filter(c => ANALYSIS.has(c.id) && c.type === 'select');
  $('pvAn').innerHTML = an.length ? an.map(c => `${esc(c.label)}: ${esc(c.options.map(o => o[1]).join('; '))}`).join('<br>') : 'Fixed for this figure.';
  $('pvMine').href = `#/make/${k}/new`; $('pvEx').href = `#/make/${k}/example`;
}
$('catList').addEventListener('click', e => { const b = e.target.closest('.cat-i'); if (!b) return; if (innerWidth <= 860) location.hash = '#/make/' + b.dataset.k; else select(b.dataset.k); });
$('catList').addEventListener('dblclick', e => { const b = e.target.closest('.cat-i'); if (b) location.hash = '#/make/' + b.dataset.k; });
$('catList').addEventListener('keydown', e => {
  const items = [...document.querySelectorAll('.cat-i')].filter(b => !b.hidden && !b.parentElement.hidden), i = items.findIndex(b => b.dataset.k === sel);
  if (e.key === 'ArrowDown' || e.key === 'ArrowUp') { e.preventDefault(); const n = items[Math.max(0, Math.min(items.length - 1, i + (e.key === 'ArrowDown' ? 1 : -1)))]; if (n) { select(n.dataset.k); n.focus(); } }
  if (e.key === 'Enter' && sel) { e.preventDefault(); location.hash = '#/make/' + sel; }
});
$('q').addEventListener('input', () => {
  const words = $('q').value.trim().toLowerCase().split(/\s+/).filter(Boolean); let first = null;
  document.querySelectorAll('.cat-grp').forEach(g => {
    let n = 0;
    g.querySelectorAll('.cat-i').forEach(b => { const m = MODES[b.dataset.k], hay = (m.name + ' ' + (m.about || '') + ' ' + (m.words || '')).toLowerCase(), ok = words.every(w => hay.includes(w)); b.hidden = !ok; if (ok) { n++; first = first || b.dataset.k; } });
    g.hidden = !n;
  });
  $('catNone').hidden = !!first;
  if (first && words.length) select(first);
});
$('q').addEventListener('keydown', e => { if (e.key === 'Enter' && sel) location.hash = '#/make/' + sel; if (e.key === 'ArrowDown') { e.preventDefault(); document.querySelector(`.cat-i[data-k="${sel}"]`)?.focus(); } });

/* ---------- data sheet ---------- */
const MAXROWS = 300;
let grid = [], view = 'sheet';
function gridFromText(t) {
  const lines = t.replace(/\r/g, '').split('\n'); while (lines.length && !lines[lines.length - 1].trim()) lines.pop();
  if (!lines.length) return [];
  const tab = lines.some(l => l.includes('\t')), comma = !tab && lines.some(l => l.includes(',')), semi = !tab && !comma && lines.some(l => l.includes(';'));
  if (tab) return lines.map(l => l.split('\t'));
  if (comma || semi) { const d = comma ? ',' : ';'; return lines.map(l => { const o = []; let c = '', q = false; for (let i = 0; i < l.length; i++) { const ch = l[i]; if (q) { if (ch === '"' && l[i + 1] === '"') { c += '"'; i++; } else if (ch === '"') q = false; else c += ch; } else if (ch === '"') q = true; else if (ch === d) { o.push(c); c = ''; } else c += ch; } o.push(c); return o.map(x => x.trim()); }); }
  return lines.map(l => /\s{2,}/.test(l.trim()) ? l.trim().split(/\s{2,}/) : [l]);
}
function textFromGrid(g) {
  const rows = g.map(r => { const a = r.map(v => (v ?? '').replace(/[\t\n]/g, ' ')); while (a.length && a[a.length - 1] === '') a.pop(); return a; });
  while (rows.length && !rows[rows.length - 1].length) rows.pop();
  return rows.map(r => r.join('\t')).join('\n');
}
const colName = j => { let s = ''; j++; while (j) { const r = (j - 1) % 26; s = String.fromCharCode(65 + r) + s; j = Math.floor((j - 1) / 26); } return s; };
function renderSheet(focus) {
  const nr = Math.min(grid.length, MAXROWS), nc = Math.max(4, ...grid.slice(0, nr).map(r => r.length)) + 1, shownR = Math.max(nr + 1, 12);
  let h = `<thead><tr><th class="corner"></th>${[...Array(nc).keys()].map(j => `<th>${colName(j)}</th>`).join('')}</tr></thead><tbody>`;
  for (let i = 0; i < shownR; i++) {
    const r = grid[i] || [];
    h += `<tr${i === 0 ? ' class="hd"' : ''}><th>${i + 1}</th>${[...Array(nc).keys()].map(j => { const v = r[j] ?? ''; return `<td contenteditable="true" spellcheck="false" data-r="${i}" data-c="${j}"${v !== '' && isNum(v) ? ' class="num"' : ''}>${esc(v)}</td>`; }).join('')}</tr>`;
  }
  $('sh').innerHTML = h + '</tbody>';
  $('more').hidden = grid.length <= MAXROWS;
  $('more').textContent = `Showing the first ${MAXROWS} of ${grid.length} rows. All rows are used in the figure; switch to Text to see or edit them.`;
  if (focus) { const td = $('sh').querySelector(`td[data-r="${focus[0]}"][data-c="${focus[1]}"]`); if (td) { td.focus(); placeEnd(td); } }
}
const placeEnd = el => { const s = getSelection(), r = document.createRange(); r.selectNodeContents(el); r.collapse(false); s.removeAllRanges(); s.addRange(r); };
const setCell = (r, c, v) => { while (grid.length <= r) grid.push([]); const row = grid[r]; while (row.length <= c) row.push(''); row[c] = v; };
let sheetDeb;
function fromSheet() { $('data').value = textFromGrid(grid); clearTimeout(sheetDeb); sheetDeb = setTimeout(run, grid.length > 2000 ? 300 : 80); }
$('sh').addEventListener('input', e => { const td = e.target.closest('td'); if (!td) return; setCell(+td.dataset.r, +td.dataset.c, td.textContent); td.classList.toggle('num', isNum(td.textContent)); fromSheet(); });
$('sh').addEventListener('paste', e => {
  const td = e.target.closest('td'); if (!td) return; e.preventDefault();
  const t = (e.clipboardData || window.clipboardData).getData('text/plain'); if (!t) return;
  const r0 = +td.dataset.r, c0 = +td.dataset.c, block = /[\t\n]/.test(t.trim()) ? gridFromText(t) : [[t.trim()]];
  block.forEach((row, i) => row.forEach((v, j) => setCell(r0 + i, c0 + j, v)));
  renderSheet([r0, c0]); fromSheet();
});
$('sh').addEventListener('keydown', e => {
  const td = e.target.closest('td'); if (!td) return; const r = +td.dataset.r, c = +td.dataset.c;
  const go = (rr, cc) => { const n = $('sh').querySelector(`td[data-r="${rr}"][data-c="${cc}"]`); if (n) { e.preventDefault(); n.focus(); placeEnd(n); } else if (rr >= 0 && cc >= 0) { e.preventDefault(); renderSheet([rr, cc]); } };
  if (e.key === 'Enter' || e.key === 'ArrowDown') go(r + 1, c);
  else if (e.key === 'ArrowUp' && r > 0) go(r - 1, c);
  else if (e.key === 'Tab' && !e.shiftKey) go(r, c + 1);
});
$('sh').addEventListener('focusout', () => {
  // grow the sheet when the last empty row or column gets a value
  setTimeout(() => {
    const a = document.activeElement, nr = $('sh').tBodies[0].rows.length, nc = $('sh').tHead.rows[0].cells.length - 1;
    const need = Math.min(grid.length, MAXROWS) + 1 > nr || Math.max(0, ...grid.slice(0, MAXROWS).map(r => r.length)) + 1 > nc;
    if (need) renderSheet(a && a.dataset && a.dataset.r != null ? [+a.dataset.r, +a.dataset.c] : null);
  }, 0);
});
function setView(v) {
  view = v; $('vSheet').setAttribute('aria-pressed', v === 'sheet'); $('vText').setAttribute('aria-pressed', v === 'text');
  $('sheetBox').hidden = v !== 'sheet'; $('data').hidden = v !== 'text';
  showData();
}
$('vSheet').addEventListener('click', () => setView('sheet'));
$('vText').addEventListener('click', () => setView('text'));
const showData = () => { if (view === 'sheet') { grid = gridFromText($('data').value); renderSheet(); } };

/* ---------- figure page ---------- */
let mode = null, cur = '', fnameBase = 'figure';
const ctrlEl = id => $('c_' + id);
function readOpts() { const o = {}; for (const c of mode.controls) { const el = ctrlEl(c.id); if (el) o[c.id] = c.type === 'check' ? el.checked : el.value; } return o; }
function writeOpts(o) {
  for (const c of mode.controls) { const el = ctrlEl(c.id); if (!el || !(c.id in o)) continue; if (c.type === 'check') el.checked = !!o[c.id]; else if (c.type === 'text' || [...el.options].some(op => op.value === o[c.id])) el.value = o[c.id]; }
}
const ctrlHtml = c => {
  const id = 'c_' + c.id, cls = c.full || c.type === 'text' || c.type === 'check' ? ' class="full"' : '';
  if (c.type === 'check') return `<label class="chk full"><input type="checkbox" id="${id}"> ${esc(c.label)}</label>`;
  if (c.type === 'text') return `<div${cls}><label class="l" for="${id}">${esc(c.label)}</label><input type="text" id="${id}" autocomplete="off"${c.ph ? ` placeholder="${esc(c.ph)}"` : ''}></div>`;
  return `<div${cls}><label class="l" for="${id}">${esc(c.label)}</label><select id="${id}">${c.options.map(([v, l]) => `<option value="${v}">${esc(l)}</option>`).join('')}</select></div>`;
};
function tab(t) {
  document.querySelectorAll('.tab').forEach(b => b.setAttribute('aria-selected', b.dataset.tab === t));
  for (const p of ['data', 'an', 'fmt']) $('p-' + p).hidden = t !== p && !(t === 'fig' && p === 'data');
  $('v-make').classList.toggle('showfig', t === 'fig');
}
document.querySelectorAll('.tab').forEach(b => b.addEventListener('click', () => tab(b.dataset.tab)));

function build(key, start) {
  mode = MODES[key]; state.mode = key;
  document.title = `${mode.name} – Benchplot`;
  $('crumbs').innerHTML = `<a class="home" href="#/">New figure</a><span class="sep">/</span><b>${esc(mode.name)}</b>`;
  $('hint').textContent = mode.hint;
  $('exs').innerHTML = 'Example data: ' + mode.examples.map((e, i) => `<button type="button" data-ex="${i}">${esc(e.label)}</button>`).join('');
  const an = mode.controls.filter(c => ANALYSIS.has(c.id) && c.type !== 'text'), lab = mode.controls.filter(c => c.type === 'text'), look = mode.controls.filter(c => !an.includes(c) && !lab.includes(c));
  $('ctlAn').innerHTML = an.map(ctrlHtml).join('') || '<p class="nothing full">This figure has no analysis options.</p>';
  $('ctlLab').innerHTML = lab.map(ctrlHtml).join('') || '<p class="nothing full">No text labels for this figure.</p>';
  $('ctlLook').innerHTML = look.map(ctrlHtml).join('') || '<p class="nothing full">No appearance options.</p>';
  for (const c of mode.controls) ctrlEl(c.id).addEventListener(c.type === 'text' ? 'input' : 'change', run);
  writeOpts(mode.defaults || {});
  $('sheetWrap').hidden = true;
  const raw = isRawText(exampleText(mode));
  $('vSheet').parentElement.hidden = raw;
  view = raw ? 'text' : 'sheet'; $('sheetBox').hidden = raw; $('data').hidden = !raw;
  $('vSheet').setAttribute('aria-pressed', !raw); $('vText').setAttribute('aria-pressed', raw);
  const st = state.modes[key];
  if (start === 'new') { $('data').value = ''; for (const c of mode.controls) if (c.type === 'text') ctrlEl(c.id).value = ''; run(); }
  else if (start !== 'example' && st && st.data != null && st.data.trim()) { $('data').value = st.data; writeOpts(st.o || {}); run(); }
  else load(0);
  showData(); tab('data');
}
function load(i) {
  $('data').value = exampleText(mode, i);
  for (const c of mode.controls) if (c.type === 'text') ctrlEl(c.id).value = '';
  writeOpts(mode.defaults || {}); writeOpts(mode.examples[i].set || {}); run(); showData();
}
const setCtl = (id, v, dis) => { const el = ctrlEl(id); if (!el) return; if (v !== undefined && el.value !== v) el.value = v; if (dis !== undefined) el.disabled = dis; };
const isExample = () => mode.examples.some((e, i) => exampleText(mode, i).trim() === $('data').value.trim());
function run() {
  const text = $('data').value;
  let out;
  try { out = text.trim() ? mode.render(text, readOpts(), setCtl) : {}; }
  catch (e) { console.error(e); out = { warn: 'Part of this data couldn’t be read. Check it against the layout described above the sheet.' }; }
  cur = out.svg || '';
  $('fig').innerHTML = cur || (text.trim() ? '' : `<div class="empty"><p>Paste or type your data into the sheet, or open a file. This figure needs this layout, with names in the first row:</p>${layoutTable(mode)}</div>`);
  const sv = $('fig').querySelector('svg'), vw = sv ? +sv.getAttribute('viewBox').split(' ')[2] : 0;
  if (sv) sv.style.minWidth = vw > 1000 ? Math.min(vw, 1200) * .5 + 'px' : '';
  requestAnimationFrame(() => { $('wide').hidden = !(sv && $('fig').scrollWidth > $('fig').clientWidth + 4); });
  $('warn').textContent = out.warn || (text.trim() && !cur ? 'Nothing could be drawn from this data yet. Check it against the layout described above the sheet.' : '');
  $('capt').innerHTML = cur && out.methods ? `<b>Figure.</b> ${esc(out.methods)}` : '';
  $('cMeth').hidden = !(cur && out.methods);
  $('testName').textContent = out.head || 'Statistics';
  $('tables').innerHTML = (out.html || '').split('</table>').filter(x => x.trim()).map(t => `<div class="scroll">${t}</table></div>`).join('');
  $('statsBox').hidden = !out.html;
  $('exNote').hidden = !(cur && isExample());
  let rd = '';
  if (text.trim() && !isRawText(text)) { const { head, rows } = parseTable(text); rd = `${rows.length} row${rows.length === 1 ? '' : 's'} of data${head.length ? `, ${head.length} named column${head.length === 1 ? '' : 's'}` : ', and no column names in the first row'}.`; }
  $('read').textContent = rd; $('read').className = 'read' + (text.trim() && !cur ? ' bad' : '');
  for (const id of ['dSvg', 'dPng', 'addPanel']) $(id).disabled = !cur;
  fnameBase = out.fname || mode.name;
  state.modes[state.mode] = { data: text, o: readOpts() }; save();
}
let mt; const msg = t => { $('msg').textContent = t; clearTimeout(mt); mt = setTimeout(() => $('msg').textContent = '', 4000); };
$('exs').addEventListener('click', e => { const b = e.target.closest('[data-ex]'); if (b) load(+b.dataset.ex); });
let deb; $('data').addEventListener('input', () => { clearTimeout(deb); deb = setTimeout(run, $('data').value.length > 20000 ? 350 : 60); });
const clearData = () => { $('data').value = ''; $('sheetWrap').hidden = true; run(); showData(); tab('data'); const f = view === 'sheet' ? $('sh').querySelector('td') : $('data'); f && f.focus(); };
$('clear').addEventListener('click', clearData);
$('exReplace').addEventListener('click', clearData);
$('open').addEventListener('click', () => $('file').click());
$('file').addEventListener('change', async () => {
  const f = $('file').files[0]; if (!f) return; $('sheetWrap').hidden = true;
  if (/\.xls$/i.test(f.name)) { msg('Old .xls files can’t be read. Save as .xlsx or CSV, or paste the cells.'); $('file').value = ''; return; }
  if (/\.xlsx$/i.test(f.name) || f.type.includes('spreadsheetml')) {
    try {
      const sheets = (await readXlsx(await f.arrayBuffer())).filter(sh => sh.tsv.trim());
      if (!sheets.length) { msg('That workbook has no data.'); return; }
      const numCells = sh => sh.tsv.split(/[\t\n]/).filter(isNum).length, best = sheets.reduce((bi, sh, i) => numCells(sh) > numCells(sheets[bi]) ? i : bi, 0);
      $('data').value = sheets[best].tsv; run(); showData();
      if (sheets.length > 1) { $('sheet').innerHTML = sheets.map((sh, i) => `<option value="${i}"${i === best ? ' selected' : ''}>${esc(sh.name)}</option>`).join(''); $('sheet').onchange = () => { $('data').value = sheets[+$('sheet').value].tsv; run(); showData(); }; $('sheetWrap').hidden = false; }
      msg(`Opened ${f.name}`);
    } catch (err) { msg('This Excel file couldn’t be read. Copy the cells and paste them instead.'); }
    $('file').value = ''; return;
  }
  $('data').value = await f.text(); run(); showData(); msg(`Opened ${f.name}`); $('file').value = '';
});
const fname = ext => (String(fnameBase).toLowerCase().replace(/[^a-z0-9]+/g, '-').replace(/^-|-$/g, '') || 'figure') + '.' + ext;
const err = (e, m = msg) => m(e && e.code === 'declined' ? 'Download cancelled' : 'Couldn’t save the file here');
$('dSvg').addEventListener('click', async () => { if (!cur) return; try { await dl.save({ filename: fname('svg'), data: '<?xml version="1.0" encoding="UTF-8"?>\n' + cur }); msg('Saved ' + fname('svg')); } catch (e) { err(e); } });
$('dPng').addEventListener('click', async () => { if (!cur) return; try { await dl.save({ filename: fname('png'), data: await pngBlob(cur, 4) }); msg('Saved ' + fname('png') + ' at 4×'); } catch (e) { err(e); } });
$('cMeth').addEventListener('click', async () => { try { await navigator.clipboard.writeText($('capt').textContent.replace(/^Figure\.\s*/, '')); msg('Legend copied'); } catch (e) { msg('The browser blocked copying'); } });

/* ---------- panels ---------- */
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
  $('navCount').textContent = n ? `(${n})` : '';
  $('mpBlank').hidden = !!n; $('mpBody').hidden = !n;
  $('addPanel').textContent = editing >= 0 ? `Update panel ${letter(editing) || editing + 1}` : 'Add to panels';
  $('cancelEdit').hidden = editing < 0;
  $('plist').innerHTML = panels.map((p, i) => `<li><span class="pl">${esc(letter(i) || String(i + 1))}</span><div class="th">${scopeIds(p.svg, 't' + i + '_').replace(/ width="\d+" height="\d+"/, '')}</div><span>${esc(p.title)}</span><div class="pb"><button type="button" class="b" data-pa="up" data-i="${i}"${i ? '' : ' disabled'} aria-label="Move up">↑</button><button type="button" class="b" data-pa="down" data-i="${i}"${i < n - 1 ? '' : ' disabled'} aria-label="Move down">↓</button><button type="button" class="b" data-pa="edit" data-i="${i}">Edit</button><button type="button" class="b" data-pa="del" data-i="${i}">Remove</button></div></li>`).join('');
  mpCur = compose(); $('mpFig').innerHTML = mpCur;
}
$('addPanel').addEventListener('click', () => {
  if (!cur) return;
  const o = readOpts(), snap = { mode: state.mode, title: (mode.name + (o.ylab ? ', ' + o.ylab : '')).slice(0, 80), data: $('data').value, o, svg: cur };
  if (editing >= 0) { panels[editing] = snap; msg(`Panel ${letter(editing) || editing + 1} updated`); editing = -1; }
  else { panels.push(snap); msg(`Added as panel ${letter(panels.length - 1) || panels.length}`); }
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
$('mpClear').addEventListener('click', () => { if (!confirm('Remove all panels?')) return; panels = []; editing = -1; savePanels(); renderPanels(); });
$('mpSvg').addEventListener('click', async () => { if (!mpCur) return; try { await dl.save({ filename: 'panels.svg', data: '<?xml version="1.0" encoding="UTF-8"?>\n' + mpCur }); mpMsg('Saved panels.svg'); } catch (e) { err(e, mpMsg); } });
$('mpPng').addEventListener('click', async () => { if (!mpCur) return; try { const w = dims(mpCur)[0]; await dl.save({ filename: 'panels.png', data: await pngBlob(mpCur, Math.max(1, Math.min(4, 7000 / w))) }); mpMsg('Saved panels.png'); } catch (e) { err(e, mpMsg); } });

/* ---------- routes ---------- */
function route() {
  const [page, key, start] = location.hash.replace(/^#\/?/, '').split('/');
  const v = page === 'make' && MODES[key] ? 'make' : page === 'panels' ? 'panels' : page === 'help' ? 'help' : 'home';
  for (const x of ['home', 'make', 'panels', 'help']) $('v-' + x).hidden = x !== v;
  document.querySelectorAll('[data-nav]').forEach(a => { if (a.dataset.nav === v) a.setAttribute('aria-current', 'page'); else a.removeAttribute('aria-current'); });
  if (v !== 'make') $('crumbs').innerHTML = '';
  if (v === 'home') { document.title = 'Benchplot'; buildHome(); }
  if (v === 'make') { build(key, start); if (start) history.replaceState(null, '', '#/make/' + key); }
  if (v === 'panels') { document.title = 'Panels – Benchplot'; renderPanels(); }
  if (v === 'help') document.title = 'Help – Benchplot';
  window.scrollTo(0, 0);
}
window.addEventListener('hashchange', route);
window.setFigureType = k => { location.hash = '#/make/' + k; };
renderPanels(); route();
}
