/* Site wiring: start screen, figure page (data sheet, analysis, format, figure with legend),
   panels page, help page; saved state and downloads. Figure types live in MODES. */
{
const $ = id => document.getElementById(id);

/* Figure types grouped by what the person wants to show. */
const GOALS = [
  ['Compare groups', ['compare', 'twoway', 'rm', 'counts']],
  ['Relationships', ['corr', 'rsm']],
  ['Survival, diagnostics, meta-analysis', ['km', 'roc', 'forest']],
  ['Lab assays', ['qpcr', 'wb', 'elisa', 'dose', 'mm', 'growth']],
  ['Genes and omics', ['volcano', 'ma', 'heatmap', 'pca', 'umap', 'enrich', 'manhattan']],
  ['Sequences, genomes, trees', ['island', 'phylo', 'logo']],
  ['Sets', ['venn']]
];
/* Which select/check controls are analysis choices. Text inputs are labels; the rest is appearance. */
const ANALYSIS = new Set(['gin', 'rep', 'fitm', 'eff', 'cmp', 'test', 'comp', 'within', 'inter', 'kind', 'method', 'model', 'alpha', 'fc', 'by', 'pool', 'yates', 'corr', 'pos', 'link', 'dist', 'crow', 'ccol', 'pre', 'pcs', 'fixed', 'gw', 'bg', 'case', 'win', 'best', 'orient', 'bl', 'err']);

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
  if (d) dl = d; else for (const id of ['dOpen', 'mpOpen']) $(id).hidden = true;
})();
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

/* ---------- start screen: gallery ---------- */
const SHORT = { 'Compare groups': 'Groups', 'Relationships': 'Relationships', 'Survival, diagnostics, meta-analysis': 'Clinical', 'Lab assays': 'Assays', 'Genes and omics': 'Omics', 'Sequences, genomes, trees': 'Genomes', 'Sets': 'Sets' };
let chip = 'all', galBuilt = false;
const thumbOf = k => exampleOut(k).svg.replace(/ width="\d+" height="\d+"/, '');
function buildHome() {
  if (!galBuilt) {
    galBuilt = true;
    $('chips').innerHTML = `<button type="button" class="chip" role="tab" data-c="all">All</button>` + GOALS.map(([g], i) => `<button type="button" class="chip" role="tab" data-c="${i}">${esc(SHORT[g] || g)}</button>`).join('');
    $('galBody').innerHTML = `<div class="grid">${GOALS.map(([g, ks], i) => ks.filter(k => MODES[k]).map(k => `<a class="fig-t" href="#/make/${k}" data-k="${k}" data-c="${i}" title="${esc(MODES[k].about || '')}"><span class="im"><div data-th="${k}"></div></span><span class="nm">${esc(MODES[k].name)}</span></a>`).join('')).join('')}</div>`;
    const io = 'IntersectionObserver' in window ? new IntersectionObserver(es => es.forEach(en => { if (en.isIntersecting) { io.unobserve(en.target); setTimeout(() => { en.target.innerHTML = thumbOf(en.target.dataset.th); }, 0); } }), { rootMargin: '400px' }) : null;
    document.querySelectorAll('[data-th]').forEach(el => io ? io.observe(el) : (el.innerHTML = thumbOf(el.dataset.th)));
  }
  buildMine(); $('q').value = ''; setChip(chip);
  const st = state.modes[state.mode], m = MODES[state.mode];
  const mine = m && st && st.data && st.data.trim() && !m.examples.some((e, i) => exampleText(m, i).trim() === st.data.trim());
  $('resume').hidden = !mine;
  if (mine) { $('resume').href = '#/make/' + state.mode; let sv = ''; try { sv = scopeIds(m.render(st.data, { ...baseOpts(m), ...(st.o || {}) }, () => { }).svg || '', 'rs_').replace(/ width="\d+" height="\d+"/, ''); } catch (e) { } $('resume').innerHTML = `<span class="rt">${sv}</span><span><b>Continue: ${esc(m.name)}</b>Your data is still here</span>`; }
}
function setChip(c) {
  chip = c;
  document.querySelectorAll('.chip').forEach(b => b.setAttribute('aria-selected', b.dataset.c === String(c)));
  filter();
}
function filter() {
  const words = $('q').value.trim().toLowerCase().split(/\s+/).filter(Boolean); let any = false;
  $('mine').hidden = !saved.length || !!words.length || chip !== 'all';
  document.querySelectorAll('#galBody .fig-t').forEach(t => {
    const m = MODES[t.dataset.k], hay = (m.name + ' ' + (m.about || '') + ' ' + (m.words || '')).toLowerCase();
    const ok = words.length ? words.every(w => hay.includes(w)) : chip === 'all' || t.dataset.c === String(chip);
    t.hidden = !ok; if (ok) any = true;
  });
  $('catNone').hidden = any;
}
$('chips').addEventListener('click', e => { const b = e.target.closest('.chip'); if (!b) return; $('q').value = ''; setChip(b.dataset.c === 'all' ? 'all' : +b.dataset.c); });
$('mineGrid').addEventListener('click', e => {
  const b = e.target.closest('[data-del]'); if (!b) return; e.preventDefault();
  const it = saved.find(x => x.id === b.dataset.del); if (!it || !confirm(`Delete “${it.name}”?`)) return;
  saved = saved.filter(x => x !== it); storeSaved(); if (openSaved === it.id) openSaved = null; buildMine(); filter();
});
$('q').addEventListener('input', () => { if ($('q').value.trim()) document.querySelectorAll('.chip').forEach(b => b.setAttribute('aria-selected', 'false')); else setChip(chip); filter(); });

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
/* a column is numeric when most of its filled cells below row 1 are numbers */
const numericCols = g => { const nc = Math.max(0, ...g.map(r => r.length)), o = []; for (let j = 0; j < nc; j++) { let n = 0, f = 0; for (let i = 1; i < g.length; i++) { const v = (g[i][j] ?? '').trim(); if (v) { f++; if (isNum(v)) n++; } } o[j] = f > 0 && n >= f * .6; } return o; };
function renderSheet(focus) {
  const nr = Math.min(grid.length, MAXROWS), nc = Math.max(4, ...grid.slice(0, nr).map(r => r.length)) + 1, shownR = Math.max(nr + 1, 12), numc = numericCols(grid);
  let h = `<thead><tr><th class="corner"></th>${[...Array(nc).keys()].map(j => `<th>${colName(j)}</th>`).join('')}</tr></thead><tbody>`;
  for (let i = 0; i < shownR; i++) {
    const r = grid[i] || [];
    h += `<tr${i === 0 ? ' class="hd"' : ''}><th>${i + 1}</th>${[...Array(nc).keys()].map(j => { const v = r[j] ?? ''; const cl = [v !== '' && isNum(v) ? 'num' : '', bad.has(i + ',' + j) ? 'bad' : ''].filter(Boolean).join(' '), why = bad.get(i + ',' + j); return `<td contenteditable="true" spellcheck="false" autocapitalize="off" enterkeyhint="next" data-r="${i}" data-c="${j}"${i > 0 && numc[j] ? ' inputmode="decimal"' : ''}${cl ? ` class="${cl}"` : ''}${why ? ` title="${esc(why)}"` : ''}>${esc(v)}</td>`; }).join('')}</tr>`;
  }
  $('sh').innerHTML = h + '</tbody>';
  $('more').hidden = grid.length <= MAXROWS;
  $('more').textContent = `Showing the first ${MAXROWS} of ${grid.length} rows. All rows are used in the figure; switch to Text to see or edit them.`;
  if (focus) { const td = $('sh').querySelector(`td[data-r="${focus[0]}"][data-c="${focus[1]}"]`); if (td) { td.focus(); placeEnd(td); } }
  shTools();
}
/* add and delete rows and columns at the selected cell */
let sel = null;
const shTools = () => {
  const ok = sel && sel[0] < grid.length;
  for (const b of $('shtools').querySelectorAll('button')) b.disabled = b.dataset.sa.endsWith('-') && !(b.dataset.sa === 'row-' ? ok : sel && grid.some(r => r.length > sel[1]));
  $('cref').textContent = sel ? colName(sel[1]) + (sel[0] + 1) : '';
};
$('sh').addEventListener('focusin', e => { const td = e.target.closest('td'); if (td) { sel = [+td.dataset.r, +td.dataset.c]; shTools(); } });
$('shtools').addEventListener('pointerdown', e => { if (e.target.closest('button')) e.preventDefault(); });
$('shtools').addEventListener('click', e => {
  const b = e.target.closest('[data-sa]'); if (!b || b.disabled) return;
  const a = b.dataset.sa, [r, c] = sel || [grid.length - 1, Math.max(0, ...grid.map(x => x.length)) - 1];
  let f = sel;
  if (a === 'row+') { const at = Math.min(r + 1, grid.length); grid.splice(at, 0, []); f = [at, Math.max(0, c)]; }
  if (a === 'col+') { const at = c + 1; for (const row of grid) if (row.length > at) row.splice(at, 0, ''); f = [Math.max(0, r), at]; }
  if (a === 'row-') { grid.splice(r, 1); f = [Math.min(r, Math.max(0, grid.length - 1)), c]; }
  if (a === 'col-') { for (const row of grid) if (row.length > c) row.splice(c, 1); f = [r, c]; }
  sel = f; renderSheet(f); fromSheet();
});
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

/* ---------- data checks: cells that look wrong, with what to change ---------- */
let bad = new Map();
function why(v, col) {
  const s = v.length > 24 ? v.slice(0, 24) + '…' : v;
  if (/^(n\/?a|nan|na|null|none|missing|n\.?d\.?|-|–|—|\.|\?|x)$/i.test(v)) return `“${s}” isn’t a number. Leave the cell empty for a missing value.`;
  if (/^[−–—]\s*\d/.test(v)) return `“${s}” starts with a dash. Type a plain minus sign (-) instead.`;
  if (/^[<>≤≥~≈]/.test(v)) return `“${s}” has a sign in front. Enter the number on its own.`;
  if (/^[-+]?\d{1,3}(,\d{3})+(\.\d+)?$/.test(v)) return `“${s}” has a thousands separator. Remove the commas (${v.replace(/,/g, '')}).`;
  if (/^[-+]?\d+,\d{3,}$/.test(v)) return `“${s}” has a comma. Use a point for decimals (${v.replace(',', '.')}).`;
  const u = v.match(/^([-+]?(\d+\.?\d*|\.\d+)(e[-+]?\d+)?)\s*([a-zµμ%°/]+.*)$/i);
  if (u) return `“${s}” has a unit. Enter only the number (${u[1]}) and put the unit in the column name.`;
  if (/^\d+(\.\d+)?\s*[±+]\s*\d/.test(v)) return `“${s}” holds two values. Put each measurement in its own row.`;
  return `“${s}” isn’t a number, but the rest of column ${col} is. Correct it or clear the cell.`;
}
function diagnose(text) {
  const out = [];
  if (!text.trim() || isRawText(text)) return out;
  const g = gridFromText(text); if (g.length < 2) return out;
  const head = g[0].map(v => (v ?? '').trim()), named = head.filter(Boolean);
  if (named.length && named.every(isNum)) out.push([0, 0, 'Row 1 holds only numbers. Put a name for each column in row 1, such as the group or the measurement.']);
  else { const seen = new Set(); head.forEach((v, j) => { const k = v.toLowerCase(); if (!k) return; if (seen.has(k)) out.push([0, j, `Two columns are called “${v}”. Give each column its own name.`]); seen.add(k); }); }
  const numc = numericCols(g);
  numc.forEach((isn, j) => {
    if (!isn) return;
    if (named.length && !named.every(isNum) && !head[j]) out.push([0, j, `Column ${colName(j)} has numbers but no name in row 1.`]);
    for (let i = 1; i < g.length; i++) { const v = (g[i][j] ?? '').trim(); if (v && !isNum(v)) out.push([i, j, why(v, colName(j))]); }
  });
  return out;
}
function showIssues(list) {
  bad = new Map(list.map(([r, c, m]) => [r + ',' + c, m]));
  $('sh').querySelectorAll('td').forEach(td => { const m = bad.get(td.dataset.r + ',' + td.dataset.c); td.classList.toggle('bad', !!m); if (m) td.title = m; else td.removeAttribute('title'); });
  $('issues').hidden = !list.length;
  if (!list.length) return;
  const n = list.length, top = list.slice(0, 5);
  $('issues').innerHTML = `<p>${n === 1 ? 'Check this cell' : `Check these ${n} cells`}</p><ul>${top.map(([r, c, m]) => `<li><button type="button" data-go="${r},${c}"><b>${colName(c)}${r + 1}</b>${esc(m)}</button></li>`).join('')}</ul>${n > 5 ? `<p style="font-weight:400;margin:4px 0 0">and ${n - 5} more, highlighted in the sheet.</p>` : ''}`;
}
$('issues').addEventListener('click', e => {
  const b = e.target.closest('[data-go]'); if (!b) return; const [r, c] = b.dataset.go.split(',').map(Number);
  if (view !== 'sheet') setView('sheet');
  if (r < MAXROWS) renderSheet([r, c]); else msg(`Row ${r + 1} is past the first ${MAXROWS} rows. Switch to Text to edit it.`);
});

/* ---------- labels changed by clicking the figure ---------- */
let ov = {};
const own = (o, k) => Object.prototype.hasOwnProperty.call(o, k);
function applyOv(svg, o) {
  if (!svg || !o || !Object.keys(o).length) return svg;
  const d = new DOMParser().parseFromString(svg, 'image/svg+xml'); let n = 0;
  d.querySelectorAll('text').forEach(t => { const k = t.textContent; if (own(o, k)) { t.textContent = o[k]; t.setAttribute('data-o', k); n++; } });
  return n ? new XMLSerializer().serializeToString(d.documentElement) : svg;
}
const forFile = svg => svg.replace(/ data-o="[^"]*"/g, '');
function ovList() {
  const ks = Object.keys(ov);
  $('ovList').innerHTML = `<div class="ovl"><p>${ks.length ? 'Changed on the figure' : 'To change any other text, such as a group name, click or tap it on the figure.'}</p>${ks.length ? `<ul>${ks.map((k, i) => `<li><span><s>${esc(k || '(empty)')}</s> to ${esc(ov[k] || '(removed)')}</span><button type="button" data-un="${i}">Undo</button></li>`).join('')}</ul><p style="margin:6px 0 0">These change the figure only. The legend and statistics use the names in your data.</p>` : ''}</div>`;
}
$('ovList').addEventListener('click', e => { const b = e.target.closest('[data-un]'); if (!b) return; delete ov[Object.keys(ov)[+b.dataset.un]]; run(); });
let ted = null;
function editText(t) {
  if (ted) ted.remove();
  const key = t.getAttribute('data-o') ?? t.textContent, pg = $('sheetpg'), pr = pg.getBoundingClientRect(), r = t.getBoundingClientRect();
  const inp = document.createElement('input'); inp.type = 'text'; inp.className = 'ted'; inp.value = t.textContent; inp.setAttribute('aria-label', 'Change this text');
  const w = Math.min(pr.width - 16, Math.max(140, r.width + 40));
  inp.style.width = w + 'px'; inp.style.left = Math.max(8, Math.min(pr.width - w - 8, r.left - pr.left + r.width / 2 - w / 2)) + 'px'; inp.style.top = (r.top - pr.top + r.height / 2 - 15) + 'px';
  pg.append(inp); ted = inp; inp.focus(); inp.select();
  let done = false;
  const end = keep => { if (done) return; done = true; inp.remove(); ted = null; if (!keep) return; const v = inp.value; if (v === key) delete ov[key]; else ov[key] = v; run(); };
  inp.addEventListener('keydown', e => { if (e.key === 'Enter') { e.preventDefault(); end(true); } if (e.key === 'Escape') end(false); });
  inp.addEventListener('blur', () => end(true));
}
$('fig').addEventListener('click', e => { const t = e.target.closest('text'); if (t && $('fig').contains(t)) editText(t); });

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
$('mini').addEventListener('click', () => tab('fig'));

function build(key, start) {
  mode = MODES[key]; state.mode = key;
  document.title = `${mode.name} – Benchplot`;
  $('crumbs').innerHTML = `<a class="home" href="#/">New figure</a><span class="sep">/</span><b>${esc(mode.name)}</b>`;
  $('hint').textContent = mode.hint; $('lay').innerHTML = layoutTable(mode);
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
  sel = null; $('saveRow').hidden = true; $('xp').hidden = true; $('dOpen').setAttribute('aria-expanded', 'false');
  if (start === 'new') { ov = {}; $('data').value = ''; for (const c of mode.controls) if (c.type === 'text') ctrlEl(c.id).value = ''; run(); }
  else if (start !== 'example' && st && st.data != null && st.data.trim()) { ov = { ...(st.ov || {}) }; $('data').value = st.data; writeOpts(st.o || {}); run(); }
  else load(0);
  showData(); tab('data');
}
function load(i) {
  ov = {}; openSaved = null;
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
  catch (e) { console.error(e); out = {}; }
  cur = applyOv(out.svg || '', ov);
  const issues = diagnose(text); showIssues(issues);
  const failed = !!text.trim() && !cur;
  if (failed) $('hintd').open = true;
  $('fig').innerHTML = cur ? shown(cur) : (text.trim() ? '' : `<div class="empty"><p>Paste your data into the sheet, or open a file. It should be laid out like this:</p>${layoutTable(mode)}</div>`);
  const sv = $('fig').querySelector('svg'), vw = sv ? +sv.getAttribute('viewBox').split(' ')[2] : 0;
  if (sv) sv.style.minWidth = vw > 1000 ? Math.min(vw, 1200) * .5 + 'px' : '';
  requestAnimationFrame(() => { $('wide').hidden = !(sv && $('fig').scrollWidth > $('fig').clientWidth + 4); });
  const cellNote = issues.length ? (issues.length === 1 ? ` Cell ${colName(issues[0][1])}${issues[0][0] + 1}: ${issues[0][2]}` : ` ${issues.length} cells in the sheet look wrong and are highlighted there. The first, ${colName(issues[0][1])}${issues[0][0] + 1}: ${issues[0][2]}`) : '';
  $('warn').textContent = failed ? 'Nothing could be drawn from this data yet.' + (cellNote || ' Compare it with the layout under “What should my data look like?” on the Data tab.') : [out.warn, issues.length ? (issues.length === 1 ? `Cell ${colName(issues[0][1])}${issues[0][0] + 1} isn’t a number, so it was left out. See the Data tab.` : `${issues.length} cells aren’t numbers, so they were left out. They are highlighted on the Data tab.`) : ''].filter(Boolean).join(' ');
  $('tip').hidden = !cur; ovList();
  $('capt').innerHTML = cur && out.methods ? `<b>Figure.</b> ${esc(out.methods)}` : '';
  $('cMeth').hidden = !(cur && out.methods);
  $('testName').textContent = out.head || 'Statistics';
  $('tables').innerHTML = (out.html || '').split('</table>').filter(x => x.trim()).map(t => `<div class="scroll">${t}</table></div>`).join('');
  $('statsBox').hidden = !out.html;
  $('exNote').hidden = !(cur && isExample());
  $('mini').hidden = !cur; if (cur && innerWidth <= 860) $('miniIm').innerHTML = scopeIds(cur, 'mn_').replace(/ width="\d+" height="\d+"/, '');
  let rd = '';
  if (text.trim() && !isRawText(text)) { const { head, rows } = parseTable(text); rd = `${rows.length} row${rows.length === 1 ? '' : 's'} of data${head.length ? `, ${head.length} named column${head.length === 1 ? '' : 's'}` : ', and no column names in the first row'}.`; }
  $('read').textContent = rd; $('read').className = 'read' + (failed ? ' bad' : '');
  for (const id of ['dOpen', 'addPanel']) $(id).disabled = !cur;
  if (!cur) { $('xp').hidden = true; $('dOpen').setAttribute('aria-expanded', 'false'); }
  fnameBase = out.fname || mode.name;
  state.modes[state.mode] = { data: text, o: readOpts(), ov }; save();
  saveBtn(); figX.update();
}
let mt; const msg = t => { $('msg').textContent = t; clearTimeout(mt); mt = setTimeout(() => $('msg').textContent = '', 4000); };
$('exs').addEventListener('click', e => { const b = e.target.closest('[data-ex]'); if (b) load(+b.dataset.ex); });
let deb; $('data').addEventListener('input', () => { clearTimeout(deb); deb = setTimeout(run, $('data').value.length > 20000 ? 350 : 60); });
const clearData = () => { ov = {}; openSaved = null; $('data').value = ''; $('sheetWrap').hidden = true; run(); showData(); tab('data'); const f = view === 'sheet' ? $('sh').querySelector('td') : $('data'); f && f.focus(); };
$('clear').addEventListener('click', clearData);
$('exReplace').addEventListener('click', clearData);
$('open').addEventListener('click', () => $('file').click());
$('file').addEventListener('change', () => { const f = $('file').files[0]; if (f) openDataFile(f); });
async function openDataFile(f) {
  $('sheetWrap').hidden = true;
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
}
// installed app on a computer: files opened with Benchplot (Open with…) arrive here
if ('launchQueue' in window) window.launchQueue.setConsumer(async p => {
  const h = p.files && p.files[0]; if (!h) return;
  const f = await h.getFile();
  if (!/^#\/make\//.test(location.hash)) { location.hash = '#/make/compare/new'; await new Promise(r => setTimeout(r, 200)); }
  openDataFile(f);
});
// offline use: cache the app's files after the first visit
if ('serviceWorker' in navigator && location.protocol === 'https:') addEventListener('load', () => navigator.serviceWorker.register('sw.js').catch(() => {}));
const fname = (ext, base = fnameBase) => (String(base).toLowerCase().replace(/[^a-z0-9]+/g, '-').replace(/^-|-$/g, '') || 'figure') + '.' + ext;
const err = (e, m = msg) => m(e && e.code === 'declined' ? 'Download cancelled' : 'Couldn’t save the file here');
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
  mpCur = compose(); $('mpFig').innerHTML = mpCur ? shown(mpCur) : ''; mpX.update();
}
$('addPanel').addEventListener('click', () => {
  if (!cur) return;
  const o = readOpts(), snap = { mode: state.mode, title: (mode.name + (o.ylab ? ', ' + o.ylab : '')).slice(0, 80), data: $('data').value, o, ov: { ...ov }, svg: forFile(cur) };
  if (editing >= 0) { panels[editing] = snap; msg(`Panel ${letter(editing) || editing + 1} updated`); editing = -1; }
  else { panels.push(snap); msg(`Added as panel ${letter(panels.length - 1) || panels.length}`); }
  savePanels(); renderPanels();
});
$('cancelEdit').addEventListener('click', () => { editing = -1; renderPanels(); });
$('plist').addEventListener('click', e => {
  const b = e.target.closest('[data-pa]'); if (!b) return; const i = +b.dataset.i, a = b.dataset.pa;
  if (a === 'up' || a === 'down') { const j = a === 'up' ? i - 1 : i + 1; [panels[i], panels[j]] = [panels[j], panels[i]]; if (editing === i) editing = j; else if (editing === j) editing = i; }
  if (a === 'del') { panels.splice(i, 1); if (editing === i) editing = -1; else if (editing > i) editing--; }
  if (a === 'edit') { const p = panels[i]; editing = i; state.modes[p.mode] = { data: p.data, o: p.o, ov: p.ov || {} }; save(); location.hash = '#/make/' + p.mode; }
  savePanels(); renderPanels();
});
$('mpCols').addEventListener('change', () => { savePanels(); renderPanels(); });
$('mpLab').addEventListener('change', () => { savePanels(); renderPanels(); });
$('mpClear').addEventListener('click', () => { if (!confirm('Remove all panels?')) return; panels = []; editing = -1; savePanels(); renderPanels(); });
/* ---------- download: journal width, printed text size, SVG, PNG, PDF or TIFF ---------- */
const XKEY = 'benchplot_export';
let xo = { fmt: 'pdf', w: '0', t: '0', dpi: '300' }; try { Object.assign(xo, JSON.parse(localStorage.getItem(XKEY) || '{}')); } catch (e) { }
const shown = svg => (+xo.w || +xo.t) ? BPX.sized(svg, +xo.w, +xo.t).svg : svg;
function makeExport(root, btn, getSvg, getBase, say, redraw) {
  const id = root.id, opt = (v, l) => `<option value="${v}">${l}</option>`;
  root.innerHTML = `<div class="xf"><span class="xl">Format</span><div class="seg" role="group" aria-label="File format">${['svg', 'png', 'pdf', 'tiff'].map(f => `<button type="button" data-f="${f}">${f.toUpperCase()}</button>`).join('')}</div></div>
    <div class="xf"><label for="${id}W">Width</label><select id="${id}W" data-x="w">${opt(0, 'As on screen')}${opt(85, '85 mm (1 column)')}${opt(120, '120 mm (1.5 columns)')}${opt(180, '180 mm (2 columns)')}</select></div>
    <div class="xf"><label for="${id}T">Text size</label><select id="${id}T" data-x="t">${opt(0, 'As drawn')}${[6, 7, 8, 9, 10].map(v => opt(v, v + ' pt')).join('')}</select></div>
    <div class="xf"><label for="${id}D">Resolution</label><select id="${id}D" data-x="dpi">${opt(300, '300 dpi')}${opt(600, '600 dpi')}</select></div>
    <div class="xinfo"><span class="inf"></span><button type="button" class="b go">Download</button></div>`;
  const go = root.querySelector('.xinfo .b'), inf = root.querySelector('.inf');
  const update = () => {
    for (const b of root.querySelectorAll('[data-f]')) b.setAttribute('aria-pressed', b.dataset.f === xo.fmt);
    for (const el of root.querySelectorAll('[data-x]')) el.value = xo[el.dataset.x];
    const raster = xo.fmt === 'png' || xo.fmt === 'tiff'; root.querySelector('[data-x=dpi]').disabled = !raster;
    go.textContent = 'Download ' + xo.fmt.toUpperCase();
    const svg = getSvg(); go.disabled = !svg; if (!svg || root.hidden) return;
    const z = BPX.sized(svg, +xo.w, +xo.t), mm = v => Math.round(v);
    let t = `${+xo.w ? 'Prints at' : 'At screen size this is'} ${mm(z.wmm)} × ${mm(z.hmm)} mm, with ${z.pt.toFixed(1)} pt text`;
    if (raster) { const px = v => Math.round(v / 25.4 * +xo.dpi); t += `, ${px(z.wmm)} × ${px(z.hmm)} pixels`; }
    inf.innerHTML = esc(t + '.') + (z.pt < 5.95 ? ' <span class="lo">Most journals ask for at least 6 pt. Choose a larger text size.</span>' : '');
  };
  root.addEventListener('click', e => { const b = e.target.closest('[data-f]'); if (!b) return; xo.fmt = b.dataset.f; keep(); update(); });
  root.addEventListener('change', e => { const el = e.target.closest('[data-x]'); if (!el) return; xo[el.dataset.x] = el.value; keep(); if (el.dataset.x !== 'dpi') redraw(); update(); });
  const keep = () => { try { localStorage.setItem(XKEY, JSON.stringify(xo)); } catch (e) { } };
  btn.addEventListener('click', () => { root.hidden = !root.hidden; btn.setAttribute('aria-expanded', !root.hidden); update(); });
  go.addEventListener('click', async () => {
    const svg = forFile(getSvg() || ''); if (!svg) return;
    const z = BPX.sized(svg, +xo.w, +xo.t), f = xo.fmt, name = fname(f === 'tiff' ? 'tif' : f, getBase()), dpi = +xo.dpi;
    go.disabled = true; const label = go.textContent; go.textContent = f === 'pdf' ? 'Making the PDF…' : 'Preparing…';
    try {
      let data, note = '';
      if (f === 'svg') data = '<?xml version="1.0" encoding="UTF-8"?>\n' + z.svg;
      else if (f === 'pdf') { const r = await BPX.pdf(z.svg, z); data = r.blob; if (r.raster) note = `. This figure type goes into the PDF as a ${r.raster} dpi image`; }
      else { const r = await (f === 'png' ? BPX.png : BPX.tiff)(z.svg, z, dpi); data = r.blob; if (r.dpi < dpi) note = ` at ${r.dpi} dpi, the most this device can draw`; }
      await dl.save({ filename: name, data }); say('Saved ' + name + note);
    } catch (e) { console.error(e); err(e, say); }
    finally { go.textContent = label; go.disabled = false; }
  });
  return { update };
}
const figX = makeExport($('xp'), $('dOpen'), () => cur, () => fnameBase, msg, () => run());
const mpX = makeExport($('mpXp'), $('mpOpen'), () => mpCur, () => 'panels', mpMsg, () => renderPanels());

/* ---------- saved figures ---------- */
const SKEY = 'benchplot_saved';
let saved = []; try { saved = JSON.parse(localStorage.getItem(SKEY) || '[]') || []; } catch (e) { }
let openSaved = null;
const storeSaved = () => { try { localStorage.setItem(SKEY, JSON.stringify(saved)); return true; } catch (e) { return false; } };
const snapOf = () => ({ mode: state.mode, data: $('data').value, o: readOpts(), ov: { ...ov } });
const sameSnap = (a, b) => a.mode === b.mode && a.data === b.data && JSON.stringify(a.o) === JSON.stringify(b.o) && JSON.stringify(a.ov || {}) === JSON.stringify(b.ov || {});
const day = t => new Date(t).toLocaleDateString(undefined, { day: 'numeric', month: 'short', year: 'numeric' });
function saveBtn() {
  const b = $('saveFig'), it = openSaved && saved.find(x => x.id === openSaved && x.mode === state.mode);
  if (!cur) { b.disabled = true; b.textContent = it ? 'Saved' : 'Save'; return; }
  if (it) { const same = sameSnap(it, snapOf()); b.disabled = same; b.textContent = same ? 'Saved' : 'Save changes'; }
  else { b.disabled = false; b.textContent = 'Save'; }
}
$('saveFig').addEventListener('click', () => {
  const it = openSaved && saved.find(x => x.id === openSaved && x.mode === state.mode);
  if (it) { const old = { ...it }; Object.assign(it, snapOf(), { t: Date.now() }); if (!storeSaved()) { Object.assign(it, old); msg('This figure’s data is too large to save in the browser. Download the figure and keep your data file.'); return; } msg(`Saved “${it.name}”`); saveBtn(); return; }
  const o = readOpts(); $('saveName').value = (o.ylab || mode.name).slice(0, 80);
  $('saveRow').hidden = false; $('saveName').focus(); $('saveName').select();
});
$('saveRow').addEventListener('submit', e => {
  e.preventDefault(); if (!cur) return;
  const name = $('saveName').value.trim() || mode.name, it = { id: Date.now().toString(36) + Math.random().toString(36).slice(2, 6), name, ...snapOf(), t: Date.now() };
  saved.unshift(it);
  if (!storeSaved()) { saved.shift(); msg('This figure’s data is too large to save in the browser. Download the figure and keep your data file.'); return; }
  openSaved = it.id; $('saveRow').hidden = true; msg(`Saved as “${name}”. It’s on the New figure page.`); saveBtn();
});
$('saveNo').addEventListener('click', () => { $('saveRow').hidden = true; });
const snapSvg = (it, pre) => { try { const m = MODES[it.mode]; return scopeIds(applyOv(m.render(it.data, { ...baseOpts(m), ...(it.o || {}) }, () => { }).svg || '', it.ov), pre).replace(/ width="[^"]+" height="[^"]+"/, ''); } catch (e) { return ''; } };
function buildMine() {
  const list = saved.filter(it => MODES[it.mode]);
  $('mineGrid').innerHTML = list.map(it => `<div class="fig-t mine-t"><a href="#/saved/${esc(it.id)}"><span class="im"><div data-sv="${esc(it.id)}"></div></span><span class="nm">${esc(it.name)}</span><span class="dt">${esc(MODES[it.mode].name)}, ${day(it.t)}</span></a><button type="button" class="del" data-del="${esc(it.id)}" aria-label="Delete ${esc(it.name)}">×</button></div>`).join('');
  const fill = el => { const it = saved.find(x => x.id === el.dataset.sv); if (it) el.innerHTML = snapSvg(it, 'sv' + it.id + '_'); };
  const io = 'IntersectionObserver' in window ? new IntersectionObserver(es => es.forEach(en => { if (en.isIntersecting) { io.unobserve(en.target); setTimeout(() => fill(en.target), 0); } }), { rootMargin: '300px' }) : null;
  $('mineGrid').querySelectorAll('[data-sv]').forEach(el => io ? io.observe(el) : fill(el));
  $('mine').hidden = !list.length;
}

/* ---------- routes ---------- */
function route() {
  let [page, key, start] = location.hash.replace(/^#\/?/, '').split('/'), from = null;
  if (page === 'saved') {
    const it = saved.find(x => x.id === key);
    if (it && MODES[it.mode]) { from = it.id; state.modes[it.mode] = { data: it.data, o: it.o, ov: it.ov || {} }; page = 'make'; key = it.mode; start = undefined; history.replaceState(null, '', '#/make/' + key); }
  }
  openSaved = from;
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
