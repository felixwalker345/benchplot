/* Page wiring: figure-type picker, controls, saving state, downloads. */
{
const $ = id => document.getElementById(id);
const MENU = [['Statistics', ['compare', 'twoway', 'corr', 'counts', 'km', 'roc', 'forest']], ['Lab assays', ['qpcr', 'wb', 'elisa', 'dose', 'mm', 'growth']], ['Omics', ['volcano', 'ma', 'heatmap', 'pca', 'umap', 'enrich', 'manhattan']], ['Genomes and sequences', ['island', 'phylo', 'logo']], ['Design and sets', ['rsm', 'venn']]];
const KEY = 'resfig2';
let state = { mode: 'compare', modes: {} };
try { const s = JSON.parse(localStorage.getItem(KEY) || 'null'); if (s && s.modes) state = s; else { const old = JSON.parse(localStorage.getItem('resfig') || 'null'); if (old && old.data) state.modes.compare = { data: old.data, o: old }; } } catch (e) { }
const save = () => { try { localStorage.setItem(KEY, JSON.stringify(state)); } catch (e) { } };

// picker
const picker = makePicker(MENU, k => { if (k !== state.mode) build(k); }, () => state.mode);
window.setFigureType = k => build(k);

let cur = '', mode = null;
const ctrlEl = id => $('c_' + id);
function readOpts() {
  const o = {}; for (const c of mode.controls) { const el = ctrlEl(c.id); o[c.id] = c.type === 'check' ? el.checked : el.value; } return o;
}
function writeOpts(o) {
  for (const c of mode.controls) { const el = ctrlEl(c.id); if (!(c.id in o)) continue; if (c.type === 'check') el.checked = !!o[c.id]; else if (c.type === 'text' || [...el.options].some(op => op.value === o[c.id])) el.value = o[c.id]; }
}
function build(key) {
  mode = MODES[key]; state.mode = key; picker.set(key);
  $('hint').textContent = mode.hint;
  $('exs').innerHTML = 'Example data (made up): ' + mode.examples.map((e, i) => `<button type="button" data-ex="${i}">${esc(e.label)}</button>`).join('');
  $('ctrls').innerHTML = mode.controls.map(c => {
    const id = 'c_' + c.id, cls = c.full ? ' class="full"' : '';
    if (c.type === 'check') return `<label class="chk full"><input type="checkbox" id="${id}"> ${esc(c.label)}</label>`;
    if (c.type === 'text') return `<div${cls}><label class="l" for="${id}">${esc(c.label)}</label><input type="text" id="${id}" autocomplete="off"${c.ph ? ` placeholder="${esc(c.ph)}"` : ''}></div>`;
    return `<div${cls}><label class="l" for="${id}">${esc(c.label)}</label><select id="${id}">${c.options.map(([v, l]) => `<option value="${v}">${esc(l)}</option>`).join('')}</select></div>`;
  }).join('');
  for (const c of mode.controls) ctrlEl(c.id).addEventListener(c.type === 'text' ? 'input' : 'change', run);
  writeOpts(mode.defaults || {});
  const st = state.modes[key];
  if (st && st.data != null) { $('data').value = st.data; writeOpts(st.o || {}); run(); } else load(0);
}
function load(i) {
  const e = mode.examples[i]; $('data').value = typeof e.data === 'function' ? e.data() : e.data;
  for (const c of mode.controls) if (c.type === 'text') ctrlEl(c.id).value = '';
  writeOpts(mode.defaults || {}); writeOpts(e.set || {}); run();
}
const set = (id, v, dis) => { const el = ctrlEl(id); if (!el) return; if (v !== undefined && el.value !== v) el.value = v; if (dis !== undefined) el.disabled = dis; };
function run() {
  let out;
  try { out = mode.render($('data').value, readOpts(), set); }
  catch (e) { console.error(e); out = { warn: 'Something in this data couldn’t be read. Check that the columns match the description above.' }; }
  cur = out.svg || ''; $('fig').innerHTML = cur || `<div class="empty">${$('data').value.trim() ? 'Nothing to draw yet. Check the message below.' : 'Paste your data, open a file or pick an example to draw the figure.'}</div>`;
  const sv = $('fig').querySelector('svg'), vw = sv ? +sv.getAttribute('viewBox').split(' ')[2] : 0;
  if (sv) sv.style.minWidth = vw > 640 ? Math.min(vw, 760) * .78 + 'px' : '';
  requestAnimationFrame(() => { $('wide').hidden = !(sv && $('fig').scrollWidth > $('fig').clientWidth + 4); });
  $('warn').textContent = out.warn || '';
  $('testName').textContent = out.head || '';
  $('tables').innerHTML = (out.html || '').split('</table>').filter(x => x.trim()).map(t => `<div class="scroll">${t}</table></div>`).join('');
  $('methods').textContent = out.methods || '—';
  fnameBase = out.fname || 'results';
  state.modes[state.mode] = { data: $('data').value, o: readOpts() }; save();
}
let fnameBase = 'results';
$('exs').addEventListener('click', e => { const b = e.target.closest('[data-ex]'); if (b) load(+b.dataset.ex); });
let deb; $('data').addEventListener('input', () => { clearTimeout(deb); deb = setTimeout(run, $('data').value.length > 20000 ? 350 : 60); });
$('clear').addEventListener('click', () => { $('data').value = ''; run(); $('data').focus(); });
$('open').addEventListener('click', () => $('file').click());
$('file').addEventListener('change', async () => { const f = $('file').files[0]; if (!f) return; $('sheetWrap').hidden = true;
  if (/\.xls$/i.test(f.name)) { msg('Old .xls files can’t be read here. Save as .xlsx or CSV, or copy and paste the cells.'); $('file').value = ''; return; }
  if (/\.xlsx$/i.test(f.name) || f.type.includes('spreadsheetml')) {
    try {
      const sheets = (await readXlsx(await f.arrayBuffer())).filter(sh => sh.tsv.trim());
      if (!sheets.length) { msg('That workbook has no data.'); return; }
      const numCells = sh => sh.tsv.split(/[\t\n]/).filter(isNum).length, best = sheets.reduce((bi, sh, i) => numCells(sh) > numCells(sheets[bi]) ? i : bi, 0);
      $('data').value = sheets[best].tsv; run();
      if (sheets.length > 1) { $('sheet').innerHTML = sheets.map((sh, i) => `<option value="${i}"${i === best ? ' selected' : ''}>${esc(sh.name)}</option>`).join(''); $('sheet').onchange = () => { $('data').value = sheets[+$('sheet').value].tsv; run(); }; $('sheetWrap').hidden = false; }
      msg(`Opened ${f.name}${sheets.length > 1 ? ` (sheet “${sheets[best].name}”; choose another beside Clear)` : ''}.`);
    } catch (err) { msg('This Excel file couldn’t be read. Copy the cells and paste them instead.'); }
    $('file').value = ''; return;
  }
  const t = await f.text(); $('data').value = t; run(); msg(`Opened ${f.name}.`); $('file').value = ''; });

// downloads
let mt; const msg = t => { $('msg').textContent = t; clearTimeout(mt); mt = setTimeout(() => $('msg').textContent = '', 3000); };
// Save with an ordinary browser download; inside a Claude artifact, use Claude's own download feature.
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
const fname = ext => (String(fnameBase).toLowerCase().replace(/[^a-z0-9]+/g, '-').replace(/^-|-$/g, '') || 'results') + '.' + ext;
const err = e => msg(e && e.code === 'declined' ? 'Download cancelled.' : 'Couldn’t save here. Use Copy SVG instead.');
$('dSvg').addEventListener('click', async () => { if (!cur) return; try { await dl.save({ filename: fname('svg'), data: '<?xml version="1.0" encoding="UTF-8"?>\n' + cur }); msg('SVG saved.'); } catch (e) { err(e); } });
async function pngBlob(svg, sc) {
  const u = URL.createObjectURL(new Blob([svg], { type: 'image/svg+xml' })); const im = new Image(); await new Promise((a, b) => { im.onload = a; im.onerror = b; im.src = u; });
  const m = svg.match(/viewBox="0 0 ([\d.]+) ([\d.]+)"/), c = document.createElement('canvas'); c.width = m[1] * sc; c.height = m[2] * sc; const g = c.getContext('2d'); g.fillStyle = '#fff'; g.fillRect(0, 0, c.width, c.height); g.drawImage(im, 0, 0, c.width, c.height); URL.revokeObjectURL(u);
  return new Promise(r => c.toBlob(r, 'image/png'));
}
$('dPng').addEventListener('click', async () => {
  if (!cur) return;
  try { await dl.save({ filename: fname('png'), data: await pngBlob(cur, 4) }); msg('PNG saved at 4× size (about 600 dpi at 8 cm wide).'); } catch (e) { err(e); }
});
$('cSvg').addEventListener('click', async () => { try { await navigator.clipboard.writeText(cur); msg('SVG code copied.'); } catch (e) { msg('Copy was blocked here.'); } });
$('cMeth').addEventListener('click', async () => { try { await navigator.clipboard.writeText($('methods').textContent); msg('Text copied.'); } catch (e) { msg('Copy was blocked here.'); } });

// multi-panel figure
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
      const i = r * cols + k, x = XS[k], pre = 'p' + i + '_';
      const content = inner(c.p.svg).replace(/id="([^"]+)"/g, `id="${pre}$1"`).replace(/url\(#([^)]+)\)/g, `url(#${pre}$1)`);
      body += `<svg x="${x}" y="${y + lh}" width="${c.w}" height="${c.h}" viewBox="0 0 ${c.w} ${c.h}">${content}</svg>`;
      if (lh > 8) body += `<text x="${x + 2}" y="${y + 30}" font-family="${FONT}" font-size="30" font-weight="700" fill="${INK}">${esc(letter(i))}</text>`;
    });
    y += lh + rh + gap;
  }
  return svgWrap(Math.round(W), y - gap + 4, body, 'Multi-panel figure');
}
let mpCur = '';
function renderPanels() {
  $('mp').hidden = !panels.length;
  $('addPanel').textContent = editing >= 0 ? `Update panel ${letter(editing) || editing + 1}` : `Add to multi-panel figure${panels.length ? ` (${panels.length})` : ''}`;
  $('cancelEdit').hidden = editing < 0;
  $('mpNote').textContent = panels.length ? `${panels.length} panel${panels.length > 1 ? 's' : ''}. Each panel is a snapshot: edit one to change its data or settings.` : '';
  $('plist').innerHTML = panels.map((p, i) => `<li${i === editing ? ' class="ed"' : ''}><div class="th">${p.svg.replace(/id="([^"]+)"/g, `id="t${i}_$1"`).replace(/url\(#([^)]+)\)/g, `url(#t${i}_$1)`)}</div><div class="pt"><b>${esc(letter(i) || String(i + 1))}</b><span>${esc(p.title)}</span></div><div class="pb"><button type="button" data-pa="up" data-i="${i}"${i ? '' : ' disabled'} aria-label="Move panel earlier">↑</button><button type="button" data-pa="down" data-i="${i}"${i < panels.length - 1 ? '' : ' disabled'} aria-label="Move panel later">↓</button><button type="button" data-pa="edit" data-i="${i}">Edit</button><button type="button" data-pa="del" data-i="${i}">Remove</button></div></li>`).join('');
  $('plist').querySelectorAll('.th svg').forEach(el => el.removeAttribute('width') || el.removeAttribute('height'));
  mpCur = compose(); $('mpFig').innerHTML = mpCur;
}
$('addPanel').addEventListener('click', () => {
  if (!cur) { msg('Draw a figure first, then add it.'); return; }
  const snap = { mode: state.mode, title: (mode.name + (readOpts().ylab ? ' · ' + readOpts().ylab : '')).slice(0, 80), data: $('data').value, o: readOpts(), svg: cur };
  if (editing >= 0) { panels[editing] = snap; msg(`Panel ${letter(editing) || editing + 1} updated.`); editing = -1; }
  else { panels.push(snap); msg(`Added as panel ${letter(panels.length - 1) || panels.length}. The multi-panel figure is at the bottom of the page.`); }
  savePanels(); renderPanels();
});
$('cancelEdit').addEventListener('click', () => { editing = -1; renderPanels(); });
$('plist').addEventListener('click', e => {
  const b = e.target.closest('[data-pa]'); if (!b) return; const i = +b.dataset.i, a = b.dataset.pa;
  if (a === 'up' || a === 'down') { const j = a === 'up' ? i - 1 : i + 1; [panels[i], panels[j]] = [panels[j], panels[i]]; if (editing === i) editing = j; else if (editing === j) editing = i; }
  if (a === 'del') { panels.splice(i, 1); if (editing === i) editing = -1; else if (editing > i) editing--; }
  if (a === 'edit') {
    const p = panels[i]; editing = i;
    state.modes[p.mode] = { data: p.data, o: p.o }; build(p.mode);
    window.scrollTo({ top: 0, behavior: 'smooth' }); msg(`Editing panel ${letter(i) || i + 1}. Change the data or settings, then press “Update panel”.`);
  }
  savePanels(); renderPanels();
});
$('mpCols').addEventListener('change', () => { savePanels(); renderPanels(); });
$('mpLab').addEventListener('change', () => { savePanels(); renderPanels(); });
$('mpClear').addEventListener('click', () => { if (!confirm('Remove all panels from the multi-panel figure?')) return; panels = []; editing = -1; savePanels(); renderPanels(); });
$('mpSvg').addEventListener('click', async () => { if (!mpCur) return; try { await dl.save({ filename: 'multi-panel-figure.svg', data: '<?xml version="1.0" encoding="UTF-8"?>\n' + mpCur }); mpMsg('SVG saved.'); } catch (e) { mpMsg(e && e.code === 'declined' ? 'Download cancelled.' : 'Couldn’t save here.'); } });
$('mpPng').addEventListener('click', async () => { if (!mpCur) return; try { const w = dims(mpCur)[0]; await dl.save({ filename: 'multi-panel-figure.png', data: await pngBlob(mpCur, Math.max(1, Math.min(4, 7000 / w))) }); mpMsg('PNG saved at print resolution.'); } catch (e) { mpMsg(e && e.code === 'declined' ? 'Download cancelled.' : 'Couldn’t save here.'); } });
renderPanels();

build(MODES[state.mode] ? state.mode : 'compare');
}
