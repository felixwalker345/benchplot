/* Figure descriptions and search words, the searchable figure picker, and the Excel (.xlsx) reader. */

const ABOUT = {
  compare: ['Compare a measurement between two or more groups, such as treated versus control, with t-tests, ANOVA or non-parametric tests.', 't-test anova bar chart box plot violin mann whitney wilcoxon kruskal paired groups mean sem dot plot dunn'],
  twoway: ['Compare groups defined by two factors at once, such as genotype and treatment, with grouped bars and two-way ANOVA.', 'two-way anova 2-way factorial interaction grouped bar chart clustered genotype treatment sex time main effect'],
  corr: ['See whether two measurements rise and fall together, with a fitted line and its confidence band.', 'scatter pearson spearman regression linear relationship association r squared'],
  counts: ['Compare proportions or counts between groups, such as responders in each arm.', 'chi-square chi squared fisher contingency table proportion percentage stacked bar categorical'],
  km: ['Compare survival or time-to-event between groups, with censored follow-up and the log-rank test.', 'survival kaplan meier log-rank censored time to event median survival clinical death relapse'],
  roc: ['Show how well a marker or model score separates two outcomes, with the AUC and the best cut-off.', 'roc auc receiver operating characteristic sensitivity specificity diagnostic biomarker classifier delong youden'],
  forest: ['Show effect sizes with confidence intervals for several studies or subgroups, and pool them in a meta-analysis.', 'forest meta-analysis odds ratio hazard ratio risk ratio subgroup pooled heterogeneity i2'],
  qpcr: ['Turn qPCR Ct values into fold changes relative to a control group (2^−ΔΔCt), with statistics on ΔCt.', 'qpcr rt-pcr ct delta delta ct ddct fold change gene expression housekeeping gapdh'],
  wb: ['Normalise western blot band intensities to a loading control and compare groups.', 'western blot densitometry band intensity imagej loading control actin gapdh protein'],
  elisa: ['Fit a standard curve and read sample concentrations off it, applying dilution factors.', 'elisa standard curve 4pl four parameter logistic absorbance od interpolate concentration bradford bca'],
  dose: ['Fit dose–response curves and estimate IC50 or EC50 with confidence intervals.', 'dose response ic50 ec50 viability inhibition hill slope 4pl drug concentration mtt'],
  mm: ['Fit enzyme rates to the Michaelis–Menten equation to estimate Km and Vmax, with an optional double-reciprocal plot.', 'enzyme kinetics michaelis menten km vmax lineweaver burk substrate inhibitor rate'],
  growth: ['Plot growth curves from a plate reader and work out growth rates and doubling times.', 'growth curve od600 bacteria yeast cells doubling time growth rate plate reader lag'],
  volcano: ['Show fold change against significance for every gene in a differential expression result.', 'volcano rna-seq deseq2 edger limma differential expression fold change padj fdr genes'],
  ma: ['Show fold change against average expression for every gene in a differential expression result.', 'ma plot mean average deseq2 basemean differential expression rna-seq'],
  heatmap: ['Show a matrix of values, such as genes across samples, with rows and columns clustered.', 'heatmap clustering hierarchical dendrogram z-score expression matrix genes samples'],
  pca: ['Show how samples group together using principal component analysis.', 'pca principal component analysis dimensionality reduction samples clustering batch omics'],
  umap: ['Plot single-cell UMAP coordinates you already have, coloured by cluster or by a gene.', 'umap tsne single cell scrna-seq seurat scanpy clusters cell types embedding'],
  enrich: ['Show the top enriched pathways or GO terms from an enrichment analysis.', 'enrichment go gene ontology kegg pathway clusterprofiler gprofiler david gsea dot plot'],
  manhattan: ['Show genome-wide association results by chromosome position, with a QQ plot to check inflation.', 'manhattan qq gwas snp association genome wide qtl p-value chromosome lambda'],
  island: ['Draw genes along a stretch of genome, shade a genomic island and add GC content and GC skew.', 'genomic island gene map genome region gc content gc skew operon pathogenicity plasmid annotation'],
  phylo: ['Draw a phylogenetic tree from a Newick file, circular or rectangular, with coloured clades.', 'phylogenetic tree phylogeny newick circular cladogram phylogram bootstrap iqtree raxml mega evolution'],
  logo: ['Show which bases or amino acids are conserved at each position of aligned sequences.', 'sequence logo motif alignment conservation information content bits transcription factor binding site'],
  rsm: ['Model how a response depends on two factors and find the optimum, from a designed experiment.', 'response surface rsm design of experiments doe central composite optimisation contour 3d quadratic'],
  venn: ['Compare lists, such as gene sets, and count what they share, as a Venn diagram or UpSet plot.', 'venn upset overlap intersection gene lists sets compare shared unique']
};
Object.entries(ABOUT).forEach(([k, [about, words]]) => { if (MODES[k]) { MODES[k].about = about; MODES[k].words = words; } });

/* searchable picker; calls onPick(key) */
function makePicker(menu, onPick, getCur) {
  const btn = document.getElementById('pickBtn'), panel = document.getElementById('pickPanel'), q = document.getElementById('pickQ'), list = document.getElementById('pickList');
  let items = [], active = -1;
  const norm = s => s.toLowerCase().normalize('NFD').replace(/[\u0300-\u036f]/g, '').replace(/[–—-]/g, ' ');
  function render() {
    const terms = norm(q.value).split(/\s+/).filter(Boolean);
    const hit = k => { const hay = norm(`${MODES[k].name} ${MODES[k].about} ${MODES[k].words}`); return terms.every(t => hay.includes(t)); };
    items = []; let h = '';
    menu.forEach(([g, ks]) => {
      const ok = ks.filter(hit); if (!ok.length) return;
      h += `<div class="pg" role="presentation">${esc(g)}</div>`;
      ok.forEach(k => { items.push(k); h += `<div class="po" role="option" id="po_${k}" data-k="${k}" aria-selected="${k === getCur()}"><b>${esc(MODES[k].name)}</b><span>${esc(MODES[k].about)}</span></div>`; });
    });
    list.innerHTML = h || `<p class="pn">No figure matches “${esc(q.value)}”. Try a test or assay name, such as t-test, survival or ELISA.</p>`;
    active = items.length ? Math.max(0, items.indexOf(getCur())) : -1; if (terms.length) active = items.length ? 0 : -1; mark();
  }
  function mark() { list.querySelectorAll('.po').forEach((el, i) => el.classList.toggle('act', i === active)); const el = list.querySelectorAll('.po')[active]; if (el) { el.scrollIntoView({ block: 'nearest' }); q.setAttribute('aria-activedescendant', el.id); } }
  function open() { panel.hidden = false; btn.setAttribute('aria-expanded', 'true'); q.value = ''; render(); setTimeout(() => q.focus(), 0); }
  function close(focus) { panel.hidden = true; btn.setAttribute('aria-expanded', 'false'); if (focus) btn.focus(); }
  btn.addEventListener('click', () => panel.hidden ? open() : close());
  q.addEventListener('input', render);
  q.addEventListener('keydown', e => {
    if (e.key === 'ArrowDown') { e.preventDefault(); active = Math.min(items.length - 1, active + 1); mark(); }
    else if (e.key === 'ArrowUp') { e.preventDefault(); active = Math.max(0, active - 1); mark(); }
    else if (e.key === 'Enter') { e.preventDefault(); if (items[active]) { onPick(items[active]); close(true); } }
    else if (e.key === 'Escape') { e.preventDefault(); close(true); }
  });
  list.addEventListener('click', e => { const o = e.target.closest('.po'); if (o) { onPick(o.dataset.k); close(true); } });
  document.addEventListener('click', e => { if (!panel.hidden && !panel.contains(e.target) && !btn.contains(e.target)) close(); });
  return { set: k => { btn.querySelector('span').textContent = MODES[k].name; document.getElementById('about').textContent = MODES[k].about || ''; } };
}

/* ---------- minimal .xlsx reader (zip + XML), no libraries ---------- */
async function readXlsx(buf) {
  const dv = new DataView(buf), u8 = new Uint8Array(buf), dec = new TextDecoder();
  let eo = -1; for (let i = buf.byteLength - 22; i >= Math.max(0, buf.byteLength - 70000); i--) if (dv.getUint32(i, true) === 0x06054b50) { eo = i; break; }
  if (eo < 0) throw new Error('not a zip');
  const n = dv.getUint16(eo + 10, true); let p = dv.getUint32(eo + 16, true); const files = {};
  for (let i = 0; i < n; i++) {
    const method = dv.getUint16(p + 10, true), csize = dv.getUint32(p + 20, true), nl = dv.getUint16(p + 28, true), el = dv.getUint16(p + 30, true), cl = dv.getUint16(p + 32, true), lo = dv.getUint32(p + 42, true);
    const name = dec.decode(u8.subarray(p + 46, p + 46 + nl)); files[name] = { method, csize, lo }; p += 46 + nl + el + cl;
  }
  const get = async name => {
    const f = files[name]; if (!f) return null;
    const start = f.lo + 30 + dv.getUint16(f.lo + 26, true) + dv.getUint16(f.lo + 28, true), data = u8.subarray(start, start + f.csize);
    if (f.method === 0) return dec.decode(data);
    if (typeof DecompressionStream === 'undefined') throw new Error('no inflate');
    return await new Response(new Blob([data]).stream().pipeThrough(new DecompressionStream('deflate-raw'))).text();
  };
  const xml = s => new DOMParser().parseFromString(s, 'application/xml');
  const wb = xml(await get('xl/workbook.xml')), rels = xml((await get('xl/_rels/workbook.xml.rels')) || '<r/>');
  const relMap = {}; [...rels.getElementsByTagName('Relationship')].forEach(r => { relMap[r.getAttribute('Id')] = r.getAttribute('Target'); });
  const ssx = await get('xl/sharedStrings.xml'), ss = ssx ? [...xml(ssx).getElementsByTagName('si')].map(si => [...si.getElementsByTagName('t')].map(t => t.textContent).join('')) : [];
  const sheets = [];
  for (const sh of wb.getElementsByTagName('sheet')) {
    const rid = sh.getAttribute('r:id') || sh.getAttributeNS('http://schemas.openxmlformats.org/officeDocument/2006/relationships', 'id');
    let target = relMap[rid] || ''; target = target.startsWith('/') ? target.slice(1) : 'xl/' + target.replace(/^\.\//, '');
    const sx = await get(target); if (!sx) continue;
    const grid = [];
    for (const row of xml(sx).getElementsByTagName('row')) {
      const ri = (+row.getAttribute('r') || grid.length + 1) - 1, line = grid[ri] = grid[ri] || [];
      let ci = 0;
      for (const c of row.getElementsByTagName('c')) {
        const ref = c.getAttribute('r'); if (ref) { const L = ref.replace(/\d+/g, ''); ci = [...L].reduce((a, ch) => a * 26 + ch.charCodeAt(0) - 64, 0) - 1; }
        const t = c.getAttribute('t'), v = c.getElementsByTagName('v')[0];
        let val = '';
        if (t === 's') val = v ? ss[+v.textContent] ?? '' : '';
        else if (t === 'inlineStr') val = [...c.getElementsByTagName('t')].map(x => x.textContent).join('');
        else if (t === 'b') val = v && v.textContent === '1' ? 'TRUE' : 'FALSE';
        else if (v) { const num = Number(v.textContent); val = t === 'str' || t === 'e' || !isFinite(num) ? v.textContent : String(+num.toPrecision(12)); }
        line[ci] = String(val).replace(/[\t\r\n]+/g, ' '); ci++;
      }
    }
    const rows = [...grid].map(r => (r || []).map(c => c ?? ''));
    while (rows.length && !rows[rows.length - 1].some(c => c !== '')) rows.pop();
    sheets.push({ name: sh.getAttribute('name'), tsv: rows.map(r => r.join('\t')).join('\n') });
  }
  return sheets;
}
