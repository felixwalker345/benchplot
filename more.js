/* Venn / UpSet diagrams and sequence logos. */

/* ---------- Venn and UpSet ---------- */
function lnFact(n) { let s = 0; for (let i = 2; i <= n; i++) s += Math.log(i); return s; }
function hyperUpper(k, N, a, b) { // P(X >= k), X ~ Hypergeometric(N, a successes, b draws)
  const lf = []; let acc = 0; lf[0] = 0; for (let i = 1; i <= N; i++) { acc += Math.log(i); lf[i] = acc; }
  const lc = (n, r) => lf[n] - lf[r] - lf[n - r]; let p = 0;
  for (let x = k; x <= Math.min(a, b); x++) p += Math.exp(lc(a, x) + lc(N - a, b - x) - lc(N, b));
  return Math.min(1, p);
}
function lensArea(r1, r2, d) {
  if (d >= r1 + r2) return 0; if (d <= Math.abs(r1 - r2)) return Math.PI * Math.min(r1, r2) ** 2;
  const a = r1 * r1 * Math.acos((d * d + r1 * r1 - r2 * r2) / (2 * d * r1)), b = r2 * r2 * Math.acos((d * d + r2 * r2 - r1 * r1) / (2 * d * r2));
  return a + b - 0.5 * Math.sqrt((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2));
}
function distFor(r1, r2, area) { let lo = Math.abs(r1 - r2), hi = r1 + r2; if (area <= 0) return hi + Math.min(r1, r2) * .15; if (area >= Math.PI * Math.min(r1, r2) ** 2) return lo; for (let i = 0; i < 60; i++) { const m = (lo + hi) / 2; if (lensArea(r1, r2, m) > area) lo = m; else hi = m; } return (lo + hi) / 2; }
MODES.venn = {
  name: 'Venn diagram and UpSet plot',
  hint: 'One column per set (for example gene lists from different experiments), with the set name in the first row and one item per cell. Columns can be different lengths. Two or three sets draw a Venn diagram; four or more draw an UpSet plot.',
  examples: [{ label: 'Three gene lists', set: {}, data: EXAMPLES.venn }],
  controls: [
    { id: 'view', label: 'View', type: 'select', options: [['auto', 'Automatic'], ['venn', 'Venn diagram (2–3 sets)'], ['upset', 'UpSet plot']] },
    { id: 'case', label: 'Ignore upper/lower case', type: 'check' },
    { id: 'bg', label: 'Background size for an overlap test (2 sets)', type: 'text', ph: 'e.g. 20000 genes', full: true }
  ],
  defaults: { case: true },
  render(text, o) {
    const { head, rows } = parseTable(text.includes('\t') ? text : text.replace(/,/g, '\t'));
    const k = Math.max(head.length, ...rows.map(r => r.length)); if (k < 2) return { warn: 'Paste at least two columns, one per set.' };
    const names = Array.from({ length: k }, (_, j) => head[j] || 'Set ' + (j + 1)), norm = v => o.case ? String(v).trim().toUpperCase() : String(v).trim();
    const sets = names.map((_, j) => { const m = new Map(); rows.forEach(r => { const v = (r[j] || '').trim(); if (v) m.set(norm(v), v); }); return m; });
    const items = new Map(); sets.forEach((st, j) => st.forEach((orig, key) => { if (!items.has(key)) items.set(key, { name: orig, mask: 0 }); items.get(key).mask |= 1 << j; }));
    const regions = new Map(); items.forEach(it => { if (!regions.has(it.mask)) regions.set(it.mask, []); regions.get(it.mask).push(it.name); });
    const regName = m => names.filter((_, j) => m & (1 << j)).join(' ∩ ') + (names.filter((_, j) => m & (1 << j)).length < k ? ' only' : '');
    const view = o.view === 'auto' ? (k <= 3 ? 'venn' : 'upset') : (o.view === 'venn' && k > 3 ? 'upset' : o.view);
    const fs = 16, col = j => CAT[j % CAT.length]; let s = '', W, H;
    if (view === 'venn') {
      const sz = sets.map(st => st.size), inter = (a, b) => [...items.values()].filter(it => (it.mask & (1 << a)) && (it.mask & (1 << b))).length;
      const r = sz.map(n => Math.sqrt(Math.max(n, .5) / Math.PI));
      let C;
      if (k === 2) C = [[0, 0], [distFor(r[0], r[1], inter(0, 1)), 0]];
      else { const d01 = distFor(r[0], r[1], inter(0, 1)), d02 = distFor(r[0], r[2], inter(0, 2)), d12 = distFor(r[1], r[2], inter(1, 2)); const x = (d01 * d01 + d02 * d02 - d12 * d12) / (2 * d01 || 1); C = [[0, 0], [d01, 0], [x, Math.sqrt(Math.max(0, d02 * d02 - x * x))]]; }
      const bx0 = Math.min(...C.map((c, i) => c[0] - r[i])), bx1 = Math.max(...C.map((c, i) => c[0] + r[i])), by0 = Math.min(...C.map((c, i) => c[1] - r[i])), by1 = Math.max(...C.map((c, i) => c[1] + r[i]));
      W = 640; H = 520; const sc = Math.min((W - 200) / (bx1 - bx0), (H - 140) / (by1 - by0)), ox = (W - (bx1 - bx0) * sc) / 2 - bx0 * sc, oy = 70 - by0 * sc;
      const P = ([x, y]) => [ox + x * sc, oy + y * sc];
      C.forEach((c, i) => { const [x, y] = P(c); s += `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="${(r[i] * sc).toFixed(1)}" fill="${col(i)}" fill-opacity=".22" stroke="${col(i)}" stroke-width="2.2"/>`; });
      // region label positions by grid sampling
      const acc = new Map(), G = 140;
      for (let a = 0; a < G; a++) for (let b = 0; b < G; b++) { const x = bx0 + (bx1 - bx0) * (a + .5) / G, y = by0 + (by1 - by0) * (b + .5) / G; let m = 0; C.forEach((c, i) => { if ((x - c[0]) ** 2 + (y - c[1]) ** 2 <= r[i] ** 2) m |= 1 << i; }); if (!m) continue; const e = acc.get(m) || [0, 0, 0]; e[0] += x; e[1] += y; e[2]++; acc.set(m, e); }
      const missing = [];
      regions.forEach((list, m) => { const e = acc.get(m); if (!e) { missing.push(m); return; } const [x, y] = P([e[0] / e[2], e[1] / e[2]]); s += txt(x, y, String(list.length), { fs: fs + 2, w: 600 }); });
      const cx = S.mean(C.map(c => c[0])), cy = S.mean(C.map(c => c[1]));
      C.forEach((c, i) => { let dx = c[0] - cx, dy = c[1] - cy; const L = Math.hypot(dx, dy) || 1; if (Math.hypot(dx, dy) < 1e-9) { dx = i ? 1 : -1; dy = 0; } else { dx /= L; dy /= L; } const [x, y] = P([c[0] + dx * r[i] * 1.08, c[1] + dy * r[i] * 1.08]); const sideX = Math.abs(dx) > Math.abs(dy); s += txt(x + (sideX ? Math.sign(dx) * 6 : 0), y + (sideX ? 0 : Math.sign(dy) * 16), `${names[i]} (${sz[i]})`, { a: sideX ? (dx > 0 ? 'start' : 'end') : 'middle', fs, w: 600, fill: col(i) }); });
      if (missing.length) s += txt(W / 2, H - 16, `Not drawn to scale: ${missing.map(m => `${regName(m)} ${regions.get(m).length}`).join(', ')}`, { fs: fs - 3, fill: '#666' });
    } else {
      const reg = [...regions.entries()].sort((a, b) => b[1].length - a[1].length).slice(0, 25), nr = reg.length, cw = 30, rowH = 26;
      const labW = Math.max(...names.map(n => n.length)) * 8 + 16, setW = 130, mL = setW + labW + 20, barH = 220, mT = 20, W0 = mL + nr * cw + 20;
      W = Math.max(W0, 500); H = mT + barH + 16 + k * rowH + 30;
      const ymax = Math.max(...reg.map(r => r[1].length)), yt = niceTicks(0, ymax), Yb = v => mT + barH - v / yt.t[yt.t.length - 1] * barH, mY = j => mT + barH + 16 + j * rowH + rowH / 2;
      s += yAxis(Yb, yt.t, yt.step, mL - 6, mT, barH, 'Intersection size', fs - 2).replace(`translate(22,`, `translate(${mL - 56},`);
      reg.forEach(([m, list], i) => { const x = mL + i * cw + cw / 2; s += `<rect x="${x - 10}" y="${Yb(list.length)}" width="20" height="${mT + barH - Yb(list.length)}" fill="#333"/>` + txt(x, Yb(list.length) - 10, String(list.length), { fs: fs - 5 }); });
      names.forEach((n, j) => { if (j % 2 === 0) s += `<rect x="${mL - 4}" y="${mY(j) - rowH / 2}" width="${nr * cw + 8}" height="${rowH}" fill="#f3f3f3"/>`; s += txt(mL - 12, mY(j), n, { a: 'end', fs: fs - 2 }); });
      const smax = Math.max(...sets.map(st => st.size));
      sets.forEach((st, j) => { const w = st.size / smax * (setW - 40); s += `<rect x="${setW - w}" y="${mY(j) - 8}" width="${w}" height="16" fill="${col(j)}"/>` + txt(setW - w - 4, mY(j), String(st.size), { a: 'end', fs: fs - 5 }); });
      reg.forEach(([m], i) => { const x = mL + i * cw + cw / 2, on = names.map((_, j) => !!(m & (1 << j))), js = on.map((v, j) => v ? j : -1).filter(j => j >= 0); if (js.length > 1) s += `<path d="M${x},${mY(js[0])} V${mY(js[js.length - 1])}" stroke="#333" stroke-width="3"/>`; on.forEach((v, j) => { s += `<circle cx="${x}" cy="${mY(j)}" r="7" fill="${v ? '#333' : '#d6d6d6'}"/>`; }); });
      s += txt(setW / 2, H - 10, 'Set size', { fs: fs - 3 });
    }
    const svg = svgWrap(W, H, s, view === 'venn' ? 'Venn diagram' : 'UpSet plot');
    const reg = [...regions.entries()].sort((a, b) => b[1].length - a[1].length);
    let html = table(['Region', 'Items', 'Examples'], reg.map(([m, list]) => [regName(m), list.length, list.slice(0, 12).join(', ') + (list.length > 12 ? ', …' : '')]));
    let m = `${view === 'venn' ? 'Venn diagram' : 'UpSet plot'} of ${k} sets (${names.map((n, j) => `${n}, ${sets[j].size}`).join('; ')}; ${items.size} distinct items${o.case ? ', matched ignoring case' : ''}).${view === 'venn' ? ' Circle areas are proportional to set sizes and pairwise overlaps; three-way areas are approximate.' : ' Bars show the number of items in each exclusive intersection.'}`;
    let head2 = '';
    const N = +String(o.bg || '').replace(/[^\d.]/g, '');
    if (k === 2 && N > 0) {
      const a = sets[0].size, b = sets[1].size, ov = (regions.get(3) || []).length;
      if (N < items.size) html += table(['Overlap test', 'Value'], [['Background', 'smaller than the number of items, so no test was run']]);
      else { const p = hyperUpper(ov, Math.round(N), a, b), fe = ov * N / (a * b); html += table(['Overlap test (hypergeometric)', 'Value'], [['Overlap', ov], ['Expected by chance', f3(a * b / N)], ['Fold enrichment', f3(fe)], ['p (overlap at least this large)', fp(p)]]); m += ` The overlap was tested against a background of ${Math.round(N).toLocaleString('en')} items with a one-sided hypergeometric test (${ov} shared, ${f3(fe)}-fold enrichment, ${S.fmtP(p)}).`; head2 = `Overlap ${ov}, ${S.fmtP(p)}`; }
    }
    return { svg, warn: o.view === 'venn' && k > 3 ? 'Venn diagrams here handle up to three sets, so an UpSet plot is shown.' : '', head: head2, html, methods: m, fname: view === 'venn' ? 'venn' : 'upset' };
  }
};

/* ---------- sequence logo ---------- */
const NT_COL = { A: '#109648', C: '#255c99', G: '#f7a72b', T: '#d62839', U: '#d62839' };
const AA_COL = c => 'GSTYC'.includes(c) ? '#109648' : 'QN'.includes(c) ? '#8a5fbf' : 'KRH'.includes(c) ? '#255c99' : 'DE' .includes(c) ? '#d62839' : '#222';
MODES.logo = {
  name: 'Sequence logo',
  hint: 'Aligned sequences of equal length (binding sites, motifs or a protein alignment), one per line or in FASTA format. DNA, RNA and protein are recognised automatically. Gaps (−) are allowed.',
  examples: [{ label: 'Transcription factor sites', set: {}, data: EXAMPLES.logo }],
  controls: [
    { id: 'units', label: 'Letter height', type: 'select', options: [['bits', 'Information (bits)'], ['prob', 'Probability']] },
    { id: 'corr', label: 'Small-sample correction', type: 'check' },
    { id: 'start', label: 'Number of the first position', type: 'text', ph: '1' }
  ],
  defaults: { corr: true },
  render(text, o) {
    const lines = text.replace(/\r/g, '').split('\n'); const seqs = []; let cur = null;
    for (const l of lines) { const t = l.trim(); if (!t) continue; if (t.startsWith('>')) { if (cur != null) seqs.push(cur); cur = ''; } else if (cur != null) cur += t; else seqs.push(t); }
    if (cur != null) seqs.push(cur);
    const S0 = seqs.map(q => q.toUpperCase().replace(/[^A-Z\-.*]/g, '').replace(/\./g, '-')).filter(Boolean);
    if (S0.length < 2) return { warn: 'Paste at least two aligned sequences.' };
    const L = Math.min(...S0.map(q => q.length)); let warn = new Set(S0.map(q => q.length)).size > 1 ? `Sequences have different lengths, so all were cut to the shortest (${L}). ` : '';
    const sq = S0.map(q => q.slice(0, L)), chars = new Set(sq.join('').replace(/[-*N]/g, ''));
    const nuc = [...chars].every(c => 'ACGTU'.includes(c)), rna = chars.has('U'), alpha = nuc ? (rna ? 'ACGU' : 'ACGT').split('') : 'ACDEFGHIKLMNPQRSTVWY'.split(''), smax = Math.log2(alpha.length);
    const cols = Array.from({ length: L }, (_, i) => { const cnt = Object.fromEntries(alpha.map(a => [a, 0])); let n = 0; sq.forEach(q => { const c = q[i]; if (c in cnt) { cnt[c]++; n++; } }); const f = alpha.map(a => [a, n ? cnt[a] / n : 0]); const Hs = -f.reduce((s2, [, p]) => s2 + (p > 0 ? p * Math.log2(p) : 0), 0), en = o.corr && n ? (alpha.length - 1) / (2 * Math.LN2 * n) : 0; return { f, n, R: n ? Math.max(0, smax - (Hs + en)) : 0 }; });
    const bits = o.units !== 'prob', ymax = bits ? smax : 1, fs = 16, cw = Math.max(16, Math.min(44, 820 / L)), mL = 70, mT = 20, PH = 220, W = mL + L * cw + 20, H = mT + PH + 64;
    const Y = v => mT + PH - v / ymax * PH, start = Number.isFinite(+o.start) && o.start !== '' ? +o.start : 1;
    let s = '';
    cols.forEach((c, i) => {
      let base = 0; const x = mL + i * cw;
      [...c.f].sort((a, b) => a[1] - b[1]).forEach(([a, p]) => { const hgt = (bits ? p * c.R : p) / ymax * PH; if (hgt < .4) return; const yb = Y(0) - base; s += `<text x="0" y="0" font-family="Helvetica, Arial, sans-serif" font-weight="700" font-size="100" textLength="68" lengthAdjust="spacingAndGlyphs" fill="${nuc ? NT_COL[a] : AA_COL(a)}" transform="translate(${(x + 1).toFixed(2)},${yb.toFixed(2)}) scale(${((cw - 2) / 68).toFixed(4)},${(hgt / 72).toFixed(4)})">${a}</text>`; base += hgt; });
      const lab = start + i; if (L <= 40 || lab % 5 === 0) s += txt(x + cw / 2, mT + PH + 16, String(lab), { fs: fs - 3 });
    });
    const tk = bits ? Array.from({ length: Math.floor(smax) + 1 }, (_, i) => i) : [0, .25, .5, .75, 1];
    s += yAxis(Y, tk, bits ? 1 : .25, mL, mT, PH, bits ? 'Bits' : 'Probability', fs, v => bits ? String(v) : v.toFixed(2)).replace('translate(22,', 'translate(24,') + `<path d="M${mL},${mT + PH} H${W - 20}" stroke="${INK}" stroke-width="1.4"/>` + txt(mL + L * cw / 2, mT + PH + 42, 'Position', { fs });
    const svg = svgWrap(W, H, s, 'Sequence logo');
    const cons = cols.map(c => c.f.reduce((b, a) => a[1] > b[1] ? a : b)[0]).join('');
    const html = table(['Alignment', 'Value'], [['Sequences', sq.length], ['Length', L], ['Alphabet', nuc ? (rna ? 'RNA' : 'DNA') : 'Protein'], ['Consensus', cons], ['Total information', cols.reduce((a, c) => a + c.R, 0).toFixed(2) + ' bits']])
      + table(['Position', 'Most common', 'Information (bits)', 'Sequences'], cols.map((c, i) => [start + i, `${cons[i]} (${(c.f.reduce((b, a) => a[1] > b[1] ? a : b)[1] * 100).toFixed(0)}%)`, c.R.toFixed(2), c.n]));
    const m = `Sequence logo of ${sq.length} aligned ${nuc ? (rna ? 'RNA' : 'DNA') : 'protein'} sequences. ${bits ? `Stack height is the information content at each position, log2(${alpha.length}) − H${o.corr ? ' minus a small-sample correction (Schneider et al., 1986)' : ''}, and letter height is proportional to its frequency.` : 'Letter heights are frequencies.'} Gaps are not counted.`;
    return { svg, warn, head: `Consensus ${cons.length > 30 ? cons.slice(0, 30) + '…' : cons}`, html, methods: m, fname: 'sequence logo' };
  }
};
