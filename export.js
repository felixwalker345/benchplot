/* Print-ready export: sizes a figure to a journal column, sets the printed text size,
   and writes SVG, PNG (with dpi), TIFF (PackBits) or vector PDF (jsPDF + svg2pdf, loaded on first use). */
const BPX = (() => {
  const MM_PER_IN = 25.4;
  const vb = svg => { const m = svg.match(/viewBox="0 0 ([\d.]+) ([\d.]+)"/); return m ? [+m[1], +m[2]] : [600, 400]; };

  /* the most common font size among the figure's text: its body text */
  function bodyFont(svg) {
    const n = {};
    for (const m of svg.matchAll(/<text\b[^>]*>/g)) { if (/textLength=/.test(m[0])) continue; const f = m[0].match(/font-size="([\d.]+)"/); if (f) n[f[1]] = (n[f[1]] || 0) + 1; }
    const best = Object.entries(n).sort((a, b) => b[1] - a[1] || b[0] - a[0])[0];
    return best ? +best[0] : 16;
  }
  /* width in mm (0 = as drawn) and text size in pt (0 = as drawn) → sized svg plus what it prints at */
  function sized(svg, widthMm, pt) {
    const [w, h] = vb(svg);
    const mmPerUnit = widthMm ? widthMm / w : 0.2645833; // as drawn: 1 unit = 1 css px
    const body = bodyFont(svg);
    let k = 1;
    if (pt) k = Math.min(3, Math.max(0.4, (pt * MM_PER_IN / 72) / mmPerUnit / body));
    let out = svg;
    if (k !== 1) out = out.replace(/<text\b[^>]*>/g, tag => /textLength=/.test(tag) ? tag : tag.replace(/font-size="([\d.]+)"/, (_, f) => `font-size="${+(f * k).toFixed(2)}"`));
    const wmm = w * mmPerUnit, hmm = h * mmPerUnit;
    if (widthMm) out = out.replace(/^<svg([^>]*?) width="[\d.]+" height="[\d.]+"/, `<svg$1 width="${+wmm.toFixed(2)}mm" height="${+hmm.toFixed(2)}mm"`);
    return { svg: out, wmm, hmm, pt: body * k * mmPerUnit * 72 / MM_PER_IN, k };
  }

  async function canvasOf(svg, wpx, hpx) {
    const u = URL.createObjectURL(new Blob([svg], { type: 'image/svg+xml' })); const im = new Image();
    try { await new Promise((a, b) => { im.onload = a; im.onerror = b; im.src = u; }); }
    finally { setTimeout(() => URL.revokeObjectURL(u), 1000); }
    const c = document.createElement('canvas'); c.width = wpx; c.height = hpx;
    const g = c.getContext('2d'); g.fillStyle = '#fff'; g.fillRect(0, 0, wpx, hpx); g.drawImage(im, 0, 0, wpx, hpx);
    return c;
  }
  /* pixel size for a raster export; caps the area so phones can draw it */
  const MAXPX = 16e6;
  function pixels(s, dpi) {
    let wpx = Math.round(s.wmm / MM_PER_IN * dpi), hpx = Math.round(s.hmm / MM_PER_IN * dpi), used = dpi;
    if (wpx * hpx > MAXPX) { const f = Math.sqrt(MAXPX / (wpx * hpx)); wpx = Math.floor(wpx * f); hpx = Math.floor(hpx * f); used = Math.floor(dpi * f); }
    return { wpx, hpx, dpi: used };
  }

  /* CRC32 for PNG chunks */
  const CRC = (() => { const t = new Uint32Array(256); for (let n = 0; n < 256; n++) { let c = n; for (let k = 0; k < 8; k++) c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1; t[n] = c >>> 0; } return t; })();
  const crc32 = b => { let c = 0xffffffff; for (let i = 0; i < b.length; i++) c = CRC[(c ^ b[i]) & 255] ^ (c >>> 8); return (c ^ 0xffffffff) >>> 0; };
  async function png(svg, s, dpi) {
    const p = pixels(s, dpi), c = await canvasOf(svg, p.wpx, p.hpx);
    const blob = await new Promise(r => c.toBlob(r, 'image/png'));
    const src = new Uint8Array(await blob.arrayBuffer());
    // add a pHYs chunk after IHDR so the file carries its resolution
    const ppm = Math.round(p.dpi / 0.0254), ch = new Uint8Array(21), dv = new DataView(ch.buffer);
    dv.setUint32(0, 9); ch.set([112, 72, 89, 115], 4); dv.setUint32(8, ppm); dv.setUint32(12, ppm); ch[16] = 1;
    dv.setUint32(17, crc32(ch.subarray(4, 17)));
    const at = 8 + 25, out = new Uint8Array(src.length + 21);
    out.set(src.subarray(0, at)); out.set(ch, at); out.set(src.subarray(at), at + 21);
    return { blob: new Blob([out], { type: 'image/png' }), ...p };
  }

  /* baseline RGB TIFF with PackBits compression */
  function packBits(src) {
    const out = [], n = src.length; let i = 0;
    while (i < n) {
      let r = 1; while (i + r < n && r < 128 && src[i + r] === src[i]) r++;
      if (r >= 2) { out.push((257 - r) & 255, src[i]); i += r; continue; }
      let l = 1; while (i + l < n && l < 128 && !(i + l + 1 < n && src[i + l] === src[i + l + 1])) l++;
      out.push(l - 1); for (let q = 0; q < l; q++) out.push(src[i + q]); i += l;
    }
    return out;
  }
  async function tiff(svg, s, dpi) {
    const p = pixels(s, dpi), c = await canvasOf(svg, p.wpx, p.hpx), W = p.wpx, H = p.hpx;
    const px = c.getContext('2d').getImageData(0, 0, W, H).data;
    const RPS = 16, strips = [], row = new Uint8Array(W * 3);
    for (let y0 = 0; y0 < H; y0 += RPS) {
      const parts = [];
      for (let y = y0; y < Math.min(H, y0 + RPS); y++) { for (let x = 0, o = y * W * 4; x < W; x++, o += 4) { row[x * 3] = px[o]; row[x * 3 + 1] = px[o + 1]; row[x * 3 + 2] = px[o + 2]; } parts.push(packBits(row)); }
      const len = parts.reduce((a, b) => a + b.length, 0), u = new Uint8Array(len); let q = 0; for (const a of parts) { u.set(a, q); q += a.length; } strips.push(u);
    }
    const nS = strips.length, tags = 13, ifdSize = 2 + tags * 12 + 4;
    let off = 8; const ifdOff = off; off += ifdSize;
    const bpsOff = off; off += 6; const xresOff = off; off += 8; const yresOff = off; off += 8;
    const soOff = off; off += nS * 4; const sbOff = off; off += nS * 4;
    const dataOff = off; const total = dataOff + strips.reduce((a, b) => a + b.length, 0);
    const buf = new ArrayBuffer(total), dv = new DataView(buf), u8 = new Uint8Array(buf);
    dv.setUint16(0, 0x4949); dv.setUint16(2, 42, true); dv.setUint32(4, ifdOff, true);
    let t = ifdOff; dv.setUint16(t, tags, true); t += 2;
    const tag = (id, type, count, val) => { dv.setUint16(t, id, true); dv.setUint16(t + 2, type, true); dv.setUint32(t + 4, count, true); if (type === 3 && count === 1) dv.setUint16(t + 8, val, true); else dv.setUint32(t + 8, val, true); t += 12; };
    tag(256, 4, 1, W); tag(257, 4, 1, H); tag(258, 3, 3, bpsOff); tag(259, 3, 1, 32773); tag(262, 3, 1, 2);
    tag(273, 4, nS, nS === 1 ? dataOff : soOff); tag(277, 3, 1, 3); tag(278, 4, 1, RPS); tag(279, 4, nS, nS === 1 ? strips[0].length : sbOff);
    tag(282, 5, 1, xresOff); tag(283, 5, 1, yresOff); tag(284, 3, 1, 1); tag(296, 3, 1, 2);
    dv.setUint32(t, 0, true);
    for (let i = 0; i < 3; i++) dv.setUint16(bpsOff + i * 2, 8, true);
    dv.setUint32(xresOff, p.dpi, true); dv.setUint32(xresOff + 4, 1, true); dv.setUint32(yresOff, p.dpi, true); dv.setUint32(yresOff + 4, 1, true);
    let d = dataOff;
    strips.forEach((sb, i) => { dv.setUint32(soOff + i * 4, d, true); dv.setUint32(sbOff + i * 4, sb.length, true); u8.set(sb, d); d += sb.length; });
    return { blob: new Blob([buf], { type: 'image/tiff' }), ...p };
  }

  /* vector PDF; libraries and fonts load the first time */
  const loadScript = src => new Promise((a, b) => { const s = document.createElement('script'); s.src = src; s.onload = a; s.onerror = () => b(new Error('load ' + src)); document.head.append(s); });
  let libs = null;
  function loadPdf() {
    if (!libs) libs = (async () => {
      if (!window.jspdf) await loadScript('vendor/jspdf.umd.min.js');
      if (!window.svg2pdf) await loadScript('vendor/svg2pdf.umd.min.js');
      const b64 = async f => { const r = await fetch('vendor/' + f); if (!r.ok) throw new Error(f); const u = new Uint8Array(await r.arrayBuffer()); let s = ''; for (let i = 0; i < u.length; i += 32768) s += String.fromCharCode.apply(null, u.subarray(i, i + 32768)); return btoa(s); };
      const fonts = {}; for (const [st, f] of [['normal', 'LiberationSans-Regular.ttf'], ['bold', 'LiberationSans-Bold.ttf'], ['italic', 'LiberationSans-Italic.ttf']]) fonts[st] = [f, await b64(f)];
      return fonts;
    })().catch(e => { libs = null; throw e; });
    return libs;
  }
  async function pdf(svg, s) {
    const fonts = await loadPdf();
    const { jsPDF } = window.jspdf;
    const doc = new jsPDF({ unit: 'mm', format: [s.wmm, s.hmm], orientation: s.wmm > s.hmm ? 'l' : 'p', compress: true });
    for (const [st, [f, data]] of Object.entries(fonts)) { doc.addFileToVFS(f, data); doc.addFont(f, 'Sans', st); }
    // stretched letters (sequence logos) don't convert; place those figures as a 600 dpi image
    if (/textLength=/.test(svg)) { const p = pixels(s, 600), c = await canvasOf(svg, p.wpx, p.hpx); doc.addImage(c, 'PNG', 0, 0, s.wmm, s.hmm); return { blob: doc.output('blob'), raster: p.dpi }; }
    // svg2pdf draws text strokes over the fill, so drop the white halos; use the embedded font
    const clean = svg
      .replace(/<text\b[^>]*>/g, tag => {
        tag = tag.replace(/ stroke="#fff" stroke-width="[\d.]+" paint-order="stroke"/, '').replace(/font-family="[^"]*"/, 'font-family="Sans"').replace(/font-weight="(600|700|bold)"/, 'font-weight="bold"');
        // svg2pdf ignores dominant-baseline: move the baseline by hand
        const bl = (tag.match(/dominant-baseline="([^"]+)"/) || [])[1], fs = +((tag.match(/font-size="([\d.]+)"/) || [])[1] || 16);
        const dy = bl === 'central' || bl === 'middle' ? fs * .35 : bl === 'hanging' ? fs * .72 : 0;
        tag = tag.replace(/ dominant-baseline="[^"]+"/, '');
        if (!dy) return tag;
        return / y="[-\d.]+"/.test(tag) ? tag.replace(/ y="([-\d.]+)"/, (_, y) => ` y="${+(+y + dy).toFixed(2)}"`) : tag.replace('<text', `<text y="${+dy.toFixed(2)}"`);
      })
      .replace(/⁻/g, '-');
    const host = document.createElement('div'); host.style.cssText = 'position:fixed;left:-99999px;top:0;width:10px;height:10px;overflow:hidden';
    host.innerHTML = clean; document.body.append(host);
    try { await doc.svg(host.querySelector('svg'), { x: 0, y: 0, width: s.wmm, height: s.hmm }); }
    finally { host.remove(); }
    return { blob: doc.output('blob') };
  }

  return { sized, png, tiff, pdf, bodyFont, vb };
})();
