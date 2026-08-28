/* pCAT circos plot - the static replacement for CirclosPlot.R's createCircos.

   circlize draws through an R graphics device, so the ring is emitted as inline
   SVG here. The layout follows the original: sectors sized by chromosome
   length, the first sector starting at the top (circos.par("start.degree" = 90))
   and running clockwise, one link per fusion in the sample, the queried fusion
   in red and every other fusion in the sample in black, legend bottom left.

   Two deviations:
   - circos.initializeWithIdeogram() draws banded cytobands. Shipping a cytoband
     table for that is ~800 rows of data for decoration, so each chromosome is
     drawn as a plain band with its label instead.
   - That default ideogram is hg19, but both fusion tables carry hg38
     breakpoints (PPTC ABL1 chr9:130713946 and BCR chr22:23179704 are both hg38
     positions), so production was drawing hg38 coordinates onto an hg19 ring.
     The lengths below are hg38, which is what the data actually is. */
(function (global) {
  'use strict';

  // GRCh38 primary assembly, chr1-22 then X, Y, in the order circlize uses.
  const HG38 = [
    ['chr1', 248956422], ['chr2', 242193529], ['chr3', 198295559],
    ['chr4', 190214555], ['chr5', 181538259], ['chr6', 170805979],
    ['chr7', 159345973], ['chr8', 145138636], ['chr9', 138394717],
    ['chr10', 133797422], ['chr11', 135086622], ['chr12', 133275309],
    ['chr13', 114364328], ['chr14', 107043718], ['chr15', 101991189],
    ['chr16', 90338345], ['chr17', 83257441], ['chr18', 80373285],
    ['chr19', 58617616], ['chr20', 64444167], ['chr21', 46709983],
    ['chr22', 50818468], ['chrX', 156040895], ['chrY', 57227415],
  ];

  const esc = s => String(s ?? '').replace(/[&<>"']/g,
    c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));

  const norm = c => {
    const s = String(c ?? '').trim();
    return s.startsWith('chr') ? s : `chr${s}`;
  };

  /** Draw the ring and the fusion links.

     links: [{ donor_chr, leftbreak, acceptor_chr, rightbreak, selected }]
     Anything whose chromosome is not in the assembly, or whose position falls
     outside it, is skipped and counted in the returned `skipped`. */
  function circosSVG(opts) {
    const { links = [], label = '', size = 520, gapDeg = 1 } = opts;

    const total = HG38.reduce((a, c) => a + c[1], 0);
    const span = 360 - HG38.length * gapDeg;
    const start = new Map();
    let deg = 0;
    for (const [name, len] of HG38) {
      start.set(name, deg);
      deg += (len / total) * span + gapDeg;
    }
    const lenOf = new Map(HG38);

    const cx = size / 2, cy = size / 2;
    const rOut = size / 2 - 34, rIn = rOut - 13;

    // start.degree = 90 puts sector one at the top; clockwise from there.
    const pt = (a, r) => {
      const t = (a * Math.PI) / 180;
      return [cx + r * Math.sin(t), cy - r * Math.cos(t)];
    };
    const angleAt = (chr, pos) => {
      const c = norm(chr), len = lenOf.get(c);
      if (len === undefined) return null;
      const p = Number(pos);
      if (!Number.isFinite(p) || p < 0 || p > len) return null;
      return start.get(c) + (p / len) * ((len / total) * span);
    };

    let s = `<svg xmlns="http://www.w3.org/2000/svg" width="${size}" height="${size}" `
      + `viewBox="0 0 ${size} ${size}" style="max-width:100%;height:auto" `
      + `font-family="Arial, Helvetica, sans-serif" font-size="10">`
      + `<rect width="${size}" height="${size}" fill="#fff"/>`;

    // Chromosome ring.
    for (const [name, len] of HG38) {
      const a0 = start.get(name), a1 = a0 + (len / total) * span;
      const [x0, y0] = pt(a0, rOut), [x1, y1] = pt(a1, rOut);
      const [x2, y2] = pt(a1, rIn), [x3, y3] = pt(a0, rIn);
      const big = a1 - a0 > 180 ? 1 : 0;
      s += `<path d="M${x0.toFixed(1)},${y0.toFixed(1)} `
        + `A${rOut},${rOut} 0 ${big} 1 ${x1.toFixed(1)},${y1.toFixed(1)} `
        + `L${x2.toFixed(1)},${y2.toFixed(1)} `
        + `A${rIn},${rIn} 0 ${big} 0 ${x3.toFixed(1)},${y3.toFixed(1)} Z" `
        + `fill="#e8e8e8" stroke="#555" stroke-width="0.6"/>`;
      const mid = (a0 + a1) / 2;
      const [lx, ly] = pt(mid, rOut + 12);
      // Horizontal, not tangential: a rotated label is upside down over the
      // bottom half of the ring.
      s += `<text x="${lx.toFixed(1)}" y="${ly.toFixed(1)}" text-anchor="middle" `
        + `dominant-baseline="middle">${esc(name.replace('chr', ''))}</text>`;
    }

    // Links. The selected fusion is drawn last so it sits on top, as the
    // original does by re-applying it after the black pass.
    let skipped = 0;
    const draw = sel => {
      let out = '';
      for (const f of links) {
        if (!!f.selected !== sel) continue;
        const a = angleAt(f.donor_chr, f.leftbreak);
        const b = angleAt(f.acceptor_chr, f.rightbreak);
        if (a === null || b === null) { if (!sel) skipped++; continue; }
        const [x0, y0] = pt(a, rIn), [x1, y1] = pt(b, rIn);
        // Quadratic through the centre, the usual circos ribbon shape.
        out += `<path d="M${x0.toFixed(1)},${y0.toFixed(1)} Q${cx},${cy} ${x1.toFixed(1)},${y1.toFixed(1)}" `
          + `fill="none" stroke="${sel ? '#e41a1c' : '#000'}" `
          + `stroke-width="${sel ? 2 : 1}" opacity="${sel ? 1 : 0.55}"/>`;
      }
      return out;
    };
    s += draw(false) + draw(true);

    // Legend, bottom left, as the original packs it.
    const ly0 = size - 34;
    s += `<line x1="12" y1="${ly0}" x2="34" y2="${ly0}" stroke="#e41a1c" stroke-width="2"/>`
      + `<text x="40" y="${ly0 + 4}" font-size="11">${esc(label)}</text>`
      + `<line x1="12" y1="${ly0 + 16}" x2="34" y2="${ly0 + 16}" stroke="#000" stroke-width="2" opacity="0.55"/>`
      + `<text x="40" y="${ly0 + 20}" font-size="11">Other fusions in this sample</text>`;

    return { svg: s + `</svg>`, skipped };
  }

  global.PCAT = global.PCAT || {};
  global.PCAT.circosSVG = circosSVG;
})(window);
