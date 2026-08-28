/* pCAT heatmap - the static replacement for ComplexHeatmap.R's Multigene_Heatmap.

   ComplexHeatmap draws through grid onto an R graphics device, which a browser
   has none of, so the heatmap is emitted as inline SVG. That keeps the layout
   the original had (column dendrogram over a clinical annotation strip over the
   matrix, gene labels on the right, row dendrogram on the left, expression
   legend left and feature legend right) and makes "Download SVG" the same
   document the user is already looking at.

   Two deliberate departures, both listed in build/README.md:
   - circlize's colorRamp2 interpolates in LAB by default; this ramp interpolates
     in sRGB, so mid-scale blues and reds sit a shade off the original.
   - hclust's leaf ordering is reproduced by the convention below, which matches
     R for every case where the merge heights are distinct. Tied heights can
     order a pair the other way round, which mirrors the dendrogram without
     changing which samples cluster together. */
(function (global) {
  'use strict';

  // ---- clustering ---------------------------------------------------------

  /** Euclidean distance, skipping cells that scale() left as NaN. */
  function euclid(a, b) {
    let s = 0, n = 0;
    for (let i = 0; i < a.length; i++) {
      const d = a[i] - b[i];
      if (Number.isFinite(d)) { s += d * d; n++; }
    }
    // A pair sharing no comparable cell is treated as maximally distant rather
    // than NaN, which would poison the linkage.
    return n ? Math.sqrt(s * a.length / n) : Infinity;
  }

  /** Agglomerative clustering with complete linkage over Euclidean distance,
      the pair of defaults ComplexHeatmap's Heatmap() passes to hclust/dist.
      Returns { order, merge, height }: `order` is the leaf order to draw in,
      `merge` uses hclust's sign convention (negative = singleton, positive =
      the 1-based index of an earlier merge). */
  function hclust(vectors) {
    const n = vectors.length;
    if (n === 0) return { order: [], merge: [], height: [] };
    if (n === 1) return { order: [0], merge: [], height: [] };

    const d = new Float64Array(n * n);
    for (let i = 0; i < n; i++) {
      for (let j = i + 1; j < n; j++) {
        const v = euclid(vectors[i], vectors[j]);
        d[i * n + j] = v; d[j * n + i] = v;
      }
    }

    const active = [];
    for (let i = 0; i < n; i++) active.push(i);
    const tag = new Array(n);           // cluster id in hclust's sign convention
    for (let i = 0; i < n; i++) tag[i] = -(i + 1);
    const merge = [], height = [], kids = new Map();

    for (let step = 0; step < n - 1; step++) {
      let bi = 0, bj = 1, best = Infinity;
      for (let x = 0; x < active.length; x++) {
        for (let y = x + 1; y < active.length; y++) {
          const v = d[active[x] * n + active[y]];
          if (v < best) { best = v; bi = x; bj = y; }
        }
      }
      const a = active[bi], b = active[bj];

      // hclust lists singletons before clusters, and orders like with like by
      // ascending index; the drawn dendrogram follows that same order.
      let p = tag[a], q = tag[b];
      if ((p < 0) === (q < 0) ? Math.abs(p) > Math.abs(q) : p > 0) { const t = p; p = q; q = t; }
      merge.push([p, q]);
      height.push(best);
      kids.set(step + 1, [p, q]);

      // Complete linkage: the new cluster's distance is the farther of the two.
      for (const k of active) {
        if (k === a || k === b) continue;
        const v = Math.max(d[a * n + k], d[b * n + k]);
        d[a * n + k] = v; d[k * n + a] = v;
      }
      tag[a] = step + 1;
      active.splice(bj, 1);
    }

    // Leaf order: depth-first through the merge tree, first entry first.
    const order = [];
    (function walk(node) {
      if (node < 0) { order.push(-node - 1); return; }
      const [l, r] = kids.get(node);
      walk(l); walk(r);
    })(n > 1 ? merge.length : -1);
    return { order, merge, height };
  }

  // ---- colour -------------------------------------------------------------

  const clamp = (v, lo, hi) => v < lo ? lo : v > hi ? hi : v;
  const hex = c => '#' + c.map(v => Math.round(clamp(v, 0, 255))
    .toString(16).padStart(2, '0')).join('');

  /** Piecewise-linear ramp through anchor colours, as colorRamp2 / colorRampPalette. */
  function ramp(anchors, t) {
    const n = anchors.length - 1;
    const x = clamp(t, 0, 1) * n;
    const i = Math.min(Math.floor(x), n - 1);
    const f = x - i;
    return hex(anchors[i].map((v, k) => v + f * (anchors[i + 1][k] - v)));
  }

  const BLUE_WHITE_RED = [[0, 0, 255], [255, 255, 255], [255, 0, 0]];

  /** colorRamp2(c(-4, 0, 4), c("blue", "white", "red")), clamped at the ends. */
  const exprColor = z => Number.isFinite(z)
    ? ramp(BLUE_WHITE_RED, (clamp(z, -4, 4) + 4) / 8) : '#e0e0e0';

  // R's green, yellow, pink, purple, orange, the anchors of the feature palette.
  const FEATURE_ANCHORS = [[0, 255, 0], [255, 255, 0], [255, 192, 203],
    [160, 32, 240], [255, 165, 0]];

  /** colorRampPalette(c("green","yellow","pink","purple","orange"))(n). */
  function featureColors(n) {
    if (n <= 1) return [hex(FEATURE_ANCHORS[0])];
    const out = [];
    for (let i = 0; i < n; i++) out.push(ramp(FEATURE_ANCHORS, i / (n - 1)));
    return out;
  }

  // ---- drawing ------------------------------------------------------------

  const esc = s => String(s ?? '').replace(/[&<>"']/g,
    c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));

  /** Dendrogram polylines over `order`, drawn into a box of `span` x `depth`. */
  function dendrogram(tree, order, span, depth, horizontal) {
    if (!tree.merge.length) return '';
    const slot = span / order.length;
    const pos = new Map();                      // leaf index -> centre along span
    order.forEach((leaf, i) => pos.set(-leaf - 1, slot * (i + 0.5)));
    const maxH = Math.max(...tree.height) || 1;
    const at = new Map();                       // merge index -> [centre, height]
    let out = '';
    tree.merge.forEach(([a, b], i) => {
      const A = a < 0 ? [pos.get(a), 0] : at.get(a);
      const B = b < 0 ? [pos.get(b), 0] : at.get(b);
      const h = (tree.height[i] / maxH) * depth;
      at.set(i + 1, [(A[0] + B[0]) / 2, h]);
      // Each merge is the usual bracket: up from each child, across at h.
      const pts = horizontal
        ? [[depth - A[1], A[0]], [depth - h, A[0]], [depth - h, B[0]], [depth - B[1], B[0]]]
        : [[A[0], depth - A[1]], [A[0], depth - h], [B[0], depth - h], [B[0], depth - B[1]]];
      out += `<polyline points="${pts.map(p => `${p[0].toFixed(1)},${p[1].toFixed(1)}`).join(' ')}" `
        + `fill="none" stroke="#333" stroke-width="0.8"/>`;
    });
    return out;
  }

  /** Draw the gene-by-sample heatmap. Returns the SVG source.

     opts: { genes, samples, z (genes x samples), rowTree, colTree, feature:
     { name, values, numeric, colors } } - `values` is aligned to `samples`. */
  function heatmapSVG(opts) {
    const { genes, samples, z, rowTree, colTree, feature } = opts;
    const nG = genes.length, nS = samples.length;

    const rowDend = rowTree ? 90 : 0;
    const colDend = colTree ? 90 : 0;
    const annoH = feature.numeric ? 60 : 22;
    const cellH = 18;
    const bodyW = Math.max(360, Math.min(760, nS * 6));
    const bodyH = nG * cellH;

    const padL = 96 + rowDend;            // expression legend, then row dendrogram
    const padT = 16;
    const labelW = 8 + Math.max(...genes.map(g => g.length)) * 7;
    const padR = labelW + 150;            // gene labels, then the feature legend
    const padB = 30;
    const W = padL + bodyW + padR;
    const bodyX = padL, bodyY = padT + colDend + annoH + 10;
    const cw = bodyW / nS;

    // A long feature legend can run past the matrix, so the canvas grows to
    // whichever of the two ends lower.
    const legendH = feature.numeric ? 0 : feature.colors.size * 16;
    const H = Math.max(bodyY + bodyH, bodyY + legendH) + padB;

    // Intrinsic size keeps the downloaded SVG at full scale; the style lets it
    // shrink to the column it is shown in without losing sharpness.
    let s = `<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" `
      + `viewBox="0 0 ${W} ${H}" style="max-width:100%;height:auto" `
      + `font-family="Arial, Helvetica, sans-serif" font-size="11">`
      + `<rect width="${W}" height="${H}" fill="#fff"/>`;

    if (colTree) {
      s += `<g transform="translate(${bodyX},${padT})">`
        + dendrogram(colTree, colTree.order, bodyW, colDend - 6, false) + `</g>`;
    }
    if (rowTree) {
      s += `<g transform="translate(${bodyX - rowDend},${bodyY})">`
        + dendrogram(rowTree, rowTree.order, bodyH, rowDend - 6, true) + `</g>`;
    }

    // Clinical annotation: a bar chart for a numeric feature, a colour strip
    // otherwise, exactly the branch ComplexHeatmap.R takes on its regex test.
    const annoY = padT + colDend;
    if (feature.numeric) {
      const nums = feature.values.map(Number);
      const top = Math.max(...nums.filter(Number.isFinite), 0);
      const base = Math.min(...nums.filter(Number.isFinite), 0);
      const scale = top - base || 1;
      s += `<g>`;
      nums.forEach((v, i) => {
        if (!Number.isFinite(v)) return;
        const h = ((v - base) / scale) * annoH;
        s += `<rect x="${(bodyX + i * cw).toFixed(2)}" y="${(annoY + annoH - h).toFixed(2)}" `
          + `width="${Math.max(cw, 0.5).toFixed(2)}" height="${h.toFixed(2)}" fill="#2194E0"/>`;
      });
      s += `<line x1="${bodyX}" y1="${annoY + annoH}" x2="${bodyX + bodyW}" y2="${annoY + annoH}" `
        + `stroke="#333" stroke-width="0.8"/>`;
      s += `<text x="${bodyX + bodyW + 6}" y="${annoY + annoH}" font-size="10">${esc(top.toPrecision(3))}</text>`;
      s += `</g>`;
    } else {
      feature.values.forEach((v, i) => {
        s += `<rect x="${(bodyX + i * cw).toFixed(2)}" y="${annoY}" `
          + `width="${Math.max(cw, 0.5).toFixed(2)}" height="${annoH}" `
          + `fill="${feature.colors.get(v) || '#cccccc'}"/>`;
      });
    }
    s += `<text x="${bodyX - 6}" y="${annoY + annoH / 2 + 3}" text-anchor="end" font-size="10">`
      + `${esc(feature.name)}</text>`;

    // Matrix body.
    for (let r = 0; r < nG; r++) {
      const y = bodyY + r * cellH;
      for (let c = 0; c < nS; c++) {
        s += `<rect x="${(bodyX + c * cw).toFixed(2)}" y="${y}" `
          + `width="${Math.max(cw, 0.5).toFixed(2)}" height="${cellH}" `
          + `fill="${exprColor(z[r][c])}" shape-rendering="crispEdges"/>`;
      }
      s += `<text x="${bodyX + bodyW + 6}" y="${y + cellH / 2 + 4}">${esc(genes[r])}</text>`;
    }

    // Expression legend, left, as heatmap_legend_side = "left".
    const lx = 18, ly = bodyY, lh = Math.min(bodyH, 160);
    s += `<defs><linearGradient id="pcatExpr" x1="0" y1="1" x2="0" y2="0">`
      + [0, 0.25, 0.5, 0.75, 1].map(t =>
        `<stop offset="${t}" stop-color="${ramp(BLUE_WHITE_RED, t)}"/>`).join('')
      + `</linearGradient></defs>`
      + `<rect x="${lx}" y="${ly}" width="16" height="${lh}" fill="url(#pcatExpr)" stroke="#333" stroke-width="0.5"/>`
      + `<text x="${lx + 20}" y="${ly + 8}" font-size="10">4</text>`
      + `<text x="${lx + 20}" y="${ly + lh / 2 + 3}" font-size="10">0</text>`
      + `<text x="${lx + 20}" y="${ly + lh}" font-size="10">-4</text>`
      + `<text x="${lx}" y="${ly - 8}" font-size="11" font-weight="bold">Expression</text>`;

    // Feature legend, right, as annotation_legend_side = "right".
    if (!feature.numeric) {
      let fy = bodyY;
      const fx = bodyX + bodyW + labelW + 14;
      s += `<text x="${fx}" y="${fy - 8}" font-size="11" font-weight="bold">${esc(feature.name)}</text>`;
      for (const [v, col] of feature.colors) {
        s += `<rect x="${fx}" y="${fy}" width="12" height="12" fill="${col}" stroke="#333" stroke-width="0.5"/>`
          + `<text x="${fx + 17}" y="${fy + 10}" font-size="10">${esc(v)}</text>`;
        fy += 16;
      }
    }
    return s + `</svg>`;
  }

  /** Per-gene z-score across the samples, as scale() on the gene columns. */
  function zscore(row) {
    const ok = row.filter(Number.isFinite);
    const n = ok.length;
    if (n < 2) return row.map(() => NaN);
    const m = ok.reduce((a, b) => a + b, 0) / n;
    // scale() divides by the sample sd, so n-1 in the denominator.
    const sd = Math.sqrt(ok.reduce((a, b) => a + (b - m) ** 2, 0) / (n - 1));
    return sd ? row.map(v => (v - m) / sd) : row.map(() => NaN);
  }

  /** corrplot(type="upper", insig="blank"), the other half of ComplexHeatmap.R.

     Circle area carries |R| and its fill carries R over the same 20-step
     blue-white-red ramp corrplot was given; a pair whose p exceeds sigLevel is
     left blank. Labels sit on the top edge and down the diagonal, which is
     where corrplot's default tl.pos = "td" puts them for an upper triangle.

     opts: { genes, r, p, sigLevel } - r and p are square, gene-by-gene. */
  function corrplotSVG(opts) {
    const { genes, r, p, sigLevel = 0.05 } = opts;
    const n = genes.length;
    const cell = clamp(620 / n, 9, 24);
    const grid = n * cell;

    // colorRampPalette(c("blue","white","red"))(20), the palette corrplot bins into.
    const BINS = 20;
    const steps = [];
    for (let i = 0; i < BINS; i++) steps.push(ramp(BLUE_WHITE_RED, i / (BINS - 1)));
    const binOf = v => steps[clamp(Math.floor((v + 1) / 2 * BINS), 0, BINS - 1)];

    const labelPx = Math.max(...genes.map(g => g.length)) * 6.2 + 10;
    const padL = labelPx, padT = labelPx, padR = 96, padB = 16;
    const W = padL + grid + padR, H = padT + grid + padB;

    let s = `<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" `
      + `viewBox="0 0 ${W} ${H}" style="max-width:100%;height:auto" `
      + `font-family="Arial, Helvetica, sans-serif" font-size="${Math.min(11, cell * 0.8).toFixed(1)}">`
      + `<rect width="${W}" height="${H}" fill="#fff"/>`;

    for (let i = 0; i < n; i++) {
      const cy = padT + (i + 0.5) * cell;
      // Column label on the top edge, reading upward.
      const cx = padL + (i + 0.5) * cell;
      s += `<text x="${cx.toFixed(1)}" y="${(padT - 5).toFixed(1)}" text-anchor="start" `
        + `transform="rotate(-90 ${cx.toFixed(1)} ${(padT - 5).toFixed(1)})">${esc(genes[i])}</text>`;
      // Row label immediately left of that row's diagonal cell.
      s += `<text x="${(padL + i * cell - 5).toFixed(1)}" y="${(cy + 3).toFixed(1)}" `
        + `text-anchor="end">${esc(genes[i])}</text>`;

      for (let j = i; j < n; j++) {
        const v = r[i][j];
        if (!Number.isFinite(v)) continue;
        if (i !== j && !(p[i][j] <= sigLevel)) continue;   // insig = "blank"
        const rad = Math.abs(v) * (cell / 2 - 0.8);
        if (rad <= 0) continue;
        s += `<circle cx="${(padL + (j + 0.5) * cell).toFixed(1)}" cy="${cy.toFixed(1)}" `
          + `r="${rad.toFixed(2)}" fill="${binOf(v)}" stroke="#666" stroke-width="0.3"/>`;
      }
    }

    // Colour scale on the right, as corrplot's default cl.pos = "r".
    const bx = padL + grid + 24, bh = Math.min(grid, 220), by = padT;
    s += `<defs><linearGradient id="pcatCor" x1="0" y1="1" x2="0" y2="0">`
      + steps.map((c, i) => `<stop offset="${(i / (BINS - 1)).toFixed(3)}" stop-color="${c}"/>`).join('')
      + `</linearGradient></defs>`
      + `<rect x="${bx}" y="${by}" width="14" height="${bh}" fill="url(#pcatCor)" stroke="#333" stroke-width="0.5"/>`;
    [1, 0.5, 0, -0.5, -1].forEach((t, k) => {
      const y = by + (k / 4) * bh;
      s += `<text x="${bx + 18}" y="${(y + 3).toFixed(1)}" font-size="10">${t}</text>`;
    });
    return s + `</svg>`;
  }

  global.PCAT = global.PCAT || {};
  Object.assign(global.PCAT, {
    hclust, heatmapSVG, corrplotSVG, zscore, featureColors, exprColor,
  });
})(window);
