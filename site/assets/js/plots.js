/* pCAT plotting and statistics - the static replacement for BoxPlot.R and
   ScatterPlot.R, drawn with plotly.js instead of ggplotly.

   The interactions the original UI advertises are preserved: hover a point for the
   model name, click a legend entry to suppress a group, drag to zoom.

   Two deliberate departures from the R code, both noted in build/README.md:
   stat_n_text is replaced by group sizes carried in the axis tick labels and the
   legend, and "Download PDF" becomes "Download SVG", since a static page has no
   ggsave. */
(function (global) {
  'use strict';

  // BoxPlot.R drops a row whose feature is empty or NA, then drops every row
  // whose feature merely *contains* Unknow / unknown / not reported, because it
  // tests with grepl rather than an exact match. That substring test is kept
  // here: it is what takes out inferred_ethnicity's Mixed_or_Unknown (14
  // models) and prior_therapy's "Unknown (24 days post DX)", which an anchored
  // match would have plotted as their own boxes. The empty / NA / N/A tokens
  // stay exact - they are the master table's spellings of a MySQL null.
  const NULL_TOKEN = /^(|NA|N\/A)$/;
  const UNKNOWN_SUBSTR = /Unknow|unknown|not reported|Not Reported/;
  const isMissing = (v) => {
    if (v == null) return true;
    const s = String(v).trim();
    return NULL_TOKEN.test(s) || UNKNOWN_SUBSTR.test(s);
  };

  /* Palettes from BoxPlot.R. Each colorRampPalette there is given exactly as many
     anchors as levels, so the ramp returns the anchors themselves. */
  const MUT_LEVELS = ['Wild_Type', 'Missense_Mutation', 'Silent', 'Nonsense_Mutation',
    'Splice_Region', 'Frame_Shift_Del', 'Frame_Shift_Ins', 'Splice_Site',
    'Nonstop_Mutation', 'In_Frame_Del', 'In_Frame_Ins', 'Translation_Start_Site'];
  // Anchor order in BoxPlot.R runs Missense..Translation_Start_Site then Wild_Type.
  const MUT_COLORS = {
    Missense_Mutation: '#FF00E4', Silent: 'cyan', Nonsense_Mutation: 'orange',
    Splice_Region: 'pink', Frame_Shift_Del: 'green', Frame_Shift_Ins: 'purple',
    Splice_Site: 'yellow', Nonstop_Mutation: '#27AE60', In_Frame_Del: '#5B2C6F',
    In_Frame_Ins: '#7E5109', Translation_Start_Site: '#7B241C', Wild_Type: '#C7C7C7',
  };
  const CPN_LEVELS = ['-2', '-1', '0', '1', '2'];
  const CPN_COLORS = { '-2': 'cyan', '-1': 'orange', '0': 'pink', '1': 'purple', '2': 'red' };
  const DRUG_LEVELS = ['PD1', 'PD2', 'SD', 'PR', 'CR', 'MCR'];
  const FALLBACK = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd',
    '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', '#17becf'];

  // Readability limits for a dodged box plot: at most this many boxes sharing
  // one facet slot, and at most this many entries in the colour legend. Past
  // either, boxPlot switches to a composite axis. Both were set by eye against
  // the pptc features; the widest plots that still read are copy number at
  // three per cohort and reported_ethnicity at four.
  const MAX_DODGE = 4;
  const MAX_LEGEND = 8;

  const CONFIG = { responsive: true, displaylogo: false, modeBarButtonsToRemove: ['lasso2d'] };
  const FONT = { family: 'Arial, Helvetica, sans-serif', size: 12 };

  // ---- statistics -----------------------------------------------------------

  function lgamma(z) {
    const g = [76.18009172947146, -86.50532032941677, 24.01409824083091,
      -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
    let x = z, y = z, tmp = x + 5.5;
    tmp -= (x + 0.5) * Math.log(tmp);
    let ser = 1.000000000190015;
    for (let j = 0; j < 6; j++) ser += g[j] / ++y;
    return -tmp + Math.log(2.5066282746310005 * ser / x);
  }

  /** Continued fraction for the incomplete beta, Lentz's method. */
  function betacf(a, b, x) {
    const TINY = 1e-30, EPS = 3e-12;
    const qab = a + b, qap = a + 1, qam = a - 1;
    let c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < TINY) d = TINY;
    d = 1 / d;
    let h = d;
    for (let m = 1; m <= 300; m++) {
      const m2 = 2 * m;
      let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < TINY) d = TINY;
      c = 1 + aa / c; if (Math.abs(c) < TINY) c = TINY;
      d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < TINY) d = TINY;
      c = 1 + aa / c; if (Math.abs(c) < TINY) c = TINY;
      d = 1 / d;
      const del = d * c;
      h *= del;
      if (Math.abs(del - 1) < EPS) break;
    }
    return h;
  }

  /** Regularized incomplete beta I_x(a, b). */
  function betai(a, b, x) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    const bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b)
      + a * Math.log(x) + b * Math.log(1 - x));
    return x < (a + 1) / (a + b + 2)
      ? bt * betacf(a, b, x) / a
      : 1 - bt * betacf(b, a, 1 - x) / b;
  }

  /** Two-sided p for a t statistic on df degrees of freedom. */
  const tTest2 = (t, df) => betai(df / 2, 0.5, df / (df + t * t));

  /** Average ranks, ties shared, as R's rank(ties.method="average"). */
  function ranks(v) {
    const ord = v.map((x, i) => i).sort((a, b) => v[a] - v[b]);
    const r = new Array(v.length);
    for (let i = 0; i < ord.length;) {
      let j = i;
      while (j + 1 < ord.length && v[ord[j + 1]] === v[ord[i]]) j++;
      const mean = (i + j) / 2 + 1;
      for (let k = i; k <= j; k++) r[ord[k]] = mean;
      i = j + 1;
    }
    return r;
  }

  function pearson(x, y) {
    const n = x.length;
    let sx = 0, sy = 0;
    for (let i = 0; i < n; i++) { sx += x[i]; sy += y[i]; }
    const mx = sx / n, my = sy / n;
    let sxy = 0, sxx = 0, syy = 0;
    for (let i = 0; i < n; i++) {
      const dx = x[i] - mx, dy = y[i] - my;
      sxy += dx * dy; sxx += dx * dx; syy += dy * dy;
    }
    return sxx && syy ? sxy / Math.sqrt(sxx * syy) : NaN;
  }

  /** cor.test equivalent. Spearman uses the t approximation, as exact=FALSE does. */
  function corTest(x, y, method) {
    const n = x.length;
    if (n < 3) return { r: NaN, p: NaN, n, method };
    const r = method === 'spearman' ? pearson(ranks(x), ranks(y)) : pearson(x, y);
    if (!isFinite(r)) return { r: NaN, p: NaN, n, method };
    const df = n - 2;
    const t = r * Math.sqrt(df / Math.max(1 - r * r, Number.MIN_VALUE));
    return { r, p: tTest2(Math.abs(t), df), n, method };
  }

  /** Least-squares line, as geom_smooth(method=lm). */
  function linfit(x, y) {
    const n = x.length;
    let sx = 0, sy = 0;
    for (let i = 0; i < n; i++) { sx += x[i]; sy += y[i]; }
    const mx = sx / n, my = sy / n;
    let sxy = 0, sxx = 0;
    for (let i = 0; i < n; i++) { sxy += (x[i] - mx) * (y[i] - my); sxx += (x[i] - mx) ** 2; }
    const slope = sxx ? sxy / sxx : 0;
    return { slope, intercept: my - slope * mx };
  }

  const fmtP = p => !isFinite(p) ? 'NA' : p < 1e-4 ? p.toExponential(2) : p.toPrecision(2);

  // ---- plots ----------------------------------------------------------------

  /** Order categories by the median of their values, as reorder(..., FUN=median). */
  function orderByMedian(points, key, ascending) {
    const groups = new Map();
    for (const p of points) {
      if (!groups.has(p[key])) groups.set(p[key], []);
      groups.get(p[key]).push(p.value);
    }
    const med = v => {
      const s = v.slice().sort((a, b) => a - b), m = s.length >> 1;
      return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2;
    };
    return [...groups.keys()].sort((a, b) =>
      (ascending ? 1 : -1) * (med(groups.get(a)) - med(groups.get(b))));
  }

  /** Box plot of expression by group, optionally split across an x facet.

     points: [{sample, value, group, x?, hover?}]. `x` facets the boxes (the disease
     cohort in pan-cancer mode) and `group` colors them; with no `x` the group is
     the axis. Returns the points actually drawn, for the data download. */
  function boxPlot(host, opts) {
    const {
      points, ylabel, xlabel = '', groupLabel = '', groupLevels = null,
      colors = null, minGroupSize = 1, ascending = false, jitter = true,
      orderLevels = true, axisOrder = null,
    } = opts;

    // Drop rows the R code drops: missing or unknown group, missing facet.
    let rows = points.filter(p => !isMissing(p.group) && isFinite(p.value)
      && (p.x === undefined || !isMissing(p.x)));

    // minimum_box_size applies to each (x, group) box, not to the whole group.
    const boxKey = p => `${p.x ?? ''} ${p.group}`;
    const sizes = new Map();
    for (const p of rows) sizes.set(boxKey(p), (sizes.get(boxKey(p)) || 0) + 1);
    rows = rows.filter(p => sizes.get(boxKey(p)) >= minGroupSize);
    if (!rows.length) return { rows, empty: true };

    let faceted = rows[0].x !== undefined;

    // How many boxes would have to share one slot, and how many colours the
    // legend would carry. Both decide whether a dodged plot stays legible.
    const groupsIn = key => {
      const m = new Map();
      for (const p of rows) {
        const k = String(p[key]);
        if (!m.has(k)) m.set(k, new Set());
        m.get(k).add(String(p.group));
      }
      return m;
    };
    const groupCount = new Set(rows.map(p => String(p.group))).size;
    const widestSlot = faceted
      ? Math.max(...[...groupsIn('x').values()].map(g => g.size)) : 1;

    // Dodging inside a facet only reads for a few boxes and a short legend.
    // Past either limit the boxes are slivers and the legend is a wall:
    // histology_detailed puts 29 subtypes on the axis with up to six inside
    // one cohort, and site_of_specimen 60 with fourteen. Those plots move to a
    // composite axis instead - one full-width box per cohort-and-group pair,
    // ordered by median and drawn grey, exactly the treatment feature ==
    // histology already gets. Cohorts still never pool, because the cohort
    // stays in the category key. The prefix is dropped wherever the group
    // already names one cohort, which is the usual case for a sub-
    // classification of histology and keeps the ticks short.
    const composite = faceted && !axisOrder
      && (widestSlot > MAX_DODGE || groupCount > MAX_LEGEND
        || rows.every(p => String(p.group) === String(p.x)));
    if (composite) {
      const spans = new Map();          // group -> the cohorts it appears in
      for (const p of rows) {
        const g = String(p.group);
        if (!spans.has(g)) spans.set(g, new Set());
        spans.get(g).add(String(p.x));
      }
      rows = rows.map(p => ({
        ...p,
        cat: spans.get(String(p.group)).size > 1
          ? `${p.x} \u00b7 ${p.group}` : String(p.group),
      }));
    }

    // The composite axis only moves the cohort into the category; the colour
    // dimension is untouched, so a mutation plot keeps its palette and its
    // clickable legend while its boxes go back to full width.
    const axisKey = composite ? 'cat' : faceted ? 'x' : 'group';
    const present = new Set(rows.map(p => String(p[axisKey])));
    const order = axisOrder ? axisOrder.filter(v => present.has(String(v)))
      : orderLevels ? orderByMedian(rows, axisKey, ascending)
        : [...present].sort((a, b) =>
          String(a).localeCompare(String(b), undefined, { numeric: true }));

    // Plotly's boxmode 'group' divides every category slot by the number of box
    // traces, whether or not a trace has a box in that slot. ggplot's dodge
    // divides a slot only by the groups actually in it, so a faithful port has
    // to narrow the split. Two shapes of data made it visible: a plot with no
    // facet, where the group IS the axis and every trace owns one category, so
    // N groups drew N boxes at 1/N width each sitting off its own tick; and
    // pan-cancer by a near-nested feature such as organ_of_origin, where a
    // cohort carries one or two organs but the slot was still cut six ways.
    //
    // Groups that never share a slot can share an offsetgroup, so a greedy
    // colouring of the co-occurrence graph cuts the split down to the widest
    // slot: one colour when nothing co-occurs (full-width, centred boxes), two
    // for organ_of_origin, still six for a feature like histology_detailed2
    // where ALL alone has six subtypes. Per-slot dodging is not expressible.
    const slotGroups = new Map();
    for (const p of rows) {
      const k = String(p[axisKey]);
      if (!slotGroups.has(k)) slotGroups.set(k, new Set());
      slotGroups.get(k).add(String(p.group));
    }
    const conflict = new Map();
    for (const gs of slotGroups.values()) {
      for (const a of gs) {
        if (!conflict.has(a)) conflict.set(a, new Set());
        for (const b of gs) if (a !== b) conflict.get(a).add(b);
      }
    }
    const offsetOf = new Map();
    [...conflict.keys()]
      .sort((a, b) => conflict.get(b).size - conflict.get(a).size || a.localeCompare(b))
      .forEach(g => {
        const taken = new Set([...conflict.get(g)].map(o => offsetOf.get(o)));
        let i = 0;
        while (taken.has(i)) i++;
        offsetOf.set(g, i);
      });

    let levels = groupLevels
      ? groupLevels.filter(l => rows.some(p => p.group === l))
      : [...new Set(rows.map(p => p.group))].sort();
    if (!faceted && !composite) levels = levels.filter(l => order.includes(l));

    // Colour earns its place only when the legend is short enough to read. Past
    // MAX_LEGEND - 29 detailed histologies, 60 specimen sites - the ticks
    // already name every box, so one grey trace carries the lot. Same when the
    // colour dimension holds a single level and encodes nothing.
    // Only where the tick labels already name each box: a composite axis, or an
    // unfaceted plot whose axis IS the group. A dodged facet still needs its
    // legend, however long, because nothing else identifies the boxes.
    const collapse = levels.length > MAX_LEGEND && (composite || !faceted);
    const mono = collapse || levels.length === 1;

    const color = (g, i) => (colors && colors[g]) || FALLBACK[i % FALLBACK.length];
    const nOf = new Map();
    for (const p of rows) nOf.set(p[axisKey], (nOf.get(p[axisKey]) || 0) + 1);

    const traces = (collapse ? ['all'] : levels).map((g, i) => {
      const sel = collapse ? rows : rows.filter(p => p.group === g);
      return {
        type: 'box',
        name: `${g} (n=${sel.length})`,
        legendgroup: g,
        offsetgroup: String(offsetOf.get(String(g)) ?? 0),
        x: sel.map(p => String(p[axisKey])),
        y: sel.map(p => p.value),
        text: sel.map(p => p.hover || p.sample),
        hoverinfo: 'text+y',
        boxpoints: jitter ? 'all' : false,
        jitter: 0.5,
        pointpos: 0,
        marker: { size: 5, color: mono ? '#8c8c8c' : color(g, i),
          line: { width: 0.5, color: '#333' } },
        fillcolor: mono ? '#bdbdbd' : color(g, i),
        line: { color: '#333', width: 1 },
        opacity: 0.85,
      };
    });

    const layout = {
      font: FONT,
      margin: { l: 70, r: 20, t: 20, b: 130 },
      boxmode: 'group',
      showlegend: !mono && (faceted || levels.length > 1),
      legend: { orientation: 'h', y: -0.35, x: 0 },
      xaxis: {
        title: { text: composite && groupLabel ? groupLabel : xlabel },
        type: 'category',
        categoryorder: 'array',
        categoryarray: order.map(String),
        tickvals: order.map(String),
        ticktext: order.map(v => `${v} (n=${nOf.get(v)})`),
        tickangle: -60,
        tickfont: { color: '#d16a0a', size: 11 },
        automargin: true,
      },
      yaxis: { title: { text: ylabel }, zeroline: false, automargin: true },
    };
    Plotly.react(host, traces, layout, CONFIG);
    return { rows, empty: false };
  }

  /** Scatter of y against x with a least-squares line and the correlation stat. */
  function scatterPlot(host, opts) {
    const { points, xlabel, ylabel, method = 'spearman' } = opts;
    const rows = points.filter(p => isFinite(p.x) && isFinite(p.value));
    if (rows.length < 3) return { rows, empty: true, stat: null };

    const xs = rows.map(p => p.x), ys = rows.map(p => p.value);
    const stat = corTest(xs, ys, method);
    const { slope, intercept } = linfit(xs, ys);
    const x0 = Math.min(...xs), x1 = Math.max(...xs);

    const traces = [
      {
        type: 'scatter', mode: 'markers', name: 'samples',
        x: xs, y: ys,
        text: rows.map(p => p.hover || p.sample),
        hoverinfo: 'text+x+y',
        marker: { size: 7, color: 'rgba(0,0,0,0)', line: { color: '#333', width: 1 } },
        showlegend: false,
      },
      {
        type: 'scatter', mode: 'lines', name: 'lm',
        x: [x0, x1], y: [x0 * slope + intercept, x1 * slope + intercept],
        line: { color: '#3366cc', width: 2 },
        hoverinfo: 'skip', showlegend: false,
      },
    ];
    const layout = {
      font: FONT,
      margin: { l: 70, r: 20, t: 20, b: 60 },
      xaxis: { title: { text: xlabel }, automargin: true },
      yaxis: { title: { text: ylabel }, automargin: true },
      annotations: [{
        xref: 'paper', yref: 'paper', x: 0.02, y: 0.98,
        xanchor: 'left', yanchor: 'top', showarrow: false, align: 'left',
        font: { color: 'red', size: 12, family: FONT.family },
        text: `R = ${stat.r.toPrecision(2)} p-value = ${fmtP(stat.p)}` +
          `<br>method: ${stat.method}<br>#samples ${stat.n}`,
      }],
    };
    Plotly.react(host, traces, layout, CONFIG);
    return { rows, empty: false, stat };
  }

  // ---- downloads ------------------------------------------------------------

  const csvCell = v => {
    const s = v == null ? '' : String(v);
    return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
  };

  function downloadCSV(filename, fields, rows) {
    const body = [fields.join(','), ...rows.map(r => r.map(csvCell).join(','))].join('\n');
    const a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([body], { type: 'text/csv' }));
    a.download = filename;
    a.click();
    URL.revokeObjectURL(a.href);
  }

  /** Vector download. ggsave wrote PDF; a browser gives SVG for the same purpose. */
  function downloadPlot(host, filename) {
    return Plotly.downloadImage(host, { format: 'svg', filename, width: 1000, height: 700 });
  }

  global.PCAT = global.PCAT || {};
  Object.assign(global.PCAT, {
    boxPlot, scatterPlot, corTest, linfit, downloadCSV, downloadPlot,
    isMissing, fmtP,
    levels: { MUT_LEVELS, MUT_COLORS, CPN_LEVELS, CPN_COLORS, DRUG_LEVELS },
  });
})(window);
