/* pCAT static portal - shared helpers.
   Replaces the Shiny/DataTables runtime with plain JS over exported JSON. */
(function (global) {
  'use strict';

  const cache = new Map();

  /** Fetch an exported table file once. Not every export is a {fields, rows}
      table - cpn.json is a sparse store - so the raw JSON is available too. */
  async function loadJSON(name) {
    if (!cache.has(name)) {
      cache.set(name, fetch(`data/${name}.json`).then(r => {
        if (!r.ok) throw new Error(`${name}.json: ${r.status}`);
        return r.json();
      }));
    }
    return cache.get(name);
  }

  const tables = new Map();

  /** Fetch an exported {fields, rows} table and wrap it for lookup. */
  async function loadTable(name) {
    if (!tables.has(name)) {
      tables.set(name, loadJSON(name).then(t => new Table(t.fields, t.rows, t.note)));
    }
    return tables.get(name);
  }

  class Table {
    constructor(fields, rows, note) {
      this.fields = fields;
      this.rows = rows;
      this.note = note || '';
      this._idx = new Map();
      this.col = {};
      fields.forEach((f, i) => { this.col[f] = i; });
    }
    get(row, field) { return row[this.col[field]]; }
    /** Rows grouped by a field value, built once per field. */
    by(field) {
      if (!this._idx.has(field)) {
        const i = this.col[field], m = new Map();
        for (const r of this.rows) {
          const k = r[i];
          if (!m.has(k)) m.set(k, []);
          m.get(k).push(r);
        }
        this._idx.set(field, m);
      }
      return this._idx.get(field);
    }
    lookup(field, value) { return this.by(field).get(value) || []; }
    /** Distinct non-empty values of a field, sorted. */
    values(field) {
      return [...new Set(this.rows.map(r => r[this.col[field]]))]
        .filter(v => v !== '' && v != null && v !== 'NA')
        .sort((a, b) => String(a).localeCompare(String(b), undefined, { numeric: true }));
    }
    /** One object per row, for convenient rendering. */
    obj(row) {
      const o = {};
      this.fields.forEach((f, i) => { o[f] = row[i]; });
      return o;
    }
  }

  const esc = s => String(s ?? '').replace(/[&<>"']/g,
    c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));

  /** Sortable, searchable, paginated table. columns: [{key,label,render?,sortNumeric?}] */
  function renderTable(host, columns, rows, opts) {
    opts = opts || {};
    const state = { page: 0, len: opts.pageLength || 10, q: '', sort: -1, dir: 1 };
    host.innerHTML = '';
    host.classList.add('pcat-table');

    const controls = document.createElement('div');
    controls.className = 'd-flex justify-content-between align-items-center mb-2 flex-wrap';
    controls.innerHTML =
      `<label class="mb-0 mr-2">Show
         <select class="pcat-len">${[10, 20, 30, 50].map(n =>
        `<option${n === state.len ? ' selected' : ''}>${n}</option>`).join('')}</select>
         entries</label>
       <label class="mb-0">Search:
         <input type="search" class="pcat-q" autocomplete="off"></label>`;
    const wrap = document.createElement('div');
    wrap.className = 'table-responsive';
    const tbl = document.createElement('table');
    tbl.className = 'table table-sm table-hover pcat-grid';
    wrap.appendChild(tbl);
    const foot = document.createElement('div');
    foot.className = 'd-flex justify-content-between align-items-center mt-2 flex-wrap';
    host.append(controls, wrap, foot);

    const cellText = (r, c) => {
      const v = r[c.key];
      return c.text ? c.text(r) : (v ?? '');
    };

    function view() {
      let out = rows;
      if (state.q) {
        const q = state.q.toLowerCase();
        out = out.filter(r => columns.some(c =>
          String(cellText(r, c)).toLowerCase().includes(q)));
      }
      if (state.sort >= 0) {
        const c = columns[state.sort];
        out = out.slice().sort((a, b) => {
          const x = cellText(a, c), y = cellText(b, c);
          const nx = parseFloat(x), ny = parseFloat(y);
          const both = !isNaN(nx) && !isNaN(ny) && String(x).trim() !== '' && String(y).trim() !== '';
          const cmp = both ? nx - ny : String(x).localeCompare(String(y), undefined, { numeric: true });
          return cmp * state.dir;
        });
      }
      return out;
    }

    function draw() {
      const v = view();
      const start = state.page * state.len;
      const page = v.slice(start, start + state.len);
      tbl.innerHTML =
        `<thead><tr>${columns.map((c, i) =>
          `<th data-i="${i}" class="pcat-th${state.sort === i ? ' sorted' : ''}">${esc(c.label)}` +
          `<span class="pcat-arrow">${state.sort === i ? (state.dir > 0 ? '▲' : '▼') : '⇅'}</span></th>`
        ).join('')}</tr></thead>` +
        `<tbody>${page.map(r => `<tr>${columns.map(c =>
          `<td>${c.render ? c.render(r) : esc(r[c.key])}</td>`).join('')}</tr>`).join('')}</tbody>`;
      if (!v.length) {
        tbl.innerHTML += `<tbody><tr><td colspan="${columns.length}" class="text-center text-muted py-3">No matching records</td></tr></tbody>`;
      }
      const pages = Math.max(1, Math.ceil(v.length / state.len));
      foot.innerHTML =
        `<div class="text-muted small">Showing ${v.length ? start + 1 : 0} to ${Math.min(start + state.len, v.length)} of ${v.length} entries` +
        `${v.length !== rows.length ? ` (filtered from ${rows.length})` : ''}</div>` +
        `<div class="pcat-pager">
           <button class="btn btn-sm btn-light" data-p="prev"${state.page === 0 ? ' disabled' : ''}>Previous</button>
           <span class="mx-2 small">Page ${state.page + 1} of ${pages}</span>
           <button class="btn btn-sm btn-light" data-p="next"${state.page >= pages - 1 ? ' disabled' : ''}>Next</button>
         </div>`;
      tbl.querySelectorAll('.pcat-th').forEach(th => th.onclick = () => {
        const i = +th.dataset.i;
        if (state.sort === i) state.dir = -state.dir; else { state.sort = i; state.dir = 1; }
        state.page = 0; draw();
      });
      foot.querySelectorAll('[data-p]').forEach(b => b.onclick = () => {
        state.page += b.dataset.p === 'next' ? 1 : -1; draw();
      });
    }

    controls.querySelector('.pcat-len').onchange = e => {
      state.len = +e.target.value; state.page = 0; draw();
    };
    let t;
    controls.querySelector('.pcat-q').oninput = e => {
      clearTimeout(t);
      t = setTimeout(() => { state.q = e.target.value.trim(); state.page = 0; draw(); }, 150);
    };
    draw();
    return { redraw: draw };
  }

  /** Vertical "features / values" table, as used on the model detail page. */
  function renderDetail(host, pairs) {
    host.innerHTML = `<table class="table table-sm pcat-grid pcat-detail"><tbody>${
      pairs.map(([k, v]) =>
        `<tr><th class="pcat-feature">${esc(k)}</th><td>${esc(v === '' || v == null ? 'NA' : v)}</td></tr>`
      ).join('')}</tbody></table>`;
  }

  function message(host, text, kind) {
    host.innerHTML = `<div class="pcat-msg ${kind || 'info'}">${esc(text)}</div>`;
  }

  const param = k => new URLSearchParams(location.search).get(k);

  /* Type-ahead over a large list, validating against it as the user types.
     Replaces the Shiny selectizeInput(server=TRUE) picker. A plain <select> is
     unusable at 13,916 genes. */
  function autocomplete(input, opts) {
    opts = opts || {};
    let items = [], upper = [], onPick = opts.onPick || (() => {});
    // onCommit fires on Enter or blur whatever the value, so a caller can clear
    // stale results when the typed text is not a real entry.
    const onCommit = opts.onCommit || (() => {});
    const max = opts.max || 50;

    const menu = document.createElement('div');
    menu.className = 'pcat-ac-menu';
    menu.hidden = true;
    const note = document.createElement('div');
    note.className = 'pcat-ac-note';
    input.insertAdjacentElement('afterend', menu);
    menu.insertAdjacentElement('afterend', note);
    let active = -1, shown = [];

    const matches = q => {
      if (!q) return [];
      const u = q.toUpperCase();
      const pre = [], sub = [];
      for (let i = 0; i < items.length; i++) {
        const t = upper[i];
        if (t.startsWith(u)) pre.push(items[i]);
        else if (t.includes(u)) sub.push(items[i]);
        if (pre.length >= max) break;
      }
      return pre.concat(sub).slice(0, max);
    };

    const isValid = () => upper.includes(input.value.trim().toUpperCase());

    function status() {
      const v = input.value.trim();
      input.classList.toggle('is-valid', !!v && isValid());
      input.classList.toggle('is-invalid', !!v && !isValid());
      // While the menu is open it already shows the candidates, so the
      // "not found" line would only sit behind it.
      const suppress = !menu.hidden;
      note.textContent = !v ? (opts.hint || '')
        : isValid() || suppress ? '' : `"${v}" is not in this dataset`;
      note.className = 'pcat-ac-note' + (v && !isValid() && !suppress ? ' invalid' : '');
    }

    function close() { menu.hidden = true; active = -1; status(); }

    function open(q) {
      shown = matches(q);
      if (!shown.length) { close(); return; }
      menu.innerHTML = shown.map((s, i) =>
        `<div class="pcat-ac-item${i === active ? ' active' : ''}" data-i="${i}">${esc(s)}</div>`
      ).join('') + (shown.length >= max
        ? `<div class="pcat-ac-more">showing first ${max} matches, keep typing</div>` : '');
      menu.hidden = false;
      menu.querySelectorAll('.pcat-ac-item').forEach(d => {
        d.onmousedown = e => { e.preventDefault(); choose(+d.dataset.i); };
      });
    }

    function choose(i) {
      if (i < 0 || i >= shown.length) return;
      input.value = shown[i];
      close(); status(); onPick(input.value);
    }

    input.autocomplete = 'off';
    input.addEventListener('input', () => { open(input.value.trim()); status(); });
    input.addEventListener('focus', () => { if (input.value.trim()) open(input.value.trim()); });
    input.addEventListener('blur', () => setTimeout(() => { close(); onCommit(); }, 120));
    input.addEventListener('keydown', e => {
      if (menu.hidden && e.key !== 'Enter') return;
      if (e.key === 'ArrowDown' || e.key === 'ArrowUp') {
        e.preventDefault();
        active += e.key === 'ArrowDown' ? 1 : -1;
        active = Math.max(0, Math.min(shown.length - 1, active));
        open(input.value.trim());
      } else if (e.key === 'Enter') {
        e.preventDefault();
        if (active >= 0) choose(active);
        else { close(); if (isValid()) onPick(input.value.trim()); else onCommit(); }
      } else if (e.key === 'Escape') close();
    });

    return {
      setItems(list, hint) {
        items = list; upper = list.map(s => s.toUpperCase());
        opts.hint = hint || ''; input.value = ''; close(); status();
      },
      value: () => (isValid() ? input.value.trim() : ''),
      /** Fill the picker programmatically, as the "Example" links do. */
      set(v) { input.value = v; close(); status(); return isValid(); },
      isValid
    };
  }

  /** Site chrome, matching the original navbar markup. */
  function navbar() {
    return `
<nav class="navbar navbar-expand-lg navbar-dark" style="background-color:#d16a0a;padding:0.5rem 1rem 0 1rem;">
  <a href="index.html" class="navbar-brand text-center" style="margin-right:0.8rem">
    <img src="assets/img/favicon.png" alt="GCCRI Logo" class="logo"></a>
  <div class="mr-auto d-block">
    <a href="index.html" style="text-decoration:none;font-size:1.5rem"><span class="nav-title-font">
      <span class="title-special">P</span>DX for <span class="title-special">C</span>hildhood c
      <span class="title-special">A</span>ncer <span class="title-special">T</span>herapeutics</span></a>
  </div>
  <button class="navbar-toggler" type="button" id="pcat-nav-toggle"
    aria-controls="collapsibleNavbar" aria-expanded="false" aria-label="Toggle navigation">
    <span class="navbar-toggler-icon"></span>
  </button>
  <div class="collapse navbar-collapse" id="collapsibleNavbar">
    <ol class="menu navbar-nav ml-auto">
      <a href="analysis.html"><li class="menu-item text-center"><div>
        <i class="far fa-chart-bar"></i><span>Portal</span></div></li></a>
      <a href="documentation.html"><li class="menu-item text-center"><div>
        <i class="fas fa-file-alt"></i><span>Documentation</span></div></li></a>
    </ol>
  </div>
</nav>`;
  }

  function footer() {
    return `<div class="container copyright py-4 text-center text-white">
      <span style="font-family:'Times New Roman',Times,serif;font-size:1.1rem;">
      Copyright &copy; ZhengLab, UT Health, San Antonio. 2020</span></div>`;
  }

  function chrome() {
    const top = document.getElementById('pcat-navbar');
    if (top) top.innerHTML = navbar();
    const bot = document.getElementById('pcat-footer');
    if (bot) bot.innerHTML = footer();
    // Below Bootstrap's lg breakpoint the nav links collapse behind the hamburger.
    // Bootstrap's own collapse plugin needs jQuery, which this site does not load,
    // so toggle the class directly.
    const tog = document.getElementById('pcat-nav-toggle');
    const menu = document.getElementById('collapsibleNavbar');
    if (tog && menu) {
      tog.addEventListener('click', function () {
        const open = menu.classList.toggle('show');
        tog.setAttribute('aria-expanded', open ? 'true' : 'false');
      });
    }
  }

  global.PCAT = { loadTable, loadJSON, renderTable, renderDetail, message, param, chrome, esc, autocomplete };
})(window);
