/* pCAT expression store - one gene at a time, over static files.

   The matrix is a gene-indexed float32 binary split across a few shards. A gene's
   record is at a computable offset, so a lookup is a single HTTP Range request for
   ~1 KB instead of a 50 MB download. Servers that ignore Range send the whole shard;
   the slice is taken client-side and the shard is then cached, so it still works.

   Values are FPKM as exported. log2p() applies the portal's display transform. */
(function (global) {
  'use strict';

  const BASE = 'data/expression';
  const stores = new Map();

  class Store {
    constructor(manifest, genes) {
      this.m = manifest;
      this.genes = genes.genes;
      this.entrez = genes.entrez;
      this.samples = manifest.samples;
      this.index = new Map();
      this.genes.forEach((g, i) => { this.index.set(g, i); });
      this._shard = new Map();   // whole shards, only if Range is unsupported
      this._gene = new Map();    // per-gene records already fetched
    }

    has(gene) { return this.index.has(gene); }

    /** Float32Array of one gene's values, aligned to this.samples. Null if absent. */
    async values(gene) {
      const i = this.index.get(gene);
      if (i === undefined) return null;
      if (!this._gene.has(gene)) this._gene.set(gene, this._read(i));
      return this._gene.get(gene);
    }

    /** Values as {sample: value} pairs, dropping samples the caller does not want. */
    async bySample(gene, keep) {
      const v = await this.values(gene);
      if (!v) return null;
      const out = new Map();
      this.samples.forEach((s, i) => {
        if (!keep || keep.has(s)) out.set(s, v[i]);
      });
      return out;
    }

    async _read(i) {
      const { genes_per_shard: gps, row_bytes: rb, shards } = this.m;
      const shard = shards[Math.floor(i / gps)];
      const start = (i % gps) * rb;

      if (this._shard.has(shard.file)) {
        const buf = await this._shard.get(shard.file);
        return new Float32Array(buf, start, rb / 4);
      }
      const url = `${BASE}/${shard.file}`;
      const r = await fetch(url, { headers: { Range: `bytes=${start}-${start + rb - 1}` } });
      if (!r.ok) throw new Error(`${shard.file}: ${r.status}`);
      const buf = await r.arrayBuffer();
      if (buf.byteLength === rb) return new Float32Array(buf);
      // Range ignored: keep the shard so the next gene is free.
      if (buf.byteLength !== shard.bytes) {
        throw new Error(`${shard.file}: expected ${rb} or ${shard.bytes} bytes, got ${buf.byteLength}`);
      }
      this._shard.set(shard.file, Promise.resolve(buf));
      return new Float32Array(buf, start, rb / 4);
    }
  }

  /** Load a dataset's manifest and gene list once. Currently only 'pptc'. */
  function loadExpression(db) {
    db = db || 'pptc';
    if (!stores.has(db)) {
      stores.set(db, Promise.all([
        fetch(`${BASE}/${db}.json`).then(r => {
          if (!r.ok) throw new Error(`${db}.json: ${r.status}`);
          return r.json();
        }),
        fetch(`${BASE}/${db}_genes.json`).then(r => {
          if (!r.ok) throw new Error(`${db}_genes.json: ${r.status}`);
          return r.json();
        }),
      ]).then(([m, g]) => new Store(m, g)));
    }
    return stores.get(db);
  }

  /** The portal's display transform. Pseudocount is 0.1, not 1. */
  const log2p = x => Math.log2(x + 0.1);

  global.PCAT = global.PCAT || {};
  global.PCAT.loadExpression = loadExpression;
  global.PCAT.log2p = log2p;
})(window);
