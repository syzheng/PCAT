/* Portal page (analysis.html).

   The entry field at the top holds one gene symbol and hands it to the four
   single-gene modules as ?gene=, which each of them reads and pre-selects. The
   symbol is not validated here: loading the 51,968-name gene list just to check
   it would cost more than the check is worth, and every module already marks an
   unknown symbol in its own gene box. */
(function () {
  PCAT.chrome();

  const input = document.getElementById('portal-gene');
  const go = document.getElementById('portal-go');
  const uses = document.getElementById('portal-uses');
  const links = [...document.querySelectorAll('[data-gene-link]')];
  // Continue lands on the first single-gene module, the one the original portal
  // listed first as well.
  const first = links[0].getAttribute('href').split('?')[0];

  const gene = () => input.value.trim();

  function sync() {
    const g = gene();
    for (const a of links) {
      const base = a.getAttribute('href').split('?')[0];
      a.setAttribute('href', g ? `${base}?gene=${encodeURIComponent(g)}` : base);
    }
    uses.textContent = g ? `Uses ${g}` : 'Uses the gene above';
  }

  function open() {
    const g = gene();
    location.href = g ? `${first}?gene=${encodeURIComponent(g)}` : first;
  }

  input.addEventListener('input', sync);
  input.addEventListener('keydown', e => { if (e.key === 'Enter') open(); });
  go.addEventListener('click', open);
  sync();
})();
