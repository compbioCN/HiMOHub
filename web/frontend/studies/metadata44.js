/* The caller loads /api/metadata44?idx=… into window.data44 before rendering. */
(() => {
  "use strict";

  const esc = value => String(value ?? "").replace(/[<>&"']/g, c => ({
    "<": "&lt;",
    ">": "&gt;",
    "&": "&amp;",
    '"': "&quot;",
    "'": "&#39;"
  })[c]);
  const fmt = x => typeof x === "number" ? x.toLocaleString("en-US") : esc(x);
  const link = (url, label) => /^https:\/\//i.test(url || "") ? '<a href="' + esc(url) + '" target="_blank" rel="noopener noreferrer">' + esc(label) + '</a>' : "";
  const field = (label, text) => '<div><dt>' + esc(label) + '</dt><dd>' + text + '</dd></div>';
  const article = p => {
    const title = p.title ? '<span class="ref-title44">' + esc(p.title) + '</span>' : "";
    const cite = [p.journal, p.year].filter(Boolean).map(esc).join(" · ");
    const links = [p.doi && link("https://doi.org/" + p.doi, "DOI " + p.doi), p.pmid && link("https://pubmed.ncbi.nlm.nih.gov/" + p.pmid + "/", "PMID " + p.pmid), p.pmcid && link("https://pmc.ncbi.nlm.nih.gov/articles/" + p.pmcid + "/", "Full text")];
    return '<div class="publication44">' + title + '<div class="sources44">' + [cite, ...links].filter(Boolean).join(" ") + '</div></div>';
  };
  window.meta44 = t => {
    const d = window.data44?.[t?.idx];
    if (!d) return "";
    const study = [];
    if (d.summary && d.summary !== d.title) study.push('<p class="description44">' + esc(d.summary) + '</p>');
    if (d.design && d.design !== d.summary) study.push('<p class="design44"><strong>Design</strong> ' + esc(d.design) + '</p>');
    const counts = d.counts.map(([k, v]) => field(k === "Donor IDs in atlas" ? "Study donor codes" : k, fmt(v))).join("");
    const references = d.papers.length ? article(d.papers[0]) + (d.papers.length > 1 ? '<details><summary>' + (d.papers.length - 1) + (d.papers.length > 2 ? " more publications" : " more publication") + '</summary>' + d.papers.slice(1).map(article).join("") + '</details>' : "") : link(d.search, "Search PubMed");
    const more = [];
    if (d.platform) more.push(field("Platform", esc(d.platform)));
    if (d.tissue) more.push(field("Tissue", esc(d.tissue)));
    if (d.matrices.length) more.push(field("Matrix columns", d.matrices.map(([name, n, unit]) => '<div>' + esc(name) + ' · ' + fmt(n) + ' ' + esc(unit) + '</div>').join("")));
    const links = d.sources.map(([name, url]) => link(url, name)).filter(Boolean).join(" ");
    if (/^\/(study|assay|spatial)\/?$/.test(location.pathname)) {
      const compact = [],
        breakdown = [];
      const aliases = {
        'Sample IDs in atlas': 'Atlas samples',
        'Donor IDs in atlas': 'Study donor codes'
      };
      for (const [k, n] of d.counts) {
        const specimen = /· specimens$/i.test(k);
        (specimen ? breakdown : compact).push(field(aliases[k] || k, fmt(n)));
      }
      if (breakdown.length) study.unshift('<dl class="counts44">' + breakdown.join('') + '</dl>');
      const paper = d.papers[0];
      const cite = paper ? [paper.journal, paper.year].filter(Boolean).map(esc).join(' · ') : '';
      const pubLabel = paper?.same_title ? 'Same title in PubMed' : 'Publications';
      const pubs = !paper ? link(d.search, 'Search PubMed') : '<details><summary>' + pubLabel + ' (' + d.papers.length + ')' + (cite ? ' · ' + cite : '') + '</summary>' + d.papers.map(article).join('') + '</details>';
      return '<section class="metadata44 compact68" aria-label="Study information"><div class="study44">' + '<div class="title44">' + esc(d.title) + '</div>' + (compact.length ? '<dl class="counts44">' + compact.join('') + '</dl>' : '') + (d.note ? '<p class="note44">' + esc(d.note) + '</p>' : '') + (study.length ? '<details class="design47"><summary>Study design</summary>' + study.join('') + '</details>' : '') + '</div><div class="records44">' + (links ? '<div class="sources44">' + links + '</div>' : '') + pubs + (more.length ? '<details><summary>Dataset details</summary><dl>' + more.join('') + '</dl></details>' : '') + '<div class="links68"></div></div></section>';
    }
    return '<section class="metadata44" aria-label="Study information"><div class="study44">' + '<div class="title44">' + esc(d.title) + '</div>' + (study.length ? '<details class="design47"><summary>Study design</summary>' + study.join("") + '</details>' : '') + (counts ? '<dl class="counts44">' + counts + '</dl>' : '') + (d.note ? '<p class="note44">' + esc(d.note) + '</p>' : '') + '</div><dl class="records44">' + field("Source data", '<div class="sources44">' + links + '</div>') + field(d.papers[0]?.same_title ? "Same title in PubMed" : d.papers.length > 1 ? "Publications" : "Publication", references) + (more.length ? '<div><details><summary>Dataset details</summary><dl>' + more.join("") + '</dl></details></div>' : "") + '</dl></section>';
  };
})();
