'use strict';

(() => {
  const header = document.querySelector('#hub58');
  const menu = header.querySelector('#links');
  const switcher = header.querySelector('#hamburger');
  const path = location.pathname.replace(/\/$/, '') || '/';
  const atlas = '/classic#atlas',
    programs = '/classic#landscape';
  const sections = {
    [atlas]: [[atlas, 'Integrated UMAP'], [atlas + '?tab=types', 'Cell types'], [atlas + '?tab=subtypes', 'Cell subtypes'], [atlas + '?tab=markers', 'Markers'], [atlas + '?tab=composition', 'Composition'], ['/classic#gene', 'Donor comparisons'], ['/atlas-clusters', 'Cluster chart']],
    [programs]: [[programs, 'Program landscape'], ['/program-compare', 'Compare programs'], ['/classic#states', 'Program families'], ['/classic#states?tab=family_genes', 'Gene sets'], ['/classic#states?tab=family_scores', 'Cell specificity'], ['/classic#findings', 'Cross-disease activity'], ['/classic#networks', 'Program coordination'], ['/classic#omics', 'Multi-omic evidence'], ['/replication', 'Program evidence']],
    '/datasets': [['/datasets', 'Dataset browser'], ['/datasets?access=sc', 'Atlas projects'], ['/classic#assays', 'Molecular datasets'], ['/classic#datasets', 'Study registry']],
    '/diseases': [['/diseases', 'Disease directory'], ['/classic#disease', 'Disease explorer']],
    '/gene': [['/gene', 'Gene exploration'], ['/classic#expression', 'Expression browser'], ['/classic#evidence', 'Molecular evidence']],
    '/analysis': [['/analysis', 'Study analyses'], ['/comparisons', 'Group comparisons'], ['/tools', 'Molecular assays'], ['/classic#analysis', 'Study results'], ['/classic#tx', 'Treatment explorer'], ['/classic#bio', 'Biomarkers'], ['/validation28', 'Validation'], ['/evidence', 'Study coverage']],
    '/spatial': [['/spatial', 'Spatial RNA'], ['/spatial-protein', 'Spatial protein'], ['/classic#spatial', 'Spatial explorer']],
    '/downloads': [['/downloads', 'Data downloads'], ['/classic#tables', 'Source data'], ['/agent#data', 'Result tables'], ['/classic#download', 'Data tables & API'], ['/documentation#api', 'API documentation']],
    '/statistics': [['/statistics', 'Statistics'], ['/classic#stats', 'Study statistics']],
    '/documentation': [['/documentation', 'Documentation'], ['/documentation#api', 'Read-only API'], ['/classic#docs', 'Analysis guide']],
    '/research': [['/research', 'Research assistant'], ['/agent#query', 'Evidence query'], ['/agent#plot', 'Study plots'], ['/agent#data', 'Source data'], ['/classic#agent', 'Query tools']]
  };
  const modern = {
    '/study': '/datasets',
    '/assay': '/datasets',
    '/compare': '/datasets',
    '/mapping': '/workspace',
    '/survival': '/gene',
    '/program-compare': programs,
    '/replication': programs,
    '/validation28': '/analysis',
    '/agent': '/research',
    '/atlas-clusters': atlas
  };
  const routes = new Map();
  for (const [parent, items] of Object.entries(sections)) {
    for (const [link] of items) if (!routes.has(link)) routes.set(link, parent);
  }
  function close() {
    switcher.setAttribute('aria-expanded', 'false');
    menu.classList.remove('open');
  }
  function active(parent) {
    header.querySelectorAll('#links a,#open37').forEach(a => {
      const on = a.id === 'open37' ? parent === '/research' : a.getAttribute('href') === parent;
      if (on) a.setAttribute('aria-current', 'page');else a.removeAttribute('aria-current');
    });
  }
  function tabs(parent, key) {
    const box = document.createElement('nav');
    box.className = 'tabs58';
    box.setAttribute('aria-label', 'Section');
    for (const [url, name] of sections[parent] || []) {
      const a = document.createElement('a');
      a.href = url;
      a.textContent = name;
      if (url === key) a.setAttribute('aria-current', 'page');
      box.append(a);
    }
    return box;
  }
  function classic(id, par) {
    close();
    const root = '/classic#' + id,
      target = root + '?tab=' + par.get('tab');
    const key = routes.has(target) ? target : root,
      parent = routes.get(key) || '/';
    active(parent);
    const title = document.getElementById('title');
    title.querySelector('.tabs58')?.remove();
    if (sections[parent]) title.append(tabs(parent, key));
    document.body.dataset.section = id;
    document.title = (title.querySelector('h1')?.textContent || 'Atlas') + ' | HiMOHub';
  }
  function current() {
    const parent = modern[path] || routes.get(path) || path;
    active(parent);
    if (path === '/agent' && location.hash === '#data') active('/downloads');
    if (path === '/datasets' && location.search === '?access=sc') return path + location.search;
    return path === '/documentation' && location.hash === '#api' ? path + location.hash : path;
  }
  // Render next to the existing page title. Leave the study-specific tools untouched.
  function section(name) {
    const key = current();
    const parent = modern[path] || routes.get(path) || path;
    return sections[parent] ? tabs(parent, key).outerHTML : '';
  }
  window.hub58 = {
    classic,
    section
  };
  function init() {
    switcher.onclick = () => {
      const on = menu.classList.toggle('open');
      switcher.setAttribute('aria-expanded', String(on));
    };
    header.addEventListener('click', ev => {
      if (ev.target.closest('a,#open37')) close();
    });
    document.addEventListener('keydown', ev => {
      if (ev.key === 'Escape' && menu.classList.contains('open')) {
        close();
        switcher.focus();
      }
    });
    document.addEventListener('click', ev => {
      if (!header.contains(ev.target)) close();
    });
    matchMedia('(max-width: 1120px)').addEventListener('change', close);
    if (path === '/classic') return;
    current();
    if (['/validation28', '/atlas-clusters', '/agent'].includes(path)) {
      document.body.classList.add('standalone58');
      if (path !== '/agent') header.insertAdjacentHTML('afterend', '<div class="sub58">' + section() + '</div>');
    }
    window.addEventListener('hashchange', () => {
      const key = current();
      if (path === '/documentation') document.querySelectorAll('.tabs58 a').forEach(a => {
        if (a.getAttribute('href') === key) a.setAttribute('aria-current', 'page');else a.removeAttribute('aria-current');
      });
    });
  }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', init);else init();
})();
