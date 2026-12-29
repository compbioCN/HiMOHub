'use strict';

(() => {
  // All controls use the same group field and the same project embedding.
  window.mapLayers58 = (form, fields) => {
    const u = form.elements;
    const group = u.group;
    const layers = [['lineage', 'Atlas cell types'], ['subtype', 'Atlas subtypes'], ['local', 'Project cell types']];
    const panel = document.createElement('div');
    panel.className = 'layer58';
    panel.setAttribute('role', 'group');
    panel.setAttribute('aria-label', 'UMAP annotation');
    const buttons = new Map();
    for (const [key, title] of layers) {
      const b = document.createElement('button');
      b.type = 'button';
      b.textContent = title + ' (' + fields[key].length + ')';
      b.dataset.layer = key;
      b.onclick = () => {
        group.value = key;
        group.dispatchEvent(new Event('change', {
          bubbles: true
        }));
      };
      panel.append(b);
      buttons.set(key, b);
    }
    const extra = document.createElement('select');
    extra.setAttribute('aria-label', 'Other annotations');
    extra.append(new Option('Other annotations', ''));
    const counts = new Map();
    for (const item of group.options) {
      if (!buttons.has(item.value)) counts.set(item.text, (counts.get(item.text) || 0) + 1);
    }
    for (const item of group.options) if (!buttons.has(item.value)) {
      const option = item.cloneNode(true);
      if (counts.get(item.text) > 1) {
        option.text += item.value.startsWith('r_') || item.value.endsWith('46') ? ' (clinical)' : ' (atlas)';
        item.text = option.text;
      }
      extra.append(option);
    }
    extra.onchange = () => {
      if (!extra.value) return;
      group.value = extra.value;
      u.gene.value = '';
      u.program.value = '';
      group.dispatchEvent(new Event('change', {
        bubbles: true
      }));
    };
    extra.options[0].disabled = true;
    panel.append(extra);
    group.closest('label').hidden = true;
    form.before(panel);
    // The legend is redrawn when the annotation or the expression overlay changes.
    const plot = document.getElementById('plot'),
      grid = document.getElementById('grid');
    const local = () => buttons.get('local').getAttribute('aria-pressed') === 'true';
    plot.addEventListener('click', event => {
      const button = event.target.closest('.mapkey button[data-i][aria-pressed="true"]');
      if (!button || !local()) return;
      const label = fields.local[+button.dataset.i]?.label;
      if (!label) return;
      grid.dataset.pickedCluster = label;
      const select = grid.querySelector('.cluster-composition58 select');
      if (select && select.value !== label) {
        select.value = label;
        select.dispatchEvent(new Event('change'));
      }
    });
    grid.addEventListener('change', event => {
      if (!event.target.matches('.cluster-composition58 select')) return;
      grid.dataset.pickedCluster = event.target.value;
      if (!local()) return;
      const i = fields.local.findIndex(r => r.label === event.target.value);
      plot.querySelector('.mapkey button[data-i="' + i + '"][aria-pressed="false"]')?.click();
    });
    return query => {
      for (const [key, button] of buttons) button.setAttribute('aria-pressed', String(key === query.group));
      extra.value = buttons.has(query.group) ? '' : query.group;
    };
  };
})();
