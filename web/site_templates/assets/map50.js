// The catalogue renders the home page after loading study metadata.
(() => {
  const view = document.getElementById('view');
  if (!view || location.pathname !== '/') return;
  function setup(grid) {
    if (grid.classList.contains('map50')) return;
    const map = grid.querySelector('.anatomy');
    const pins = [...map.querySelectorAll('.pin[data-org]')];
    const cards = [...grid.querySelectorAll('.sysgrid article[data-org]')];
    const label = document.createElement('span');
    label.className = 'map50-label';
    label.setAttribute('aria-hidden', 'true');
    label.hidden = true;
    map.append(label);
    grid.classList.add('map50');
    map.setAttribute('role', 'group');
    map.setAttribute('aria-label', 'Browse diseases by body system');

    // Keep the label in the clear spaces between rows of anatomical landmarks.
    // Positions refer to the original illustration, independent of its scale.
    for (const pin of pins) {
      const y = parseFloat(pin.style.top);
      pin.dataset.labelTop = (y < 16 ? 0 : y < 48 ? 28 : y < 70 ? 67 : 75) + '%';
      pin.dataset.system = pin.title;
      pin.removeAttribute('title');
    }
    let selected;
    function highlight(node) {
      const key = node?.dataset.org;
      if (selected === key) return;
      selected = key;
      for (const item of [...pins, ...cards]) {
        item.toggleAttribute('data-highlight50', item.dataset.org === key);
      }
      const pin = pins.find(item => item.dataset.org === key);
      label.hidden = !pin;
      if (pin) {
        label.textContent = pin.dataset.system;
        label.style.top = pin.dataset.labelTop;
      }
    }

    // Keep every original link usable on the first tap. Tapping the icon or
    // blank area in a card also previews its location without navigation.
    const itemFor = node => grid.contains(node) ? node.closest('[data-org]') : null;
    for (const item of [...pins, ...cards]) {
      item.addEventListener('pointerenter', event => {
        if (event.pointerType !== 'touch') highlight(item);
      });
      item.addEventListener('pointerleave', event => {
        if (event.pointerType !== 'touch') highlight(itemFor(document.activeElement));
      });
      item.addEventListener('focusin', () => highlight(item));
      item.addEventListener('focusout', event => highlight(itemFor(event.relatedTarget)));
      item.addEventListener('click', () => highlight(item));
    }
    document.addEventListener('pointerdown', event => highlight(itemFor(event.target)));
    document.addEventListener('keydown', event => {
      if (event.key === 'Escape') highlight(null);
    });
  }
  const ready = () => {
    const grid = view.querySelector('.homegrid');
    if (grid) setup(grid);
    return !!grid;
  };
  if (!ready()) {
    const observer = new MutationObserver(() => {
      if (ready()) observer.disconnect();
    });
    observer.observe(view, {
      childList: true
    });
  }
})();
