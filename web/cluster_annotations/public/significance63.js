'use strict';

// Keep only display options, scoped to the active page. No samples or query strings are stored.
window.significance63 = (() => {
  const settings = new Map();
  return function (host, draw, {
    hasP = true,
    hasQ = true,
    qLabel = 'BH q',
    context = ''
  } = {}) {
    if (!hasP && !hasQ) throw Error('A volcano plot needs P or q values.');
    host.classList.add('significance63');
    host.innerHTML = '<label>Color by <select aria-label="Color by"></select></label>' + '<label>Cutoff <input aria-label="Cutoff" type="number" step="any" min="0" max="1" value="0.05" required></label>' + '<span role="alert" hidden>Enter a cutoff above 0 and at most 1.</span>';
    const select = host.querySelector('select'),
      input = host.querySelector('input'),
      error = host.querySelector('span');
    if (hasP) select.add(new Option('Raw P', 'p'));
    if (hasQ) select.add(new Option(qLabel, 'q'));
    select.disabled = select.options.length === 1;
    const prior = settings.get(context);
    if (prior && Array.from(select.options).some(option => option.value === prior.metric)) {
      select.value = prior.metric;
      input.value = prior.cutoff;
    }
    const state = {};
    function apply() {
      const metric = select.value,
        cutoff = input.valueAsNumber;
      const valid = Number.isFinite(cutoff) && cutoff > 0 && cutoff <= 1;
      error.hidden = valid;
      input.setAttribute('aria-invalid', String(!valid));
      if (!valid || metric === state.value?.metric && cutoff === state.value.cutoff) return;
      const label = metric === 'p' ? 'Raw P' : qLabel;
      state.value = {
        metric,
        cutoff,
        label,
        rule: label + ' < ' + cutoff,
        suffix: metric + '_' + cutoff,
        passes(p, q) {
          const x = metric === 'p' ? p : q;
          return Number.isFinite(x) && x >= 0 && x < cutoff;
        }
      };
      if (context && host.isConnected) settings.set(context, {
        metric,
        cutoff
      });
      draw(state.value);
    }
    let pending;
    function commit() {
      clearTimeout(pending);
      if (host.isConnected) apply();
    }
    input.oninput = () => {
      clearTimeout(pending);
      pending = setTimeout(commit, 180);
    };
    select.onchange = () => {
      if (!(input.valueAsNumber > 0 && input.valueAsNumber <= 1)) input.value = state.value.cutoff;
      commit();
    };
    input.onchange = commit;
    input.onkeydown = ev => {
      if (ev.key === 'Enter') {
        ev.preventDefault();
        commit();
      }
      if (ev.key === 'Escape') {
        input.value = state.value.cutoff;
        commit();
      }
    };
    apply();
    return state;
  };
})();
