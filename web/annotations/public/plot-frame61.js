/* Use plot coordinates, so the same strokes go into SVG and bitmap exports. */
'use strict';

(() => {
  const ink = '#23354d',
    weight = 1.15,
    edge = .8,
    alpha = .76;
  const valid = (x, y, w, h) => [x, y, w, h].every(Number.isFinite) && w !== 0 && h !== 0;
  const svg = (x, y, w, h) => {
    if (!valid(x, y, w, h)) return '';
    return '<rect class="plot-frame61" aria-hidden="true" x="' + Math.min(x, x + w) + '" y="' + Math.min(y, y + h) + '" width="' + Math.abs(w) + '" height="' + Math.abs(h) + '" fill="none" stroke="' + ink + '" stroke-width="' + weight + '" vector-effect="non-scaling-stroke" pointer-events="none"/>';
  };
  const stroke = (ctx, x, y, w, h, bar) => {
    if (!valid(x, y, w, h)) return;
    ctx.save();
    ctx.setLineDash([]);
    ctx.strokeStyle = ink;
    ctx.lineJoin = 'miter';
    ctx.lineWidth = bar ? Math.min(edge, Math.abs(w), Math.abs(h)) : weight;
    if (bar) ctx.globalAlpha *= alpha;
    ctx.strokeRect(x, y, w, h);
    ctx.restore();
  };
  window.plotFrame61 = Object.freeze({
    svg,
    canvas: (...args) => stroke(...args, false),
    column: (...args) => stroke(...args, true),
    bar: ' class="plot-bar61" stroke="' + ink + '" stroke-opacity="' + alpha + '" stroke-width="' + edge + '" vector-effect="non-scaling-stroke"'
  });
})();
