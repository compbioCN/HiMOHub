async function launch31(t) {
  const opts = products31[t.idx] || {};
  if (opts.bk) {
    try {
      await load30('bk31');
      await window.bk31($('#bk31'), par, t);
    } catch (x) {
      err30($('#bk31'), x);
    }
  }
  if (opts.mx) {
    try {
      await load30('mx31');
      await window.mx31.study($('#mx31'), t);
    } catch (x) {
      err30($('#mx31'), x);
    }
  }
}
