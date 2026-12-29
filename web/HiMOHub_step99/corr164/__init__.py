"""Compute one requested pair without screening all genes. Keep the single-gene search."""

from functools import wraps
from math import isfinite, sqrt, fsum


def install(b):
    if getattr(b.corr, "pair164", False):
        return
    base = b.corr
    byclass = {}
    for k, (j, t) in enumerate(b.cl):
        byclass.setdefault(t, []).append((k, j))

    @wraps(base)
    def corr(d):
        genes = b.parse(d)
        if len(genes) != 2 or genes[0] == genes[1]:
            return base(d)
        i, j = genes
        study = set(b.ids(d))
        level = d.get("lineage", "")
        if level and level not in b.C["lineages"]:
            raise ValueError("Choose a cell type.")
        points = []
        measured = 0
        for row, project in byclass.get(level, ()):
            if project not in study:
                continue
            x = float(b.cm[row, i])
            if not isfinite(x):
                continue
            measured += 1
            y = float(b.cm[row, j])
            if isfinite(y):
                points.append(dict(id=project, x=x, y=y))
        n = len(points)
        result = dict(rows=[], points=points, projects=measured)
        if n < 5:
            return result

        # Preserve the original variance guard. Use the existing kernel near a
        # numerical boundary so the rounded coefficient and row presence agree.
        def sums(k):
            vals = [r[k] for r in points]
            return vals, fsum(vals), fsum(x * x for x in vals)

        x, sx, xx = sums("x")
        y, sy, yy = sums("y")
        vx = xx - sx * sx / n
        vy = yy - sy * sy / n
        if xx == 0 or yy == 0:
            return result
        if vx <= 1e-12 + 1e-6 * xx or vy <= 1e-12 + 1e-6 * yy:
            return base(d)
        cross = fsum(u * v for u, v in zip(x, y)) - sx * sy / n
        r = cross / sqrt(vx * vy)
        error = 8 * n * 2.23e-16 * max(xx / vx, yy / vy)
        if not isfinite(r) or abs(abs(r - round(r, 6)) - 5e-7) < error:
            return base(d)
        result["rows"] = [dict(gene=b.sym[j], r=round(r, 6), projects=n)]
        return result

    corr.pair164 = True
    b.corr = corr
