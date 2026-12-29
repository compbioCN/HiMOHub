"""Filtered reference atlas density maps. Use the exact same bins for pixels and label positions."""

import base64
import io
from collections import defaultdict
import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter

SIDE = 824
MODES = {"": (0, 1), "cell": (0,), "nucleus": (1,)}


def selection(args, rows):
    """Canonicalize a selection. A lineage opens its own cluster map."""
    lineage, mode = args.get("lineage", ""), args.get("mode", "")
    local = args.get("local", "") in ("1", "true")

    def keys(k):
        return set(args[k].split(",")) if args.get(k) else set()

    groups, clusters = keys("lineages"), keys("clusters")
    valid = {r["lineage"] for r in rows}
    if mode not in MODES or args.get("local", "") not in ("", "0", "1", "true", "false"):
        raise ValueError("Unknown map setting")
    if lineage:
        if groups or lineage not in valid:
            raise ValueError("Select one lineage to explore clusters")
        rows = [r for r in rows if r["lineage"] == lineage]
        if not clusters.issubset({r["cluster"] for r in rows}):
            raise ValueError("Cluster is outside this lineage")
        if clusters:
            rows = [r for r in rows if r["cluster"] in clusters]
    else:
        if local or clusters or not groups.issubset(valid):
            raise ValueError("Invalid lineage selection")
        if groups:
            rows = [r for r in rows if r["lineage"] in groups]
    return tuple(int(r["id"]) for r in rows if int(r[mode or "n"]) > 0), mode, local, bool(lineage)


def anchor(parts):
    # Smooth a low-resolution histogram, then snap to a real occupied pixel.
    # A weighted center by itself could land in the gap between two islands.
    ix = np.concatenate([p[0] for p in parts])
    n = np.concatenate([p[1] for p in parts])
    y, x = np.divmod(ix, SIDE)
    side = SIDE // 4
    bins = (y // 4) * side + (x // 4)
    density = np.bincount(bins, weights=n, minlength=side**2).reshape(side, side)
    peak = gaussian_filter(density, 2.4, mode="constant").argmax()
    cy, cx = np.array(divmod(int(peak), side)) * 4 + 1.5
    pos = ((x - cx) ** 2 + (y - cy) ** 2).argmin()
    return [int(v) for v in (x[pos], y[pos], x.min(), y.min(), x.max(), y.max(), n.sum())]


def draw(rows, K, mode, by_cluster, annotate=True):
    a = np.zeros((SIDE * SIDE, 4), dtype="f")
    parts = defaultdict(list)
    total = 0
    for row in rows:
        key = row["cluster" if by_cluster else "lineage"]
        col = bytes.fromhex(row["subcolor" if by_cluster else "color"][1:])
        rgb = np.array(list(col) + [255]) / 255
        for j in MODES[mode]:
            idx = 2 * int(row["id"]) + j
            s = slice(K.indptr[idx], K.indptr[idx + 1])
            indices, counts = K.indices[s], K.data[s]
            if not len(indices):
                continue
            a[indices] += counts[:, None] * rgb
            total += int(counts.sum())
            if annotate:
                parts[key].append((indices, counts))
    if total <= 0:
        raise ValueError("No captured profiles in this selection")
    positions = {key: anchor(values) for key, values in parts.items()}
    a = gaussian_filter(a.reshape(SIDE, SIDE, 4), (0.88, 0.88, 0))
    density = a[:, :, 3:]
    coeff = (1 - np.exp(-density * 1.9)) ** 0.6
    rgb = 1 - coeff + coeff * a[:, :, :3] / np.maximum(0.00001, density)
    buf = io.BytesIO()
    Image.fromarray((np.clip(rgb, 0, 1) * 255).astype("uint8")).save(buf, format="PNG")
    return buf.getvalue(), total, positions


def response(rows, K, mode, by_cluster):
    png, n, positions = draw(rows, K, mode, by_cluster)
    if n != sum(int(r[mode or "n"]) for r in rows):
        raise ValueError("Atlas counts inconsistent")
    return dict(count=n, size=SIDE, positions=positions, png=base64.b64encode(png).decode("ascii"))
