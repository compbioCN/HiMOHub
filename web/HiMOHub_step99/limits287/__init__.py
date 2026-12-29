"""Whole-section color statistics with no coordinates or presentation sampling."""

from pathlib import Path
from urllib.parse import parse_qsl
import re, subprocess

D = Path(__file__).resolve().parent
_FIELDS = {"view", "layer", "summary287", "gene", "id", "anchor287"}
_MARKER = "     if d.get('view')=='across253':"


def install(src, once=None):
    """Patch the in-memory candidate handler inside its existing spatial throttle."""
    api = """     if not {'summary287','anchor287'}.isdisjoint(parse_qs(u.query,keep_blank_values=True,max_num_fields=30)):
      import limits287
      return limits287.reply(self,sp,u.query,web69)
"""
    if src.count(_MARKER) != 1 or "import limits287" in src:
        raise ValueError("Unexpected S283 handler")
    if once:
        return once(src, _MARKER, api + _MARKER)
    return src.replace(_MARKER, api + _MARKER)


server_patch = install


def read(query):
    rows = parse_qsl(
        query,
        strict_parsing=True,
        keep_blank_values=True,
        max_num_fields=len(_FIELDS),
        errors="strict",
    )
    d = dict(rows)
    if set(d) != _FIELDS or any(not x for x in d.values()):
        raise ValueError("Choose one section pair and one gene.")
    return d


def summary(sp, d):
    import across253 as scope
    import numpy as np

    if set(d) != _FIELDS or (d["view"], d["layer"], d["summary287"]) != ("map", "gene", "scale"):
        raise ValueError("Select a full-section gene scale.")
    gene = d["gene"]
    if not re.fullmatch(r"[A-Za-z][A-Za-z0-9._-]{0,59}", gene):
        raise ValueError("Choose a measured gene symbol.")
    p, ref = sp.get_id(d)
    _, base = sp.get_id({"id": d["anchor287"]})
    key, anchor = ref["id"], base["id"]
    if scope.cohort(ref) != scope.cohort(base) or scope.INDEX[key] != scope.INDEX[anchor]:
        raise ValueError("Choose sections from the same matched panel.")
    # S253 indexes sections with identical ordered feature panels. Verify this
    # symbol in both active feature files as well as checking panel membership.
    ref_genes = sp.features(key)[0]
    anchor_genes = sp.features(anchor)[0]
    column = sp.lookup(key, gene)
    if (
        len(ref_genes) != len(anchor_genes)
        or sp.lookup(anchor, gene) != column
        or str(ref_genes[column]) != gene
        or str(anchor_genes[column]) != gene
    ):
        raise ValueError("Choose a matching gene on both sections.")
    n = ref["n"]
    raw = sp.val(p, n, column)
    if (p / "fast.ok").exists():
        depth = np.load(p / "fast_depth.npy", mmap_mode="r")
    else:
        with np.load(p / "map.npz") as f:
            depth = f["depth"]
    # Preserve S30's arithmetic order, dtypes and no-positive fallback. S279
    # also checks detected > 0 before accepting a scale as a reference.
    if raw.shape != (n,) or depth.shape != (n,) or not n:
        raise ValueError("Missing full-section coverage.")
    with np.errstate(divide="ignore", invalid="ignore"):
        values = np.log1p(raw * 1.0e4 / depth)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Invalid section data.")
    pos = values[values > 0]
    return dict(
        summary287="scale",
        anchor287=anchor,
        id=key,
        gene=gene,
        layer="gene",
        n=n,
        region=n,
        detected=int(np.count_nonzero(raw)),
        max=float(np.max(values)),
        scale=float(np.quantile(pos, 0.98)) if len(pos) else 1.0,
        panel_size=len(ref_genes),
        measure287="log1p_per_10000",
        **{k: ref[k] for k in scope.keyfields},
    )


def reply(h, sp, query, web):
    result = summary(sp, read(query))
    return web.deliver(h, web.object_data(web.encode(result)), "application/json")


def patch(src):
    start = src.index(
        "         const req=await fetch(url({view:'map',id:ref.id,layer:'gene',gene:symbol,image221:1}),{signal})"
    )
    end = src.index("       }\n       const assigned=ref.positive?", start)
    part = src[start:end]
    if src.count(part) != 1:
        raise ValueError("Unexpected S283 map call.")
    return src.replace(part, (D / "compact.js").read_text())


def build(out):
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    source = (D.parents[1] / "HiMOHub_step283/public/spatial30.js").read_text()
    text = patch(source)
    subprocess.run(["node", "--check"], input=text, text=True, check=True)
    (out / "spatial30.js").write_text(text)
