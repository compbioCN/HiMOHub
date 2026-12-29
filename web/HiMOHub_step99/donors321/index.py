"""Anonymous public response summaries. Both site entries and overlap come from S289."""

from pathlib import Path
from urllib.parse import urlencode
from functools import lru_cache
import json, hashlib, math, struct
import effects286, shared289

D = Path(__file__).resolve().parent
PROJECT = "GSE20881"
KEY = "m1073_700da58c89f0"
FIELDS = ("Response", "Response · colon", "Response · ileum")
SITES = ("all", "colon", "ileum")
CODE = struct.Struct("<5d")
STAT = ("effect", "lo", "hi", "p", "q")


@lru_cache(maxsize=1)
def _pooled():
    meta = json.loads((D / "meta321.json").read_text())
    buf = (D / "pooled321.bin").read_bytes()
    if (
        meta["key"] != KEY
        or len(buf) != meta["genes"] * CODE.size
        or any(
            meta[k] != hashlib.sha256(z).hexdigest()
            for k, z in [
                ("checksum", buf),
                ("source286", effects286.INDEX.read_bytes()),
                ("source289", shared289.DATA.read_bytes()),
            ]
        )
    ):
        raise RuntimeError("Recheck the GSE20881 response registry.")
    return meta, buf


def lookup(gene, reverse=False):
    if type(reverse) is not bool:
        raise ValueError("Choose one group order.")
    meta, buf = _pooled()
    z = shared289.annotate(effects286.lookup(dict(gene=gene, reverse=int(reverse))))
    indexes = [
        i for i, row in enumerate(z["rows"]) if row["key"] == KEY and row["field"] in FIELDS[1:]
    ]
    a, b = [z["rows"][i] for i in indexes]
    (match,) = [x for x in z["overlaps"] if (x["left"], x["right"]) == tuple(indexes)]
    if (a["field"], b["field"]) != FIELDS[1:] or any(
        a[k] != b[k]
        for k in ("a", "b", "label1", "label2", "symbol", "unit", "probes", "gene_row", "source")
    ):
        raise RuntimeError("Expected matching site contrasts.")
    design = match["design"]
    obs = match["observed"]
    if any(
        x is not None
        and (
            x["switched"]
            or x["biopsiesShared"]
            or x["union"] != x["nLeft"] + x["nRight"] - x["shared"]
        )
        for x in (obs, design)
    ):
        raise RuntimeError("Unexpected overlap in the response groups.")
    if not obs:
        return dict(gene=z["gene"], reverse=reverse, rows=[], overlap=None)
    symbol = a["symbol"]

    def group(side, i):
        return side["left" + i] + side["right" + i] - side["shared" + i]

    pooled = dict(
        donors1=group(design, "1"),
        donors2=group(design, "2"),
        n1=group(obs, "1"),
        n2=group(obs, "2"),
        columns1=a["columns1"] + b["columns1"],
        columns2=a["columns2"] + b["columns2"],
        tested=meta["tests"],
    )
    if (
        (pooled["donors1"], pooled["donors2"]) != ((16, 27) if reverse else (27, 16))
        or pooled["n1"] + pooled["n2"] != obs["union"]
        or design["shared"] != 12
        or design["union"] != 43
    ):
        raise RuntimeError("Recheck the design and available group counts.")
    e, lo, hi, p, q = CODE.unpack_from(buf, (a["gene_row"] - 1) * CODE.size)
    if reverse:
        e, lo, hi = -e, -hi, -lo
    if math.isfinite(p):
        pooled.update(status="tested", effect=e, lo=lo, hi=hi, p=p, q=q)
    else:
        pooled.update(status="untestable", **dict.fromkeys(STAT))
    overlap = dict(
        design_overlap=design["shared"],
        design_union=design["union"],
        observed_overlap=obs["shared"],
        observed_overlap1=obs["shared1"],
        observed_overlap2=obs["shared2"],
        observed_union=obs["union"],
        observed_colon_only=obs["nLeft"] - obs["shared"],
        observed_ileum_only=obs["nRight"] - obs["shared"],
        tested_both_sites=match["testedBoth"],
    )
    rows = []
    for f, site, item in zip(FIELDS, SITES, (pooled, a, b)):
        ok = item["status"] == "tested"
        detail = dict(
            idx=1073,
            key=KEY,
            selected=KEY,
            field=f,
            mode="contrast",
            level="gene",
            a=a["a"],
            b=a["b"],
        )
        if ok:
            detail.update(find74=symbol, color72="q", cut72="0.05")
        rows.append(
            dict(
                project=PROJECT,
                key=KEY,
                idx=1073,
                field=f,
                site=site,
                gene=symbol,
                probes=a["probes"],
                gene_row=a["gene_row"],
                case=a["label1"],
                ref=a["label2"],
                group1=a["a"],
                group2=a["b"],
                reverse=reverse,
                kind="array",
                scale=a["unit"],
                method="Welch t test",
                test_unit="donor codes",
                paired=False,
                design_n1=item["donors1"],
                design_n2=item["donors2"],
                biopsies1=item["columns1"],
                biopsies2=item["columns2"],
                observed_n1=item["n1"],
                observed_n2=item["n2"],
                test_n1=item["n1"] if ok else None,
                test_n2=item["n2"] if ok else None,
                effect_status=item["status"],
                bh_tests=item["tested"],
                ci_level=0.95 if ok else None,
                source=a["source"],
                url="/assay?" + urlencode(detail),
                **{k: item[k] for k in STAT},
                **overlap,
            )
        )
    return dict(gene=symbol, reverse=reverse, rows=rows, overlap=overlap)
