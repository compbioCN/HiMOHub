"""Report all five frozen discovery candidates in each comparison, including nulls and unmapped genes."""

from common import *

ref = {
    r["symbol"]: int(r["direction"])
    for r in q("select symbol,direction from discovery where iut_bh<0.05")
}
assert len(ref) == 5
z = {(r["contrast"], r["symbol"]): r for r in read("markers.tsv") if r["symbol"] in ref}
out = []
for j in read("contrasts.tsv"):
    tag = j["contrast"]
    for sym, d in ref.items():
        x = z.get((tag, sym), {})
        r = dict(
            contrast=tag,
            disease_id=j["disease_id"],
            tissue=j["tissue"],
            group1=j["group1"],
            group0=j["group0"],
            block_id=j["block_id"],
            symbol=sym,
            discovery_cohort_direction=d,
            effect=x.get("effect", ""),
            p=x.get("p", ""),
            within_contrast_fdr=x.get("fdr", ""),
            same_sign=("" if not x else int(float(x["effect"]) * d > 0)),
        )
        out.append(r)
write("frozen_candidates.tsv", out)
print(len(out), sum(bool(r["effect"]) for r in out))
