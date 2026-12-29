"""Exact replays, row integrity, rank and influence diagnostics."""

from common import *
import design, catalog
import numpy as np
from scipy.stats import t, rankdata, false_discovery_control as bh
from collections import Counter, defaultdict

om = {"metabolomics", "lipidomics"}
ev = defaultdict(dict)
groups = defaultdict(dict)
for r in read(prev / "evidence.tsv.gz"):
    if r["modality"] in om:
        assert r["feature"] not in ev[r["contrast"]]
        ev[r["contrast"]][r["feature"]] = r
for r in read(prev / "model_units.tsv.gz"):
    if r["contrast"] in ev:
        groups[r["contrast"]][r["unit_id"]] = int(r["is_case"])
anns = defaultdict(list)
for r in read("features.tsv.gz"):
    anns[r["file_id"]].append(r)
sub = defaultdict(list)
for r in read("samples.tsv.gz"):
    sub[r["file_id"]].append(r)
oldsum = {r["contrast"]: r for r in read(prev / "summary.tsv") if r["modality"] in om}
out = []
summary = []
units = []
exclusions = []


def fit(
    tag,
    path,
    dd,
    mod,
    site,
    role,
    scale,
    names,
    Y,
    arm,
    desc,
    ids,
    unit="specimen",
    cov=(),
    genes=None,
):
    old = ev[tag]
    src = design.source[path]
    pr = src["project"]
    fid = src["id"]
    feature = anns[fid]
    raw = np.load("input/" + fid[:16] + ".npz")
    assert [r["feature"] for r in feature] == catalog.names(names)
    assert all(
        r["file_id"] == fid and r["scale"] == scale and r["unit"] == unit for r in old.values()
    )
    ks = [code(pr, s) for s in ids]
    assert dict(zip(ks, map(int, arm))) == groups[tag] and len(set(ks)) == len(ks)
    X = np.column_stack([np.ones(len(arm)), arm, *cov])
    H = np.linalg.pinv(X)
    h = np.sum(X * H.T, axis=1)
    df = len(arm) - X.shape[1]
    assert h.max() < 0.99999
    y = np.asarray(Y, float)
    mat = raw["values"]
    ss = list(raw["sample_keys"])
    if unit == "specimen":
        assert np.array_equal(y, mat[:, [ss.index(i) for i in ks]], equal_nan=True)
        links = [[i] for i in ks]
    else:
        baseline = "0" if tag.startswith("ST000785") else "Baseline"
        end = tag.split("_")[-1].replace("12months", "12 months")
        if tag.startswith("ST000785"):
            srcnames = next(
                t for t in src["p"].read_text().splitlines() if t.startswith("Samples\t")
            ).split("\t")[1:]
            times = {code(pr, s): s.split("-")[-1] for s in srcnames}
        else:
            times = {s["sample_key"]: design.iv(s["source_group"])["Time point"] for s in sub[fid]}
        pairs = {
            (s["source_subject_code_hash"], times[s["sample_key"]]): s["sample_key"]
            for s in sub[fid]
            if s["source_subject_code_hash"]
        }
        links = [[pairs[k, baseline], pairs[k, end]] for k in ks]
        with np.errstate(divide="ignore", invalid="ignore"):
            v = np.log2(mat[:, [ss.index(q[1]) for q in links]]) - np.log2(
                mat[:, [ss.index(q[0]) for q in links]]
            )
        assert np.array_equal(y, v, equal_nan=True)
    for key, s, g in zip(ks, links, arm):
        units.append(
            dict(
                project=pr,
                file_id=fid,
                contrast=tag,
                unit=unit,
                unit_id=key,
                is_case=int(g),
                sample_key=s[0],
                followup_sample_key=s[1] if len(s) > 1 else "",
            )
        )
    log = scale.startswith("log2_") and not scale.startswith("log2_change")
    finite = np.isfinite(y).all(1)
    keep = finite.copy()
    if log:
        keep &= (y > 0).all(1)
        y = np.log2(np.where(y > 0, y, np.nan))
    z = y[keep]
    coef = z @ H.T
    res = (z - coef @ X.T) / (1 - h)
    se = np.sqrt(res**2 @ H[1] ** 2)
    keep[np.where(keep)[0][se <= 1e-10]] = False
    for i in np.where(~keep)[0]:
        why = (
            "missing_or_invalid"
            if not finite[i]
            else "nonpositive"
            if log and not np.isfinite(y[i]).all()
            else "degenerate"
        )
        exclusions.append(dict(contrast=tag, feature_key=feature[i]["feature_key"], reason=why))
    k = se > 1e-10
    z = z[k]
    coef = coef[k]
    se = se[k]
    res = res[k]
    eff = coef[:, 1]
    p0 = 2 * t.sf(abs(eff / se), df)
    q = bh(p0)
    # Recompute BH once per distinct numeric vector within this comparison.
    # Equal source rows remain separately accessible.
    _, rep, inv, freq = np.unique(
        z, axis=0, return_index=True, return_inverse=True, return_counts=True
    )
    inv = inv.ravel()
    qprofiles = bh(p0[rep])[inv]
    centered = scale.startswith("log2_") and len(z) >= 30
    cpass = np.zeros(len(keep[keep]), bool)
    if centered:
        # Sensitivity to shifts of the whole measured panel, not a replacement for native units.
        offset = np.median(z - np.median(z, axis=1)[:, None], axis=0)
        oz = z - offset
        ob = oz @ H.T
        oe = ob[:, 1]
        osd = np.sqrt((((oz - ob @ X.T) / (1 - h)) ** 2) @ (H[1] ** 2))
        oc = np.ones(len(oe))
        valid = osd > 1e-10
        oc[valid] = 2 * t.sf(abs(oe[valid] / osd[valid]), df)
        oq = bh(oc)
        cpass = (oe * eff > 0) & (oq < 0.05)
    aa = [feature[i] for i in np.where(keep)[0]]
    assert len(aa) == len(old)
    for v, key in [(eff, "effect"), (se, "se"), (q, "fdr")]:
        np.testing.assert_allclose(
            v, [float(old[a["feature"]][key]) for a in aa], rtol=1e-8, atol=1e-10
        )
    loo = eff[:, None] - res * H[1]
    flip = np.sum(loo * eff[:, None] <= 0, axis=1)
    # Check one analytic leave-one-out value per row against a direct refit.
    np.testing.assert_allclose(loo[:, 0], (z[:, 1:] @ np.linalg.pinv(X[1:]).T)[:, 1], atol=1e-9)
    rz = (rankdata(z, axis=1) - 0.5) * 100 / len(arm)
    b = rz @ H.T
    rs = np.sqrt((((rz - b @ X.T) / (1 - h)) ** 2) @ (H[1] ** 2))
    rp = np.ones(len(rs))
    k = rs > 1e-10
    rp[k] = 2 * t.sf(abs(b[k, 1] / rs[k]), df)
    rq = bh(rp)
    stable = (q < 0.05) & (rq < 0.05) & (b[:, 1] * eff > 0) & (flip == 0)
    for i, a in enumerate(aa):
        out.append(
            dict(
                old[a["feature"]],
                feature_key=a["feature_key"],
                label_caution=a["label_caution"],
                profile_group=aa[rep[inv[i]]]["feature_key"],
                profile_multiplicity=freq[inv[i]],
                profile_q=qprofiles[i],
                panel_adjusted_effect=oe[i] if centered else "",
                panel_adjusted_q=oq[i] if centered else "",
                panel_concordant=int(cpass[i]) if centered else "",
                rank_effect=b[i, 1],
                rank_p=rp[i],
                rank_q=rq[i],
                rank_estimable=int(rs[i] > 1e-10),
                loo_min=loo[i].min(),
                loo_max=loo[i].max(),
                loo_sign_loss=int(flip[i]),
                stable=int(stable[i]),
            )
        )
    assert int(oldsum[tag]["n_BH05"]) == sum(q < 0.05)
    summary.append(
        dict(
            oldsum[tag],
            file_id=fid,
            source_unit=feature[0]["source_unit"],
            scale=scale,
            direction=desc,
            n_input=len(y),
            n_rank_BH05=sum(rq < 0.05),
            n_original_BH05_loo_loss=sum((q < 0.05) & (flip > 0)),
            n_stable=sum(stable),
            n_profiles=len(rep),
            n_stable_profiles=sum(stable[rep] & (qprofiles[rep] < 0.05)),
            n_stable_profiles_panel_concordant=sum(
                stable[rep] & (qprofiles[rep] < 0.05) & cpass[rep]
            )
            if centered
            else "",
            panel_offset_effect=(offset @ H[1]) if centered else "",
        )
    )
    print(tag, len(aa), sum(q < 0.05), sum(stable), flush=True)


if __name__ == "__main__":
    design.replay(fit)
    assert set(ev) == set(oldsum) == {r["contrast"] for r in summary}
    write("evidence.tsv.gz", out)
    write("summary.tsv", summary)
    write("modelsamples.tsv.gz", units)
    write("excluded_features.tsv.gz", exclusions)
