from submit import *


def tracks():
    schedules = collections.defaultdict(list)
    qc = []
    for r in read("tracks.tsv"):
        p = r["project"].split("GSE")[-1]
        s = r["title"]
        k = r["sid"]
        x = read("tracks/" + k + ".tsv")
        val = {t["symbol"]: float(t["signal"]) for t in x}
        assert len(val) == len(x) and min(val.values()) >= 0
        qc.append(
            dict(
                project=acc(p),
                sample=k,
                file_id=r["file_id"],
                signal_total=sum(val.values()),
                n_promoter=len(x),
                covered=sum(int(t["covered"]) > 0 for t in x),
            )
        )

        def keep(lbl, d, case, dis, tissue, contrast, pair=False, note=""):
            z = dict(sample=k, donor=d, arm="case" if case else "control", file_id=r["file_id"])
            schedules[p, lbl, dis, tissue, contrast, pair, note].append((z, val))

        if p == "118253":
            group, code, cell = s.split()[0].split(".")
            if cell in ["DN", "SM", "T3", "aN"]:
                keep(
                    cell,
                    group + code,
                    group == "SLE",
                    "01.02",
                    "blood B cells " + cell,
                    "SLE vs healthy",
                )
        elif p == "273008":
            d, h, _ = s.split()
            keep(h, d, d.startswith("SLE"), "01.02", "blood CD4 CD38" + h, "SLE vs healthy")
        elif p == "183257":
            d = s.split("(")[-1].split(")")[0]
            keep(
                "CD4",
                d,
                d.startswith("AD"),
                "06.02",
                "blood CD4 T cells",
                "atopic dermatitis vs healthy",
            )
        elif p == "255396":
            keep(
                "mono",
                s.split()[-1],
                "Patient" in s,
                "06.02",
                "monocytes",
                "atopic dermatitis with urticaria vs healthy",
                note="Mixed phenotype, cannot attribute to AD alone.",
            )
        elif p == "148403":
            d = s.split("_")[-1]
            u = next(v for v in json.loads(r["desc"]) if v.startswith("diagnosis:"))
            keep(
                "JQ1_IL1b" if "IL1b" in s else "JQ1",
                d,
                "JQ1" in s,
                "01.01",
                "synovial fibroblasts",
                "ex vivo JQ1 vs DMSO" + (" with IL1b" if "IL1b" in s else ""),
                True,
                "Mixed healthy and RA donors. This is a paired ex vivo contrast, not a clinical effect.",
            )
    save("tables/atac_track_qc.tsv", qc)
    for (p, l, di, t, c, pair, note), x in schedules.items():
        meta = [z for z, _ in x]
        feats = sorted(x[0][1])
        Y = np.array([[y[j] for j in feats] for _, y in x])
        sel = (Y > 0).sum(0) >= 3
        fs = np.array(feats)[sel].tolist()
        submit(
            "BW_" + p + "_" + l,
            p,
            "ATAC_track",
            di,
            t,
            c,
            "log2(1 + mean BigWig signal)",
            meta,
            fs,
            np.log2(1 + Y[:, sel]),
            sym=fs,
            paired=pair,
            method="paired_t" if pair else "HC3",
            note="Fixed panel, hg19 TSS ±1 kb. Track units differ by study. " + note,
        )


def repertoire():
    a = read("tables/repertoire_libraries.tsv")
    gs = {r["sample_id"]: r for p in ("165045", "354519", "308513", "352228") for r in gsm(p)}
    pools = collections.defaultdict(list)
    for r in a:
        p = r["project"].split("GSE")[-1]
        sid = r["file"].split("_")[0]
        if p not in ("165045", "354519", "308513", "352228"):
            continue
        if p == "165045":
            num = r["file"].split("_")[1]
            (m,) = [
                x
                for x in gs.values()
                if x["title"].startswith(num + ",") and "TCR-seq" in x["title"]
            ]
            sid = m["sample_id"]
        else:
            m = gs[sid]

        def keep(label, d, case, di, t, c, age=False, note=""):
            z = dict(
                sample=sid,
                donor=d,
                arm="case" if case else "control",
                file_id=r["file_id"],
                depth=r["depth"],
            )
            if age:
                z["age"] = float(m["age_raw"])
            pools[p, label, di, t, c, age, note].append((z, r))

        if p == "165045":
            keep(
                "CP",
                num,
                m["disease_raw"] != "None",
                "02.08",
                "pancreatic immune cells",
                "chronic pancreatitis vs controls",
                note="Hereditary and idiopathic patients combined. Three controls.",
            )
        elif p == "354519":
            if "RA_OA_synovium" not in m["characteristics_json"] or int(r["depth"]) < 30:
                continue
            code = re.search("(RA|OA)[0-9]+", m["title"])[0]
            keep(
                r["chain"],
                code,
                code.startswith("RA"),
                "01.01",
                "synovium",
                "RA vs OA",
                note="RA_OA_synovium batch only. Cell depth varies. Exclude <30 productive cells.",
            )
        elif p == "308513":
            code = m["title"].replace(", ", "")[4:]
            assert m["sex"] == "F" or code.startswith("NHD")
            for lbl, di in [("SS", "01.04"), ("RA", "01.01")]:
                if code.startswith((lbl, "HC")):
                    keep(
                        lbl,
                        code,
                        code.startswith(lbl),
                        di,
                        "blood B cells",
                        lbl + " vs HC",
                        True,
                        "Women only. HC reused. Differences in source annotation, read depth and preparation may influence results.",
                    )
        elif p == "352228" and "_CD4" in r["file"]:
            d = m["title"].split("_")[0]
            keep("MS", d, d.startswith("MS"), "04.01", "blood non-naive CD4", "MS vs healthy")
    for (p, l, di, t, c, age, note), a in pools.items():
        sample = [z for z, r in a]
        ch = a[0][1]["chain"]
        unit = a[0][1]["unit"]
        depth = min(int(z["depth"]) for z in sample)
        m = next(x for x in (1000, 100, 30) if x <= depth)
        fs = ["top1", "top10", "collision", "cdr3_len", "rich" + str(m)]
        if ch == "IGH" and all(r["IGHG"] for _, r in a):
            fs += ["IGHA", "IGHG", "IGHM", "IGHD", "IGHE"]
        Y = np.array([[float(r[k]) for k in fs] for _, r in a])
        submit(
            "VDJ_" + p + "_" + l,
            p,
            "BCR" if ch == "IGH" else "TCR",
            di,
            t,
            c,
            "percentage points, junction length in amino acids, rarefied richness in clonotypes",
            sample,
            fs,
            Y,
            "age" if age else "none",
            note="Chain " + ch + ", weight " + unit + ". " + note,
        )


def oral():
    obs = []
    for p in ["21929", "32159"]:
        gs = {m["sample_id"]: m for m in gsm(p)}
        for r in files(p):
            with op(r) as f:
                for l in f:
                    if l.startswith('"ID_REF"'):
                        break
                ids = next(csv.reader([l], delimiter="\t"))[1:]
                rows = [v for v in csv.reader(f, delimiter="\t") if v and not v[0].startswith("!")]
            (gp,) = set(gs[s]["platform"] for s in ids)
            annot = {x["ID"]: x for x in read("tables/" + gp + ".tsv")}
            assert len(annot) == len(rows)
            y = np.array([x[1:] for x in rows], float).T
            assert y.shape[0] == len(ids)
            keys = np.array([annot[x[0]].get("Name", annot[x[0]].get("NAME", "")) for x in rows])
            sel = np.array(
                [not re.search("control|blank|universal", k, re.I) and bool(k) for k in keys]
            )
            names = sorted(set(keys[sel]))
            if p == "32159":
                u = y[:, np.array(["16S Universal" in k for k in keys])]
                scale = np.median(u, axis=1)
                print(gp, "universal percentiles", np.quantile(scale, [0, 0.05, 0.5, 0.95, 1]))
                Z = np.log2(y + 1) - np.log2(scale[:, None] + 1)
            else:
                Z = y
            V = np.column_stack([np.mean(Z[:, keys == k], axis=1) for k in names])
            np.savez_compressed(
                "tables/" + gp + ".npz", features=np.array(names), matrix=V, samples=np.array(ids)
            )
            meta = []
            for i, s in enumerate(ids):
                m = gs[s]
                case = m["disease_raw"] == "periodontitis"
                if p == "21929":
                    key = next(
                        x for x in json.loads(m["characteristics_json"]) if "sample_number:" in x
                    ).split(": ")[1]
                    case = key.startswith("GCF")
                    d = re.sub("^(PP|GCF)", "", key)
                else:
                    d = s
                z = dict(sample=s, donor=d, arm="case" if case else "control", file_id=r["file_id"])
                meta.append(z)
                obs.append(
                    dict(
                        project=acc(p),
                        platform=gp,
                        **z,
                        n_positive=int(sum(y[i] > 1)),
                        universal_median=scale[i] if p == "32159" else "",
                    )
                )
            if p == "32159":
                # Calculate sample-level associations. No reliable donor key.
                ix = np.flatnonzero(scale >= 100)
                print("oral QC", len(ix))
                keep = np.ptp(V[ix], axis=0) > 0
                submit(
                    "PD_HOMIM_plaque",
                    p,
                    "HOMIM",
                    "08.01",
                    "subgingival plaque",
                    "periodontitis vs healthy",
                    "log2 probe intensity relative to universal 16S",
                    [meta[i] for i in ix],
                    np.array(names)[keep].tolist(),
                    V[ix][:, keep],
                    note="Sample-level screen only. Independent donors not established. Universal 16S median ≥100. Technical spots with identical probe labels averaged.",
                    entity="sample only",
                )
            elif gp == "GPL10445":
                common = set.intersection(
                    *[{m["donor"] for m in meta if m["arm"] == a} for a in ("case", "control")]
                )
                idx = [i for i, m in enumerate(meta) if m["donor"] in common]
                keep = (V[idx] > 0).sum(0) >= 3
                submit(
                    "PD_HOMIM_paired",
                    p,
                    "HOMIM",
                    "08.01",
                    "gingival fluid and plaque",
                    "gingival crevicular fluid vs plaque in periodontitis",
                    "HOMIM score points (0–5)",
                    [meta[i] for i in idx],
                    np.array(names)[keep].tolist(),
                    V[idx][:, keep],
                    paired=True,
                    method="paired_t",
                    note="Same GPL10445 only, paired by source sample code. Other 11 fluid profiles on GPL10444 not combined.",
                )
    save("tables/HOMIM_samples.tsv", obs)


if __name__ == "__main__":
    for fun in [tracks, repertoire, oral]:
        try:
            fun()
        except Exception:
            import traceback

            traceback.print_exc()
            raise
