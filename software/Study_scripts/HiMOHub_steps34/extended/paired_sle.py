from submit import *
import h5py, math


def get(o, s):
    v = o[s]
    return (
        np.append(v["categories"][:], b"NA")[v["codes"][:]] if isinstance(v, h5py.Group) else v[:]
    )


def run():
    all0 = []
    for tag, mod in [("ef30c2", "TCR"), ("64e6df", "BCR")]:
        r = one(tag)
        with h5py.File(stage(r), "r", locking=False) as f:
            o = f["obs"]
            cl = get(o, "raw_clonotype_id")
            ss = get(o, "sample")
            ds = get(o, "donor_id")
            tp = get(o, "timepoint")
            dose = get(o, "dose")
            ok = (
                get(o, "is_primary_data")
                & get(o, mod + ".contig")
                & ~get(o, ("TCR" if mod == "BCR" else "BCR") + ".contig")
                & (cl != b"NA")
            )
            valid = {}
            for s in sorted(set(ss)):
                mask = ss == s
                (d,) = set(ds[mask])
                (t,) = set(tp[mask])
                (a,) = set(dose[mask])
                d = d.decode()
                t = t.decode()
                z = collections.Counter(cl[mask & ok])
                n = sum(z.values())
                meta = dict(
                    sample=s.decode(),
                    donor=d,
                    visit=t,
                    dose=a.decode(),
                    file_id=r["file_id"],
                    depth=n,
                )
                all0.append(
                    dict(
                        project=r["projects"],
                        modality=mod,
                        all_cells=int(mask.sum()),
                        **meta,
                        observed_clones=len(z),
                    )
                )
                if n < 100:
                    continue
                counts = sorted(z.values(), reverse=True)
                collision = 100 * sum(k * (k - 1) for k in counts) / (n * (n - 1))
                rich = sum(
                    1
                    - (
                        math.exp(
                            math.lgamma(n - k + 1)
                            - math.lgamma(n - k - 100 + 1)
                            - math.lgamma(n + 1)
                            + math.lgamma(n - 100 + 1)
                        )
                        if n - k >= 100
                        else 0
                    )
                    for k in counts
                )
                assert (d, t) not in valid
                valid[d, t] = (
                    meta,
                    [100 * counts[0] / n, 100 * sum(counts[:10]) / n, collision, rich],
                )
            for visit in ("D28", "M3"):
                ids = sorted(
                    set.intersection(*[{d for d, t in valid if t == v} for v in ("Base", visit)])
                )
                print(mod, visit, len(ids))
                if len(ids) < 4:
                    continue
                ms = []
                y = []
                for v in [visit, "Base"]:
                    for d in ids:
                        z, x = valid[d, v]
                        ms.append(dict(**z, arm="case" if v == visit else "control"))
                        y.append(x)
                submit(
                    "SLE_" + mod + "_" + visit,
                    r["projects"],
                    mod,
                    "01.02",
                    "blood " + mod[0] + " cells",
                    visit + " vs Base",
                    "percentage points and clonotypes per 100 cells",
                    ms,
                    ["top1", "top10", "collision", "rich100"],
                    y,
                    paired=True,
                    method="paired_t",
                    note="Paired SLE time points. Author clonotype assignments within each sample, no clonotype ID matching between libraries. Dose groups combined. No untreated arm.",
                )
    save("tables/SLE_clone_profiles.tsv", all0)


if __name__ == "__main__":
    run()
