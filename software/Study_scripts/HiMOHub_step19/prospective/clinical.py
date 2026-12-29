from timing import *


def study():
    ext = pd.read_pickle(Q / "external.pkl")
    d = pd.read_pickle(Q / "discovery.pkl")
    ext = {"E-MTAB-14509": d, **ext}
    rows = []
    diag = []
    vals = []
    for name, t in ext.items():
        w = 4 if name == "GSE178228" else 12
        cov = ["arm", "dose"] if name == "GSE117239" else [] if name == "GSE178228" else ["arm"]
        if name == "GSE201827":
            continue
        y = t.dropna(subset=["d1", "PASI"]).copy()
        y["dEnd"] = y.Four - y.Four0
        for stage, key in [("Week1", "d1"), ("End", "dEnd")]:
            Z = cov + ["PASI0", "Four0"]
            y["input"] = z(y[key])
            r = calc(y, "PASI", ["input"], Z)
            x, u = partial(y, "PASI", "input", Z)
            vals.append(
                dict(cohort=name, week=w, model=stage, partial_r=np.corrcoef(x, u)[0, 1], **r)
            )
            if name == "E-MTAB-14509":
                for kind, k, other in [
                    ("Blood adjusted", "input", "B"),
                    ("Skin adjusted", "B", "input"),
                ]:
                    y["B"] = z(y.b1 if stage == "Week1" else y.blood_Four - y.blood_Four0)
                    z1 = Z + [other, "blood_Four0"]
                    x, u = partial(y, "PASI", k, z1)
                    diag.append(
                        dict(
                            cohort=name,
                            week=w,
                            model=stage,
                            predictor=kind,
                            partial_r=np.corrcoef(x, u)[0, 1],
                            **calc(y, "PASI", [k], z1),
                        )
                    )
        for arm, dat in y.groupby("treatment_raw" if "treatment_raw" in y else "arm"):
            rec = dict(
                cohort=name,
                week=w,
                arm=("Adalimumab" if arm == 1 else "Ustekinumab" if arm == 0 else arm),
            )
            x, u = partial(dat, "PASI", "dEnd", ["PASI0", "Four0"])
            rows.append(
                dict(
                    **rec,
                    n=len(dat),
                    PASI0=dat.PASI0.mean(),
                    PASI=dat.PASI.mean(),
                    responded=dat.PASI75.sum(),
                    r_PASI=np.corrcoef(x, u)[0, 1],
                )
            )
    for name, table in [("clinic", vals), ("paired_clinic", diag)]:
        a = pd.DataFrame(table)
        a["q"] = st.false_discovery_control(a.p)
        print(export(a, name).round(3).to_string(index=False))
    print(export(rows, "clinical_arms").round(3).to_string(index=False))


if __name__ == "__main__":
    study()
