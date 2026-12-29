import os
from interaction import *
import h5py, glob


def combine(p, cl):
    step = root / "HiMOHub_step8"
    u = read(root / "HiMOHub_step14/perstudy/units.tsv")
    selected = np.load(step / "release" / "analysis_rows.npy", mmap_mode="r")
    assert len(selected) == 23031807
    df = estimates(p, cl, ["RNASET2", "NCF4"])
    arr = u[u.project.str.startswith("CELLxGENE/" + p[:6])]
    a = arr.iloc[0]
    s = a.file_id
    path = glob.glob(
        os.environ["HIMOHUB_DATA_ROOT"].rstrip("/") + "/objects/" + s[:2] + "/" + s + "/*.h5ad"
    )[0]
    with h5py.File(path) as f:
        c = f["obs/donor_id"]
        dc = c["codes"][:]
        cat = c["categories"].asstr()[:]
    linked = []
    for unit in arr.itertuples():
        ix = selected[unit.a : unit.b] - unit.start
        m = pd.read_pickle(step / "core/metadata" / (unit.unit + ".pkl")).iloc[ix]
        m = m.loc[m.donor.isin(df.index), ["donor", "row"]]
        linked.append(pd.DataFrame({"donor": m.donor, "ID": cat[dc[m.row]]}).drop_duplicates())
    cc = pd.concat(linked).drop_duplicates()
    assert len(cc) == len(df) == cc.ID.nunique()
    return df.join(cc.set_index("donor")).set_index("ID")


def matched():
    s = combine("fe4b89_ileal_epithelium", "Epithelial")
    v = combine("a37f85_ileum_lamina_propria", "T")
    ix = s.index.intersection(v.index)
    s, v = s.loc[ix], v.loc[ix]
    assert (s.dx == v.dx).all() and (s.sex == v.sex).all() and (s.age_num == v.age_num).all()
    return s, v


if __name__ == "__main__":
    s, v = matched()
    print("Matched subjects with concordant CD status, age and sex", len(s))
    X = pd.DataFrame(
        dict(
            intercept=1,
            case=s.dx.ne("Ref").astype(float),
            age=pd.to_numeric(s.age_num),
            sex=s.sex.eq("male").astype(int),
        )
    )
    for g in ["RNASET2"]:
        y = s[g] - v[g]
        fit = sm.OLS(y, X).fit(cov_type="HC3", use_t=True)
        print(g, fit.params["case"], fit.pvalues["case"])
