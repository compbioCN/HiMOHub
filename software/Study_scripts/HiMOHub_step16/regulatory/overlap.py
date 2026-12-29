import os
from base import *
import glob, h5py


def review():
    step = root / "HiMOHub_step8"
    u = read(root / "HiMOHub_step14/perstudy/units.tsv")
    selected = np.load(step / "release" / "analysis_rows.npy", mmap_mode="r")
    assert len(selected) == 23031807
    old = {}
    out = []
    for p in pkeys + ["a37f85_ileum_lamina_propria"]:
        req = set()
        for fn in (core / "models").glob(p + "__02.01__*.donors"):
            cl = fn.name.split("__")[-1].split(".donors")[0]
            if cl in ["MonoMac", "T", "Epithelial", "B", "Plasma", "Fibroblast"]:
                req.update(read(fn).donor)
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
            m = m.loc[m.donor.isin(req), ["donor", "row"]]
            linked.append(pd.DataFrame({"donor": m.donor, "ID": cat[dc[m.row]]}).drop_duplicates())
        cc = pd.concat(linked).drop_duplicates()
        assert len(cc) == len(req) == cc.ID.nunique()
        new = set(cc.ID)
        for other, h in old.items():
            out.append(
                dict(project1=other, project2=p, n1=len(h), n2=len(new), shared=len(h & new))
            )
        old[p] = new
    print(save(out, "original_id_overlap"))


if __name__ == "__main__":
    review()
