from types import SimpleNamespace
from basis import *
import sys

sys.path.insert(0, str(A / "discovery"))
import transfer as tr
from multiprocessing import get_context

top = tr.read(tr.B / "contexts.tsv")
top = top.loc[top.design.isin(["case_ref"]) & (top.n1.astype(int) >= 15)].copy()
print("scope", top.compartment.value_counts())
proxies = [
    "PTPRC",
    "EPCAM",
    "CD68",
    "CSF1R",
    "CD3E",
    "CD79A",
    "CD163",
    "CD14",
    "VWF",
    "COL1A1",
    "SLC4A1",
    "CEACAM8",
    "CXCR2",
    "FCGR3B",
    "SPI1",
    "TLR2",
    "CLEC7A",
    "CD2",
    "MS4A1",
    "TRAC",
    "CD19",
    "CCR7",
    "CD8A",
    "CD4",
    "NKG7",
    "GNLY",
    "FCGR3A",
    "HBB",
    "PECAM1",
    "KRT8",
]
tr.genes = sorted(set(tr.genes + proxies))


def getdata(s):
    D, X = tr.design(s)
    ind = D[:, 1] == 1
    Z = np.delete(D[ind], 1, 1)
    W = X.to_numpy()[ind]
    Y = res(Z, W)
    nh = len(Y) - np.linalg.matrix_rank(Z)
    if nh < 10:
        return None
    H = pd.DataFrame(z(Y), columns=X.columns)
    meta = pd.DataFrame(
        [
            dict(
                idx=s.idx,
                project=s.project,
                dx=s.disease_id,
                diagnosis=s.disease,
                block=s.block,
                assay=s.assay,
                site=s.compartment,
                n=int(s.n1),
                df=nh,
                unit=s.unit,
            )
        ]
        * len(H)
    )
    return meta, H


if __name__ == "__main__":
    with get_context("fork").Pool(6) as pool:
        out = pool.map(getdata, [SimpleNamespace(**s) for s in top.to_dict("records")])
    out = [y for y in out if y]
    m = pd.concat([x[0] for x in out], ignore_index=True)
    U = pd.concat([x[1] for x in out], ignore_index=True)
    tab("tissue_meta", m)
    np.savez_compressed("tissue_scores.npz", arr=U.to_numpy("f"), genes=np.array(list(U.columns)))
    print(m.shape, U.shape)
