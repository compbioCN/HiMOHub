"""Rebuild per-position and per-compartment quantities from GSE294965, without modifying NFS originals."""

from support import *
from hashlib import sha256


def gather():
    source = paths().query('name=="GSE294965_processed_data.h5ad"').iloc[0]
    with h5py.File(source.path) as f:
        obs = f["obs"]
        raw = f["layers/counts"]
        indptr = raw["indptr"][:]
        x = sparse.csr_matrix(
            (raw["data"][:].astype("int32"), raw["indices"][:], indptr), shape=raw.attrs["shape"]
        )
        x.sum_duplicates()
        x.eliminate_zeros()
        cg = f["var/_index"].asstr()[:]
        total = x.sum(1).A1
        mask = (total >= 10) & (np.diff(x.indptr) >= 5) & (obs["celltype_l1_prob"][:] >= 0.5)

        def cat(k):
            ans = obs[k + "/categories"].asstr()[:][obs[k + "/codes"][:]]
            return ans[mask]

        case = cat("Disease")
        unit = obs["Patient_Sample_ID/codes"][:][mask]
        lookup = [
            sha256(("GEO/GSE294965|" + s).encode()).hexdigest()[:16]
            for s in obs["Patient_Sample_ID/categories"].asstr()[:]
        ]
        label = cat("celltype_l1")
        keep = np.isin(case, ["SLE", "Cntrl"])
        reg = np.where(
            obs["is_in_glom"][:], "Glom", np.where(obs["is_in_periglom"][:], "Peri", "Other")
        )[mask]
        gid = obs["glom_ID/codes"][:][mask]
        c = pd.DataFrame(
            dict(
                unit=np.asarray(lookup)[unit],
                group=case,
                region=reg,
                glom=gid,
                cell=label,
                batch=cat("batch"),
                biopsy=obs["Biopsy_ID/codes"][:][mask],
                slide=obs["Slide_ID/codes"][:][mask],
                x=obs["x_centroid"][:][mask],
                y=obs["y_centroid"][:][mask],
                umi=total[mask],
            )
        )
        c = c.loc[keep].reset_index(drop=True)
        x = x[mask][keep]
        print(
            "cells",
            c.shape,
            x.shape,
            c.groupby(["group", "region"]).size(),
            c.groupby("region").glom.describe(),
            flush=True,
        )
        assert c.unit.isin(read(Pr / "renal_units.tsv").unit).all()
        for g in ["C1QB", "C1QC", "FCER1G", "TYROBP", "LAPTM5"]:
            c[g] = x[:, np.where(cg == g)[0][0]].toarray().ravel()
        c["type"] = c.cell.replace(
            {
                v: k
                for k, j in {
                    "Myeloid": "MAC,MDC,Mono,cycMNP,cDC,pDC",
                    "Lymphoid": "T,NKC/T,B,PL,cycNKC/T",
                    "Mesangial": "MC,Fibrotic MC",
                    "Podocyte": "POD",
                    "Endothelial": "EC",
                    "Tubular": "PT,ATL,CNT,DCT,DTL,TAL,IC,PC",
                    "Stromal": "VSM/P,FIB",
                    "Parietal": "PEC",
                }.items()
                for v in j.split(",")
            }
        )
        c["type"] = c.type.where(
            c.type.isin(
                [
                    "Myeloid",
                    "Lymphoid",
                    "Mesangial",
                    "Podocyte",
                    "Endothelial",
                    "Tubular",
                    "Stromal",
                    "Parietal",
                ]
            ),
            "Other",
        )
        print(c.groupby("type").size(), flush=True)
        c.to_pickle(D / "renal_cells.pkl.gz", compression={"method": "gzip", "compresslevel": 2})
        sparse.save_npz(D / "renal_matrix.npz", x, compressed=True)
        save(pd.DataFrame({"gene": cg}), "renal_features")


if __name__ == "__main__":
    gather()
