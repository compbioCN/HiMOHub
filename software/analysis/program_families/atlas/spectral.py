import warnings, os, sys, json
import numpy as np, pandas as pd, scipy.sparse as sp, torch
from scipy.stats import spearmanr
from pathlib import Path
import anndata as ad
import scrublet as scr
from Spectra import Spectra as spectra
from multiprocessing import get_context

torch.set_num_threads(1)
dat = Path("orthogonal")
gs = json.load(open(Path(spectra.__file__).parent / "data/default_gene_sets.json"))["global"]
sigs = {
    k: [s for s in v]
    for k, v in gs.items()
    if k
    in [
        "all_type-I-ifn-response",
        "all_TNF-via-NFkB_signaling",
        "all_TGFb_response",
        "all_hypoxia-response",
        "all_G2M-transition",
        "all_cholesterol-homeostasis",
        "all_microautophagy-lysosomal",
        "all_glycolysis",
    ]
}
genes = np.loadtxt("cells/genes.tsv", skiprows=1, dtype=str)


def go(file):
    nm = file.stem
    if (dat / (nm + ".markers.tsv")).exists():
        return
    torch.manual_seed(855)
    np.random.seed(855)
    X = sp.load_npz(file)
    L = X.sum(1).A1
    A = sp.diags(1e4 / np.maximum(L, 1)) @ X.astype(float)
    A.data = np.log1p(A.data)
    A = A.tocsr()
    mu = A.mean(0).A1
    v = A.power(2).mean(0).A1 - mu**2
    valid = (mu > 0.025) & ~pd.Index(genes).str.match("^(MT-|RPL|RPS|HBA|HBB|MALAT1)")
    top = np.argsort(-valid.astype(float) * v / (0.1 + mu))[:480]
    h = np.where(np.isin(genes, list(set(sum(sigs.values(), [])))) & valid)[0]
    ids = np.union1d(h, top)
    G = genes[ids]
    z = ad.AnnData(A[:, ids].toarray().astype("f"))
    z.var_names = G
    gs0 = {k: list(np.intersect1d(s, G)) for k, s in sigs.items() if len(np.intersect1d(s, G)) >= 4}
    model = spectra.est_spectra(
        z,
        gs0,
        L=11,
        use_cell_types=False,
        use_highly_variable=False,
        label_factors=False,
        n_top_vals=30,
        num_epochs=140,
        verbose=False,
        filter_sets=False,
    )
    W = z.obsm["SPECTRA_cell_scores"]
    np.save(dat / (nm + ".scores"), W)
    pd.DataFrame(z.uns["SPECTRA_markers"]).to_csv(
        dat / (nm + ".markers.tsv"), sep="\t", index=False
    )
    np.savez(dat / (nm + ".fit.npz"), genes=G, factors=model.factors)
    print("DONE", nm, W.shape, flush=True)


def test(q):
    f = q.stem
    if (dat / (f + ".result.tsv")).exists():
        return
    X = sp.load_npz(q)
    m = scr.Scrublet(X, expected_doublet_rate=0.06, random_state=42, sim_doublet_ratio=2)
    score, flag = m.scrub_doublets(
        min_counts=3, min_cells=5, min_gene_variability_pctl=85, n_prin_comps=18, verbose=False
    )
    assert flag is not None
    pd.DataFrame(
        dict(row=np.load(dat / (f + ".npy")), score=score, flag=flag, threshold=m.threshold_)
    ).to_csv(dat / (f + ".result.tsv"), sep="\t", index=False)


def safe(job):
    try:
        if job.stem.startswith("qc_"):
            test(job)
        else:
            go(job)
    except Exception:
        import traceback

        (dat / (job.stem + ".err")).write_text(traceback.format_exc())


if __name__ == "__main__":
    with get_context("fork").Pool(11) as pool:
        pool.map(
            safe,
            list(dat.glob("*.npz"))
            if not list(dat.glob("*.fit.npz"))
            else [q for q in dat.glob("*.npz") if not q.stem.endswith(".fit")],
            chunksize=1,
        )
