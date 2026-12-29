"""Validate the two expression layers, the expression decomposition and the local query adapter."""

from common import *
import sqlite3, zipfile
from evidence import lookup
import h5py, anndata as ad
from concurrent.futures import ThreadPoolExecutor

r = {}
db = sqlite3.connect("file:cohort_inventory.sqlite?mode=ro", uri=True)


def q(sql):
    return db.execute(sql).fetchone()[0]


assert q("pragma integrity_check") == "ok"
r["tables"] = q("select count(*) from catalog")
r["sql_rows"] = q("select sum(n) from catalog")
for t, v in [
    ("subprogram", "SM_T.4_01"),
    ("state", "T.4"),
    ("project", "GEO/GSE209832"),
    ("gene", "ISG15"),
    ("lineage", "B"),
    ("program", "MP_T_01"),
    ("disease", "02.01"),
]:
    res = lookup(t, v)
    assert res["status"] == "ok" and not res["unavailable"], t
assert lookup("gene", "nonsense123456zzzz")["status"] == "no_match"
assert lookup("gene", "' OR 1=1")["status"] == "no_match"


def audit(f):
    assert not Path(f[0]).is_symlink() and sha(f[0]) == f[1], f[0]


with ThreadPoolExecutor(6) as e:
    list(e.map(audit, db.execute("select path,sha256 from catalog")))
r["registry"] = q("select count(*) from atlas_coverage")
r["expression_projects"] = q("select count(*) from atlas_coverage where study_profiles>0")
r["cell_accessions"] = q("select sum(has_cell) from atlas_coverage")
r["state_accessions"] = q("select sum(has_state) from atlas_coverage")
r["model_projects"] = q("select count(*) from atlas_coverage where scope='model'")
r["model_with_mp_effect"] = q("select count(distinct project) from atlas_effects")
r["mp_diseases"] = q("select count(distinct disease_id) from atlas_effects")
r["main_test_diseases"] = q(
    "select count(distinct disease_id) from inventory_jobs where role='modeled'"
)
r["active_lineages"] = q("select sum(enabled) from classify_calibration")
for name in [
    "atlas_programs",
    "atlas_effects",
    "states_states",
    "states_subprograms",
    "states_subeffects",
    "states_proportions",
    "states_rates",
    "states_decomposition",
    "states_umap",
]:
    r[name] = q("select count(*) from " + name)
assert (
    r["model_projects"] == 74
    and r["registry"] == 379
    and r["expression_projects"] == 90
    and r["cell_accessions"] == 196
)
for s in ["states", "omitted"]:
    m = q("select max(abs(total-mixture-within-unallocated)) from " + s + "_decomposition")
    assert m < 1e-6
    r[s + "_decomposition_max_error"] = m
for t in ["atlas/sample.h5ad", "matrix/atlas.h5ad"]:
    obj = ad.read_h5ad(t, backed="r")
    assert obj.obs_names.is_unique and obj.var_names.is_unique
    r[t] = obj.shape
    if "matrix" in t:
        assert obj.obsm["programs"].shape == (33316, 63)
        assert np.isfinite(obj.obsm["X_umap_aligned"][:, 0]).sum() == 9242
    else:
        assert obj.obs.file_id.nunique() == 2203 and np.isfinite(obj.obsm["X_umap"]).all()
        assert len(obj) == 107209
    obj.file.close()
all_rows = list(read("cells/shards.tsv"))
for (key,), rows in group(all_rows, "file_id").items():
    used = []
    for t in rows:
        with h5py.File(t["file"]) as a:
            o = a["obs"]
            assert len(o["state_id"]) == int(t["profiles"])
            ids = o["state_id"][:]
            exc = o["exclusive_row"][:]
            assert sum((ids > 0) & exc) == int(t["unique_state_rows"])
            if len(rows) > 1:
                used.extend(o["source_row"].asstr()[:].astype("i4")[exc].tolist())
    assert len(used) == len(set(used)), rows
for col in [
    "profiles",
    "non_reused",
    "usable",
    "unique_state_rows",
    "eligible_states",
    "stable_states",
]:
    r["shards_" + col] = sum(int(t[col]) for t in all_rows)
assert r["shards_non_reused"] == 4785163


# Check exact counts of each projected state against the arrays kept for the barcode-level browser.
def library(t):
    a = np.load(t["path"])
    b = np.load(t["label_path"])
    c = np.load(t["state_path"])
    assert a["file_id"].item() == t["file_id"] and len(a["total_umi"]) == len(b["code"]) == len(
        c["state_id"]
    ) == int(t["cells"])
    assert np.count_nonzero(b["code"]) == int(t["lineage_assigned"]) and np.count_nonzero(
        c["state_id"]
    ) == int(t["state_assigned"])
    assert not np.any((b["code"] == 0) & (c["state_id"] > 0))
    return [int(t[k]) for k in ["cells", "lineage_assigned", "state_assigned"]]


f = {t["file_id"]: t for t in read("atlas/technical_files.tsv")}
with ThreadPoolExecutor(6) as e:
    res = list(e.map(library, f.values()))
r["technical_files"] = len(f)
r["technical_barcodes"], r["transfer_lineage"], r["transfer_state"] = map(int, np.sum(res, 0))
with zipfile.ZipFile("report/cohort_inventory.xlsx") as book:
    assert book.testzip() is None
for pdf in Path("report").glob("*.pdf"):
    assert b"%%EOF" in pdf.read_bytes()[-200:]
r["checks"] = "PASS"
Path("report/summary.json").write_text(json.dumps(r, indent=2) + "\n")
print(json.dumps(r))
