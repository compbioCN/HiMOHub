from base import *
import shutil
from scipy.stats import false_discovery_control as bh

shutil.copyfile(E / "release/evidence.sqlite", R / "evidence.sqlite")
h = Hub()
clin = OLD / "clinical/derived"
sp = OLD / "spatial_reg/data"
src = {
    "atlas": "clusters",
    "contrib": "contribution",
    "models": "models",
    "programs": "programs",
    "compare": "shared",
    "omit": "omission_check",
    "severity": "severity",
    "sensitivity": "sensitivity",
}
entries = {k: R / (v + ".tsv") for k, v in src.items()}
for k, v in [
    ("treatment", "interaction"),
    ("antibodies", "cite_auc"),
    ("repertoires", "diversity"),
    ("centres", "performance"),
    ("flow", "flow"),
    ("histology", "partial"),
    ("blood", "psort_tissue"),
    ("ibdverse", "pair_test"),
]:
    entries[k] = clin / (v + ".tsv")
for k, v in [
    ("methylation", "gingiva_matched"),
    ("metabolites", "saliva_nmr"),
    ("lipids", "gingiva_lipids"),
    ("microbes", "oral_microbes"),
    ("niches", "program_spatial"),
    ("protein_imaging", "spatial_protein"),
    ("genetics", "program_genetics"),
    ("qtl", "chr5_locus"),
    ("renal", "kidney_effects"),
    ("coordinates", "glomerulus_roi"),
    ("chromatin", "atac_correlation"),
    ("accessibility", "atac_delta.tsv.gz"),
]:
    entries[k] = sp / (v if v.endswith(".gz") else v + ".tsv")
for k, v in [
    ("genesets", "sets"),
    ("bridges", "bridges"),
    ("coupling", "coupling"),
    ("abundance", "abundance"),
]:
    entries[k] = D / (v + ".tsv")
entries["bulk"] = E / "bulk/tests.tsv"
entries["cohort_effects"] = E / "bulk/effects.tsv"
diag = read(OLD.parent / "source_registry/tables/diseases.tsv")
diag["label"] = (
    "Rheumatoid arthritis|Systemic lupus erythematosus|Axial spondyloarthritis|Sjögren syndrome|Systemic sclerosis|Polymyositis|Dermatomyositis|Behçet disease|Psoriatic arthritis|Gout|Still disease|ANCA-associated vasculitis|Crohn disease|Ulcerative colitis|Chronic gastritis|Autoimmune hepatitis|Primary biliary cholangitis|Metabolic steatohepatitis|Acute pancreatitis|Chronic pancreatitis|Celiac disease|Asthma|COPD|Idiopathic pulmonary fibrosis|Cystic fibrosis|Rhinitis|Rhinosinusitis|Multiple sclerosis|NMOSD|Alzheimer disease|Parkinson disease|Guillain–Barré syndrome|Atherosclerosis|Myocarditis|Type 2 diabetes|Obesity|Psoriasis|Atopic dermatitis|Vitiligo|Acne vulgaris|Pemphigus|Hidradenitis suppurativa|IgA nephropathy|Lupus nephritis|Anti-GBM disease|Interstitial cystitis|Endometriosis|Prostatitis|Periodontitis|Gingivitis|Peri-implantitis|Oral lichen planus|Recurrent aphthous stomatitis|Mucous membrane pemphigoid|Oral submucous fibrosis|Oral candidiasis|Pulpitis|Apical periodontitis|Sepsis|Macrophage activation syndrome".split(
        "|"
    )
)
z = read(R / "models.tsv")
diag["models"] = diag.disease_id.map(z.groupby("dx").size()).fillna(0).astype(int)
a = pd.read_sql("select * from registry", h.c)
diag["registrations"] = (
    diag.disease_id.map(a.groupby("disease_id").project.nunique()).fillna(0).astype(int)
)
write(diag, "diseases.tsv")
entries["disease"] = R / "diseases.tsv"
write(a, "registry.tsv")
entries["registry"] = R / "registry.tsv"
for name in ["pairs", "protein", "spatial", "qpcr"]:
    write(pd.read_sql("select * from " + name, h.c), name + ".tsv")
    entries[name] = R / (name + ".tsv")
h.close()
l = []
for k, f in entries.items():
    path = R / f.name
    if f != path:
        shutil.copyfile(f, path)
    t = read(path)
    l.append(
        dict(
            dataset=k,
            rows=len(t),
            fields=len(t.columns),
            filename=path.name,
            source=f.relative_to(OLD.parent),
            sha256=sha(path),
        )
    )
for fn in ["X_umap.npz", "X_umap_within.npz", "evidence.sqlite", "genome.sqlite"]:
    path = R / fn
    l.append(
        dict(
            dataset=fn.split(".")[0],
            rows=23031807 if fn.startswith("X_umap") else 3501799 if fn == "genome.sqlite" else 0,
            fields=0,
            filename=fn,
            source=path.relative_to(OLD.parent),
            sha256=sha(path),
        )
    )
write(l, "catalog.tsv")
print(len(l), "tables", a.project.nunique(), diag.disease_id.nunique())
print(diag[diag.registrations == 0].disease)
