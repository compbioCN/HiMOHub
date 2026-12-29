"""Assemble the panels and their evidence without raw profiles."""

from draw9 import *
import csv, zipfile, hashlib

f = HERE / "release"
src = DIR / "evidence"
src.mkdir(exist_ok=True)


def write(frame, n):
    frame.to_csv(src / (n + ".tsv"), index=False, sep="\t", float_format="%.11g")


def hh(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


entries = []
for key, lab in [
    ("genes", "C"),
    ("unrestricted", "D"),
    ("leave", "D"),
    ("clinical", "E"),
    ("origin", "E"),
]:
    d = js(key)
    assert d["results"] and not d["error"]
    entries.append(dict(panel=lab, **d))
(src / "HiMOAgent.json").write_text(json.dumps(entries, indent=2, ensure_ascii=False) + "\n")
write(
    expr[expr.lineage.isin(lc)].assign(
        relative_mean=lambda z: z["mean"] / z.groupby("gene")["mean"].transform("max")
    ),
    "C_expression",
)
write(expr, "C_all_lineages")
write(vals, "D_sources")
write(pd.DataFrame([base, dn]), "D_mean")
write(auds.loc[["Marker", "Blood"]].reset_index(), "E_AUROC")
write(pd.DataFrame([ab]), "E_paired")
write(perf.query("scope=='Overall'"), "F_benchmark")
write(pairs, "G_pairs")
(src / "README.md").write_text("""# HiMOHub Figure 9

The seven individual panels and combined figure are supplied as print-size PDFs. Follow a GEO accession or the skin IFN label in the PDF to visit the corresponding study. The figure legend lists sample definitions, score transformations and statistical tests.

HiMOAgent.json records five successful calls used to prepare C–E. The additional questions retrieve the full estimate before exclusion and the GEO links. The three illustrated queries are individual examples selected for clarity. Other phrasings can give incomplete plans. The displayed replies are editorial summaries of structured fields, with the study plot in C added by a separate feature lookup. This is not a transcript of a single multi-turn session. For the full task evaluation, use Benchmark29.zip.

Replay from the running HiMOHub service with Python 3 and no additional packages

    python replay.py http://127.0.0.1:8765

The script replays the recorded arguments without new model inference and verifies all five outputs and the study expression query. The study table retains all nine lineages, while the plotted table includes the six with at least 100 profiles. The atlas graphic and the tissue map in A use the named atlas bins and a section from Figure 6. The omics symbols are illustrative. No participant-level data are included.
""")
(
    src / "replay.py"
).write_text("""import sys,json,urllib.request as req,urllib.parse as parse,csv,math
from pathlib import Path
d=Path(__file__).resolve().parent
base=sys.argv[1] if len(sys.argv)>1 else 'http://127.0.0.1:8765'
assert parse.urlsplit(base).hostname in ['127.0.0.1','localhost']
op=req.build_opener(req.ProxyHandler({}))
for row in json.loads((d/'HiMOAgent.json').read_text()):
 r=req.Request(base+'/api/replay29',data=json.dumps(dict(plan=row['plan'])).encode(),headers={'Content-Type':'application/json'})
 fresh=json.loads(op.open(r,timeout=20).read())
 assert fresh['results']==row['results'] and fresh['version']==row['version']
 print(row['panel'],row['question'],'verified')
u=base+'/api/himo29/plot?'+parse.urlencode(dict(key='sc_81',q='S100A12 VCAN S100A8 S100A9 APOBEC3A KCNJ15'))
rows=json.loads(op.open(u,timeout=20).read())['rows']
ref=list(csv.DictReader((d/'C_all_lineages.tsv').open(),delimiter='\\t'))
assert len(ref)==len(rows)==54
for x,y in zip(rows,ref):
 for k in ('project','lineage','gene','profiles','measured'):assert str(x[k])==y[k]
 assert math.isclose(x['mean'],float(y['mean']),abs_tol=1.e-10)
print('Verified all 54 gene and lineage combinations.')
""")
figdir = HERE / "output/F9"
with zipfile.ZipFile(f / "Figure9_panels.zip", "w", zipfile.ZIP_DEFLATED) as z:
    for f0 in sorted((figdir / "panels").glob("*.pdf")):
        z.write(f0, "panels/" + f0.name)
    z.write(f / "Figure9.pdf", "Figure9.pdf")
    z.write(DIR / "legend9.md", "Figure9_legend.md")
    for f0 in sorted(src.iterdir()):
        if f0.is_file():
            z.write(f0, "evidence/" + f0.name)
with zipfile.ZipFile(f / "Figure9_panels.zip") as z:
    assert z.testzip() is None
