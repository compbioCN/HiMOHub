"""HiMOHub HTTP application. Start from a prepared runtime with Python 3.11 or later."""

from pathlib import Path
import sys, os, re, io, json, csv, threading, importlib.util, argparse

os.environ.setdefault("NUMPY_MADVISE_HUGEPAGE", "0")
from urllib.parse import urlsplit, parse_qs

P = Path(__file__).resolve().parent
if P.name in (
    "HiMOHub_step42",
    "HiMOHub_step44",
    "HiMOHub_step46",
    "HiMOHub_step47",
    "HiMOHub_step48",
    "HiMOHub_step50",
    "HiMOHub_step51",
):
    P = P.parent / "HiMOHub_step30/portal31"
W = P.parent
spec = importlib.util.spec_from_file_location("v29", W.parent / "HiMOHub_step29/portal/server29.py")
v29 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v29)
v27 = v29.v27
for folder in (
    P,
    W,
    W / "portal",
    W / "extra31",
    W / "multi31",
    W / "bulk31",
    W / "spatial31",
    W / "sc30",
    W / "extra30",
    W / "spatial30",
    W / "signature30",
):
    sys.path.insert(0, str(folder))
import browse30 as b
import assets30, service_sp31

service_sp31.install()
sys.path.insert(0, str(W.parent / "HiMOHub_step37/static"))
import static37

static37.install(assets30, service_sp31)

import importlib

mods31 = {
    "sp31": "service_sp31",
    "bk31": "service_bk31",
    "ex31": "service_ex31",
    "mx31": "service_mx31",
}
lock = threading.BoundedSemaphore(3)
pages = {
    "/analysis",
    "/",
    "/datasets",
    "/diseases",
    "/study",
    "/gene",
    "/compare",
    "/spatial",
    "/survival",
    "/assay",
    "/statistics",
    "/documentation",
    "/research",
    "/downloads",
}
# A frozen allowlist selects the deployed version of each browser asset.
# Earlier builds overlaid successive public directories at server startup.
with (W.parent / "frontend.tsv").open(encoding="utf-8", newline="") as manifest:
    assets = {
        row["route"].removeprefix("/v30/"): W.parent / row["path"]
        for row in csv.DictReader(manifest, delimiter="\t")
        if row["route"].startswith("/v30/")
    }

V37 = W.parent / "HiMOHub_step42/assets"
sys.path.insert(0, str(V37.parent / "clinical"))
import service42

service42.install(b)
static37.visual = lambda i: V37.parent / "visual42" / f"{static37._study(i)}.zip"
V44 = W.parent / "HiMOHub_step44"
for sub in ["analysis", "matrix", "meta", "assets"]:
    directory = V44 / sub
    sys.path.insert(0, str(directory))
_compare_path256 = (W.parent / "HiMOHub_step99/cost256/compare44.py").resolve()
sys.path.insert(0, str(_compare_path256.parent))
try:
    import compare44
finally:
    sys.path.remove(str(_compare_path256.parent))
if Path(compare44.__file__).resolve() != _compare_path256:
    raise RuntimeError("Unexpected comparison module location")
import order44

visible = set(json.loads((V44 / "counts/visible_idx.json").read_text()))


def classify44(r):
    if int(r["idx"]) == 3136:
        return {**r, "pmid": []}
    if int(r["idx"]) != 439:
        return r
    return {
        **r,
        "assay": "Microarray",
        **({"platform": ["Expression profiling by array · GPL21185"]} if "platform" in r else {}),
    }


public = [classify44(r) for r in b.ROWS if r["idx"] in visible]
with (W.parent / "HiMOHub_step48/portal/release/design46.tsv").open() as fp:
    first44 = {}
    for x in csv.DictReader(fp, delimiter="\t"):
        if int(x["eligible_pairs"]):
            first44.setdefault(int(x["idx"]), {x["kind"]: x["key"]})
assert len(first44) == 979
public = [
    {**r, **({"contrast44": first44[r["idx"]]} if r["idx"] in first44 else {})} for r in public
]
assert len(public) == len(visible) and sum(r["sc"] is not None for r in public) == 260
summary44 = json.loads((V44 / "counts/audit44.json").read_text())["totals"]
diseases44 = [
    dict(d, entries=sum(d["disease_id"] in r["codes"] for r in public)) for d in b.C["diseases"]
]
public_cat = dict(
    b.C,
    rows=public,
    diseases=diseases44,
    coverage44={k: summary44[k] for k in ["matrix_or_map", "result_only"]},
    assays=[t for t in b.C["assays"] if any(r["assay"] == t for r in public)],
    bykey={k: v for k, v in b.C["bykey"].items() if v in visible},
)
details = (
    json.loads((V44 / "meta/metadata44.json").read_text())
    if (V44 / "meta/metadata44.json").exists()
    else {}
)
if "3136" in details:
    details["3136"]["papers"] = [
        dict(
            pmid="34940582",
            doi="10.3390/metabo11120824",
            title="Candidate article matched by title · " + details["3136"]["title"],
            journal="Metabolites",
            year="2021",
            pmcid="PMC8706490",
        )
    ]
details["439"]["platform"] = "Expression profiling by array · GPL21185"
flags44 = json.loads((V44 / "analysis/flags.json").read_text())
V46 = W.parent / "HiMOHub_step46"
for sub in ("", "clinical", "spatial", "omics"):
    sys.path.insert(0, str(V46 / sub))
pages.update(("/tools", "/spatial-protein", "/comparisons", "/evidence"))
import sc_service30

assert Path(sc_service30.__file__).parent == V46
import cached46, clinical46, spatial46, omics46

omics46.DATA = W.parent / "HiMOHub_step48/portal/regions"
clinical46.install(b, service42, compare44, flags44)
V47 = W.parent / "HiMOHub_step47"
V48 = W.parent / "HiMOHub_step48"
V50 = W.parent / "HiMOHub_step50"
V51 = W.parent / "HiMOHub_step51/portal"
sys.path.insert(0, str(V51))
import api51

R47 = V48 / "portal/release"
pages.add("/replication")
for sub in ("groups", "single", "extra47"):
    sys.path.insert(0, str(V47 / sub))
import groups47, compare47, more47

groups47.install(cached46)
more47.install(cached46)
sys.path.insert(0, str(V48 / "portal"))
import review48

review48.install(cached46)
compare47.install(compare44)
sys.path.insert(0, str(W.parent / "HiMOHub_step58"))
import navigation58

V59 = W.parent / "HiMOHub_step59"
sys.path.insert(0, str(V59))
V65 = W.parent / "HiMOHub_step65"
for child in ["agent", "arrays"]:
    sys.path.insert(0, str(V65 / child))
import array59

array59.install(cached46)
import arrays65

arrays65.install(array59, cached46)
if (V59 / "release/contrasts.json").exists():
    R47 = V59 / "release"
if (V65 / "arrays/release/contrasts.json").exists():
    R47 = V65 / "arrays/release"
examples47 = {
    "/workspace/clusters.tsv": V47 / "refs/demo47.tsv",
    "/workspace/bulk.tsv": V47 / "sample/bulk.tsv",
    "/workspace/groups.tsv": V47 / "sample/groups.tsv",
    "/workspace/reference.json": V47 / "refs/reference47.json",
}
for key50 in ("cluster", "bulk", "counts", "protein", "beta", "metabolite", "microbe", "other"):
    for suffix50 in (".tsv", ".zip") if key50 == "cluster" else (".tsv", "-groups.tsv", ".zip"):
        examples47["/workspace/examples/" + key50 + suffix50] = (
            V50 / "examples" / (key50 + suffix50)
        )
public_cat["de"] = b.C["de"]
public_cat["special46"] = {}
views46 = set()
for tool in omics46.api({"view": "meta"})["tools"]:
    views46.add(tool["view"])
    for d in tool["datasets"]:
        assert d["idx"] in visible
        out = public_cat["special46"].setdefault(d["idx"], [])
        if not any(v["view"] == tool["view"] for v in out):
            out.append(dict(view=tool["view"], id=d["id"], title=tool["title"]))
for t in b.S:
    i = t["id"]
    z = details[str(t["idx"])]
    z["counts"] = [r for r in z["counts"] if r[0] != "Donor IDs in atlas"]
    if t["donors"]:
        z["counts"].append(["Donor IDs in atlas", t["donors"]])
    t["paths44"] = len(json.loads((order44.BASE / f"{i}.json").read_text()))
    t["fixed44"] = 0
    t.update(flags44[str(i)])
with (W.parent / "HiMOHub_step27/cellstate/path_index.tsv").open() as f:
    for r in csv.DictReader(f, delimiter="\t"):
        b.S[int(r["id"])]["fixed44"] += 1
types = {".css": "text/css", ".js": "text/javascript", ".svg": "image/svg+xml"}

V63 = W.parent / "HiMOHub_step63"
sys.path.insert(0, str(V63))
import annotation63, seurat_service30

annotation63.install(b, navigation58)
if (V65 / "visual42" / "ready.json").is_file():
    static37.visual = lambda i: V65 / "visual42" / f"{static37._study(i)}.zip"
if (V65 / "extra31" / "ready.json").is_file():
    static37.networks = lambda i: V65 / "extra31" / str(static37._study(i)) / "networks.pdf"
V67 = W.parent / "HiMOHub_step67"
for loc in ("", "markers", "extra", "trajectory", "donors", "atlas", "workbook"):
    sys.path.insert(0, str(V67 / loc))
R47 = V67 / "workbook"
static37.visual = lambda i: V67 / "visual42" / f"{static37._study(i)}.zip"
annotation63.inventory(sc_service30, assets30, static37)
V66 = W.parent / "HiMOHub_step66"
sys.path.insert(0, str(V66 / "agent"))
import marker67, portal67, extra67, order67, donor67, atlas67, programs67

marker67.install(b.sc, sc_service30)
portal67.install(b, public_cat, service42, annotation63, navigation58)
donor67.install()
public_cat["de"] = b.C["de"]
extra67.install()
order67.install(order44, b)
atlas67.install(v27, assets)
V68 = W.parent / "HiMOHub_step68"
sys.path[:0] = [str(V68 / "agent"), str(V68 / "evidence")]
import research68 as research66

assistant65 = research66.Research(b, public_cat, details, v29)
V69 = W.parent / "HiMOHub_step69"
sys.path[:0] = [str(V69 / "service"), str(V69 / "immune")]
import web69, immune69, bind69

pages.add("/program-compare")
release69 = web69.Release(public_cat, assets, types, b.sym)
bind69.connect(assistant65, release69, immune69)
from bulk69 import UNTESTED

release69.catalog_only = UNTESTED
assert len(release69.byprogram) + len(UNTESTED) == 85 and all(
    t in assistant65.programs for t in UNTESTED.values()
)
V70 = W.parent / "HiMOHub_step70"
sys.path[:0] = [str(V70 / "clinical"), str(V70 / "agent"), str(V70 / "perf"), str(V70)]
import web70

web70.install(assistant65, release69)
V71 = W.parent / "HiMOHub_step71"
sys.path[:0] = [str(V71), str(V71 / "scope"), str(V71 / "coverage")]
import scoped71, web71

scoped71.install(assistant65, release69, public_cat)
V72 = W.parent / "HiMOHub_step72"
sys.path[:0] = [str(V72), str(V72 / "clinical"), str(V72 / "replay")]
V74 = W.parent / "HiMOHub_step74"
sys.path[:0] = [str(V74), str(V74 / "engine")]
import answers74 as answers72

comparison72 = answers72.install(assistant65, public_cat, compare44, cached46, details)
V73 = W.parent / "HiMOHub_step73"
sys.path.insert(0, str(V73))
import answers73

atlas73 = answers73.install(b.sc, sc_service30, assistant65, service42)
import engine74

engine74.install(globals())
V75 = W.parent / "HiMOHub_step75"
sys.path[:0] = [str(V75), str(V75 / "engine")]
import engine75, answers75

engine75.install(globals())
answers75.install(assistant65)
V76 = W.parent / "HiMOHub_step76"
sys.path[:0] = [str(V76), str(V76 / "engine")]
import engine76

engine76.install(globals())
V77 = W.parent / "HiMOHub_step77"
sys.path[:0] = [str(V77), str(V77 / "engine")]
import engine77, answers77

engine77.install(globals())
answers77.install(assistant65, atlas73)
V78 = W.parent / "HiMOHub_step78"
sys.path[:0] = [str(V78), str(V78 / "engine")]
import engine78, answers78

engine78.install(globals())
answers78.install(assistant65, atlas73)
V79 = W.parent / "HiMOHub_step79"
sys.path[:0] = [str(V79), str(V79 / "clinical"), str(V79 / "scope"), str(V79 / "lookup")]
import clinical79, links79, scope79, lookup79

clinical79.install(assistant65)
links79.install(assistant65)
scope79.install(assistant65, atlas73)
lookup79.install(assistant65, release69)
V80 = W.parent / "HiMOHub_step80"
sys.path[:0] = [str(V80), str(V80 / "engine")]
import answers80, engine80

program80 = engine80.Engine(release69)
answers80.install(assistant65, release69, program80)
V81 = W.parent / "HiMOHub_step81"
sys.path[:0] = [str(V81), str(V81 / "engine")]
import engine81, tissue81, answers81, wait81

wait81.install(assistant65)
tissues81 = engine81.Engine(b)
tissueqa81 = answers81.install(assistant65, tissues81)
from privacy import privacy81

privacy81.install(assistant65)

V83 = W.parent / "HiMOHub_step83"
sys.path.insert(0, str(V83))
import standard83, answer83

answer83.install(assistant65, tissueqa81)
V84 = W.parent / "HiMOHub_step84"
sys.path.insert(0, str(V84))
import models84

models84.install(assistant65, public_cat, b.sc._GENEMAP)
V85 = W.parent / "HiMOHub_step85"
sys.path.insert(0, str(V85))
import scope85

scope85.install(assistant65, tissueqa81, b.sc._GENEMAP)
V86 = W.parent / "HiMOHub_step86"
sys.path.insert(0, str(V86))
import free86
from verify86 import fast87

fast87.install(assistant65)
free86.install(assistant65)
privacy81.install(assistant65)
V87 = W.parent / "HiMOHub_step87"
sys.path.insert(0, str(V87))
from direction87 import direction87

direction87.install(assistant65)
import precision87

precision87.install(assistant65)
from quality87 import multi87

multi87.install(assistant65)
privacy81.install(assistant65)
V88 = W.parent / "HiMOHub_step88"
sys.path.insert(0, str(V88))
import flow88
from panel88 import panel88
from recall88 import recall88

panel88.install(assistant65)
recall88.install(assistant65)
flow88.install(assistant65)
privacy81.install(assistant65)
V89 = W.parent / "HiMOHub_step89"
sys.path.insert(0, str(V89))
import speed89
from sources89 import sources89
from guard89 import guard89

sources89.install(assistant65)
guard89.install(assistant65)
speed89.install(assistant65)
privacy81.install(assistant65)
V90 = W.parent / "HiMOHub_step90"
sys.path.insert(0, str(V90))
V91 = W.parent / "HiMOHub_step91"
sys.path.insert(0, str(V91))
import partial91

partial91.install(assistant65)
privacy81.install(assistant65)
V93 = W.parent / "HiMOHub_step93"
sys.path.insert(0, str(V93))
import projects92

projects92.install(assistant65)
privacy81.install(assistant65)
V95 = W.parent / "HiMOHub_step95"
sys.path.insert(0, str(V95))
import criteria94

criteria94.install(assistant65)
privacy81.install(assistant65)
V96 = W.parent / "HiMOHub_step96"
sys.path.insert(0, str(V96))
import names96

names96.install(assistant65)
privacy81.install(assistant65)
V97 = W.parent / "HiMOHub_step97"
sys.path.insert(0, str(V97))
import slash97

slash97.install(assistant65)
privacy81.install(assistant65)
V98 = W.parent / "HiMOHub_step98"
sys.path.insert(0, str(V98))
import spacing98

spacing98.install(assistant65)
privacy81.install(assistant65)
V99 = W.parent / "HiMOHub_step99"
sys.path.insert(0, str(V99))
import guard99

guard99.install(assistant65)
privacy81.install(assistant65)

V101 = W.parent / "HiMOHub_step101"
sys.path.insert(0, str(V101))
import topics101

topics101.install()

sys.path.insert(0, str(W.parent / "HiMOHub_step99"))
import population102

population102.install(assistant65)
privacy81.install(assistant65)

from speed103 import fast103

fast103.install(release69, visible)
V104 = W.parent / "HiMOHub_step104"
sys.path.insert(0, str(V104))
import strata104

strata104.install(assistant65)
import align105

align105.install(assistant65)
privacy81.install(assistant65)

from speed106 import compact106

compact106.install(release69)
V106 = W.parent / "HiMOHub_step106"
sys.path.insert(0, str(V106))
import default107, drill106

default107.install(assistant65)
drill106.install(assistant65)
privacy81.install(assistant65)

from arrays107 import arraystats107

arraystats107.install(array59, cached46)
import array237

array237.install(array59, cached46)
R47 = array237.WORKBOOK
sys.path.insert(0, str(W.parent / "HiMOHub_step426/downloads"))
import catalog426

portable426 = catalog426.Catalog(R47)
V108 = W.parent / "HiMOHub_step108"
sys.path.insert(0, str(V108))
import threshold108

threshold108.install(assistant65)

V112 = W.parent / "HiMOHub_step112"
sys.path.insert(0, str(V112))
import joint112

joint112.install(assistant65)

from reply140 import finder as finder117
import terms119
import mucosa118

mucosa118.install(assistant65)
finder117.install(assistant65)
terms119.install(assistant65)
privacy81.install(assistant65)

import scope121
from long122 import follow122

scope121.install(assistant65)
follow122.install(assistant65)
privacy81.install(assistant65)

from reply140 import detection as select123
import labels124

labels124.install(assistant65, finder117)
select123.install(assistant65, tissues81)
privacy81.install(assistant65)
V126 = W.parent / "HiMOHub_step126"
sys.path.insert(0, str(V126))
import cross126, controls127, follow128

follow128.install(assistant65)
controls127.install(assistant65)
cross126.install(assistant65)
import scope130

scope130.install(assistant65, select123, tissues81)
privacy81.install(assistant65)

import newcube129 as groups129

import clarify139 as extended132
import reuse133 as groups129

extended132.install(assistant65)
privacy81.install(assistant65)

import ask147

ask147.install(assistant65)
import anchor151

anchor151.install(assistant65)
privacy81.install(assistant65)

import clinical158

clinical158.install(assistant65)
privacy81.install(assistant65)

import tasks159

tasks159.install(assistant65, tissues81)
privacy81.install(assistant65)

import visits161

visits161.install(assistant65)
privacy81.install(assistant65)

import corr164
from corr164 import display as precision164

corr164.install(b)
precision164.install(tasks159.questions68)

import corr165

corr165.install(assistant65, tissues81)
privacy81.install(assistant65)

import class167

class167.install(assistant65)
privacy81.install(assistant65)

import within172

within172.install(b)

import scope174

scope174.install(assistant65, tissues81)
privacy81.install(assistant65)

import seed175

seed175.install(b)

import cells177

cells177.install(b, tissues81)

import ask178

ask178.install(assistant65, tissues81)
privacy81.install(assistant65)

import top179

top179.install(assistant65, tissues81)
privacy81.install(assistant65)

import strata181

strata181.install(b, tissues81)

import rank182

rank182.install(assistant65, tissues81)
privacy81.install(assistant65)

import mobile183

import paired184

paired184.install(b)

import rerank185

rerank185.install(assistant65, tissues81)
privacy81.install(assistant65)

import compare186

compare186.install(assistant65, tissues81)
privacy81.install(assistant65)

import batch192

batch192.install(b, tissues81)

import ask193

ask193.install(assistant65, tissues81)
import why199

why199.install(assistant65)
import shared207

shared207.install(b)
import agent210

agent210.install(assistant65, tissues81)
import therapy211

therapy211.install(assistant65)
import count213

count213.install(assistant65, b)
import leaders215

leaders215.install(assistant65, b)
import floors216

floors216.install(assistant65, tissues81)
import scoped223

scoped223.install(assistant65)
import coverage228

coverage228.install(assistant65)
import subtypes232

subtypes232.install(assistant65, b)
import focus236

focus236.install(service_sp31)
import pick238

pick238.install(assistant65, b)
import region240

region240.install(assistant65)
import within245

within245.install(assistant65, b)
import mix246

mix246.install(assistant65)
import scope250

scope250.install(assistant65, b)
import original251

original251.install(cached46.svc.bulk)
import shared254

shared254.install(assistant65, b)
import assay255

assay255.install(cached46.svc.bulk)
import links258

links258.install(cached46.svc.bulk)
import sections260

sections260.install(assistant65)
import export264

export264.install(cached46.svc.bulk, b.assays)
import withdraw265

withdraw265.install(assistant65)
import compare267

compare267.install(cached46.svc.bulk)
import delta269

delta269.install(assistant65)
import groups270

groups270.install(cached46)
import tissue274

tissue274.install(cached46)
import pair275

pair275.install(cached46)
import viability281

viability281.install(cached46)
import pathgroups282

pathgroups282.install(cached46)
import profile284

profile284.install(cached46, assistant65)
import bowel286

bowel286.install(cached46)
import sensitivity288

sensitivity288.install(cached46, assistant65)
import cohorts289

cohorts289.install(cached46)
import matchapi291

matchapi291.install(cached46, assistant65)
import molecule292

molecule292.install(assistant65)
import methyl293

methyl293.install(assistant65)
import switch297

switch297.install(assistant65)
import fluids295

fluids295.install(assistant65)
import source294

source294.install(assistant65)
import rna297

rna297.install(assistant65)
import explain298

explain298.install(assistant65)
import transcript300

transcript300.install(assistant65)
import focus303

focus303.install(assistant65, comparison72)
import colon304

colon304.install(cached46)
import view306

view306.install(assistant65, comparison72)
import subset307

subset307.install(assistant65)
import colon310

colon310.install(assistant65, comparison72)
import samples311

samples311.install(assistant65, comparison72)
import paired316

paired316.install(assistant65, comparison72)
import donors321

donors321.install(assistant65, comparison72)
import reason326

reason326.install(donors321)
import multi325, speed331

speed331.install(multi325)
import paired335

paired335.install(multi325)
import coverage347

coverage347.install(multi325)
import regions353

regions353.install(multi325)
import spatial361

spatial361.install(multi325)
import blocks365

blocks365.install(multi325)
import panel322, panels366

panels366.install(panel322)
import check334

check334.install(assistant65)
import space340, spatial_service30 as sp340

space340.install(assistant65, sp340)
import follow337

follow337.install(assistant65)
import sensitivity338

sensitivity338.install(assistant65)
import compute339

compute339.install(cached46, compare44)
import context341

context341.install(assistant65)
import reset341

reset341.install()
import skin342

skin342.install(assistant65)
import estimable344

estimable344.install(assistant65)
import plan346

plan346.install(assistant65)
import shared348

shared348.install(assistant65)
import controls349

controls349.install(assistant65)
import pick352

pick352.install(assistant65)
import missing354

missing354.install(assistant65)
import opposite356

opposite356.install(assistant65)
import donors358

donors358.install(assistant65)
import handoff359

handoff359.install(assistant65)
import metric360

metric360.install(assistant65)
import paired363

paired363.install(assistant65)
import explain368

explain368.install(assistant65)
import combined369

combined369.install(assistant65)
import omission373

omission373.install(assistant65)
import compare379

compare379.install(assistant65)
import harmonize383

harmonize383.install(assistant65)
import ask391

ask391.install(assistant65)
import ask398

ask398.install(assistant65)
import ask403

ask403.install(assistant65)
import ask409

ask409.install(assistant65)
import limits413

limits413.install(assistant65)
import excess414

excess414.install(assistant65)
import ask420, switch421

switch421.install(ask420)
ask420.install(assistant65)
sys.path.insert(0, str(W.parent / "HiMOHub_step426/agent"))
import evidence426

evidence426.install(assistant65, v29)
import latency190

latency190.install(assistant65)
privacy81.install(assistant65)

from functools import lru_cache as memo200


@memo200(maxsize=1)
def inventory200():
    # Public release catalogues only. The tab and all user inputs stay out of this summary.
    import sc_service30 as sc, spatial_service30 as sp

    status = release69.summaries.get(("/api/sc30", "view=status"))
    cells = (json.loads(status[0]) if status else sc.query({"view": "status"}))["h5ad"]
    bulk = len(sc.query({"view": "bulk_index"})["entries"])
    catalogue = sp.query({"view": "list"})
    return dict(
        h5ad=cells,
        bulk=bulk,
        sections=len(catalogue["samples"]),
        positions=sum(r["n"] for r in catalogue["samples"]),
        projects=catalogue["projects"],
    )


def catalog203(h, u, data):
    # Keep the previous JSON representation for non-browser clients and the old filter path for every query.
    raw = json.dumps(data, ensure_ascii=False, allow_nan=False).encode()
    packet = release69.summaries.setdefault((u.path, u.query), web69.object_data(raw))
    return web69.deliver(h, packet, "application/json")


import labels204

labels204.install(static37, assets30)

import info208

info208.install(b, public_cat, service42, release69)

import study217


def reference239(data, query, de):
    """Include just one saved, already tested donor expression model. No arbitrary paths."""
    import base64, json, re, zlib

    match = re.fullmatch(r"rna239=([A-Za-z0-9_.-]{1,190})&reverse71=([01])", query)
    if not match or data.count(b"</head>") != 1:
        return data
    key, rev = match.groups()
    try:
        sources = [
            p
            for p in de.getdata()["projects"].values()
            for c in p["contrasts"]
            for m in c["models"]
            if m["key"] == key
        ]
        if len(sources) != 1:
            return data
        p = sources[0]
        sid = str(p["id"])
        c, m, f = de.getmodel({"id": sid, "model": key}, p)
        if m["key"] != key or m["level"] not in ("all", "class", "subtype"):
            return data
        x, y = m["n_case"], m["n_ref"]
        if (x != y if c["paired"] else False) or (x if c["paired"] else x + y) != m["n_donors"]:
            return data
        rows = de._gene_rows(f)
        if not rows or len(rows) != m["genes"]:
            return data
        first, second = c["case"], c["ref"]
        if rev == "1":
            first, second, x, y = second, first, y, x
            rows = [(g, -v, -hi, -lo, pval, q, mean, -t) for g, v, lo, hi, pval, q, mean, t in rows]
        meta = [
            sid,
            p["project"],
            c["key"],
            key,
            m["level"],
            m["label"],
            c["tissue"],
            c["mode"],
            "paired" if c["paired"] else "independent",
            first,
            second,
            x,
            y,
            m["n_donors"],
            m["profiles"],
            m["genes"],
            "log2_fold_change",
            "group_1_minus_group_2",
            "reverse" if rev == "1" else "forward",
            "/study?id=" + sid + "&tab=genes&model=" + key + "&reverse71=" + rev,
        ]
        raw = json.dumps(
            [list(map(str, meta)), rows], ensure_ascii=False, allow_nan=False, separators=(",", ":")
        ).encode()
        if len(raw) > 16 * 1024**2:
            return data
        payload = base64.b64encode(zlib.compress(raw, 1))
    except (ValueError, KeyError, IndexError, TypeError, OSError, OverflowError):
        return data
    # Alphabet restricted by base64. This is inert text, not executable script.
    return data.replace(
        b"</head>", b'<template id="model239">' + payload + b"</template></head>", 1
    )


V244 = W.parent / "HiMOHub_step244"


def quality252(headers):
    """Return permission to send gzip and identity. An explicit coding overrides *."""
    import re

    quality = {}
    for field in headers.get_all("Accept-Encoding", []):
        for item in field.lower().split(","):
            coding, sep, params = item.partition(";")
            coding = coding.strip()
            if coding not in ("gzip", "identity", "*"):
                continue
            value = 1.0
            if sep:
                match = re.fullmatch(r"q\s*=\s*(0(?:\.[0-9]{0,3})?|1(?:\.0{0,3})?)", params.strip())
                value = float(match[1]) if match else 0.0
            # A zero anywhere on that coding wins, including repeated field lines.
            quality[coding] = min(value, quality.get(coding, 1.0))
    weight = quality.get("gzip", quality.get("*", 0.0))
    identity = quality.get("identity", quality.get("*", 1.0) > 0)
    return weight > 0 and weight >= quality.get("identity", 0.0), identity > 0


def bytes252(raw, can_gzip, can_identity):
    import gzip

    if not can_gzip:
        return (raw, False) if can_identity else (None, False)
    if not can_identity or len(raw) >= 2048:
        packed = gzip.compress(raw, compresslevel=1, mtime=0)
        if not can_identity or len(packed) * 10 <= len(raw) * 9:
            return packed, True
    return raw, False


def model252(h, u, d, data):
    """Called only on /api/compare44, after query validation and assistant capture."""
    if (
        h.command != "GET"
        or not d.get("model")
        or not isinstance(data, dict)
        or data.get("mode") != "model"
        or d.keys() - {"id", "model", "reverse", "view"}
        or d.get("view", "genes") != "genes"
        or d.get("reverse", "0") not in ("0", "1")
        or len(d) != len(u.query.split("&"))
        or not re.fullmatch(r"0|[1-9][0-9]{0,2}", d.get("id", ""))
        or not re.fullmatch(r"[A-Za-z0-9_.-]{1,190}", d["model"])
    ):
        return h.js(data)
    return respond333(h, data)


def matrix333(h, u, d, data):
    # Only public named comparisons. Leave pasted features and user-selected columns alone.
    if (
        h.command != "GET"
        or d.get("view") != "compare"
        or len(d) != len(u.query.split("&"))
        or d.keys() - {"idx", "key", "view", "field", "a", "b", "level"}
        or not all(d.get(k) for k in ("field", "a", "b"))
        or d["field"] == "Custom columns"
        or not re.fullmatch(r"[0-9]{1,6}", d.get("idx", ""))
        or not re.fullmatch(r"[A-Za-z0-9._-]{1,128}", d.get("key", ""))
        or d.get("level", "gene") not in ("gene", "probe")
        or not isinstance(data, dict)
        or not isinstance(data.get("rows"), list)
        or not data.get("summary")
    ):
        return h.js(data)
    return respond333(h, data)


def respond333(h, data):
    # Same serialization as Handler29.js. Never cache the response or the assistant token.
    raw = json.dumps(data, ensure_ascii=False, allow_nan=False).encode("utf-8")
    body, used = bytes252(raw, *quality252(h.headers))
    h.send_response(406 if body is None else 200)
    if body is None:
        body = b""
    h.send_header("Content-Type", "application/json;charset=utf-8")
    h.send_header("X-Content-Type-Options", "nosniff")
    h.send_header("Referrer-Policy", "no-referrer")
    h.send_header("Cache-Control", "no-store")
    h.send_header(
        "Content-Security-Policy",
        "default-src 'none'; img-src 'self' data:; style-src 'self' 'unsafe-inline'; script-src 'self'; connect-src 'self'; base-uri 'none'; object-src 'none'; frame-ancestors 'none'; form-action 'none'",
    )
    h.send_header("Vary", "Accept-Encoding")
    if used:
        h.send_header("Content-Encoding", "gzip")
    h.send_header("Content-Length", str(len(body)))
    h.end_headers()
    h.wfile.write(body)


def tsv(rows):
    it = iter(rows)
    r = next(it, None)
    if not r:
        return
    stream = io.StringIO()
    w = csv.writer(stream, delimiter="\t", lineterminator="\n")
    w.writerow(r.keys())

    def put(v):
        if isinstance(v, str) and v[:1] in ("=", "+", "@", "-"):
            return "'" + v
        return v

    w.writerow([put(x) for x in r.values()])
    for a in it:
        w.writerow([put(a.get(k)) for k in r])
        if stream.tell() > 65536:
            yield stream.getvalue().encode()
            stream.seek(0)
            stream.truncate()
    yield stream.getvalue().encode()


def export_rows(d):
    for r in b.rows(d):
        yield dict(project=b.ROWS[b.S[r["id"]]["idx"]]["project"], **r)


def no():
    raise ValueError("Unknown operation")


import aliases373

aliases373.install(release69)
import exact378

exact378.install(release69)
import probe381

probe381.install(cached46, array59)
import arrayalias387

arrayalias387.install(cached46, array59)
import unify389

unify389.install(cached46, array59)
import unialias390

unialias390.install(release69)


class Handler30(v29.Handler29):
    def send(self, status, body, mime="text/plain", extra=""):
        if status == 200 and mime == "text/html":
            path = urlsplit(self.path).path
            if path in pages or path.rstrip("/") in (
                "/classic",
                "/validation28",
                "/agent",
                "/atlas-clusters",
            ):
                body = mobile183.frame(path, navigation58.frame(path, body))
                if path == "/analysis":
                    body = tissue81.frame(body)
                if path in pages:
                    body = release69.versioned(
                        self,
                        web71.frame(
                            "/study" if path in ("/assay", "/spatial") else path,
                            web70.frame(path, research66.frame(body)),
                        ),
                    )
        return super().send(status, body, mime, extra)

    def attach(self, name, mime):
        name = re.sub(r"[^A-Za-z0-9_.-]", "_", name)[:150]
        self.send_header("Content-Type", mime)
        self.send_header("Content-Disposition", 'attachment; filename="' + name + '"')
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Content-Security-Policy", "default-src 'none'")

    def stream(self, filename, mime, chunks, encoding370=None):
        if self.path.startswith(("/api/matrix44/download?", "/api/bk31/download?")):
            import transport370

            encoding370, chunks = transport370.prepare(self, filename, mime, chunks, quality252)
            if encoding370 == "reject":
                self.send_response(406)
                self.send_header("Vary", "Accept-Encoding")
                self.send_header("Cache-Control", "no-store")
                self.send_header("Content-Length", "0")
                self.end_headers()
                return
        it = iter(chunks)
        first = next(it, None)
        if first is None:
            return self.send(404, "No results")
        self.close_connection = True
        self.send_response(200)
        self.attach(filename, mime)
        if encoding370:
            self.send_header("Vary", "Accept-Encoding")
        if encoding370 == "gzip":
            self.send_header("Content-Encoding", "gzip")
        self.send_header(
            "Transfer-Encoding", "chunked"
        ) if self.protocol_version == "HTTP/1.1" else self.send_header("Connection", "close")
        self.end_headers()

        def put(z):
            if not z:
                return
            if self.protocol_version == "HTTP/1.1":
                self.wfile.write(("%x\r\n" % len(z)).encode() + z + b"\r\n")
            else:
                self.wfile.write(z)

        try:
            put(first)
            for z in it:
                put(z)
            if self.protocol_version == "HTTP/1.1":
                self.wfile.write(b"0\r\n\r\n")
        except Exception as ex:
            if not isinstance(ex, (BrokenPipeError, ConnectionResetError)):
                print("stream failed:", type(ex).__name__, filename)
        finally:
            if hasattr(it, "close"):
                it.close()

    def h5ad(self, path, head=False):
        n = path.stat().st_size
        lo = 0
        hi = n - 1
        rng = self.headers.get("Range")
        if rng:
            match = re.fullmatch(r"bytes=(\d*)-(\d*)", rng.strip())
            if match and any(match.groups()):
                a, b = match.groups()
                lo = int(a) if a else max(0, n - int(b))
                if a and b:
                    hi = min(hi, int(b))
            else:
                lo = n
            if lo > hi:
                self.send_response(416)
                self.send_header("Content-Range", f"bytes */{n}")
                self.end_headers()
                return
        with path.open("rb") as f:
            self.send_response(206 if rng else 200)
            suffix = (
                "_Figures"
                if path.parent.name in ("visual30", "visual42")
                else "_Seurat"
                if path.parent.name == "results"
                else ""
            )
            self.attach("HiMOHub_" + path.stem + suffix + path.suffix, "application/octet-stream")
            self.send_header("Accept-Ranges", "bytes")
            if rng:
                self.send_header("Content-Range", f"bytes {lo}-{hi}/{n}")
            self.send_header("Content-Length", str(hi - lo + 1))
            self.end_headers()
            if head:
                return
            f.seek(lo)
            left = hi - lo + 1
            while left:
                z = f.read(min(1024 * 1024, left))
                if not z:
                    break
                self.wfile.write(z)
                left -= len(z)

    def do_POST(self):
        if self.path == "/api/research65":
            return assistant65.post(self)
        if self.path != "/api/map51":
            return super().do_POST()
        if not v29.local(self):
            return self.send(403, "Local requests only")
        return api51.upload(self)

    def do_HEAD(self):
        if self.path == study217.ROUTE:
            return self.do_GET()
        if self.path.startswith("/api/sc30/download?") and parse_qs(urlsplit(self.path).query).get(
            "view"
        ) in (["h5ad"], ["figures"], ["seurat"]):
            return self.do_GET()
        self.send_error(405)

    def do_GET(self):
        if not v29.local(self):
            return self.send(403, "Local requests only")
        if len(self.path) > 5000:
            return self.send(414, "Long request")
        try:
            u = urlsplit(self.path)
            p = u.path
            if p.startswith("/api/finder400/"):
                import quick404

                return quick404.endpoint(self, u, quality252, respond333)
            if p.startswith("/api/rank405/"):
                import robust405

                return robust405.endpoint(self, u, quality252)
            if p == "/api/intervals422/genes.tsv":
                import intervals422

                return intervals422.endpoint(self, u, quality252)
            if p.startswith("/api/serial407/"):
                import serial407

                return serial407.endpoint(self, u, quality252)
            if p.startswith("/api/retention401/"):
                import visit401

                return visit401.endpoint(self, u, quality252)
            if p.startswith("/api/fixed399/"):
                import repeat399

                return repeat399.endpoint(self, u, quality252)
            if p.startswith("/api/pairarray392/"):
                import longview396

                return longview396.endpoint(self, u, quality252)
            if p.startswith("/api/partial384/"):
                import donorview384

                return donorview384.endpoint(self, u, cached46.svc)
            if p.startswith("/api/ileal382/"):
                import cross382

                return cross382.endpoint(self, u, quality252)
            if p.startswith("/api/split393/"):
                import split393

                return split393.endpoint(self, u, quality252)
            if p.startswith("/api/spotmap397/"):
                from spotmap397 import points
                import spatial_service30 as sp397

                return points.endpoint(self, sp397, u, quality252)
            if p.startswith("/api/spacepair394/"):
                import spacepair394, spatial_service30 as sp394

                return spacepair394.endpoint(self, sp394, u, quality252)
            if p.startswith("/api/codetect388/"):
                import codetect388

                return codetect388.endpoint(self, u, quality252)
            if p.startswith("/api/paired376/"):
                import tissue376

                return tissue376.endpoint(self, u, quality252)
            if p.startswith("/api/omit371/"):
                import omit371

                return omit371.endpoint(self, u, quality252)
            if p.startswith("/api/lineages367/"):
                import pieces367

                return pieces367.endpoint(self, u, quality252)
            if p == "/api/ileum364.tsv":
                import joint364

                return joint364.endpoint(self, u, quality252)
            if p == "/api/ileum362.json" or p.startswith("/api/ileum362/"):
                import regional362

                return regional362.endpoint(self, u, quality252)
            if p == "/api/opposing356.json":
                import opposite356

                return opposite356.data.endpoint(self, u, quality252)
            if p == "/api/concordant355.json":
                import fast355

                return fast355.endpoint(self, u, quality252)
            if p == "/api/agreement348.tsv":
                import serve347

                return serve347.endpoint(self, u, quality252)
            if p == "/api/overlap141":
                import sources141

                if not u.query:
                    return self.js(sources141.options())
                args = parse_qs(
                    u.query, max_num_fields=7, keep_blank_values=True, strict_parsing=True
                )
                if not {"left", "right"} <= set(args) <= {
                    "left",
                    "right",
                    "site",
                    "category",
                    "level",
                    "cell",
                    "gene",
                } or any(len(a) != 1 for a in args.values()):
                    raise ValueError("Select one disease on each side.")
                with self.server.throttle:
                    data141 = sources141.query(**{k: v[0] for k, v in args.items()})
                    if data141["scope"]["left"] == data141["scope"]["right"]:
                        raise ValueError("Select two different diseases.")
                    if data141["scope"]["gene"]:
                        import exclude144

                        data141["sensitivity"] = exclude144.analyze(data141)
                    return self.js(data141)
            if p == "/api/group129":
                with self.server.throttle:
                    return self.js(groups129.grouping(tissues81, u.query))
            if p == "/api/genes117.tsv":
                with self.server.throttle:
                    matches117 = finder117.download(u.query)
                    return self.stream(
                        "HiMOHub_directional_genes.tsv",
                        "text/tab-separated-values; charset=utf-8",
                        tsv(matches117),
                    )
            if p == "/api/subtypes83":
                return standard83.endpoint(self, u, tissues81)
            if p == "/api/tissue81":
                return tissue81.endpoint(self, u, tissues81)
            if p == "/api/expression76":
                args = parse_qs(u.query, max_num_fields=4, keep_blank_values=True)
                if set(args) != {"id", "level", "gene", "program"} or any(
                    len(a) != 1 for a in args.values()
                ):
                    raise ValueError("Select one feature and annotation level.")
                with self.server.throttle:
                    return self.js(engine76.resolve({k: t[0] for k, t in args.items()}))
            if p == "/api/study14":
                args = parse_qs(u.query, max_num_fields=30)
                if "map" in args.get("view", []) and (args.get("gene") or args.get("program")):
                    if any(len(a) != 1 for a in args.values()):
                        raise ValueError("Choose one map selection.")
                    d = {k: v[0] for k, v in args.items()}
                    if d.get("group") in ("local", "lineage", "subtype"):
                        with self.server.throttle:
                            return self.js(engine77.query(d))
            if p == "/api/annotation73":
                return atlas73.endpoint(self, u)
            if p == "/api/umap73":
                return atlas73.map_payload(self, u)
            if p == "/api/donors70":
                if "X-HiMOHub-Models" in self.headers:
                    from genes259 import public259

                    return public259.send(self, u, quality252, bytes252)
                return web71.donors(self, u)
            if release69.handle(self, u):
                return
            if p == "/api/omics14" and u.query == "view=index":
                with self.server.throttle:
                    return catalog203(self, u, v27.mol14.query({"view": "index"}))
            if p.rstrip("/") == "/download":
                self.send_response(302)
                self.send_header("Location", "/downloads")
                self.send_header("Content-Length", "0")
                self.end_headers()
                return
            if programs67.handle(self, p):
                return
            if p in ("/mapping", "/mapping/"):
                return api51.send(
                    self,
                    200,
                    navigation58.frame(p, (V51 / "mapping.html").read_bytes()),
                    "text/html; charset=utf-8",
                )
            if p == "/mapping/atlas.json":
                return self.send(
                    200, (V51 / "ref51/preview51.json").read_bytes(), "application/json"
                )
            if p.startswith("/mapping/") and p[9:] in (
                "demo.h5ad",
                "demo.h5",
                "demo.zip",
                "demo.rds",
                "seurat_to_10x.R",
            ):
                return self.send(
                    200,
                    (V51 / "examples51" / p[9:]).read_bytes(),
                    "application/octet-stream",
                    p[9:],
                )
            if p in ("/workspace", "/workspace/", "/v30/workcalc47.js"):
                worker = p.endswith(".js")
                data = (assets["workcalc47.js"] if worker else V51 / "workspace.html").read_bytes()
                if not worker:
                    data = navigation58.frame(p, data)
                    if p == "/workspace" and u.query.startswith("rna239="):
                        with self.server.throttle:
                            data = reference239(data, u.query, compare44.de)
                self.send_response(200)
                self.send_header(
                    "Content-Security-Policy",
                    "default-src 'none'; img-src 'self' data:; style-src 'self' 'unsafe-inline'; script-src 'self'; worker-src 'self'; connect-src 'none'; frame-ancestors 'none'; base-uri 'none'; form-action 'none'",
                )
                self.send_header(
                    "Content-Type",
                    ("text/javascript" if worker else "text/html") + "; charset=utf-8",
                )
                self.send_header("X-Content-Type-Options", "nosniff")
                self.send_header("Referrer-Policy", "no-referrer")
                self.send_header("Cache-Control", "no-store")
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                if self.command != "HEAD":
                    self.wfile.write(data)
                return
            if p in examples47:
                f = examples47[p]
                mime = {
                    ".json": "application/json",
                    ".tsv": "text/tab-separated-values",
                    ".zip": "application/zip",
                }[f.suffix]
                return self.send(
                    200, f.read_bytes(), mime, ("HiMOHub_" if "/examples/" in p else "") + f.name
                )
            if p in ("/replication/Program_evidence.xlsx", "/replication/evidence.json"):
                item = p.split("/")[-1]
                if item == "evidence.json":
                    return self.send(200, (V48 / "portal" / item).read_bytes(), "application/json")
                mime = "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
                return self.send(
                    200, (V48 / "release" / item).read_bytes(), mime, "HiMOHub_" + item
                )
            if p in pages:
                return self.send(200, (V50 / "assets/index.html").read_bytes(), "text/html")
            if p in (
                "/api/compare44",
                "/api/metadata44",
                "/api/matrix44",
                "/api/matrix44/download",
            ):
                d = {k: v[0] for k, v in parse_qs(u.query, max_num_fields=30).items()}
                if p == "/api/metadata44":
                    idx = int(d["idx"])
                    if idx not in visible:
                        raise KeyError
                    return self.js(details.get(str(idx), {}))
                if p == "/api/compare44":
                    with self.server.throttle:
                        fn = (
                            order44.query
                            if d.get("view") in ("order", "order_info")
                            else compare44.query
                        )
                        return model252(self, u, d, comparison72.capture("study", d, fn(d)))
                service_matrix44 = cached46
                if p == "/api/matrix44" and d.get("view") == "lookup":
                    raw = parse_qs(u.query, max_num_fields=5, keep_blank_values=True)
                    if any(len(v) != 1 for v in raw.values()):
                        raise ValueError("Use a single value for each lookup parameter.")
                    with self.server.throttle:
                        return self.js(engine74.lookup({k: v[0] for k, v in raw.items()}))
                if p == "/api/matrix44" and d.get("view") == "tally":
                    return self.js(cached46.svc.threshold63.query(d))
                if p.endswith("/download"):
                    if not lock.acquire(False):
                        return self.send(429, "Three downloads are active. Please retry shortly.")
                    try:
                        return self.stream(*service_matrix44.download(d))
                    finally:
                        lock.release()
                with self.server.throttle:
                    return matrix333(
                        self,
                        u,
                        d,
                        engine75.capture(
                            d, comparison72.capture("matrix", d, service_matrix44.query(d))
                        ),
                    )
            if p in ("/api/spatial46", "/api/omics46", "/api/omics46/download"):
                d = {k: v[0] for k, v in parse_qs(u.query, max_num_fields=20).items()}
                with self.server.throttle:
                    if p.endswith("/download"):
                        if d.get("view") not in views46:
                            raise ValueError("Select a molecular assay.")
                        return self.stream(
                            "HiMOHub_" + d.get("view", "assay") + ".tsv",
                            "text/tab-separated-values; charset=utf-8",
                            tsv(omics46.rows(d)),
                        )
                    return self.js((spatial46 if p == "/api/spatial46" else omics46).api(d))
            if p == "/v46/clinical_groups.zip":
                return self.h5ad(V67 / "donors/clinical_groups.zip")
            if p.startswith("/v46/"):
                file = p[5:]
                if file in {
                    "contrasts.json",
                    "contrasts.tsv",
                    "evidence.json",
                    "evidence.tsv",
                    "summary.tsv",
                    "coverage46.xlsx",
                    "tools.json",
                    "studies.json",
                    "studies.tsv",
                }:
                    f = R47 / file
                elif file in {
                    "fields.tsv",
                    "summary_protein.tsv",
                    "specimens.tsv",
                    "units.tsv",
                    "sources.tsv",
                    "cells.tsv.gz",
                }:
                    f = (
                        V46
                        / "spatial/download"
                        / ("summary.tsv" if file == "summary_protein.tsv" else file)
                    )
                else:
                    raise KeyError()
                if file.endswith(".json"):
                    return self.send(200, f.read_bytes(), "application/json")
                if file.endswith(".gz"):
                    return self.h5ad(f)
                return self.send(
                    200,
                    f.read_bytes(),
                    "text/tab-separated-values; charset=utf-8"
                    if file.endswith(".tsv")
                    else "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                    "HiMOHub_" + file,
                )
            if p == "/api/clinical42":
                with self.server.throttle:
                    return self.js(
                        service42.query(
                            {k: v[0] for k, v in parse_qs(u.query, max_num_fields=30).items()}
                        )
                    )
            group_tsv = re.fullmatch(r"/v42/groups/([0-9]{1,3})[.]tsv", p)
            if group_tsv:
                import zipfile

                ident = static37._study(group_tsv.group(1))
                revised = V46 / "clinical/groups" / f"{ident}.tsv"
                if revised.is_file():
                    return self.send(
                        200,
                        revised.read_bytes(),
                        "text/tab-separated-values",
                        f"HiMOHub_{ident}_groups.tsv",
                    )
                with zipfile.ZipFile(static37.visual(ident)) as z:
                    return self.send(
                        200,
                        z.read("stratified_counts.tsv"),
                        "text/tab-separated-values",
                        f"HiMOHub_{ident}_groups.tsv",
                    )
            if p == "/v42/coverage.tsv":
                return self.send(
                    200,
                    (V46 / "clinical/coverage.tsv").read_bytes(),
                    "text/tab-separated-values",
                    "HiMOHub_clinical.tsv",
                )
            if p.startswith("/v60/"):
                return annotation63.download(self, p)
            if p == "/api/cluster-composition":
                study = parse_qs(u.query, max_num_fields=3).get("id", [""])[0]
                if not re.fullmatch("[0-9]{1,3}", study) or int(study) >= 260:
                    raise KeyError()
                return self.send(
                    200,
                    (navigation58.COUNTS / f"{int(study)}.json").read_bytes(),
                    "application/json",
                )
            if p == "/atlas52.js":
                return self.send(200, assets["atlas52.js"].read_bytes(), "text/javascript")
            if p == "/classic":
                body, mime = self.server.assets["/"]
                return self.send(200, body, mime)
            if p.startswith("/v30/") and p[5:] in assets:
                f = assets[p[5:]]
                return self.send(200, f.read_bytes(), types[f.suffix])
            if p == "/v30/HiMOHub30_projects.tsv":
                return self.send(
                    200,
                    (V67 / "gene_index/HiMOHub30_projects.tsv").read_bytes(),
                    "text/tab-separated-values",
                    p[5:],
                )
            if p == "/v30/HiMOHub30_groups.tsv":
                return self.send(
                    200,
                    (V67 / "gene_index" / p[5:]).read_bytes(),
                    "text/tab-separated-values",
                    p[5:],
                )
            if p == "/v30/HiMOHub30.xlsx":
                return self.send(
                    200,
                    portable426.read("HiMOHub31.xlsx"),
                    "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                    "HiMOHub30.xlsx",
                )
            if p in ["/v30/coverage.tsv", "/v30/input_coverage.tsv"]:
                return self.send(
                    200,
                    (
                        V67 / ("markers" if p.endswith("/coverage.tsv") else "gene_index") / p[5:]
                    ).read_bytes(),
                    "text/tab-separated-values",
                    p[5:],
                )
            if p in ("/v31/microarray_provenance.tsv", "/v31/microarray_provenance.xlsx"):
                f = V244 / "public" / p.split("/")[-1]
                return self.send(
                    200,
                    f.read_bytes(),
                    "text/tab-separated-values"
                    if f.suffix == ".tsv"
                    else "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                    f.name,
                )
            if p in [
                "/v31/coverage.tsv",
                "/v31/HiMOHub31.xlsx",
                "/v31/matrices.tsv",
                "/v31/methods.tsv",
                "/v31/microarray_annotation.tsv",
            ]:
                f = R47 / p.split("/")[-1]
                body = portable426.read(f.name) if f.name in catalog426.NAMES else f.read_bytes()
                return self.send(
                    200,
                    body,
                    "text/tab-separated-values"
                    if f.suffix == ".tsv"
                    else "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                    f.name,
                )
            match = re.fullmatch(r"/api/(ex31|sp31|bk31|mx31)(/download)?", p)
            if match:
                d = {k: v[0] for k, v in parse_qs(u.query, max_num_fields=40).items()}
                mod = importlib.import_module(mods31[match[1]])
                if match[2]:
                    if not lock.acquire(False):
                        return self.send(429, "Three downloads are active. Please retry shortly.")
                    try:
                        return self.stream(*mod.download(d))
                    finally:
                        lock.release()
                with self.server.throttle:
                    response = mod.query(d)
                    if match[1] == "mx31":
                        if d.get("view") == "index":
                            response = {k: v for k, v in response.items() if int(k) in visible}
                        if d.get("view") == "inventory":
                            response = [classify44(r) for r in response if int(r["idx"]) in visible]
                        if d.get("view") == "coverage":
                            response = {
                                **response,
                                "status": {
                                    k: v for k, v in response["status"].items() if int(k) in visible
                                },
                            }
                    if p == "/api/mx31" and u.query == "view=inventory":
                        return catalog203(self, u, response)
                    return release69.snapshot(self, u, response)
            if not any(
                p.startswith(prefix)
                for prefix in (
                    "/api/browse30",
                    "/api/sc30",
                    "/api/extra30",
                    "/api/spatial30",
                    "/api/signature30",
                )
            ):
                return super().do_GET()
            d = {k: v[0] for k, v in parse_qs(u.query, max_num_fields=30).items()}
            if p == "/api/browse30/partners" and "group181" in d:
                params181 = parse_qs(u.query, max_num_fields=30, keep_blank_values=True)
                if any(len(v) != 1 for v in params181.values()):
                    raise ValueError("Choose a single value for each filter.")
            if p == "/api/browse30/inventory200":
                if u.query:
                    raise ValueError("The release summary takes no parameters.")
                with self.server.throttle:
                    return catalog203(self, u, inventory200())
            if p == "/api/browse30/assets" and not u.query:
                raw = json.dumps(assets30.inventory(), ensure_ascii=False, allow_nan=False).encode()
                return web69.deliver(self, web69.object_data(raw), "application/json")
            if p == "/api/browse30/assets":
                return self.js(assets30.inventory())
            if p == "/api/browse30/maps":
                return self.js(assets30.index(assets30.uid(d)))
            if p == "/api/browse30/image":
                return self.send(200, assets30.image(d), "image/png")
            if p == "/api/browse30/brief":
                i = int(d.get("id", ""))
                if not 0 <= i < 260:
                    raise ValueError("Unknown study")
                ext = "pdf" if d.get("format") == "pdf" else "png"
                return self.send(
                    200,
                    static37.brief(i, ext).read_bytes(),
                    "application/" + ext if ext == "pdf" else "image/png",
                    f"HiMOHub_{i}.pdf" if ext == "pdf" else "",
                )
            if p == study217.ROUTE:
                if self.path != study217.ROUTE:
                    return self.send(400, "No parameters allowed")
                return study217.download(self)
            if p == "/api/browse30/catalog":
                return self.js(public_cat)
            if p == "/api/browse30/genes":
                return self.js(b.sym)
            if p == "/api/browse30/metadata.tsv":

                def entries():
                    for e in public:
                        s = b.S[e["sc"]] if e["sc"] != None else {}
                        yield dict(
                            registry=e["idx"],
                            project=e["project"],
                            assay=e["assay"],
                            diseases="|".join(e["codes"]),
                            title=e["title"],
                            gsm=e["gsm"],
                            profiles=s.get("n"),
                            donor_codes=s.get("donors"),
                            features=s.get("measured"),
                            platforms="|".join(e["platform"]),
                            pubmed="|".join(e["pmid"]),
                            tables="|".join(e["tables"]),
                            url=e["url"],
                        )

                return self.stream(
                    "HiMOHub_registry.tsv", "text/tab-separated-values", tsv(entries())
                )
            if p.endswith("/download") or p.endswith(".tsv"):
                if not lock.acquire(False):
                    return self.send(429, "Three downloads are active. Please retry shortly.")
                try:
                    if p == "/api/browse30/expression.tsv":
                        genes = b.parse(d)
                        return self.stream(
                            "HiMOHub_" + b.sym[genes[0]] + "_expression.tsv",
                            "text/tab-separated-values",
                            tsv(export_rows(d)),
                        )
                    if p == "/api/signature30/download":
                        import signature_service30

                        return self.stream(*signature_service30.download(d))
                    if p == "/api/sc30/download":
                        if d.get("view") in ("figures", "seurat"):
                            return self.h5ad(assets30.file(d), self.command == "HEAD")
                        import sc_service30 as sc

                        if d.get("view") == "all_markers":
                            i = sc._id(d)
                            return self.stream(
                                f"HiMOHub_{i}_markers.zip", "application/zip", b.allmarkers(d)
                            )
                        if d.get("view") == "genes":
                            v = sc.query(dict(d, view="genes"))
                            return self.stream(
                                f"HiMOHub_{v['id']}_genes.tsv",
                                "text/tab-separated-values",
                                tsv(dict(gene=g) for g in v["genes"]),
                            )
                        if d.get("view") == "h5ad":
                            return self.h5ad(sc.h5ad_path(d), self.command == "HEAD")
                        return self.stream(*sc.download(d))
                    if p == "/api/spatial30/download":
                        import spatial_service30 as sp

                        if d.get("view") == "map" and d.get("area227") == "1":
                            import box227

                            return self.stream(*box227.region(sp, d, True))
                        return self.stream(*sp.download(d))
                    if p == "/api/extra30/download":
                        import extra_service30 as extra

                        return self.stream(*extra.download(d))
                    raise KeyError
                finally:
                    lock.release()
            with self.server.throttle:
                if p == "/api/signature30":
                    import signature_service30

                    return self.js(signature_service30.query(d))
                if p == "/api/sc30":
                    import sc_service30 as sc

                    if u.query == "view=bulk_index":
                        return catalog203(self, u, sc.query(d))
                    return release69.snapshot(self, u, sc.query(d))
                if p == "/api/spatial30":
                    import spatial_service30 as sp

                    if not {"summary287", "anchor287"}.isdisjoint(
                        parse_qs(u.query, keep_blank_values=True, max_num_fields=30)
                    ):
                        import limits287

                        return limits287.reply(self, sp, u.query, web69)
                    if d.get("view") == "multi325":
                        import multi325

                        return multi325.reply(self, sp, u, web69)
                    if d.get("view") == "panel322":
                        import panel322

                        return self.js(panel322.reply(sp, u.query))
                    if d.get("view") == "across253":
                        import across253

                        return web69.deliver(
                            self,
                            web69.object_data(web69.encode(across253.summarize(sp, d))),
                            "application/json",
                        )
                    if d.get("view") == "strata241":
                        import strata241

                        return web69.deliver(
                            self,
                            web69.object_data(web69.encode(strata241.summarize(sp, d))),
                            "application/json",
                        )
                    if d.get("view") == "region234":
                        import area234

                        return web69.deliver(
                            self,
                            web69.object_data(web69.encode(area234.summary(sp, d))),
                            "application/json",
                        )
                    if d.get("view") == "map" and d.get("area227") == "1":
                        import box227

                        return web69.deliver(
                            self,
                            web69.object_data(web69.encode(box227.region(sp, d))),
                            "application/json",
                        )
                    if d.get("view") == "tissue221" or (
                        d.get("view") == "map" and d.get("image221") == "1"
                    ):
                        import spatial221

                        return spatial221.reply(self, sp, d, web69)
                    if (
                        self.command == "GET"
                        and d.get("view") == "svg"
                        and d.get("first") == "33"
                        and d.keys() == {"view", "id", "first"}
                        and len(u.query.split("&")) == 3
                        and d["id"] in sp.META
                    ):
                        import ranks315

                        return self.js(ranks315.head(sp, d["id"]))
                    if (
                        self.command == "GET"
                        and d.get("view") == "svg"
                        and d.keys() == {"view", "id"}
                        and len(u.query.split("&")) == 2
                        and d["id"] in sp.META
                    ):
                        import svg305

                        return svg305.reply(self, sp, d, quality252, bytes252)
                    if u.query == "view=list&studies=1":
                        import start318

                        return catalog203(
                            self, u, start318.studies(sp.query({"view": "list"}), public_cat)
                        )
                    if u.query == "view=list":
                        return catalog203(self, u, sp.query(d))
                    return self.js(sp.query(d))
                if p == "/api/extra30":
                    import extra_service30 as extra

                    return self.js(extra.query(d))
                if p == "/api/browse30/cellcover395":
                    import cellcover395

                    return cellcover395.reply(self, b, u, web69)
                if p == "/api/browse30/dual385":
                    import dual385

                    return web69.deliver(
                        self,
                        web69.object_data(web69.encode(dual385.resolve(b, u.query))),
                        "application/json",
                    )
                ops = {
                    f.__name__: f
                    for f in [
                        b.rankgene,
                        b.partners,
                        b.general,
                        b.overview,
                        b.intent,
                        b.expression,
                        b.corr,
                        b.pair,
                        b.breakdown,
                        b.compare,
                    ]
                }
                if p.startswith("/api/browse30/"):
                    return self.js(ops[p[14:]](d))
                raise KeyError
        except (BrokenPipeError, TimeoutError, ConnectionResetError):
            pass
        except (KeyError, FileNotFoundError, IndexError):
            self.send(404, "No matching dataset or result.")
        except (TypeError, ValueError, OverflowError) as e:
            msg = (
                str(e)
                if isinstance(e, ValueError) and "/" not in str(e)
                else "Check the requested gene and project."
            )
            self.send(400, msg[:240])
        except Exception as ex:
            print("request failed", type(ex).__name__, p, repr(ex)[:200], flush=True)
            self.send(500, "Could not read these results.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--port", type=int, default=18780)
    v27.serve.__globals__["ThreadingHTTPServer"].request_queue_size = 128
    v27.serve.__globals__["Handler"] = Handler30
    v27.serve(ap.parse_args().port)
