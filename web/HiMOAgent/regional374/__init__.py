"""Public resection estimates and sensitivity checks. Read-only, offline."""

from functools import lru_cache
from pathlib import Path
from hashlib import sha256
from struct import Struct
from urllib.parse import urlencode
import csv, gzip, io, json, re
from ._digests import DIGEST

if __package__ and "." in __package__:
    from .. import ileum362
else:
    import ileum362

D = Path(__file__).resolve().parent
SOURCE = "sc_d16062d4661957c4b079"
STUDY = "GEO/GSE134809"
PARENT = "CELLxGENE/19053a82-9c89-4fb8-bd19-d7b1800b0b7b"
SCOPE = "paired_resection_374"
KEY = "GSE134809_ileum_involved_vs_uninvolved_S374_atlas"
MODELS = ("atlas", "geo", "v2")
TITLES = {
    "atlas": "reference atlas counts",
    "geo": "Deposited GEO counts, same cells",
    "v2": "reference atlas counts, 10x v2 only",
}
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE134809"
HCA = "https://explore.data.humancellatlas.org/projects/504e0cee-1688-40fa-b936-361c4a831f87"
CXG = "https://cellxgene.cziscience.com/collections/f11cb29c-b546-4738-9bd8-66ea621a7bd5"
PAPER = "https://doi.org/10.1016/j.cell.2019.08.008"
ANCHOR = "/study?id=44&tab=genes"


def _read(name):
    data = (D / name).read_bytes()
    if sha256(data).hexdigest() != DIGEST[name]:
        raise ValueError("Unexpected resection evidence.")
    return data


def _check(model):
    if model not in MODELS:
        raise ValueError("Choose atlas, geo or v2.")
    return model


def _gene(g):
    if (
        not isinstance(g, str)
        or len(g) > 100
        or not re.fullmatch("[A-Za-z0-9][A-Za-z0-9_.-]{0,59}", g.strip())
    ):
        raise ValueError("Provide one exact gene symbol.")
    return g.strip().upper()


def audit_tsv():
    return _read("library_audit374.tsv")


def counts_tsv(model="atlas"):
    return gzip.decompress(_read("counts_" + _check(model) + "374.tsv.gz"))


def tests_tsv(model="atlas"):
    return gzip.decompress(_read("tests_" + _check(model) + "374.tsv.gz"))


def missing_tsv(model="atlas"):
    return gzip.decompress(_read("missing_" + _check(model) + "374.tsv.gz"))


@lru_cache(maxsize=3)
def _meta(model):
    q = json.loads(_read("models374.json"))[model]
    n = 9 if model == "v2" else 10
    if (
        q["variant"] != model
        or q["paired_donors"] != n
        or q["model"] != KEY[:-5] + model
        or len(q["pair_order"]) != n
        or "M08" in q["pair_order"]
        or q["profiles"] != q["profiles_1"] + q["profiles_2"]
        or q["tested"] + q["filtered"] != q["measured"]
    ):
        raise ValueError("Mismatched resection model.")
    q.update(
        scope=SCOPE,
        key=q["model"],
        title=TITLES[model],
        source=SOURCE,
        project="GSE134809",
        study=STUDY,
        parent_project=PARENT,
        id=44,
        source_url=GEO,
        hca_url=HCA,
        atlas_url=CXG,
        paper_url=PAPER,
        case="Involved",
        ref="Uninvolved",
        site="Ileal lamina propria",
        disease="CD",
        tissue="ileum",
        effect="Involved minus uninvolved",
        scale="log2 fold change",
        pair_scale="TMM-normalized voom log2 CPM",
        population="Named profiles from paired ileal resections",
        design="paired",
        paired=True,
        n1=n,
        n2=n,
        donors=n,
        genes=q["tested"],
        bh_tests=q["tested"],
        ci_level=0.95,
        correction="BH within model",
        method="Donor pseudobulk, TMM and limma-voom",
        adjustment="Donor fixed effects",
        source_pairs=11,
        source_profiles=50962,
        source_profiles_1=28179,
        source_profiles_2=22783,
        source_libraries=22,
        conflict_pairs=1,
        conflict_profiles=6351,
        conflict_samples=["GSM3972023", "GSM3972024"],
        sensitivity=model != "atlas",
        independent_cohorts=1,
    )
    return q


def summary(model="atlas"):
    q = _meta(_check(model)).copy()
    for key in ("conflict_samples", "pair_order"):
        q[key] = list(q[key])
    return q


def _rows(tsv):
    return csv.DictReader(io.StringIO(tsv.decode()), delimiter="\t")


@lru_cache(maxsize=3)
def _catalog(model):
    q = _meta(model)
    tested = {}
    for j, r in enumerate(_rows(tests_tsv(model))):
        tested[r["gene"].upper()] = (
            j,
            r["gene"],
            *(
                float(r[k])
                for k in (
                    "effect",
                    "lo",
                    "hi",
                    "p",
                    "q",
                    "mean_involved_logCPM",
                    "mean_uninvolved_logCPM",
                )
            ),
            *(int(r[k]) for k in ("pairs_higher", "pairs_lower", "pairs_equal")),
        )
    missing = {r["gene"].upper(): (r["gene"], r["reason"]) for r in _rows(missing_tsv(model))}
    if (
        len(tested) != q["tested"]
        or len(missing) + len(tested) != 25870
        or tested.keys() & missing.keys()
    ):
        raise ValueError("Unexpected paired gene family.")
    return tested, missing


@lru_cache(maxsize=3)
def _values(model):
    q = _meta(model)
    st = Struct("<" + str(2 * q["donors"]) + "d")
    data = _read("pairs_" + model + "374.bin")
    if len(data) != q["tested"] * st.size:
        raise ValueError("Unexpected paired values.")
    return st, data


def pairs(gene, model="atlas"):
    """Descriptive differences on the normalized scale before fitting weights."""
    gene = _gene(gene)
    hit = _catalog(_check(model))[0].get(gene)
    if hit is None:
        return []
    meta = _meta(model)
    st, raw = _values(model)
    values = st.unpack_from(raw, hit[0] * st.size)
    n = meta["donors"]
    return [
        dict(pair=k, involved=x, uninvolved=y, delta=x - y)
        for k, x, y in zip(meta["pair_order"], values[:n], values[n:])
    ]


def query(gene, model="atlas"):
    gene = _gene(gene)
    meta = _meta(_check(model))
    lookup, miss = _catalog(model)
    fields = (
        "project",
        "study",
        "parent_project",
        "id",
        "source",
        "source_url",
        "hca_url",
        "paper_url",
        "atlas_url",
        "key",
        "variant",
        "title",
        "scope",
        "site",
        "tissue",
        "population",
        "disease",
        "case",
        "ref",
        "paired",
        "design",
        "n1",
        "n2",
        "donors",
        "profiles",
        "profiles_1",
        "profiles_2",
        "scale",
        "pair_scale",
        "ci_level",
        "genes",
        "bh_tests",
        "sensitivity",
        "method",
        "correction",
        "adjustment",
    )
    row = {k: meta[k] for k in fields}
    row.update(
        gene=gene,
        kind="donor",
        unit="donor",
        test_unit="donors",
        tier="Exploratory",
        control="uninvolved",
        level="all",
        mode="cell",
        url=ANCHOR + "&" + urlencode({"gene": gene}) + "#regional374",
        model_url=ANCHOR + "#regional374",
    )
    if gene in lookup:
        _, symbol, e, lo, hi, p, q, m1, m2, up, down, equal = lookup[gene]
        row.update(
            symbol=symbol,
            status="tested",
            effect_status="tested",
            reason=None,
            test_n1=meta["n1"],
            test_n2=meta["n2"],
            effect=e,
            lo=lo,
            hi=hi,
            p=p,
            q=q,
            mean1=m1,
            mean2=m2,
            direction="higher" if e > 0 else "lower" if e < 0 else "zero",
            pairs_higher=up,
            pairs_lower=down,
            pairs_equal=equal,
        )
    else:
        symbol, reason = miss.get(gene, (None, "outside_gene_index"))
        row.update(symbol=symbol, status="untested", effect_status="untested", reason=reason)
        row.update(
            dict.fromkeys(
                (
                    "test_n1",
                    "test_n2",
                    "effect",
                    "lo",
                    "hi",
                    "p",
                    "q",
                    "mean1",
                    "mean2",
                    "direction",
                    "pairs_higher",
                    "pairs_lower",
                    "pairs_equal",
                )
            )
        )
    return row


def compare(gene):
    """Same atlas symbol, four separate fits. Only two study sources."""
    gene = _gene(gene)
    result = {m: query(gene, m) for m in MODELS}
    result["s362"] = ileum362.query(gene)
    if len({r["symbol"] for r in result.values()}) != 1:
        raise ValueError("Inconsistent atlas symbols.")
    return dict(gene=gene, **result)
