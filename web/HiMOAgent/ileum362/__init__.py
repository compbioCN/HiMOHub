"""Read-only S362 terminal-ileum paired results. No caching of queries or responses."""

import csv
from functools import lru_cache
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
import re
from struct import Struct
from urllib.parse import urlencode

D = Path(__file__).resolve().parent
KEY = "GSE266616_TI_inflamed_vs_adjacent_S362"
SCOPE = "paired_ileum_362"
SOURCE = "sc_43c9f860acfa5b0d579d"
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE266616"
ANCHOR = "/study?id=51&tab=genes&model=new51_ileum__Total"
PAIRS = Struct("<22d")
_DIGEST = {
    "audit362.json": "5ad90e3c9f3d9dbeba47c4d0b5bca605d4e0d83e851bb05df6c969e18eab011f",
    "region362.tsv": "8a19a1227bcb297d1574bef8ea2af9a5ab7a90872d79bd98f7b50ec28070fe79",
    "pairing362.tsv": "9d9b153b1de10bd0ab26408c45f68b92f6915746a8ec24b11e87221d1a8133a1",
    "model362.json": "b352c84c98058c45d372af210946d483a3cc6f7485300af6d5ae17254d13336e",
    "pair_logcpm362.bin": "6942a6cb953192189038d55b6f2cc134670e79e2e1598260fe4ac05654344766",
    "tests362.tsv.gz": "5b8ad6196e99fd0bd5e1f6698190ff451d4a6b0468173c8a26ebc2edb7730c9a",
    "missing362.tsv.gz": "0cdb5a2543332d98a0c07de67cf5ad29b6c6f727d1515ea971283c930ac0ff38",
}


def _read(name):
    data = (D / name).read_bytes()
    if sha256(data).hexdigest() != _DIGEST[name]:
        raise ValueError("Unexpected S362 data. Recheck the study release.")
    return data


@lru_cache(maxsize=1)
def _summary_bytes():
    audit = json.loads(_read("audit362.json"))
    fit = json.loads(_read("model362.json"))
    if (
        audit["model"] != fit["model"]
        or KEY != fit["model"]
        or audit["paired_donors"] != fit["paired_donors"]
    ):
        raise ValueError("Unexpected paired model.")
    return json.dumps(
        dict(
            {**audit, **fit},
            scope=SCOPE,
            case="Inflamed",
            ref="Adjacent to inflamed",
            n1=11,
            n2=11,
            donors=11,
            profiles=audit["named_profiles"],
            bh_tests=fit["tested"],
            genes=fit["tested"],
            source_url=GEO,
            pair_scale="TMM-normalized voom log2 CPM",
            region_donors={"inflamed": 11, "adjacent": 13, "noninflamed": 8, "healthy": 16},
            case_donors_in_study_site=20,
            donors_in_study_site=36,
        ),
        allow_nan=False,
    )


def summary():
    """Fresh anonymous study metadata. No per-donor clinical variables."""
    return json.loads(_summary_bytes())


def tests_tsv():
    """UTF-8 TSV bytes, one row per tested gene, including original P and within-model BH q."""
    return gzip.decompress(_read("tests362.tsv.gz"))


def missing_tsv():
    """UTF-8 TSV bytes, indexed genes without an estimable test in this specific model."""
    return gzip.decompress(_read("missing362.tsv.gz"))


def pairing_tsv():
    return _read("pairing362.tsv")


def region_tsv():
    return _read("region362.tsv")


@lru_cache(maxsize=1)
def _catalog():
    # Frozen public numeric estimates. No donor metadata, chat history or requests.
    tests = {}
    for j, r in enumerate(csv.DictReader(io.StringIO(tests_tsv().decode()), delimiter="\t")):
        tests[r["gene"].upper()] = (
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
                    "mean_inflamed_logCPM",
                    "mean_adjacent_logCPM",
                )
            ),
            *(int(r[k]) for k in ("pairs_higher", "pairs_lower", "pairs_equal")),
        )
    missing = {
        r["gene"].upper(): (r["gene"], r["reason"])
        for r in csv.DictReader(io.StringIO(missing_tsv().decode()), delimiter="\t")
    }
    if len(tests) != 15771 or len(missing) != 10099 or tests.keys() & missing.keys():
        raise ValueError("Unexpected S362 gene family.")
    return tests, missing


@lru_cache(maxsize=1)
def _profiles():
    data = _read("pair_logcpm362.bin")
    if len(data) != len(_catalog()[0]) * PAIRS.size:
        raise ValueError("Unexpected S362 paired profile dimensions.")
    return data


def _gene(gene):
    if (
        not isinstance(gene, str)
        or len(gene) > 100
        or not re.fullmatch("[A-Za-z0-9][A-Za-z0-9_.-]{0,59}", gene.strip())
    ):
        raise ValueError("Provide one exact gene symbol.")
    return gene.strip().upper()


def pairs(gene):
    """Unweighted normalized expression per anonymous pair. Missing tests return []."""
    entry = _catalog()[0].get(_gene(gene))
    if entry is None:
        return []
    values = PAIRS.unpack_from(_profiles(), entry[0] * PAIRS.size)
    return [
        dict(pair=f"P{j + 1:02d}", inflamed=x, adjacent=y, delta=x - y)
        for j, (x, y) in enumerate(zip(values[:11], values[11:]))
    ]


def query(gene):
    """Inflamed minus adjacent tissue only. The original CD versus control fit is separate."""
    gene = _gene(gene)
    tested, missing = _catalog()
    row = dict(
        gene=gene,
        project="GSE266616",
        study="GEO/GSE266616",
        id=51,
        idx=244,
        source=SOURCE,
        source_url=GEO,
        key=KEY,
        scope=SCOPE,
        kind="donor",
        design="paired",
        paired=True,
        site="Terminal ileum",
        tissue="ileum",
        disease="CD",
        control="adjacent",
        level="all",
        mode="cell",
        population="All named profiles",
        case="Inflamed",
        ref="Adjacent to inflamed",
        n1=11,
        n2=11,
        donors=11,
        profiles=60849,
        profiles_1=28896,
        profiles_2=31953,
        unit="donor",
        test_unit="donors",
        scale="log2 fold change",
        pair_scale="TMM-normalized voom log2 CPM",
        ci_level=0.95,
        genes=15771,
        bh_tests=15771,
        correction="BH within model",
        tier="Exploratory",
        method="Donor pseudobulk, TMM and limma-voom",
        adjustment="Donor fixed effects",
        url=ANCHOR + "&" + urlencode({"gene": gene}) + "#regional362",
        model_url=ANCHOR + "#regional362",
    )
    if gene in tested:
        _, symbol, e, lo, hi, p, q, m1, m2, higher, lower, equal = tested[gene]
        row.update(
            symbol=symbol,
            status="tested",
            effect_status="tested",
            reason=None,
            test_n1=11,
            test_n2=11,
            effect=e,
            lo=lo,
            hi=hi,
            p=p,
            q=q,
            mean1=m1,
            mean2=m2,
            direction="higher" if e > 0 else "lower" if e < 0 else "zero",
            pairs_higher=higher,
            pairs_lower=lower,
            pairs_equal=equal,
        )
    else:
        symbol, reason = missing.get(gene, (None, "outside_gene_index"))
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
