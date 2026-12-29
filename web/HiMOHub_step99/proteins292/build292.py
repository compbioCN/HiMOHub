"""Build only the local public tissue protein index. No network or RNA join."""

from names292 import G, approved, D, P, protein_data, openpyxl, io
from collections import Counter
import hashlib, csv, json, gzip, math
from pathlib import Path


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def norm(x):
    return x.strip().upper()


def dump(data):
    return json.dumps(
        data, separators=(",", ":"), ensure_ascii=False, allow_nan=False, sort_keys=True
    ).encode()


def generate():
    if not __debug__:
        raise RuntimeError("Run with integrity checks enabled.")
    assert sha(G) == "24f1aa6eb075f4650a7bbb747c87a5f89bb31a595d65aef567ced39f1c88481d"
    assert (
        sha(P / "gutprotein/all.tsv")
        == "40a90baea013bff19ed681c49d2de7724135a4ba473c5e2d8fe4cba73872eade"
    )
    symbols = approved()
    skin = openpyxl.load_workbook(
        io.BytesIO((P / "skinprotein/supp2.zip").read_bytes()), read_only=True, data_only=True
    )
    labels = Counter(norm(r[1]) for r in skin["S1"].iter_rows(min_row=3, values_only=True) if r[1])
    s2 = Counter(norm(r[1]) for r in skin["S2"].iter_rows(min_row=3, values_only=True) if r[1])
    skin.close()
    with (P / "gutprotein/all.tsv").open() as f:
        colon = Counter(
            norm(r["symbols"].split(";")[0])
            for r in csv.DictReader(f, delimiter="\t")
            if r["coverage"] == "+" and len(set(r["symbols"].split(";"))) == 1
        )
    report = {
        "sha256_inputs": {
            str(p.relative_to(D.parents[1])): sha(p)
            for p in [
                P / "skinprotein/supp2.zip",
                P / "gutprotein/proteome.xlsx",
                P / "gutprotein/all.tsv",
                G,
            ]
        }
    }
    indices = {}
    for dx, rows in protein_data().items():
        rejected = Counter()
        keep = {}
        for raw, r in rows.items():
            key = norm(raw)
            if key not in symbols:
                rejected["not_unique_official_protein_coding"] += 1
                continue
            if (labels if dx == "PsO" else colon)[key] != 1:
                rejected["duplicate_after_normalization"] += 1
                continue
            if dx == "PsO" and (s2[key] > 1 or bool(s2[key]) != r["skin_in_S2"]):
                rejected["unclear_S2_assignment"] += 1
                continue
            gene, gene_id, hgnc = symbols[key]
            assert key not in keep and math.isfinite(r["fc"]) and r["fc"] > 0 and r["protein_ids"]
            keep[key] = dict(r, gene=gene, gene_id=gene_id, hgnc=hgnc, source_symbol=raw)
        assert len(keep) == (799 if dx == "PsO" else 4884), (len(keep), rejected)
        # Compress repeated study metadata only once for each panel. A flat
        # result object is reconstructed on demand for a single exact hit.
        shared = {
            k: v
            for k, v in next(iter(keep.values())).items()
            if all(e[k] == v for e in keep.values())
        }
        fields = sorted(set(next(iter(keep.values()))) - shared.keys())
        shared.update(
            dx=dx,
            disease="Psoriasis" if dx == "PsO" else "Ulcerative colitis",
            tissue="Skin" if dx == "PsO" else "Colon",
            unit="participants",
            effect_unit="case/reference abundance ratio",
            assay_method="Tissue mass spectrometry",
            quantified_unit="samples",
            workbook_url=shared["source_url"]
            if dx == "PsO"
            else "https://pmc-oa-opendata.s3.amazonaws.com/PMC6350310.1/12014_2019_9224_MOESM2_ESM.xlsx",
            case_site="Lesional skin" if dx == "PsO" else "Rectum or sigmoid colon",
            reference_site="Healthy skin" if dx == "PsO" else "Rectum",
        )
        payload = dict(
            study=shared,
            fields=fields,
            rows={k: [row[f] for f in fields] for k, row in keep.items()},
        )
        filename = D / (dx + ".json.gz")
        filename.write_bytes(gzip.compress(dump(payload), compresslevel=7, mtime=0))
        report[dx] = dict(
            rows=len(keep),
            passed=sum(r["passed"] for r in keep.values()),
            partial=sum(
                r["n_quantified"] is not None and r["n_quantified"] < 32 for r in keep.values()
            ),
            candidate_rows=len(rows),
            excluded=dict(rejected),
            sha256=sha(filename),
        )
        indices[dx] = set(keep)
    report["overlap"] = len(indices["PsO"] & indices["UC"])
    (D / "manifest.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


if __name__ == "__main__":
    print(generate())
