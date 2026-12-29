"""Prepare small public model summaries. Never package source samples or subject IDs."""

from collections import Counter, defaultdict
from pathlib import Path
import re, hashlib, csv, json, gzip
import numpy as np
from scipy.stats import false_discovery_control

D = Path(__file__).resolve().parent
R = D.parents[1]
L = R / "HiMOHub_step14/omics"
M = R / "HiMOHub_step30/multi31/mat"
P = R / "HiMOHub_phase3/multi"
B = R / "HiMOHub_phase3b/multi"
meta = R / "HiMOHub_step44/meta/metadata44.json"
rules = {
    "ar435": (
        1809,
        "PXD043901_month1_vs_baseline",
        "Month 1 after nonsurgical therapy",
        "Pretreatment baseline",
        10,
        10,
        10,
        241,
    ),
    "ar436": (
        1809,
        "PXD043901_month6_vs_baseline",
        "Month 6 after nonsurgical therapy",
        "Pretreatment baseline",
        10,
        10,
        10,
        231,
    ),
    "ar236": (
        1776,
        "early_RA_vs_controls",
        "ACPA+ early RA at baseline",
        "HC1 and HC2 controls at baseline",
        11,
        63,
        None,
        1438,
    ),
    "ar434": (
        1776,
        "ALTRA_baseline_progressor_vs_nonprogressor",
        "ACPA+ at risk, later progression",
        "ACPA+ at risk, no observed progression",
        16,
        28,
        None,
        1457,
    ),
}


def tsv(file):
    with file.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def read(file):
    return json.loads(file.read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def generate():
    legacy = {r["key"]: r for r in read(L / "legacy.json") if r["key"] in rules}
    source = read(meta)
    for idx, matrix, dx, site, study in [
        (1809, "1809_lfq", "Perio", "Saliva", "PXD043901"),
        (1776, "1776_main", "RA", "Plasma", "Allen Institute Olink"),
    ]:
        info = read(M / matrix / "info.json")
        src = source[str(idx)]
        (paper,) = src["papers"]
        assert (info["m"], info["n"]) == ((1680, 30) if idx == 1809 else (1484, 253))
        assert [c[1] for c in src["counts"][:2]] == ([10, 30] if idx == 1809 else [133, 253])
        assert paper["doi"] == (
            "10.1111/jcpe.13990" if idx == 1809 else "10.1126/scitranslmed.adt7214"
        )
        study_info = dict(
            dx=dx,
            disease="Periodontitis" if idx == 1809 else "Rheumatoid arthritis",
            tissue=site,
            study=study,
            project=info["project"],
            idx=idx,
            matrix=matrix,
            n_participants=src["counts"][0][1],
            n_samples=info["n"],
            matrix_rows=info["m"],
            assay="MS_LFQ" if idx == 1809 else "Olink",
            unit="subject_pair" if idx == 1809 else "subject",
            scale="log2_LFQ" if idx == 1809 else "normalized_NPX",
            doi=paper["doi"],
            pmid=paper["pmid"],
            source_url=src["sources"][0][1],
            url=f"/assay?idx={idx}&matrix={matrix}",
            paper_url="https://doi.org/" + paper["doi"],
            method="limma with robust empirical Bayes, 95% CIs and BH per model",
            adjustment="Subject fixed effects" if idx == 1809 else "Age, sex and assay batch",
        )
        if idx == 1809:
            study_info.update(
                pairing="Inferred from LFQ column labels and the public visit design. Both contrasts share participants and baseline. No untreated arm.",
                eligible_human_groups=772,
            )
        index = {
            "study": study_info,
            "models": {},
            "hits": defaultdict(list),
            "assays": defaultdict(list),
        }
        if idx == 1809:
            ann = tsv(B / "saliva_lfq_annotation.tsv")
            assert len(ann) == 772
            for r in ann:
                if r["gene"]:
                    index["assays"][r["gene"].upper()].append(
                        dict(
                            feature=r["feature"],
                            protein_ids=r["uniprot_ids"],
                            **{n: int(r[n]) for n in ("n0", "n1", "n6")},
                        )
                    )
        else:
            for line in (M / matrix / "names.txt").read_text().splitlines():
                label, oid = line.split(" · ")
                index["assays"][label.upper()].append(dict(feature=oid))
        for key, (i, contrast, case, reference, na, nb, pairs, n) in rules.items():
            if i != idx:
                continue
            old = legacy[key]
            assert all(old[f] == study_info[f] for f in ("project", "assay", "unit", "scale"))
            assert (old["case"], old["ref"], old["rows"], old["contrast"], old["site"]) == (
                na,
                0 if pairs else nb,
                n,
                contrast,
                site.lower(),
            )
            raw = tsv(
                B / "saliva_lfq_annotation.tsv"
                if pairs
                else P / "protein_annotation.tsv"
                if key == "ar236"
                else B / "olink_annotation.tsv"
            )
            lookup = {r.get("feature") or r["assay_id"]: r for r in raw}
            assert len(raw) == len(lookup)
            with np.load(L / "cache" / (key + ".npz"), allow_pickle=False) as z:
                vals = {k: v for k, v in z.items()}
            assert len(vals["feature"]) == n and len(set(vals["feature"])) == n
            np.testing.assert_allclose(false_discovery_control(vals["p"]), vals["q"], rtol=1e-10)
            np.testing.assert_allclose(vals["q_recomputed"], vals["q"], rtol=1e-10)
            info = dict(
                key=key,
                contrast=contrast,
                case=case,
                reference=reference,
                n_case=na,
                n_ref=nb,
                n_pairs=pairs,
                unit=old["unit"],
                scale=old["scale"],
                tests=n,
                mapped_genes=len({v.decode().strip('"') for v in vals["gene"]} - {""}),
                visit_month={"ar435": 1, "ar436": 6}.get(key),
            )
            index["models"][key] = info
            for j, f in enumerate(vals["feature"]):
                feature = f.decode()
                r = lookup[feature]
                gene = vals["gene"][j].decode().strip('"')
                assert r["gene"] == gene
                if not gene:
                    continue
                assert re.fullmatch("[A-Za-z][A-Za-z0-9-]*", gene), gene
                hit = dict(
                    key=key,
                    gene=gene,
                    feature=feature,
                    model_row=j + 1,
                    **{f: float(vals[f][j]) for f in ["effect", "lo", "hi", "p", "q"]},
                )
                assert hit["lo"] <= hit["effect"] <= hit["hi"] and 0 <= hit["p"] <= hit["q"] <= 1
                if pairs:
                    assert r["n0"] == r["n" + str(info["visit_month"])] == "10"
                    hit.update(protein_ids=r["uniprot_ids"])
                else:
                    assert r["assay"] == gene and int(r["n"]) == na + nb
                    hit.update(
                        protein_ids=r.get("uniprot_id") or r["uniprot"],
                        n_below_lod=int(r["n_below_lod"]),
                        panel=r["panel"],
                    )
                index["hits"][gene.upper()].append(hit)
            print(key, n, info["mapped_genes"])
        assert all(k in index["assays"] for k in index["hits"])
        payload = json.dumps(
            index, separators=(",", ":"), ensure_ascii=False, allow_nan=False
        ).encode()
        f = D / (dx + ".json.gz")
        f.write_bytes(gzip.compress(payload, compresslevel=7, mtime=0))
        print(dx, len(index["hits"]), f.stat().st_size, sha(f))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable source integrity assertions.")
    generate()
