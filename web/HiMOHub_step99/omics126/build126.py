"""Recalculate the registered comparison from gated field counts, audit study workbooks, and
export a compact table for the assistant. Only aggregate study data leave this build script."""

from inspect126 import ROOT, HERE, a, json
from pathlib import Path
from io import BytesIO
import csv, hashlib, math, itertools, statistics as stats
from collections import defaultdict, Counter
from scipy.stats import false_discovery_control, t
import openpyxl, immune69

S = ROOT / "HiMOHub_step48/spatial"
P = ROOT / "HiMOHub_step37"
GENES = ["S100A8", "S100A9"]
MATCHES = {
    "PsO": ("06.01", "Skin", "GSE314158", "Psoriatic skin", "Lesional skin", "Healthy skin", 7, 14),
    "UC": (
        "02.02",
        "Colon",
        "GSE283625",
        "UC colon",
        "Untreated UC colonic mucosa",
        "Healthy colonic mucosa",
        8,
        8,
    ),
}


def rows(f):
    with f.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def close(x, y):
    assert math.isclose(float(x), float(y), rel_tol=1e-8, abs_tol=1e-11), (x, y)


def checked_file(path, sha):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == sha
    return path


def proteins():
    f = checked_file(
        P / "skinprotein/supp2.zip",
        "9c364d52f7d1375ad3b267297eda0022068e6ea2854db7ee35d5f121b16c3f98",
    )
    b = openpyxl.load_workbook(BytesIO(f.read_bytes()), read_only=True, data_only=True)
    s1 = list(b["S1"].iter_rows(min_row=3, values_only=True))
    s2 = list(b["S2"].iter_rows(min_row=3, values_only=True))
    assert len(s1) == 899
    qs = false_discovery_control([row[5] for row in s1])
    b.close()
    g = checked_file(
        P / "gutprotein/proteome.xlsx",
        "c4b38a309d76b6932cc8d3b67d94415bd1c97d17c8a0b588ccc7f5da3313dd56",
    )
    gu = rows(P / "gutprotein/all.tsv")
    assert len(gu) == 8562
    covered = [r for r in gu if r["coverage"] == "+" and len(set(r["symbols"].split(";"))) == 1]
    raw = {gene: next(r for r in covered if r["symbols"] == gene) for gene in GENES}
    b = openpyxl.load_workbook(g, read_only=True, data_only=True)
    maxrow = max(int(r["row"]) for r in raw.values())
    sheet = list(b["All proteins"].iter_rows(max_row=maxrow, max_col=10, values_only=True))
    b.close()
    out = {}
    for gene in GENES:
        common = immune69.TISSUE_PROTEINS[gene]
        ((ix, sk),) = [(i, r) for i, r in enumerate(s1) if r[1] == gene]
        (in2,) = [r for r in s2 if r[1] == gene]
        assert sk[0] == ix + 3 and in2[1] == sk[1] and common["skin_in_S2"]
        close(sk[8], common["skin_fc"])
        close(qs[ix], common["skin_extra_BH"])
        assert common["skin_screen"] == bool(sk[5] < 0.05 and (sk[8] >= 1.5 or sk[8] <= 1 / 1.5))
        assert sum(r["symbols"].split(";")[0] == gene for r in covered) == 1
        r = raw[gene]
        row = int(r["row"])
        gu_raw = sheet[row - 1]
        assert gu_raw[7] == gene and gu_raw[4] == "+" and gu_raw[3] == 32
        close(gu_raw[1], common["gut_fc"])
        assert common["gut_author_hit"] == (gu_raw[0] == "+")
        for dx, tissue, study, doi, n1, n2 in immune69.PROTEIN_PROJECTS:
            assert tissue == MATCHES[dx][1]
            skin = dx == "PsO"
            out[gene, dx] = dict(
                study=study,
                doi=doi,
                url="https://doi.org/" + doi,
                fc=common["skin_fc" if skin else "gut_fc"],
                n_case=n1,
                n_ref=n2,
                case=MATCHES[dx][4],
                reference=MATCHES[dx][5],
                passed=common["skin_screen" if skin else "gut_author_hit"],
                screen="S2 membership, reported T(l,h) < 0.05 and F(l,h) ≥ 1.5 or ≤ 1/1.5"
                if skin
                else "Author flag Significant UC_K",
                skin_extra_BH=common["skin_extra_BH"] if skin else None,
                sheet="S1" if skin else "All proteins",
                row=sk[0] if skin else row,
                protein_ids=sk[3] if skin else gu_raw[9],
                source_url="https://journals.plos.org/plosone/article/file?type=supplementary&id=10.1371/journal.pone.0240956.s003"
                if skin
                else "https://pmc.ncbi.nlm.nih.gov/articles/PMC6350310/",
                assay="Tissue proteomics",
            )
    return out


def spatial():
    rest = [
        r["gene"]
        for r in rows(S / "genes.tsv")
        if r["program"] == "S100 inflammatory response" and r["gene"] not in GENES
    ]
    assert len(set(rest)) == len(rest) == 9
    tab = defaultdict(dict)
    for r in rows(S / "gated_counts.tsv"):
        assert int(r["pair"]) == int(r["S100A8"]) + int(r["S100A9"])
        fields = tab[r["project"], r["record"], r["group_code"], r["id"]]
        assert r["gate"] not in fields
        fields[r["gate"]] = r
    assert len(tab) == 541
    registered = {(r["project"], r["test"]): r for r in rows(S / "allocation.tsv")}
    api = {(r["project"], r["test"]): r for r in a.ev["spatial"]}
    assert set(registered) == set(api) and len(api) == 9
    results = {}
    for project, gene in registered:
        per_sample = defaultdict(lambda: [0, 0])
        nfields = ncells = 0
        for (pid, donor, group, field), gates in tab.items():
            if project != pid:
                continue
            e, i = gates["PanCK high CD45 low"], gates["CD45 high PanCK low"]
            x, y, b, d = int(e[gene]), int(i[gene]), int(e["other"]), int(i["other"])
            nfields += 1
            ncells += int(e["cells"]) + int(i["cells"])
            n = x + y + b + d
            if n:
                per_sample[donor, group][0] += x * d / n
                per_sample[donor, group][1] += y * b / n
        by = defaultdict(list)
        for (donor, g), (num, den) in per_sample.items():
            by[donor].append(math.log2(num / den))
        if project == "GSE314158":
            assert all({group for who, group in per_sample if who == d} == {"LS", "NL"} for d in by)
        if project == "GSE283625":
            assert all(len(v) == 1 for v in by.values())
        v = list(map(stats.mean, by.values()))
        n = len(v)
        mu = stats.mean(v)
        width = t.ppf(0.975, n - 1) * stats.stdev(v) / math.sqrt(n)
        p = (
            sum(
                abs(sum(a * b for a, b in zip(v, z))) >= abs(sum(v)) - 1e-12
                for z in itertools.product([-1, 1], repeat=n)
            )
            / 2**n
        )
        results[project, gene] = dict(
            n=n,
            positive=sum(x > 0 for x in v),
            effect=mu,
            lo=mu - width,
            hi=mu + width,
            odds_ratio=2**mu,
            odds_ratio_lo=2 ** (mu - width),
            odds_ratio_hi=2 ** (mu + width),
            p=p,
            fields=nfields,
            specimens=len(per_sample),
            gated_cells=ncells,
        )
    for key, q in zip(results, false_discovery_control([r["p"] for r in results.values()])):
        results[key]["q"] = q
        for name in (
            "n",
            "positive",
            "effect",
            "lo",
            "hi",
            "p",
            "q",
            "odds_ratio",
            "odds_ratio_lo",
            "odds_ratio_hi",
        ):
            close(registered[key][name], results[key][name])
            close(registered[key][name], api[key][name])
    out = {}
    for dx, (code, tissue, project, site, _, _, n, ns) in MATCHES.items():
        (study,) = a.index[project]
        assert (
            study["codes"] == [code]
            and a.dx[dx]["disease_id"] == code
            and study["assay"] == "Spatial RNA"
        )
        for gene in GENES:
            r = api[project, gene].copy()
            stats0 = results[project, gene]
            assert r["tissue"] == site and r["n"] == n and stats0["specimens"] == ns
            r.update(
                study_url=r["url"],
                url="/replication?tab=spatial",
                source_url=study["url"],
                assay="CosMx spatial RNA",
                specimens=ns,
                fields=stats0["fields"],
                gated_cells=stats0["gated_cells"],
                unit="participant",
                sampling="Average of paired lesional and non-lesional specimens within participant"
                if dx == "PsO"
                else "UC colectomy tissue",
                comparison="PanCK-high CD45-low vs CD45-high PanCK-low, target transcript relative to the nine remaining S100 program genes",
                reference_genes=rest,
                correction="BH across nine tests in three spatial studies",
            )
            out[gene, dx] = r
    return out


def main():
    r = spatial()
    p = proteins()
    assert set(r) == set(p) == set(itertools.product(GENES, MATCHES))
    combined = [
        dict(
            gene=gene,
            dx=dx,
            disease=a.dx[dx]["label"],
            tissue=MATCHES[dx][1],
            spatial=r[gene, dx],
            protein=p[gene, dx],
            matching="Same disease and organ across separate studies",
        )
        for gene, dx in r
    ]
    (HERE / "evidence126.json").write_text(
        json.dumps(combined, ensure_ascii=False, allow_nan=False, indent=2) + "\n"
    )
    for row in combined:
        print(row["gene"], row["dx"], row["spatial"]["odds_ratio"], row["protein"]["fc"])


if __name__ == "__main__":
    main()
