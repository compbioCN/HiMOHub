from common import *
import numpy as np, math

Counter = collections.Counter


def true(t):
    return t.lower() in ["true", "t", "yes", "y", "1"]


aa = re.compile(r"[ACDEFGHIKLMNPQRSTVWY]+$")


def canonical(x):
    return x.split(",")[0].split("*")[0].upper()


def parse(r):
    name = r["name"]
    pr = r["projects"].split("|")[0]
    cells = {}
    clones = Counter()
    isotypes = Counter()
    used = 0
    nr = 0
    cp = ""
    unit = "reads"
    if "165045" in name:
        pr = "GEO/GSE165045"
    with op(r) as f:
        t = csv.reader(f, delimiter="," if ".csv" in name else "\t")
        head = next(t)
        if "cloneCount" in head:
            head.insert(0, "index")
        for row in t:
            nr += 1
            x = dict(zip(head, row))
            constant = ""
            barcode = ""
            if "barcode" in x or "cell_id" in x:
                if not all(
                    true(x.get(k, "T"))
                    for k in ["productive", "is_cell", "full_length", "high_confidence"]
                ):
                    continue
                if "barcode" in x:
                    barcode = x["barcode"]
                    V, J, S, constant = x["v_gene"], x["j_gene"], x["cdr3"], x["c_gene"]
                    score = int(x["umis"])
                else:
                    barcode = x["cell_id"]
                    V, J, S, constant = x["v_call"], x["j_call"], x["junction_aa"], x["c_call"]
                    score = int(x["duplicate_count"])
                unit = "cells"
                cnt = 1
            elif "sequence_id" in x:
                if not true(x["productive"]):
                    continue
                V, J, S, constant = x["v_call"], x["j_call"], x["junction_aa"], x["c_call"]
                cnt = int(x["duplicate_count"])
                unit = "duplicate_count"
            elif "cloneCount" in x:
                V, J, S, constant = x["bestVHit"], x["bestJHit"], x["aaSeqCDR3"], x["bestCHit"]
                cnt = int(x["cloneCount"])
                unit = "cloneCount"
            elif "sequenceStatus" in x:
                if x["sequenceStatus"] != "In":
                    continue
                V, J, S = x["vGeneName"], x["jGeneName"], x["aminoAcid"]
                cnt = int(x["count (templates/reads)"])
                unit = "templates_or_reads"
            elif "cdr3aa" in x:
                V, J, S = x["v"], x["j"], x["cdr3aa"]
                cnt = int(x["count"])
                unit = "count"
            elif "V segments" in x:
                V, J, S = x["V segments"], x["J segments"], x["CDR3 amino acid sequence"]
                cnt = int(x["Count"])
                unit = "count"
            elif "V gene" in x:
                if int(x["Frame"]) != 0 or int(x["Number of stop codons"]) > 0:
                    continue
                V, J, S = x["V gene"], x["J gene"], x["Amino acid sequence"]
                cnt = int(x["Number of reads"])
            else:
                raise ValueError(head[:8])
            v = canonical(V)
            j = canonical(J)
            if (
                not v.startswith(("TRBV", "IGHV", "TCRBV"))
                or not j.startswith(("TRBJ", "IGHJ", "TCRBJ"))
                or cnt <= 0
                or not aa.fullmatch(S)
            ):
                continue
            ch = "IGH" if v.startswith("IGH") else "TRB"
            if cp:
                assert cp == ch
            cp = ch
            k = (v, j, S)
            iso = canonical(constant)[:4]
            if barcode:
                if barcode not in cells or cells[barcode][0] < score:
                    cells[barcode] = (score, k, iso)
                elif cells[barcode][0] == score and cells[barcode][1] != k:
                    cells[barcode] = (score, None, None)
            else:
                clones[k] += cnt
                isotypes[iso] += cnt
            used += 1
    for _, k, c in cells.values():
        if k:
            clones[k] += 1
            isotypes[c] += 1
    ans = dict(
        project=pr,
        file_id=r["file_id"],
        file=name,
        chain=cp,
        unit=unit,
        rows=nr,
        eligible_records=used,
        depth=sum(clones.values()),
        richness=len(clones),
    )
    if clones:
        n = ans["depth"]
        vals = np.array(sorted(clones.values(), reverse=True), dtype=float)
        rel = vals / n
        ans.update(
            top1=100 * rel[0],
            top10=100 * rel[:10].sum(),
            shannon=float(-(rel * np.log(rel)).sum()),
            collision=100 * (vals * (vals - 1)).sum() / (n * (n - 1)) if n > 1 else "",
            singleton=100 * np.sum(vals == 1) / n,
            cdr3_len=sum(len(k[2]) * v for k, v in clones.items()) / n,
        )
        if cp == "IGH" and any(k.startswith("IGH") for k in isotypes):
            for k in ("IGHA", "IGHG", "IGHM", "IGHD", "IGHE"):
                ans[k] = 100 * isotypes[k] / n
        for m in (30, 100, 1000):
            if m <= n:
                # Expected richness in a random sample of m counted units without replacement.
                u, v = np.unique(vals.astype(int), return_counts=True)
                ans["rich" + str(m)] = sum(
                    c
                    * (
                        1
                        - (
                            math.exp(
                                math.lgamma(n - z + 1)
                                - math.lgamma(n - z - m + 1)
                                - math.lgamma(n + 1)
                                + math.lgamma(n - m + 1)
                            )
                            if n - z >= m
                            else 0
                        )
                    )
                    for z, c in zip(u, v)
                )
    return ans


def tasks():
    return [
        r
        for r in M.values()
        if re.search(
            "contig_annotations|filtered_TCR_table|airr_rearrangement|BCR_clonotype_table|TCR_clonotype_table",
            r["name"],
        )
        or (
            r["projects"] in [acc(n) for n in ["121082", "156980", "148966", "352228", "308513"]]
            and r["category"] == "result"
        )
    ]


def process(r):
    try:
        t = cache / (r["file_id"] + ".clone.json")
        if t.exists():
            return json.loads(t.read_text())
        a = parse(r)
        t.write_text(json.dumps(a))
        return a
    except Exception as e:
        print("ERROR", r["name"], type(e), str(e)[:130], flush=True)
        return None


if __name__ == "__main__":
    import multiprocessing as mp

    tasks0 = sorted(tasks(), key=lambda r: -int(r["expected_bytes"]))
    print(len(tasks0), flush=True)
    with mp.get_context("fork").Pool(5) as pool:
        vals = []
        for i, v in enumerate(pool.imap_unordered(process, tasks0)):
            if v:
                vals.append(v)
            if i % 30 == 0:
                print(i, flush=True)
    save("tables/repertoire_libraries.tsv", sorted(vals, key=lambda v: v["file"]))
    print(Counter((r["project"], r["chain"]) for r in vals))
    assert len(vals) == len(tasks0)
