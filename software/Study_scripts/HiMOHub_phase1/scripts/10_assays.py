"""Conservative, bounded header checks for processed assay files."""

import csv, gzip, zipfile, tarfile, io, re, math
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from collections import Counter
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
T = ROOT / "tables"


def read(t):
    with (T / t).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


rows = [
    r
    for r in read("manifest.tsv")
    if re.search("质谱蛋白|靶向蛋白|代谢组|脂质组|16S", r["modality"])
]
assert not any("|" in r["projects"] for r in rows)


def num(v):
    try:
        return math.isfinite(float(v))
    except (ValueError, TypeError):
        return False


def oral(p):
    with p.open(encoding="utf8") as f:
        it = csv.reader(f, delimiter="\t")
        h = next(it)
        dims = [
            [i for i, k in enumerate(h) if k.startswith(prefix)]
            for prefix in ("LFQ intensity ", "iBAQ ", "Intensity ")
        ]
        flags = [
            h.index(c) for c in ["Only identified by site", "Reverse", "Potential contaminant"]
        ]
        assert len({frozenset(h[i].split(" ")[-1] for i in cols) for cols in dims}) == 1
        assert all(len(col) == 30 for col in dims)
        n = ok = measured = 0
        for r in it:
            n += 1
            if any(r[i] == "+" for i in flags):
                continue
            ok += 1
            measured += any(num(r[i]) and float(r[i]) > 0 for i in dims[0])
    return [
        "sample_matrix_candidate",
        "proteinGroups",
        len(h),
        30,
        f"{n} protein groups; {ok} without reverse/contaminant/site-only; {measured} with positive LFQ; 30 shared LFQ/iBAQ/intensity keys; visit map needed",
    ]


def assess(rr, fmt):
    if not rr:
        return ["review", fmt, 0, "", "no rows"]
    maxcols = max(map(len, rr))
    maxnum = max(sum(num(v) for v in row) for row in rr)
    hdr = " ".join(str(k) for r in rr[:3] for k in r[:50]).lower()
    stat = bool(
        re.search(
            "fold.?change|p[._ -]?value|q[._ -]?value|adjusted p|log2fc|fdr|padj|vip score", hdr
        )
    )
    signal = bool(
        re.search(
            r"intensity|abundance|npx|rfu|spectral count|signal|olink|\.raw\b|\.d\b|\.wiff|\.mzml|\.mzxml|\.mzdata|\.cdf|\.mzdata|\.fastq|\.cel|\.idat|\.bam",
            hdr,
        )
    )
    sample = bool(
        re.search(
            "sample|patient|participant|specimen|subject|individual|run.?id|replicate|biospecimen|injection",
            hdr,
        )
    )
    detail = f"preview rows={len(rr)}; max numeric per row={maxnum}; statistics={int(stat)}; abundance={int(signal)}; sample={int(sample)}"
    if sample and signal and maxnum:
        level = "sample_matrix_candidate"
    elif stat:
        level = "summary_candidate"
    elif maxnum >= 4 and (maxnum >= maxcols * 0.45 or signal):
        level = "sample_matrix_candidate"
    elif sample and maxnum < 2:
        level = "support_candidate"
    else:
        level = "review"
    return [level, fmt, maxcols, "", detail]


def peek(r):
    p = Path(r["path"])
    name = p.name.lower()
    with p.open("rb") as f:
        magic = f.read(24)
    if r["category"] == "annotation":
        return ["support", "manifest", 0, "", "annotation; checked file prefix only"]
    if "043901" in r["projects"]:
        return oral(p)
    if magic.startswith(b"SQLite"):
        return ["review", "sqlite", 0, "", "integrated database; table selection required"]
    if magic.startswith(b"PK"):
        with zipfile.ZipFile(p) as z:
            members = z.namelist()
            sheets = [n for n in members if re.fullmatch("xl/worksheets/sheet[0-9]+.xml", n)]
            if sheets:
                ss = []
                if "xl/sharedStrings.xml" in members:
                    with z.open("xl/sharedStrings.xml") as f:
                        for _, e in ET.iterparse(f):
                            if e.tag.endswith("}si"):
                                ss.append("".join(e.itertext()))
                                e.clear()
                            if len(ss) >= 600:
                                break
                rr = []
                with z.open(sheets[0]) as f:
                    for _, e in ET.iterparse(f):
                        if e.tag.endswith("}row"):
                            row = []
                            for c in e:
                                v = "".join(c.itertext())
                                if c.get("t") == "s":
                                    v = ss[int(v)] if v.isdigit() and int(v) < len(ss) else "text"
                                row.append(v)
                            rr.append(row)
                            e.clear()
                            if len(rr) == 8:
                                break
                res = assess(rr, "xlsx")
                res[-1] += "; sheets=" + str(len(sheets))
                return res
            return [
                "review",
                "zip",
                0,
                "",
                f"{len(members)} members; matrix-like names="
                + str(
                    sum(
                        bool(re.search("matrix|proteingroups|rfu|abundance|intensity", n, re.I))
                        for n in members
                    )
                ),
            ]
    if name.endswith((".tar", ".tar.gz")):
        with tarfile.open(p, "r|*") as tf:
            first = tf.next()
            return [
                "other_modality" if "visium" in name else "review",
                "tar",
                0,
                "",
                "first archive member read" if first else "empty archive",
            ]
    if magic.startswith(b"Rar") or magic.startswith(b"\xd0\xcf"):
        return ["review", "rar_or_legacy_xls", 0, "", "binary signature only"]
    with gzip.open(p, "rb") if magic.startswith(b"\x1f\x8b") else p.open("rb") as f:
        lines = (
            f.read(524288 if "mwtab" in name else 131072 if "series_matrix" in name else 32768)
            .decode("utf-8-sig", errors="replace")
            .splitlines()
        )
    if name.endswith(".rds"):
        return ["review", "RDS", 0, "", "binary R object; class and axes not verified"]
    if "series_matrix" in name:
        gsm = next((l for l in lines if l.startswith("!Sample_geo_accession")), None)
        n = gsm.count("GSM") if gsm else 0
        return [
            "sample_matrix_candidate" if n else "review",
            "GEO Series Matrix",
            0,
            n or "",
            "GSM header only; confirm assay and numeric payload",
        ]
    if "mwtab" in name:
        z = [s for s in lines if re.search(r"^(Samples|Metabolite)\t", s, re.I)]
        if z:
            return [
                "sample_matrix_candidate",
                "mwTab",
                len(z[0].split("\t")),
                "",
                "sample header detected",
            ]
        return ["review", "mwTab", 0, "", "no sample header in preview"]
    if "mztab" in name:
        head = next((s for s in lines if s.startswith(("PRH", "PEH", "PSH"))), "")
        return [
            "sample_matrix_candidate" if "abundance_assay" in head else "review",
            "mzTab",
            head.count("\t") + 1 if head else 0,
            "",
            "abundance column check; identification alone insufficient",
        ]
    delim = max(("\t", ",", ";"), key=lambda c: sum(l.count(c) for l in lines[:5]))
    return assess(
        list(csv.reader(lines[:8], delimiter=delim)),
        {"\t": "TSV", ",": "CSV", ";": "semicolon"}[delim],
    )


def audit(r):
    try:
        res = peek(r)
    except Exception as e:
        res = ["review", "error", 0, "", type(e).__name__]
    return [r["file_id"], r["projects"], r["modality"], r["name"], *res]


out = []
with ThreadPoolExecutor(10) as pool:
    for job in as_completed([pool.submit(audit, r) for r in rows]):
        out.append(job.result())
        if len(out) % 40 == 0:
            print(len(out), flush=True)
with (T / "assay_files.tsv").open("w") as fp:
    w = csv.writer(fp, delimiter="\t", lineterminator="\n")
    w.writerow(
        "file_id project modality name tier format preview_width assay_columns evidence".split()
    )
    w.writerows(sorted(out, key=lambda r: r[1:4]))
print(Counter(r[4] for r in out), next(r[8] for r in out if "043901" in r[1]))
assert len({r[0] for r in out}) == len(rows)
tiers = Counter(r[4] for r in out)
oral_result = next(r for r in out if r[1] == "PRIDE/PXD043901" and r[3] == "proteinGroups.txt")
assert oral_result[5:8] == ["proteinGroups", 303, 30] and oral_result[8].startswith(
    "1800 protein groups; 1676 without reverse/contaminant/site-only; 1608 with positive LFQ"
), "Update the oral QC report for changed source data"
np = len({r[1] for r in out if r[4] == "sample_matrix_candidate"})
nf = len({r[1] for r in out})
(ROOT / "report" / "assay_notes.md").write_text(
    f"""# 蛋白组、代谢组、脂质组与微生物组文件分层

本表按文件分层，项目级标签包括质谱蛋白、靶向蛋白、代谢组、脂质组、16S 扩增子和 16S 探针芯片。共 {nf} 个项目、{len(rows)} 份文件。多组学项目含配套文件以及仅属空间转录组的独立结果。表中不会汇总供者人数。

- sample_matrix_candidate 有 {tiers["sample_matrix_candidate"]} 份，涉及 {np} 个项目。定量列、数值密度、GSM 头或样本表头提示存在可分析矩阵或长表，尚需核对行列方向、缺失编码、单位、技术重复及样本分组。
- summary_candidate 有 {tiers["summary_candidate"]} 份。表头含差异、统计或显著性信息，可能混有独立测量值，需继续调查。
- support 有 {tiers["support"]} 份，来自原文件注释分类，只检查了文件前缀。support_candidate 有 {tiers["support_candidate"]} 份，表头提示为说明或映射。
- review 有 {tiers["review"]} 份，含压缩包、二进制对象、仅见鉴定列的 mzTab 或预览信息不足者。other_modality 有 {tiers["other_modality"]} 份，为多组学项目的 Visium 文件，移交空间分析。
- 预览普通文本前 32 KiB、GEO 前 128 KiB、mwTab 前 512 KiB。XLSX 只看首张有效工作表前 8 行和最多 600 个共享字符串，压缩包只查目录或首条记录。行数、列数和自动分类仅供分流。没有将表头或含数值的注释当成正式通过质控的证据。

## 牙周炎唾液蛋白组 PXD043901

已逐行检查本次清单唯一文件 proteinGroups.txt。原表共 303 列，1,800 条蛋白组记录。剔除仅位点鉴定、反向库和污染标志后剩 1,676 条，1,608 条在至少一个 LFQ 列有正值。原始强度、iBAQ 和 LFQ 各 30 列，复用同一组 30 个检测键。三类读数不可相加，蛋白组记录也未按基因去重。

原检索资料记录 10 位病例、治疗前与治疗后第 1、6 月三个访视。本批未发现独立的检测键到受试者、访视的对应表，不能从列名直接推定配对。现阶段适合筛查蛋白检出情况。纵向比较需先取得公开映射、确认技术重复和缺失，再按受试者计算。以上均为公开数据再分析。
""",
    encoding="utf8",
)
print(nf, np)
