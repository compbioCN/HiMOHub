"""Inspect a bounded prefix of preselected, already downloaded bulk or array objects.
Reads the registry inventory, not remote URLs. Six concurrent file reads at most."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict, Counter
import datetime, os, sqlite3, csv, math, json, gzip, re, time, sys, io, zipfile
from xml.etree import ElementTree as ET

R = Path(__file__).resolve().parent
BASE = Path(os.environ.get("HIMOHUB_SOURCE_REGISTRY", R.parent.parent / "source_registry")).resolve()
DB = BASE / "source_registry.sqlite"
CACHE = R / "header_cache.jsonl.gz"


def connect():
    d = sqlite3.connect(DB.as_uri() + "?mode=ro&immutable=1", uri=True)
    d.row_factory = sqlite3.Row
    d.executescript("""CREATE TEMP VIEW scope AS SELECT DISTINCT project,modality FROM project_modalities WHERE modality='表达芯片' OR modality='bulk RNA-seq（含分选细胞）';
 CREATE TEMP VIEW pfiles AS SELECT DISTINCT s.project,s.modality,l.file_id FROM scope s JOIN links l USING(project);""")
    return d


def candidates(d):
    sql = """SELECT m.file_id,m.name,m.projects,m.category,m.modality,m.role,m.source,m.expected_bytes,
 p.detected,p.first_sha256,a.disposition,a.review_path FROM manifest m JOIN v_assets a USING(file_id)
 JOIN probes p USING(file_id) WHERE m.file_id IN (SELECT file_id FROM pfiles) ORDER BY m.file_id"""
    return {x["file_id"]: dict(x) for x in d.execute(sql)}


def isnum(x):
    try:
        return math.isfinite(float(x))
    except (TypeError, ValueError):
        return False


def excelhead(p):
    with zipfile.ZipFile(p) as z:
        ss = []
        if "xl/sharedStrings.xml" in z.namelist():
            with z.open("xl/sharedStrings.xml") as s:
                for _, el in ET.iterparse(s):
                    if el.tag.endswith("}si"):
                        ss.append("".join(x.text or "" for x in el.iter() if x.tag.endswith("}t")))
                        if len(ss) >= 8192:
                            break
                    if s.tell() > 4 * 1024**2:
                        break
        sheets = sorted(k for k in z.namelist() if re.fullmatch(r"xl/worksheets/sheet\d+\.xml", k))
        out = []
        if not sheets:
            return out
        with z.open(sheets[0]) as s:
            for _, row in ET.iterparse(s):
                if row.tag.endswith("}row"):
                    values = []
                    for el in row:
                        if not el.tag.endswith("}c"):
                            continue
                        col = 0
                        for letter in re.match("[A-Z]*", el.get("r", ""))[0]:
                            col = col * 26 + ord(letter) - 64
                        if col > 5000:
                            break
                        val = next((e.text for e in el if e.tag.endswith("}v")), None) or ""
                        if el.get("t") == "s":
                            val = ss[int(val)] if val.isdigit() and int(val) < len(ss) else ""
                        if el.get("t") == "inlineStr":
                            val = "".join(k.text or "" for k in el.iter() if k.tag.endswith("}t"))
                        while len(values) < col - 1:
                            values.append("")
                        values.append(val)
                    if values:
                        out.append(values)
                    if len(out) >= 12:
                        break
                if s.tell() > 2 * 1024**2:
                    break
        return out


def parse(p, r):
    geo = r["role"] == "series_matrix"
    isgz = p.name.lower().endswith(".gz")
    line = 1
    if r["detected"] == "xlsx":
        return excelhead(p), "xlsx_first_sheet", 1
    with (gzip.open if isgz else open)(p, "rb") as fp:
        if geo:
            while fp.tell() < 8 * 1024**2:
                b = fp.readline(1024**2)
                if not b:
                    break
                line += 1
                if b.startswith(b"!series_matrix_table_begin"):
                    break
            else:
                raise ValueError("geo_header_limit")
        raw = fp.read(192 * 1024)
        if len(raw) == 192 * 1024:
            raw = raw[: max(0, raw.rfind(b"\n"), raw.rfind(b"\r"))]
        if raw.startswith((b"\xff\xfe", b"\xfe\xff")):
            text = raw.decode("utf-16", errors="replace")
        else:
            text = raw.decode("utf-8-sig", errors="replace")
        rows = text.splitlines()[:60]
        sep = max(("\t", ",", ";"), key=lambda s: sum(x.count(s) for x in rows[:15]))
        if rows and sum("\t" in x for x in rows) >= 0.75 * len(rows):
            sep = "\t"
        if not any(sep in x for x in rows[:15]):
            sep = "space"
        if sep == "space":
            data = [x.split() for x in rows]
        else:
            data = list(csv.reader(rows, delimiter=sep))
        return data, {"\t": "tab", ",": "comma", ";": "semicolon"}.get(sep, sep), line


def preview(r):
    k = r["file_id"]
    d = {"file_id": k, "fp": r["first_sha256"], "check": "", "sep": "", "header": [], "first": []}
    if not r["review_path"]:
        d["check"] = "held"
    elif r["category"] == "annotation":
        d["check"] = "metadata"
    elif not (
        r["detected"] in ["text", "gzip+text", "xlsx"] or r["review_path"].startswith("normalized/")
    ):
        d["check"] = "binary"
    else:
        try:
            p = BASE / r["review_path"]
            rows, sep, line = parse(p, r)
            d["sep"] = sep
            entries = [
                (i, [x.strip() for x in row])
                for i, row in enumerate(rows)
                if len(row) > 1
                and any(x.strip() for x in row)
                and not row[0].startswith(("# ", "#Program"))
            ]
            if not entries:
                d["check"] = "no_delimited_rows"
                return d
            if r["role"] == "series_matrix":
                entries = entries[:45]
            widths = Counter(len(q) for j, q in entries[:16])
            width = widths.most_common(1)[0][0]
            # GEO/supplementary matrices may omit the upper-left header cell.
            options = [(i, q) for i, q in entries if len(q) in [width - 1, width]]
            idx, header = options[0]
            values = [q for j, q in entries if j > idx and len(q) == width][
                : (40 if r["role"] == "series_matrix" else 10)
            ]
            if width >= 2 and values:
                nonempty = [
                    sum(
                        x
                        not in (
                            "",
                            "NA",
                            "na",
                            "N/A",
                            "null",
                            "NULL",
                            "NaN",
                            "NAN",
                            "---",
                            "-",
                            ".",
                            "n/a",
                        )
                        for x in xs
                    )
                    for xs in zip(*values)
                ]
                numeric = [sum(isnum(x) for x in xs) for xs in zip(*values)]
                ncols = [i + 1 for i in range(width) if nonempty[i] and numeric[i] == nonempty[i]]
                vals = [float(row[i - 1]) for row in values for i in ncols if isnum(row[i - 1])]
                offset = width - len(header)
                if offset:
                    header = [""] + header
                evidence = " ".join(" ".join(q[:5]) for q in values)[:50000]
                d.update(
                    check="preview",
                    mouse=bool(re.search(r"ENSMUS[GT][0-9]{5,}", evidence)),
                    human=bool(re.search(r"ENS[GT][0-9]{5,}", evidence)),
                    header=[x[:192] for x in header],
                    line=line + idx,
                    offset=offset,
                    width=width,
                    rows=len(values),
                    numeric=ncols,
                    first=[q[0][:70] for q in values[:4]],
                    neg=any(x < 0 for x in vals),
                    fraction=any(abs(x - round(x)) > 1e-7 for x in vals),
                    minimum=min(vals, default=None),
                    maximum=max(vals, default=None),
                    n_headers=sum(bool(x) for x in header),
                    header_unique=len(set(header)),
                    suffix_mismatch=sum(len(q) != width for j, q in entries if j > idx),
                )
            else:
                d.update(check="no_numeric_preview", header=[x[:120] for x in header[:12]])
        except Exception as e:
            d.update(check="error", error=type(e).__name__ + " " + str(e)[:120])
    return d


def main():
    start = time.time()
    d = connect()
    obj = candidates(d)
    current = {}
    if CACHE.exists() and "--refresh" not in sys.argv:
        with gzip.open(CACHE, "rt") as f:
            for line in f:
                j = json.loads(line)
                k = j["file_id"]
                if k in obj and j["fp"] == obj[k]["first_sha256"] and j["check"] != "error":
                    current[k] = j
    counts = Counter()
    temp = CACHE.with_suffix(".part")

    def process(x):
        return current.get(x["file_id"]) or preview(x)

    print("Total", len(obj), "cached", len(current), flush=True)
    with ThreadPoolExecutor(6) as pool, gzip.open(temp, "wt", compresslevel=2) as f:
        for i, j in enumerate(pool.map(process, obj.values()), 1):
            counts[j["check"]] += 1
            f.write(json.dumps(j, ensure_ascii=False, separators=(",", ":")) + "\n")
            if i % 600 == 0:
                print(i, round(time.time() - start, 1), counts, flush=True)
                f.flush()
    assert sum(counts.values()) == len(obj)
    os.replace(temp, CACHE)
    print("Final", round(time.time() - start, 1), counts, flush=True)


if __name__ == "__main__":
    main()
