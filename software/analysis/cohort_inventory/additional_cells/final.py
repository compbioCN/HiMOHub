"""Join only distinct technical rows. Check identical retained profiles against earlier files."""

from archive import *
import concurrent.futures

assert here.name == "additional_cells"
done = {}
for k in (["main"] if Path("main.jsonl").exists() else ["first", "checks", "fixed"]) + [
    "archive",
    "retried",
    "zipped",
]:
    if not Path(k + ".jsonl").exists() or (k == "retried" and Path("main.jsonl").exists()):
        continue
    for x in map(json.loads, open(k + ".jsonl")):
        done[x["file_id"]] = x
records = {r["file_id"]: r for r in inputs if r["file_id"] in done}
allrows = [x for x in done.values() if x["status"] == "ok"]
prior = key("../expanded_cells/index.tsv")


def keyid(x):
    return tuple(int(x[k]) for k in ("retained", "all_umi", "panel_umi"))


def previous(x):
    digest = hashlib.sha256()
    with np.load(Path("../expanded_cells") / x["path"]) as z:
        for k in ("mapped", "total_umi", "mt_umi", "features", "indptr", "indices", "data"):
            digest.update(z[k])
    return digest.hexdigest(), x["file_id"]


seen = {}
by = {}
rows = []
trace = []
candidate = {keyid(x) for x in allrows}
with concurrent.futures.ThreadPoolExecutor(5) as pool:
    for sig, f in pool.map(previous, [x for x in prior.values() if keyid(x) in candidate]):
        seen[sig] = ("expanded_cells", f)
columns = list(next(iter(prior.values())))
for r in sorted(done.values(), key=lambda x: x["file_id"]):
    f = r["file_id"]
    assert f not in exclude
    x = records[f]
    proj = next(p for p in x["project"].split("|") if p in projects)
    kind = ""
    folder = ""
    source = ""
    if r["status"] == "ok":
        assert Path(r["path"]) == Path("shards") / f[:2] / (f + ".npz")
        sig = r["signature"]
        if sig in seen:
            kind = "repeated_panel_and_qc"
            folder, source = seen[sig]
        else:
            assert (here / r["path"]).is_file()
            kind = "retained"
            folder = "additional_cells"
            source = f
            seen[sig] = (folder, f)
            rows.append({k: r[k] for k in columns})
    elif f in mtx and int(mtx[f]["matrix_rows"]) < 500:
        kind = "small_non_rna_panel"
    elif "CRC" in r["reason"]:
        kind = "crc_read_error"
    else:
        kind = "read_or_mapping_error"
    trace.append(
        dict(
            file_id=f,
            project=proj,
            source_format=x["format"],
            decision=kind,
            canonical_table=folder,
            canonical_file_id=source,
            retained_before_dedup=r.get("retained", ""),
        )
    )
dx = {
    j["project"]: j["source_batch"]
    for j in read("../inventory/jobs.tsv")
    if j["role"] == "modeled"
    and j["project"] in projects
    and not j["project"].startswith("CELLxGENE/")
}
ps = []
for p, s in sorted(dx.items()):
    src = [x for x in trace if x["project"] == p]
    chosen = [x for x in rows if x["project"] == p]
    ps.append(
        dict(
            project=p,
            source_batch=s,
            attempted=len(src),
            retained_files=len(chosen),
            retained_rows=sum(x["retained"] for x in chosen),
            reused=sum(x["decision"] == "repeated_panel_and_qc" for x in src),
            status="indexed"
            if chosen
            else (
                "overlap_only"
                if any(x["decision"] == "repeated_panel_and_qc" for x in src)
                else "other_format_or_unavailable"
            ),
        )
    )
result = dict(
    checked=len(trace),
    decision=Counter(x["decision"] for x in trace),
    files=len(rows),
    barcodes=sum(x["retained"] for x in rows),
    projects=len(set(x["project"] for x in rows)),
    panel_sha256=digest(Path("panel.tsv")),
    size_bytes=sum(x["bytes"] for x in rows),
    duplicates=Counter(
        x["canonical_table"] for x in trace if x["decision"] == "repeated_panel_and_qc"
    ),
)
print(result)
print(Counter(x["status"] for x in ps))
print([(x["project"][:16], x["status"]) for x in ps if x["status"] != "indexed"])
assert (
    len(rows) == len(set(x["file_id"] for x in rows))
    and not set(x["file_id"] for x in rows) & exclude
)
save("index.tsv", rows)
save("disposition.tsv", trace)
save("projects.tsv", ps)
Path("QA.json").write_text(json.dumps(result, indent=2) + "\n")

# Discard only SHA-confirmed duplicate shards that were created here.
for x in trace:
    if x["decision"] != "repeated_panel_and_qc":
        continue
    r = done[x["file_id"]]
    p = here / r["path"]
    if p.exists():
        assert (
            p.is_file() and p.resolve().is_relative_to(here / "shards") and digest(p) == r["sha256"]
        )
        p.unlink()
assert {x.stem for x in Path("shards").rglob("*.npz")} == {x["file_id"] for x in rows}
