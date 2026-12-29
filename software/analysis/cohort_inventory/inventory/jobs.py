from common import *

audit = json.loads((F / "logs/cells_audit.json").read_text())
decs = {"shared_controls_desc": B / "geo", "geo_desc": F / "geo", "extra_desc": F / "extra"}
# Components are conservative warning groups, not a count of independent studies.
parent = {k: k for k in projects}


def root(k):
    while parent[k] != k:
        k = parent[k]
    return k


def merge(v):
    v = sorted(set(q for q in v if q in parent))
    for k in v[1:]:
        parent[root(k)] = root(v[0])


for g in group(projects.values(), "overlap_group").values():
    merge(x["project"] for x in g)
for x in audit["conservative_source_groups"]:
    merge(x["projects"])
for k in ("doi", "bioproject", "pmid"):
    d = defaultdict(list)
    for p in projects:
        for uid in re.split(r"[|,;]", st[p][k]):
            if uid.strip() not in ("", "NA", "-", "."):
                d[uid.strip().lower()].append(p)
    for v in d.values():
        merge(v)
for a in ("GSE244515 GSE174609", "GSE102133 GSE59071 GSE75214"):
    merge("GEO/" + v for v in a.split())
merge(["GEO/GSE204762", audit["projects_by_job"]["AD_skin"]])
blocks = {k: "sc_" + tag(root(k)) for k in projects}
if __name__ == "__main__":
    jobs = []
    units = []
    pool = {}
    owner = {}
    lin = defaultdict(int)
    for key0, p in {**phases, **decs}.items():
        desc = key0 in decs
        mode = "descriptive" if desc else "analysis"
        d = p / mode
        for r in read(d / "summary.tsv"):
            j = r["job"]
            source = r["source"]
            b = d / j
            kind = r["suspension"]
            original = int(r["case_cells"]) + int(r["control_cells"])
            if j == "ENDO_snRNAseq_uterus":
                b = M / "repair/sensitivity/analysis" / j
            q = list(read(b / "qc.tsv"))
            m = group(read(b / "pseudobulk.tsv"), "donor")
            if r["adjust"] == "paired":
                both = set.intersection(
                    *[
                        {x["pair"] for x in q if x["arm"] == a and int(x["kept"]) >= 100}
                        for a in ("case", "control")
                    ]
                )
            allocated = 0
            total = Counter()
            arm = Counter()
            others = set()
            for x in q:
                k = x["donor"]
                n = int(x["kept"])
                if n < 100 or (r["adjust"] == "paired" and x["pair"] not in both):
                    continue
                sig = sorted((t["lineage"], int(t["cells"]), int(t["umi"])) for t in m[k])
                assert sum(v for _, v, _ in sig) == n
                uniq = (source, x["pair"] if j == "AD_paired" and x["arm"] == "case" else k)
                reason = "first"
                if j in ("Emp_immune", "Emp_nonimmune"):
                    reason = "Emphysema_lung"
                elif uniq in pool:
                    assert pool[uniq] == (kind, n, sig), (uniq, j)
                    reason = owner[uniq]
                else:
                    pool[uniq] = (kind, n, sig)
                    owner[uniq] = j
                    allocated += n
                arm[x["arm"]] += 1
                total[x["arm"]] += n
                if reason != "first":
                    others.add(reason)
                units.append(
                    dict(
                        job=j,
                        project=source,
                        unit=k,
                        arm=x["arm"],
                        suspension=kind,
                        n=n,
                        first_job=j if reason == "first" else reason,
                        pair_id=x.get("pair", ""),
                    )
                )
            t = sum(total.values())
            if j != "ENDO_snRNAseq_uterus":
                assert t == original, (j, t, original)
            jobs.append(
                dict(
                    job=j,
                    project=source,
                    block=blocks[source],
                    source_batch=key0,
                    disease_id=r["disease_id"],
                    suspension=kind,
                    tissue=r["tissue"],
                    role="supplemental_description"
                    if desc
                    else "pulp_description"
                    if j == "Pulp"
                    else "modeled",
                    case_units=arm["case"],
                    control_units=arm["control"],
                    case_obs=total["case"],
                    control_obs=total["control"],
                    observations=t,
                    allocated=allocated,
                    already_counted_in=union(others),
                    original_before_repair=original,
                    adjust=r["adjust"],
                    case_label=r["case_label"],
                    definition=r["selection"],
                    path=str(b.relative_to(H)),
                )
            )
    save("jobs.tsv", jobs)
    save("job_units.tsv.gz", units)
    for tag0 in ("modeled", "pulp_description", "supplemental_description"):
        vals = [r for r in jobs if r["role"] == tag0]
        print(
            tag0,
            len(vals),
            len(set(r["project"] for r in vals)),
            len(set(r["block"] for r in vals)),
            len(set(r["disease_id"] for r in vals)),
            sum(r["allocated"] for r in vals),
        )
    print("primary", sum(x["allocated"] for x in jobs if x["role"] != "supplemental_description"))
    print(
        "all",
        len(set(r["project"] for r in jobs)),
        len(set(r["block"] for r in jobs)),
        len(set(r["disease_id"] for r in jobs)),
        sum(r["allocated"] for r in jobs),
    )
    assert (
        sum(x["allocated"] for x in jobs if x["role"] != "supplemental_description")
        == 8272398 + 21396
    )
