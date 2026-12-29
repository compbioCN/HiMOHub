from hlib import *
import concurrent.futures


def use(project, n):
    if (
        project in ("GEO/GSE228953", "专题资源/Zenodo 10117707")
        or project == "GEO/GSE345981"
        and n.endswith(".h5")
    ):
        return True
    if (
        n == "OLINKdata.tar"
        or project.endswith(
            (
                "PXD026401",
                "PXD074024",
                "PXD080484",
                "PXD028922",
                "PXD026189",
                "PXD069517",
                "PXD083045",
                "GSE256426",
            )
        )
        or (project.endswith("OMIX016305") and n.endswith(".gg_matrix.tsv"))
    ):
        return True
    if project.startswith(
        (
            "Workbench/",
            "MetaboLights/",
            "OMIX/OMIX01494",
            "OMIX/OMIX014939",
            "OMIX/OMIX004638",
            "ImmunAID ",
            "OMIX/OMIX016221",
        )
    ):
        return n != "i_Investigation.txt"
    if project in (
        "ImmunAID paper supplement/doi:10.1038/s41467-026-70895-1#S4",
        "专题资源/Mendeley 5mkhzmswyn",
    ):
        return True
    if project == "GEO/GSE234713":
        return (
            n.startswith("GSE")
            and "normalized_matrix" not in n
            or n.endswith(("_metadata_file.csv.gz", "_exprMat_file.csv.gz"))
        )
    if project.startswith("CELLxGENE/") and "h5ad" in n and project in spatial:
        return True
    return False


spatial = {z[0] for z in rows("select project from project_modalities where modality='空间转录组'")}
src = [
    z
    for z in rows(
        "select distinct v.project,v.name,v.file_id,m.url,v.original_path,v.expected_bytes,v.disposition from v_project_files v join manifest m using(file_id) order by 1,2"
    )
    if use(z[0], z[1])
]


def once(z):
    code, n, f, url, src, size, disp = z
    if disp not in ("screened", "annotation", "subset_review"):
        return
    target = local(n)
    if not target.exists():
        with open(src, "rb") as inp, target.with_suffix(target.suffix + ".tmp").open("wb") as out:
            while part := inp.read(1048576):
                out.write(part)
        assert target.with_suffix(target.suffix + ".tmp").stat().st_size == size
        target.with_suffix(target.suffix + ".tmp").replace(target)
    assert target.stat().st_size == size
    with open(target, "rb") as g:
        sha = hashlib.file_digest(g, "sha256").hexdigest()
    return (code, n, f, url, size, sha)


if __name__ == "__main__":
    assert len(set(z[1] for z in src)) == len(src)
    with concurrent.futures.ThreadPoolExecutor(3) as ex:
        items = [z for z in ex.map(once, src) if z]
    write("sources.tsv", "project filename file_id url bytes sha256", items)
    print(collections.Counter(a[0] for a in items), sum(a[4] for a in items))
