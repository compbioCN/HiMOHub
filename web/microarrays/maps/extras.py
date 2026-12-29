from fetch import *


def download(g):
    group = g[:-3] if len(g) > 6 else "GPL"
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{group}nnn/{g}/soft/{g}_family.soft.gz"
    with urlopen(Request(url), timeout=45) as f, gzip.GzipFile(fileobj=f) as gz:
        comments = []
        for line in gz:
            if line.startswith((b"^SAMPLE", b"!platform_table_begin")):
                break
            if line.startswith(
                (
                    b"!Platform_description ",
                    b"!Platform_title ",
                    b"!Platform_organism ",
                    b"!Platform_geo_accession ",
                    b"!Platform_relation ",
                    b"!Platform_supplementary_file ",
                )
            ):
                comments.append(line.decode(errors="replace").strip())
        print(g, comments, flush=True)
        (raw / (g + ".json")).write_text(
            json.dumps(dict(gpl=g, url=url, description=comments), indent=2)
        )


for g in ["GPL24539", "GPL22516", "GPL22517"]:
    if (raw / (g + ".json")).exists():
        continue
    try:
        download(g)
    except Exception as e:
        print(g, e)
with ThreadPoolExecutor(max_workers=4) as workers:
    list(
        workers.map(
            extract,
            [
                "GPL21464",
                "GPL24721",
                "GPL6848",
                "GPL23126",
                "GPL5175",
                "GPL10558",
                "GPL6104",
                "GPL16686",
                "GPL6244",
                "GPL571",
            ],
        )
    )
