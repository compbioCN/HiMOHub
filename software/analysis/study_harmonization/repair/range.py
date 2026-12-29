import urllib.request, csv, os, concurrent.futures, time
from pathlib import Path


def fill(r):
    name = r["name"]
    f = Path("range_" + name + ".part")
    if Path(name).exists():
        return
    if not f.exists():
        f.touch(mode=0o600)
    total = int(r["expected_bytes"])
    while f.stat().st_size < total:
        start = f.stat().st_size
        end = min(total - 1, start + 8 * 1024**2 - 1)
        for n in range(3):
            try:
                with urllib.request.urlopen(
                    urllib.request.Request(
                        r["url"],
                        headers={"Range": f"bytes={start}-{end}", "Accept-Encoding": "identity"},
                    ),
                    timeout=25,
                ) as http:
                    cr = http.headers.get("Content-Range")
                    assert http.status == 206 and cr == f"bytes {start}-{end}/{total}", (
                        http.status,
                        cr,
                    )
                    d = http.read()
                    assert len(d) == end - start + 1
                    with f.open("ab") as o:
                        o.write(d)
                print(name, end, flush=True)
                break
            except Exception as e:
                print(name, str(e), flush=True)
                if n == 2:
                    return
                time.sleep(1)


with concurrent.futures.ThreadPoolExecutor(2) as ex:
    list(
        ex.map(
            fill,
            [
                r
                for r in csv.DictReader(
                    open("../../source_registry/tables/manifest.tsv"), delimiter="\t"
                )
                if r["name"] in ("UA_Endo12865963_FX1087.tar.gz", "UA_Endo12449300_FX9027.tar.gz")
                and r["url"] == "https://www.ebi.ac.uk/biostudies/files/E-MTAB-14039/" + r["name"]
            ],
        )
    )
