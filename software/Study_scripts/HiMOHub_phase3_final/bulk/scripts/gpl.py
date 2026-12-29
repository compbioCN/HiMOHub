import gzip, urllib.request, shutil, time, tempfile, os, concurrent.futures
from pathlib import Path


def one(g):
    g = "GPL" + g
    if (Path("sources") / (g + ".annot.gz")).exists():
        return
    dst = Path("sources") / (g + ".features.gz")
    if dst.exists():
        return
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{g[:-3] if len(g) > 6 else 'GPL'}nnn/{g}/soft/{g}_family.soft.gz"
    part = Path(os.getenv("HIMO_WORK", "work")) / (g + ".soft.part")
    try:
        with (
            part.open("rb") if part.exists() else urllib.request.urlopen(url, timeout=45) as http,
            gzip.open(http, "rb") as f,
            tempfile.NamedTemporaryFile(dir=dst.parent, prefix="map_") as tf,
        ):
            for line in f:
                if line.startswith(b"!platform_table_begin"):
                    break
            h = next(f)
            assert h.startswith(b"ID\t")
            with gzip.GzipFile(filename="", mode="wb", fileobj=tf, compresslevel=2, mtime=0) as out:
                out.write(h)
                done = False
                for l in f:
                    if l.startswith(b"!platform_table_end"):
                        done = True
                        break
                    out.write(l)
                assert done
            tf.flush()
            tf.seek(0)
            with dst.open("xb") as f2:
                shutil.copyfileobj(tf, f2)
            print(g, h.decode(errors="replace")[:230].strip(), flush=True)
    except Exception as e:
        print(g, str(e), flush=True)
    time.sleep(0.5)


with concurrent.futures.ThreadPoolExecutor(2) as ex:
    list(
        ex.map(
            one,
            "23159 23126 21970 14663 20111 23961 24532 14517 22067 21572 21847 19833 20115 18134 1708 19965 19803 22462 20982 18734 16209 13369 17692 17586 21185 14550 4133 13607 16686 13497 6884 15207 17077 8300 5175 16699 11532 13667 5760 5621 14951 16956 17585 24205 6102 5188 201 10999 16311 11670 1291 21827 14552 14551 16951 19983 20650".split(),
        )
    )
