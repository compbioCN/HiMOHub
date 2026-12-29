from common import *
import urllib.request, io


def collect(gpl):
    name = "GPL" + str(gpl)
    target = H / "tables" / (name + ".tsv")
    url = (
        "https://ftp.ncbi.nlm.nih.gov/geo/platforms/"
        + name[:-3]
        + "nnn/"
        + name
        + "/soft/"
        + name
        + "_family.soft.gz"
    )
    if target.exists():
        return
    try:
        rows = []
        found = False
        with urllib.request.urlopen(url, timeout=28) as resp, gzip.GzipFile(fileobj=resp) as f:
            for line in f:
                if line.startswith((b"^SAMPLE", b"^SERIES")):
                    raise ValueError("not found")
                if line.startswith(b"!platform_table_end"):
                    break
                if line.startswith(b"!platform_table_begin"):
                    found = True
                    continue
                if found:
                    rows.append(line)
            else:
                raise ValueError("truncated stream")
        assert len(rows) > 200
        target.write_bytes(b"".join(rows))
        print(url, len(rows), rows[0][:140], rows[1][:120])
    except Exception as e:
        print(name, e, flush=True)


if __name__ == "__main__":
    for n in [14581, 10445, 10444]:
        collect(n)
