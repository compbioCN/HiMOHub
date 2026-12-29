from base import *
import concurrent.futures as cf, requests, time, zipfile, struct, io, threading, subprocess, shutil

scratch = Path(os.environ["SC_CACHE"])
local = threading.local()


def part(url, a, b, total, tries=4):
    if not hasattr(local, "session"):
        local.session = requests.Session()
    last = None
    for i in range(tries):
        try:
            with local.session.get(
                url,
                headers={"Range": f"bytes={a}-{b}", "Accept-Encoding": "identity"},
                timeout=(9, 24),
                stream=True,
            ) as r:
                assert (
                    r.status_code == 206
                    and r.headers.get("Content-Range") == f"bytes {a}-{b}/{total}"
                ), (r.status_code, r.headers.get("Content-Range"))
                buf = r.content
                assert len(buf) == b - a + 1
                return buf
        except Exception as exc:
            last = exc
            time.sleep(1 + i)
    raise last


def cat(r):
    name = r["name"].split("_")[0]
    s = int(r["expected_bytes"])
    url = r["url"]
    last = part(url, s - 65536, s - 1, s)
    k = last.rfind(b"PK\x06\x06")
    assert k > 0
    n, size, offset = struct.unpack_from("<QQQ", last, k + 32)
    assert size < 10**7 and offset + size == s - 65536 + k
    path = Path("genetics") / (name + ".central")
    zbuf = part(url, offset, s - 1, s)
    path.write_bytes(zbuf)
    import tempfile

    with tempfile.TemporaryFile() as a:
        a.seek(offset)
        a.write(zbuf)
        a.seek(0)
        with zipfile.ZipFile(a) as f:
            members = sorted(
                [
                    dict(
                        name=t.filename,
                        start=t.header_offset,
                        compressed=t.compress_size,
                        expanded=t.file_size,
                        crc32=t.CRC,
                        method=t.compress_type,
                    )
                    for t in f.infolist()
                ],
                key=lambda x: x["start"],
            )
    a = members
    assert len(a) == n and a[0]["start"] == 0 and all(x["method"] == 8 for x in a)
    p = Path(r["path"]).with_name(".partial")
    limit = p.stat().st_size
    for i, t in enumerate(a):
        t["limit"] = a[i + 1]["start"] if i + 1 < len(a) else offset
        t["complete_range"] = int(t["limit"] <= limit)
    write("genetics/" + name + "_members.tsv", a)
    print(name, n, sum(t["complete_range"] for t in a), a[0], flush=True)


def fix(r):
    name = r["name"]
    url = "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/039/E-MTAB-14039/Files/" + name
    s = int(r["expected_bytes"])
    p = scratch / "fx"
    p.mkdir(exist_ok=True)
    size = 1024 * 1024

    def get(i):
        a = i * size
        b = min(s, a + size) - 1
        f = p / str(i)
        if f.exists() and f.stat().st_size == b - a + 1:
            return
        try:
            f.write_bytes(part(url, a, b, s, 3))
            print("ok", i, flush=True)
        except Exception as ex:
            print("failed", i, ex, flush=True)

    with cf.ThreadPoolExecutor(5) as pool:
        list(pool.map(get, reversed(range((s + size - 1) // size))))
    if sum(x.stat().st_size for x in p.iterdir()) != s:
        raise ValueError("still missing ranges")
    out = scratch / "fx.tmp"
    with open(out, "wb") as g:
        for i in range((s + size - 1) // size):
            g.write((p / str(i)).read_bytes())
    subprocess.run(["gzip", "-t", out], check=True)
    shutil.copyfile(out, Path("repair") / name)


if __name__ == "__main__":
    for r in rows(T / "manifest.tsv"):
        if r["name"].endswith("_eQTLs.zip") and "fix" not in sys.argv:
            cat(r)
        if "fix" in sys.argv and r["name"] == "UA_Endo12865963_FX1087.tar.gz":
            fix(r)
