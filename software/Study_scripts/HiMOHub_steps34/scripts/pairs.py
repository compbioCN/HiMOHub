from qfetch import *
import concurrent.futures as cf, subprocess, time

root = scratch / "pairs"
root.mkdir(exist_ok=True)
exe = scratch / "pairs.bin"


def pair(x):
    k, i, r = x
    dest = root / (k + str(i) + ".gz")
    if dest.exists():
        return
    p = Path(sources[k]["path"]).with_name(".partial")
    v = subprocess.run(
        [exe, str(p), r["start"], r["compressed"], r["expanded"], r["crc32"], r["name"]],
        capture_output=True,
    )
    if v.returncode:
        print("ERR", k, i, v.returncode, flush=True)
        return
    q = dest.with_suffix(".tmp")
    q.write_bytes(gzip.compress(v.stdout, compresslevel=1, mtime=0))
    q.rename(dest)


if __name__ == "__main__":
    subprocess.run(
        ["g++", "-std=c++17", "-O3", "scripts/pairs.cpp", "-ldeflate", "-o", exe], check=True
    )
    a = []
    for k in sources:
        for i, r in enumerate(rows("genetics/" + k + "_members.tsv")):
            if r["complete_range"] == "1" and "cis_qtl_pairs" in r["name"]:
                a.append((k, i, r))
    a.sort(key=lambda t: int(t[2]["start"]))
    print(len(a), flush=True)
    with cf.ThreadPoolExecutor(8) as pool:
        for i, _ in enumerate(pool.map(pair, a)):
            if i % 25 == 0:
                print(i, len(list(root.glob("*.gz"))), flush=True)
    print("done", len(list(root.glob("*.gz"))), flush=True)
