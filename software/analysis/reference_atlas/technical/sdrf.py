from info import *
import re

target = {primary(x) for x in rows.values()}
sdrfs = {
    p: f
    for f, x in mf.items()
    if x["name"].endswith(".sdrf.txt")
    for p in x["projects"].split("|")
    if p in target
}
if __name__ == "__main__":
    for p, f in sdrfs.items():
        cp(f)
        h = list(read(cache / f))
        print(
            p,
            len(h),
            [
                (k, v[:42])
                for k, v in h[0].items()
                if re.search(
                    r"(subject|individual|donor|disease|organism part|10x technology|Derived Array Data File|patient|person|Source Name|body part)",
                    k,
                )
            ],
            flush=True,
        )
