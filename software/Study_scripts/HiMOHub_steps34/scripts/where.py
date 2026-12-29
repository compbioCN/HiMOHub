from pair_check import *


def check(x):
    k, i, r = x
    p = Path(sources[k]["path"]).with_name(".partial")
    a0 = list(
        map(
            int,
            subprocess.check_output(
                [scratch / "window", p, r["start"], "8" if k == "base" else "14"]
            ).split(),
        )
    )
    g = []
    for a in a0:
        if not g or g[-1][1] + 131072 < a:
            g.append([a, a])
        else:
            g[-1][1] = a
    print(k, i, len(a0), g[:4], flush=True)
    return dict(key=k, number=i, groups=json.dumps(g))


if __name__ == "__main__":
    subprocess.run(
        ["g++", "-O3", "scripts/window.cpp", "-lz", "-o", scratch / "window"], check=True
    )
    with cf.ThreadPoolExecutor(6) as pool:
        write("genetics/offsets.tsv", pool.map(check, list(targets())))
