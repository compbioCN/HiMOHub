from common import *


def want(r):
    p = r["projects"]
    s = r["name"]
    if re.search(
        "GSE(243917|282992|112654|128644|183257|21929|32159|308513|352228|301689|208161|156980|121082|148966|277496|283715|280714|152229)($|[|])|CRA003232|E-MTAB-14061|ENA/PRJ|OMIX004638",
        p,
    ):
        if "243917" in p and "RNA" in s:
            return False
        return r["source_format"] != "bigwig" and int(r["expected_bytes"]) < 2e9
    return bool(re.search("contig_annotations|clonotype|vdj.*csv|GSE354519_series|airr_", s, re.I))


if __name__ == "__main__":
    rows = [r for r in M.values() if want(r)]
    print("staging", len(rows), sum(int(x["expected_bytes"]) for x in rows) / 1e9)

    def onef(r):
        try:
            stage(r)
        except Exception as ex:
            print("ERROR", r["name"], ex, flush=True)

    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        for i, _ in enumerate(pool.map(onef, sorted(rows, key=lambda r: int(r["expected_bytes"])))):
            if i % 100 == 0:
                print(i, flush=True)
