from info import *
from stage import *


def load(r):
    try:
        if (
            r["category"] == "result"
            and r["format"] == "mtx"
            and r["mtx_match"] == "dimensions_match"
        ):
            return stage(r)
        return cp(r["file_id"]).name
    except Exception as e:
        return ("ERROR", r["name"], repr(e))


if __name__ == "__main__":
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        rs = {
            r["file_id"]: r
            for k in sys.argv[1:]
            for cat in ["annotation", "result"]
            for r in data(k, cat)
            if cat == "result" or int(r["expected_bytes"]) <= 5000000
        }
        for ret in pool.map(load, rs.values()):
            print(ret, flush=True)
