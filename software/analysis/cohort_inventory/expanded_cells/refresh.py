from extract import *
import extract

with tempfile.TemporaryDirectory() as d:
    extract.binary = d + "/mtx"
    subprocess.run(["g++", "-O3", "sparse.cpp", "-lz", "-o", extract.binary], check=True)
    files = {x["file_id"]: x for x in targets("mtx") + targets("h5")}
    for f in sys.argv[1:]:
        assert f in files
        os.environ["REFRESH"] = f
        v = worker(files[f])
        print(v, flush=True)
        assert v[0] == "ok"
