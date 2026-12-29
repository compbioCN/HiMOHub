from pathlib import Path
import sqlite3, os, tempfile, hashlib, sys, concurrent.futures

ROOT = Path(__file__).resolve().parents[1]
P1 = Path(os.getenv("HIMO_SOURCE_REGISTRY", ROOT.parent.parent / "source_registry"))
cache = Path(os.environ["SC_CACHE"])


def source(tag):
    with sqlite3.connect(
        (P1 / "source_registry.sqlite").resolve().as_uri() + "?mode=ro&immutable=1", uri=True
    ) as c:
        c.row_factory = sqlite3.Row
        r = c.execute(
            """select distinct project,original_path,expected_bytes,file_id,name,disposition from v_project_files where file_id like ?""",
            (tag + "%",),
        ).fetchall()
        assert len(r) == 1 and r[0]["disposition"] in ("screened", "subset_review"), tag
        return dict(r[0])


def stage(tag):
    r = source(tag)
    a = Path(r["original_path"])
    b = cache / (tag + ".h5ad")
    assert a.stat().st_size == r["expected_bytes"]
    if b.exists():
        assert b.stat().st_size == r["expected_bytes"]
        return
    h = hashlib.sha256()
    with a.open("rb") as f, b.with_suffix(".tmp").open("xb") as g:
        while x := f.read(8 * 1024**2):
            h.update(x)
            g.write(x)
    assert b.with_suffix(".tmp").stat().st_size == a.stat().st_size
    b.with_suffix(".sha").write_text(h.hexdigest())
    b.with_suffix(".tmp").rename(b)
    print(tag, r["project"], r["expected_bytes"], flush=True)


if __name__ == "__main__":
    with concurrent.futures.ThreadPoolExecutor(3) as ex:
        list(ex.map(stage, sys.argv[1:]))
