from common import *
import gzip


def check(row):
    tag, n, hits = row
    f = d / "models" / (tag + ".de.tsv.gz")
    with gzip.open(f, "rb") as fp:
        v = fp.read()
        assert v.endswith(b"\n") and v.count(b"\n") == n + 1, tag
    assert (
        len(read(d / "models" / (tag + ".gene"))) * len(read(d / "models" / (tag + ".design"))) * 4
        == (d / "models" / (tag + ".bin")).stat().st_size
    )
    return tag, n, hits, hashlib.sha256(f.read_bytes()).hexdigest()


e = pd.read_csv("de.tsv", sep="\t")
with get_context("fork").Pool(16) as pool:
    Q = pool.map(check, list(zip(e.tag, e.genes, e.hits)), chunksize=1)
write(pd.DataFrame(Q, columns=["tag", "genes", "hits", "sha256"]), "verified_de.tsv")
print(len(Q), e.genes.sum(), e.hits.sum())
