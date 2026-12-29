from expression import *
from fit import L
import anndata as ad
from anndata.io import write_elem
from names.ontology import LABEL

ctab = list(read("clusters/levels.tsv"))


def categories():
    names = {v["cluster"]: v for v in read("names/subtypes.tsv")}
    cut = []
    for r in ctab:
        s = names.get(r["cluster"], {})
        x = r["cluster"]
        a = r["lineage"]
        label = LABEL[a]
        cut.append(
            dict(
                cluster=x,
                lineage=a,
                cell_type=label,
                subtype=s.get("name", label) if not x.endswith(".00") else label + " (unresolved)",
                confidence=s.get("confidence", "low"),
                markers=s.get("markers", ""),
            )
        )
    return cut


def group_code(arr, dictionary):
    if isinstance(arr, str):
        return dictionary.setdefault(arr, len(dictionary))
    x = pd.Categorical(arr)
    keys = np.array(
        [dictionary.setdefault(str(a), len(dictionary)) for a in x.categories]
        + [dictionary.setdefault("", len(dictionary))],
        dtype="i4",
    )
    return keys[x.codes]


def node(g, key, typ, version="0.1.0"):
    t = g.create_group(key)
    t.attrs.update({"encoding-type": typ, "encoding-version": version})
    return t


def array(g, key, n, typ):
    t = g.create_dataset(key, shape=n, dtype=typ)
    t.attrs.update({"encoding-type": "array", "encoding-version": "0.2.0"})
    return t


def make_obs():
    Q = catalog()
    N = sum(int(c["final"]) for c in Q)
    C = categories()
    tmp = dest / "in_progress.h5ad"
    af = dest / "HiMOHub.h5ad"
    codes = {}
    strings = "unit project block modality donor arm reference_class diagnosis_code disease diagnosis tissue source_context site treatment inflammation label lineage cell_type cluster subtype confidence scale".split()
    with h5py.File(tmp, "w", libver="latest") as f:
        f.attrs.update({"encoding-type": "anndata", "encoding-version": "0.1.0"})
        cols = {
            "row": "i8",
            "source_index": "i4",
            "ng": "i4",
            "total": "f4",
            "mt": "f4",
            "reference_cell": "bool",
            "source_label_used": "bool",
            "neighbour_vote": "f4",
            "subcluster_vote": "f4",
            "distance_squared": "f4",
        }
        obs = node(f, "obs", "dataframe", "0.2.0")
        obs.attrs["_index"] = "_index"
        obs.attrs["column-order"] = np.asarray(strings + list(cols), dtype=h5py.string_dtype())
        ix = obs.create_dataset("_index", shape=N, dtype="S11")
        ix.attrs.update({"encoding-type": "string-array", "encoding-version": "0.2.0"})
        obsm = node(f, "obsm", "dict")
        fields = {w: array(obs, w, N, typ) for w, typ in cols.items()}
        mat = {
            key: array(obsm, key, (N, l), "f4")
            for key, l in [("X_pca_corrected", 42), ("X_umap", 2), ("X_umap_within", 2)]
        }
        for w in strings:
            g = node(obs, w, "categorical", "0.2.0")
            g.attrs["ordered"] = False
            codes[w] = {}
            fields[w] = array(g, "codes", N, "i2" if w not in ["label", "donor", "unit"] else "i4")
        var = pd.DataFrame(index=pd.Index(symbols, dtype=object))
        var.index.name = "symbol"
        write_elem(f, "var", var)
        for key in ["varm", "varp", "obsp", "layers"]:
            node(f, key, "dict")
        write_elem(
            f,
            "uns",
            {
                "normalization": "log1p(10000 * expression / full-source row sum), harmonized named genes only",
                "source_index": "zero-based offset in unit matrix",
                "arm": "Source group. Use reference_class for case vs control display.",
                "within": "Local UMAP coordinates have separate frames by lineage. NaN denotes no fitted graph.",
                "gene_mask": "A feature missing from the source is encoded as zero. See measured_genes.npz with unit order as rows.",
                "crosswalk": "units.tsv",
                "atlas": "HiMOHub scRNA-seq and snRNA-seq",
            },
        )
        off = 0
        ledger = []
        ms = []
        fields2 = {w: v for w, v in fields.items()}
        lookup = {
            w: np.array([group_code(c[w], codes[w]) for c in C], dtype="i4")
            for w in ["lineage", "cell_type", "cluster", "subtype", "confidence"]
        }
        for i, c in enumerate(Q):
            u = c["unit"]
            a = np.load("atlas/" + u + ".npz")
            df = pd.read_pickle(fixed / (u + ".pkl"))
            n = len(df)
            s = slice(off, off + n)
            assert n == int(c["final"]) == len(a["cluster"])
            ix[s] = np.array(["HI%09d" % j for j in range(off + 1, off + n + 1)], dtype="S11")
            info = dict(
                unit=u,
                project=c["project"],
                block=c["block"],
                scale="counts" if c["scale"] == "0" else "lognorm",
            )
            for w in strings:
                if w in lookup:
                    v = lookup[w][a["cluster"]]
                elif w in info:
                    v = group_code(info[w], codes[w])
                else:
                    v = group_code(df["mode" if w == "modality" else w], codes[w])
                fields2[w][s] = v
            for w in ["row", "source_index", "ng", "total", "mt"]:
                fields[w][s] = df[w].values
            for w, t in [
                ("reference_cell", "train"),
                ("source_label_used", "method"),
                ("neighbour_vote", "broad_vote"),
                ("subcluster_vote", "vote"),
                ("distance_squared", "distance2"),
            ]:
                fields[w][s] = a[t] if t != "method" else a[t] == 0
            for w, t in [
                ("X_pca_corrected", "pc"),
                ("X_umap", "umap"),
                ("X_umap_within", "within"),
            ]:
                mat[w][s] = a[t]
            a.close()
            g = np.load(cache(u) / "genes.npy")
            ms.append(np.bincount(g[g >= 0], minlength=len(sid)) > 0)
            ledger.append(
                dict(
                    **info,
                    file_id=c["file_id"],
                    source=c["source"],
                    matrix=c["path"] + "/X.npz",
                    start=off,
                    stop=off + n,
                    n=n,
                    features=c["features"],
                    mapped=c["mapped"],
                )
            )
            off += n
            if i % 400 == 0:
                print("index", i, off, time.ctime(), flush=True)
        assert off == N
        save(dest / "units.tsv", ledger)
        sp.save_npz(dest / "measured_genes.npz", sp.csr_matrix(np.array(ms)))
        for w in strings:
            assert len(codes[w]) < 32767
            write_elem(obs[w], "categories", np.asarray(list(codes[w]), dtype=object))
    print("obs ready", N, time.ctime())
    tmp.rename(dest / "observation_index.h5ad")


def attach():
    Q = catalog()
    N = sum(int(c["final"]) for c in Q)
    blocks = ranges(Q)
    shards = []
    offsets = [np.array([0], dtype="i8")]
    tot = 0
    for i, rows in enumerate(blocks):
        p = xd / (str(i).zfill(4) + ".h5")
        with h5py.File(p, "r") as h:
            assert h.attrs["units"] == "|".join(c["unit"] for c in rows)
            n = int(h.attrs["nnz"])
            assert len(h["data"]) == len(h["indices"]) == h["indptr"][-1] == n
            assert sum(int(c["final"]) for c in rows) == h.attrs["n"]
            offsets.append(h["indptr"][1:] + tot)
            shards.append(
                dict(
                    file=str(p.relative_to(dest)),
                    offset=tot,
                    nnz=n,
                    rows=h.attrs["n"],
                    bytes=p.stat().st_size,
                )
            )
            tot += n
    save(dest / "expression_blocks.tsv", shards)
    tmp = dest / "observation_index.h5ad"
    with h5py.File(tmp, "a", libver="latest") as f:
        assert len(f["obs/_index"]) == N
        if "X" in f:
            del f["X"]
        X = node(f, "X", "csr_matrix")
        X.attrs["shape"] = np.array([N, len(sid)], dtype="i8")
        ptr = np.concatenate(offsets)
        assert len(ptr) == N + 1 and np.all(np.diff(ptr) > 0)
        X.create_dataset("indptr", data=ptr)
        for key, typ in [("indices", "i4"), ("data", "f4")]:
            layout = h5py.VirtualLayout(shape=(tot,), dtype=typ)
            for r in shards:
                layout[r["offset"] : r["offset"] + r["nnz"]] = h5py.VirtualSource(
                    r["file"], key, shape=(r["nnz"],)
                )
            X.create_virtual_dataset(key, layout, fillvalue=-1 if key == "indices" else np.nan)
    tmp.rename(dest / "HiMOHub.h5ad")
    print(N, len(sid), tot, len(blocks), time.ctime())


if __name__ == "__main__":
    if sys.argv[-1] == "attach":
        attach()
    else:
        make_obs()
