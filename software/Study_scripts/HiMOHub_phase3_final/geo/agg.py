"""Build library-audited, donor-collapsed count matrices from non-H5AD GEO distributions."""

from stage import *
import hashlib, json

out = here / "analysis"


def tab(p, data):
    p.parent.mkdir(exist_ok=True, parents=True)
    with (gzip.open if str(p).endswith(".gz") else open)(p, "wt", newline="") as f:
        w = csv.DictWriter(
            f,
            list(dict.fromkeys(k for row in data for k in row)),
            delimiter="\t",
            lineterminator="\n",
        )
        w.writeheader()
        w.writerows(data)


def char(r):
    return dict(s.split(": ", 1) for s in json.loads(r["characteristics_json"]))


def read(t, sep="\t", header=False):
    with checked_open(cp(t), "rt") as f:
        if header:
            next(f)
        yield from csv.reader(f, delimiter=sep)


def vec(t):
    return np.array([row[0] for row in read(t)], dtype=object)


def sha(t):
    return (cache / (single(t)["file_id"] + ".sha")).read_text()


def donor(pr, d):
    return hashlib.sha256((pr + "|" + d).encode()).hexdigest()[:20]


def parse_features(p):
    rows = list(read(p))
    assert all(len(r) >= 2 and (len(r) == 2 or r[2] == "Gene Expression") for r in rows)
    return [(r[0], r[1]) for r in rows]


def pcs(M, features, nuc):
    mt = np.array([str(sym).upper().startswith("MT-") for _, sym in features])
    assert M.dtype.kind in "iu" and M.shape[1] == len(features)
    assert (M.data > 0).all() and M.has_canonical_format
    n = M.sum(axis=1, dtype=np.int64).A1
    q = np.diff(M.indptr)
    m = M[:, mt].sum(axis=1, dtype=np.int64).A1
    return n, q, m, mt


class Data:
    def __init__(self, num, nuc=False):
        self.pr = "GEO/GSE" + num
        self.nuc = nuc
        self.q = collections.defaultdict(list)
        self.meta = {}
        self.count = collections.defaultdict(int)
        self.t = collections.defaultdict(collections.Counter)
        self.kept = collections.defaultdict(collections.Counter)
        self.fs = None
        self.tags = []
        self.mapp = {}
        self.lib = []
        self.mtag = []

    def add(
        self, tag, more, M, features, ids, attrs, celltypes, mapp, sample, obs=None, excluded=None
    ):
        assert M.shape == (len(ids), len(features)) and len(celltypes) == len(ids) and len(ids) > 0
        assert len(set(k for k, _ in features)) == len(features)
        if self.fs is None:
            self.fs = features
        assert self.fs == features
        self.tags.extend([tag, *more])
        self.mtag.append(tag)
        self.mapp.update(mapp)
        n, q, m, mt = pcs(M, features, self.nuc)
        self.mt = mt.sum()
        if obs:
            for a, b in zip((n, q), obs):
                if b is not None:
                    assert np.array_equal(a, np.array(b, dtype=int)), (
                        tag,
                        a[:4],
                        b[:4],
                        sum(a != np.array(b, dtype=int)),
                    )
        valid = np.ones(len(n), dtype=bool) if excluded is None else ~np.array(excluded, dtype=bool)
        use = valid & (n >= 500) & (q >= 200) & (m <= n * (0.05 if self.nuc else 0.2))
        ids = np.array(ids, dtype=object)
        celltypes = np.array(celltypes, dtype=object)
        key = [(d, mapp[t]) for d, t, k in zip(ids, celltypes, use) if k]
        labels = sorted(set(key))
        code = {x: i for i, x in enumerate(labels)}
        mat = sp.csr_matrix(
            (np.ones(sum(use), dtype=np.int64), ([code[a] for a in key], np.flatnonzero(use))),
            shape=(len(code), M.shape[0]),
        )
        result = (mat @ M).tocsr()
        assert result.sum() == n[use].sum()
        for i, k in enumerate(labels):
            self.count[k] += result.getrow(i)
        for d in sorted(set(ids)):
            if d in self.meta:
                assert attrs[d] == self.meta[d]
            self.meta[d] = attrs[d]
            sel = ids == d
            self.q[d].append(np.column_stack([n[sel], q[sel], m[sel], valid[sel], use[sel]]))
            self.t[d].update(celltypes[sel & valid])
            self.kept[d].update(celltypes[sel & use])
        self.lib.append(
            dict(
                project=self.pr,
                file_id=single(tag)["file_id"],
                filename=single(tag)["name"],
                label=sample,
                cells=len(ids),
                umi=int(n.sum()),
                features=M.shape[1],
                after_doublet=int(valid.sum()),
                kept=int(use.sum()),
                kept_umi=int(n[use].sum()),
                mt_genes=self.mt,
            )
        )

    def save(self, job, dx, condition, tissue, rule, adj, case, ref, otype="analysis"):
        folder = here / otype / job
        folder.mkdir(exist_ok=True, parents=True)
        donors = sorted(d for d, a in self.meta.items() if a["label"] in (case, ref))

        def info(d):
            a = self.meta[d]
            return dict(
                donor=donor(self.pr, d),
                arm="case" if a["label"] == case else "control",
                **{k: v for k, v in a.items() if k != "label"},
            )

        qc = []
        fine = []
        summ = []
        counts = []
        for d in donors:
            a = np.vstack(self.q[d])
            n, g, m, v, o = a.T
            q = v.astype(bool)
            n, g, m = n[q], g[q], m[q]
            med = lambda x: round(float(np.median(x)), 3) if len(x) else ""
            qc.append(
                dict(
                    **info(d),
                    eligible=len(a),
                    after_doublet=v.sum(),
                    low_umi=sum(n < 500),
                    low_genes=sum(g < 200),
                    high_mito=sum(m > n * (0.05 if self.nuc else 0.20)) if self.mt else "",
                    median_umi=med(n),
                    median_genes=med(g),
                    median_mito_pct=med(100 * m / np.maximum(n, 1)) if self.mt else "",
                    kept=o.sum(),
                )
            )
            for typ, num in sorted(self.t[d].items()):
                fine.append(
                    dict(
                        donor=donor(self.pr, d),
                        arm=info(d)["arm"],
                        cell_type=typ,
                        lineage=self.mapp[typ],
                        before=num,
                        kept=self.kept[d][typ],
                    )
                )
            for k in sorted(key for key in self.count if key[0] == d):
                cells = sum(j for t, j in self.kept[d].items() if self.mapp[t] == k[1])
                summ.append(dict(**info(d), lineage=k[1], cells=cells, umi=self.count[k].sum()))
                counts.append(self.count[k])
        cnt = sp.vstack(counts, format="csr")
        assert cnt.max() < 2**31 and cnt.min() >= 0 and cnt.sum() == sum(r["umi"] for r in summ)
        assert (
            sum(r["cells"] for r in summ)
            == sum(r["kept"] for r in fine)
            == sum(r["kept"] for r in qc)
        )
        sp.save_npz(folder / "counts.npz", cnt.astype(np.int32))
        tab(folder / "features.tsv.gz", [dict(ensembl=k, symbol=s) for k, s in self.fs])
        tab(folder / "qc.tsv", qc)
        tab(folder / "cell_types.tsv", fine)
        tab(folder / "pseudobulk.tsv", summ)
        source_files = [
            dict(
                source=self.pr, file_id=single(t)["file_id"], name=single(t)["name"], sha256=sha(t)
            )
            for t in dict.fromkeys(self.tags)
        ]
        tab(folder / "inputs.tsv", source_files)
        tab(folder / "libraries.tsv", self.lib)
        # Composite datasets link back to their first count file and enumerate every companion above.
        x = single(self.mtag[0])
        ans = dict(
            job=job,
            tag=x["file_id"][:6],
            disease_id=dx,
            case_label=condition,
            tissue=tissue,
            selection=rule,
            adjust=adj,
            source=self.pr,
            file_id=x["file_id"],
            filename=x["name"],
            sha256=sha(x["file_id"]),
            suspension="nucleus" if self.nuc else "cell",
            layer=x["format"],
            source_rows=sum(r["cells"] for r in self.lib),
            primary=sum(r["cells"] for r in self.lib),
            eligible=sum(r["eligible"] for r in qc),
            after_doublet=sum(r["after_doublet"] for r in qc),
            kept=sum(r["kept"] for r in qc),
            donors=len(donors),
            genes=len(self.fs),
            mt_genes=self.mt,
            cell_labels=len(set(r["cell_type"] for r in fine)),
            lineages=len(set(r["lineage"] for r in fine)),
            total_umi=cnt.sum(),
        )
        tab(folder / "summary.tsv", [ans])
        print(
            job,
            ans["kept"],
            cnt.shape,
            collections.Counter(r["arm"] for r in qc if r["kept"] >= 100),
            flush=True,
        )
