from scores import *
import importlib.util, subprocess, tempfile
from types import SimpleNamespace

HERE = Path.cwd()
out = HERE / "regions"
out.mkdir(exist_ok=True)
spec = importlib.util.spec_from_file_location("regionbuilder", SRC.parent / "build_omics.py")
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
mod.OUTPUT = out
X = A.copy()
X["pos"] = X.chr37 * 1000000000 + X.pos37 - 1
X["group"] = X["bin"]
mod.ANNOTATION = X.sort_values("pos")[["pos", "group", "symbol"]]


def process(g):
    t = matfor(g).iloc[0]
    f = MX / t.key
    cols = pd.Index(json.load(open(f / "info.json"))["labels"])
    probes = pd.Index((f / "names.txt").read_text().splitlines())
    z = (
        d[d.contrast == g.contrast]
        .copy()
        .merge(
            meta[["sample_id", "source_name"]],
            left_on="sample",
            right_on="sample_id",
            validate="one_to_one",
        )
    )
    if g.project == "GSE110607":
        z = z[z.pair.ne("14")]
        msg = "Excluded twin pair 14 because sex labels differ between sorted compartments."
    elif g.project == "GSE104471":
        g = g._replace(adjust="sex+age+chip+row+column")
        z["chip"] = z.source_name.str[:10]
        z["row"] = z.source_name.str[11:14]
        z["column"] = z.source_name.str[14:]
        msg = "Adjusted for array chip and position within tissue."
    else:
        z = z[~z["sample"].isin(["GSM1291186", "GSM1291195"])]
        msg = "Excluded the repeat biopsy taken after treatment."
    z = z.assign(adjust=g.adjust)
    ci = cols.get_indexer(z["sample"])
    assert ci.min() >= 0
    u = np.load(f / "matrix.npy", mmap_mode="r")
    r = pd.read_table(M / g.folder / "models" / (g.contrast + ".tsv.gz"), usecols=["probe"]).probe
    ri = probes.get_indexer(r)
    assert ri.min() >= 0
    y = u[ri[:, None], ci].astype(float)
    with tempfile.TemporaryDirectory(dir=HERE) as process_dir:
        root = Path(process_dir)
        (root / "models").mkdir()
        fn = str(root / "models" / g.contrast)
        Path(fn + ".probes.txt").write_text("\n".join(r) + "\n")
        z[
            ["sample", "arm", "pair", "age", "sex", "adjust"]
            + (["chip", "row", "column"] if g.project == "GSE104471" else [])
        ].to_csv(fn + ".samples.tsv", index=False, sep="\t")
        y.tofile(fn + ".f64")
        subprocess.run(["Rscript", "regional.R", fn], check=True)
        b = pd.read_table(fn + ".tsv.gz")
        j = SimpleNamespace(**g._asdict())
        j.n1 = int(z.arm.eq("1").sum())
        j.n0 = len(z) - j.n1
        j.q05 = int(b.fdr.lt(0.05).sum())
        j.tested = len(b)
        mod.methyl_model((root, j))
        p = out / ("methylation_" + g.contrast + ".json")
        doc = json.loads(p.read_text())
        doc["method"] += " " + msg
        doc["details"]["revision"] = msg
        p.write_text(json.dumps(doc, ensure_ascii=False))
        print(g.contrast, j.n1, j.n0, len(r) - len(b), flush=True)


if __name__ == "__main__":
    jobs = [
        g._asdict()
        for g in s.itertuples()
        if g.project in ("GSE110607", "GSE104471")
        or g.contrast in ("GSE32146_GPL13534_UC", "GSE42921_GPL13534_UC")
    ]

    def run(g):
        process(pd.DataFrame([g]).drop(columns="Index").itertuples().__next__())

    with mp.get_context("fork").Pool(3) as pool:
        pool.map(run, jobs)
