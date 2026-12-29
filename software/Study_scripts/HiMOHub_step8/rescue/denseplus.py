from cells import *


def test(k):
    try:
        if (units / k / "READY").exists():
            return
        X, g, c = dense(k)
        if X.data.min() < 0:
            omit("centered")
        if np.all(X.data == np.floor(X.data)):
            if X.nnz / X.shape[0] < 100:
                omit("empty_droplets_suspected")
            emit(k, X, g, c)
            return
        totals = X.sum(axis=1).A1
        mx = X.data.max()
        for fn, Y in [("linear", X), ("log1p", X.expm1() if mx < 17 else None)]:
            if Y is None:
                continue
            sums = Y.sum(axis=1).A1
            if np.all(np.isfinite(sums)) and np.quantile(np.abs(sums / 10000 - 1), 0.99) < 0.005:
                if fn == "linear":
                    Y.data = np.log1p(Y.data)
                if fn == "log1p":
                    Y = X
                emit(k, Y, g, c, scale="lognorm", source=fn + "_per10k")
                return
        omit(
            "unknown_scale "
            + str(np.quantile(totals, [0.1, 0.5, 0.9]))
            + " "
            + str(mx)
            + " "
            + str(np.quantile(sums, [0.1, 0.5, 0.9]))
        )
    except Exception as e:
        print("FAIL", k, files[k]["name"], str(e)[:160], flush=True)


if __name__ == "__main__":
    full = "114374 116222 129762 129933 133028 134520 146170 147424 150672 159977 171314 173706 175817 180697 180759 185151 196169 198805 208161 226875 234592 236111 254707 260657 260796 266239".split()
    v = [
        k
        for k in files
        if project(k).split("GSE")[-1] in full
        and files[k]["format"] == "text_or_table"
        and int(files[k]["bytes"]) > 200000
        and loc(k).exists()
        and not re.search(
            "metadata|log_norm|series_matrix|anno|barcode|cluster|samples|celltypes|TCR|BCR|GSE146170.*tpm",
            files[k]["name"],
            re.I,
        )
    ]
    with cf.ProcessPoolExecutor(3) as e:
        list(e.map(test, sorted(v, key=lambda i: int(files[i]["bytes"]))))
