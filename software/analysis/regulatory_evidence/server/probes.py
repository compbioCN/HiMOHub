from multiprocessing import Pool
from types import SimpleNamespace
import json
import re
import warnings

import numpy as np
import pandas as pd

from methpeek import root, sources, stream

warnings.filterwarnings("ignore", category=RuntimeWarning)
target = root / "server/probes"


def fetch(t):
    k = str(t.idx) + "_" + t.file_id[:16]
    if (target / (k + ".json")).exists():
        return "exists"
    try:
        with stream(t.path) as h:
            prev = None
            for j, r in enumerate(h):
                if j > 450:
                    raise ValueError("no probe header")
                if r.startswith(("!", "#")) or not r.strip():
                    continue
                if re.match(r'"?cg[0-9]{7,10}', r, re.I):
                    break
                prev = r
            if not prev or not re.match(r'"?cg[0-9]{7,10}', r, re.I):
                raise ValueError("no cg rows")
            sep = "\t" if "\t" in r else "," if "," in r else " "

            def parts(line):
                return [s.strip().strip('"') for s in line.strip("\n\r").split(sep)]

            hd = parts(prev)
            r0 = parts(r)
            if len(hd) == len(r0) - 1:
                hd.insert(0, "Probe")
            if len(hd) != len(r0):
                raise ValueError("malformed header")
            cols = [
                i
                for i, x in enumerate(hd)
                if i
                and re.search("beta", x, re.I)
                and not re.search(r"p.val|diff|delta|detection", x, re.I)
            ]
            explicit = bool(cols)
            if not cols:
                if any(
                    re.search(
                        r"detect|p.val|pval|signal|intensity|chr|chrom|annot|position", x, re.I
                    )
                    for x in hd[1:]
                ):
                    raise ValueError("signal or other fields")
                cols = list(range(1, len(hd)))
            if not cols or len(cols) > 5000:
                raise ValueError("column range")
        vals = []
        nr = 0
        with stream(t.path) as h:
            for _ in range(j):
                next(h)
            for q in pd.read_csv(
                h,
                sep=sep,
                names=list(range(len(hd))),
                header=None,
                comment="!",
                chunksize=12000,
                usecols=[0] + cols,
                low_memory=False,
                na_values=["null", "na", "NA", "NaN", "#N/A", "N/A", "NAN", "-"],
            ):
                q = q[q[0].astype(str).str.fullmatch("cg[0-9]{7,10}(_[A-Za-z0-9]+)?", na=False)]
                if q.empty:
                    continue
                x = q[cols].to_numpy(dtype=float)
                x[~np.isfinite(x)] = np.nan
                if not "m_values" in t.name.lower() and (np.nanmin(x) < 0 or np.nanmax(x) > 1):
                    raise ValueError("range outside 0..1")
                v = np.isfinite(x).sum(1)
                z = pd.DataFrame(
                    dict(
                        feature=q[0].values,
                        n=v,
                        mean=np.nanmean(x, 1),
                        minimum=np.nanmin(x, 1),
                        maximum=np.nanmax(x, 1),
                        sd_population=np.nanstd(x, axis=1),
                    )
                )
                vals.append(z[v > 0])
                nr += sum(v > 0)
        if nr < 1000:
            raise ValueError("few rows")
        v = pd.concat(vals, ignore_index=True)
        typ = (
            "CpG M values"
            if "m_values" in t.name.lower()
            else "CpG beta values"
            if explicit or "beta" in t.name.lower()
            else "CpG values [0, 1]"
        )
        if v["mean"].std() <= 1e-5:
            raise ValueError("no variation")
        info = dict(
            idx=t.idx,
            assay=t.assay,
            project=t.project,
            source=t.name,
            features=len(v),
            columns=len(cols),
            observed=int(v.n.sum()),
            key=k,
            file_id=t.file_id,
            kind=typ,
            measurement="Submitted CpG probe measurements",
            method="Summary of finite measurements per probe. No case assignment.",
        )
        np.savez_compressed(
            target / (k + ".npz"),
            feature=v.feature.to_numpy(dtype="U"),
            **{a: v[a].values for a in list(v)[1:]},
        )
        (target / (k + ".json")).write_text(json.dumps(info))
        return "ok"
    except Exception as e:
        return str(e)[:65]


if __name__ == "__main__":
    d = sources()
    target.mkdir(exist_ok=True)
    rows = d[
        (
            d.name.str.contains(
                "series_matrix|matrix|beta|normalized|processed|Normali|M_values|avgbeta",
                case=False,
            )
        )
        & d.name.str.endswith(".gz")
    ].sort_values("expected_bytes")
    with Pool(6) as pool:
        for t, z in zip(
            rows.itertuples(),
            pool.imap(fetch, [SimpleNamespace(**u) for u in rows.to_dict("records")]),
        ):
            print(t.idx, t.name, z, flush=True)
