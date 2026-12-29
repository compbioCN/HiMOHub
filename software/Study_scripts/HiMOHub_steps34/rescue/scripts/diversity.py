from design import *
from inspect_data import wb
from scipy.stats import false_discovery_control
import itertools, numpy as np

book = wb(Path("sources/pone.0284043.s011.xlsx"))
ss = {}
data = []
for tab in book.worksheets:
    head, *rows = list(tab.values)
    rows = [r for r in rows if r[0].startswith(("trim.OT", "trim.HC"))]
    rows.sort(key=lambda r: r[0])
    assert (
        len(rows) == 23
        and len(set(r[0] for r in rows)) == 23
        and all(r[0].startswith("trim.HC") for r in rows[:7])
    )
    complete = [i for i in range(1, len(head)) if all(isinstance(r[i], (float, int)) for r in rows)]
    ix = max(complete, key=lambda i: head[i])
    assert head[ix] == 43754
    for r in rows:
        ss.setdefault(r[0], dict(sample_id=r[0], arm=r[0].split(".")[1][:2]))[tab.title] = r[ix]
    x = np.array([r[ix] for r in rows])
    control = x[:7]
    case = x[7:]
    effect = case.mean() - control.mean()
    k = 0
    n = 0
    it = itertools.combinations(range(23), 7)
    while batch := list(itertools.islice(it, 10000)):
        sums = x[np.array(batch)].sum(1)
        k += int(np.count_nonzero(abs((x.sum() - sums) / 16 - sums / 7) >= abs(effect) - 1e-10))
        n += len(batch)
    assert n == 245157
    data.append(
        dict(
            project="PMC/PMC10109505",
            disease_id="08.08",
            assay="ITS1 fungal alpha diversity",
            tissue="oral rinse",
            depth=head[ix],
            measure=tab.title,
            group1="oral thrush",
            group0="healthy",
            n1=16,
            n0=7,
            mean1=case.mean(),
            mean0=control.mean(),
            diff=effect,
            p_exact=k / n,
            permutations=n,
        )
    )
for r, q in zip(data, false_discovery_control([z["p_exact"] for z in data])):
    r.update(fdr=q)
write("secondary_diversity.tsv", data)
write("secondary_samples.tsv", list(ss.values()))
