"""Fixed, disjoint signatures for tissue and bulk coordination."""

from source import *
from collections import Counter

family = load("pf_both").family.tolist()
fa = load("families").set_index("family").loc[family]
genes = {k: v.split("|") for k, v in zip(fa.index, fa.genes)}
counts = Counter(x for v in genes.values() for x in v)
signature = {k: [g for g in v if counts[g] == 1] for k, v in genes.items()}
if __name__ == "__main__":
    save(
        pd.DataFrame(
            [
                [k, v[0], len(v), len(signature[k]), "|".join(signature[k])]
                for k, v in genes.items()
            ],
            columns=["family", "original_lead", "n_original", "n_disjoint", "genes"],
        ),
        "disjoint",
    )
