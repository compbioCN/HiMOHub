"""Independent-source validation of the T-cell STAT1 result using newly recovered donor contrasts."""

from common import *
from meta import meta, contrast_precision
from scipy.special import gammaln
from scipy.stats import norm
import pandas as pd

v = pd.read_table("donor_effects.tsv.gz", dtype={"code": str}, keep_default_na=False)
primary = pd.read_table("../differential/primary.tsv")
sub = v[
    (v.is_discovery == False)
    & v["mode"].eq("cell")
    & v.ref.eq("Study controls")
    & v.tf.eq("STAT1")
    & v.cluster.eq("T")
    & ~v.block.isin(primary.block)
].copy()
sub["effective_n"] = 1 / (1 / sub.n_case + 1 / sub.n_ref)
sub.sort_values(["effective_n", "profiles", "key"], ascending=[False, False, True], inplace=True)
aliases = {
    "Rheumatoid Arthritis": "RA",
    "Systemic sclerosis": "SSc",
    "endometriosis": "Endometriosis",
    "RA-ILD patient": "RA-ILD",
    "patient with PD without DM": "PD",
    "patients with PDDM": "PD with DM",
    "patients with nonemphysematous COPD": "COPD",
    "patients with emphysematous COPD": "COPD",
    "pediatric SLE donor": "Pediatric SLE",
    "Stable IPF": "IPF",
    "Progressive IPF": "IPF",
    "Atopic dermatitis": "AD",
    "Multiple sclerosis": "MS",
    "Crohn disease": "CD",
    "Ulcerative colitis": "UC",
    "Periodontitis": "Periodontitis",
}
sub["clinical"] = sub.case.map(lambda q: aliases.get(q, q))
sub["Xvar"] = sub.key.map(contrast_precision)
sub["g"] = (
    np.exp(gammaln(sub.df / 2) - 0.5 * np.log(sub.df / 2) - gammaln((sub.df - 1) / 2))
    * sub.effect
    * np.sqrt(sub.Xvar)
    / sub.se
)
sub["var_g"] = sub.Xvar + sub.g * sub.g / (2 * sub.df)
all_sources = sub.drop_duplicates("block")
chosen = all_sources.drop_duplicates("clinical")
rows = []
for title, g in [
    ("validation", chosen),
    ("source", all_sources),
    (
        "same",
        all_sources[
            all_sources.clinical.isin(
                ["CD", "COPD", "Pediatric SLE", "RA", "SjD", "Periodontitis", "Sepsis", "AD"]
            )
        ],
    ),
]:
    r = meta(g)
    print(title, {k: v for k, v in r.items() if k not in ["diseases"]})
    rows.append(dict(test=title, **r))
sub["selected"] = sub.key.isin(chosen.key)
sub["largest_source"] = sub.key.isin(all_sources.key)
sub.to_csv("validation_all.tsv", sep="\t", index=False, float_format="%.10g")
pd.DataFrame(rows).to_csv("validation_result.tsv", sep="\t", index=False, float_format="%.10g")
print(chosen[["id", "clinical", "tissue", "g", "n_case", "n_ref"]].round(3).to_string(index=False))
