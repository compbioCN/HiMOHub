import pandas as pd, re, json
from pathlib import Path

R = Path(__file__).resolve().parents[2]
W = R / "cellular_landscape"
m = pd.read_pickle(W / "follow/private/meta.pkl")
if __name__ == "__main__":
    print(m.columns)
    s = m[
        m.characteristics_json.str.contains(
            "histolog|Nancy|Geboes|Robarts|histopath|histologic|rhi score|microscopic activity|pathological score|ulceration|histologic",
            case=False,
            na=False,
        )
    ]
    for k, g in s.groupby("project"):
        if not re.search(
            "IBD|colitis|ile|rect|colon|Croh|ulcer|skin|bronch|lung|gut|esoph|oesoph|intestinal",
            str(k) + str(g.iloc[0]),
            re.I,
        ):
            continue
        print(
            k,
            len(g),
            re.findall(
                r".{0,30}(?:histolog|Nancy|Geboes|Robarts|histopath|histologic|rhi score|microscopic activity|pathological score|ulceration|histologic).{0,50}",
                g.characteristics_json.iat[0],
                re.I,
            )[:2],
        )
