from collect import *

sys.path.insert(0, str(D / "subtypes"))
import anchors


def get():
    raw = pd.read_pickle(D16 / "paired/inputs.pkl")
    g = sets["S100"]
    print("rank", raw["14509", "0"][1][g].agg(["min", "max", "std"]))
    anchors.genes = sorted(set(sum(sets.values(), []) + anchors.genes))
    for col, site in enumerate(["blood", "skin"]):
        z = anchors.data("PSO_tx_" + site, "pasi")
        print(site, z.shape)
        for w in ["0", "1", "12"]:
            v = z[z.visit == int(w)].set_index("subject")
            base = raw["14509", w][col]
            assert set(v.index) == set(base.index)
            v = v.loc[base.index].drop(columns=["visit", "arm", "outcome"])
            pair = list(raw["14509", w])
            pair[col] = v
            raw["14509", w] = tuple(pair)
            if w == "0":
                print(v[g].agg(["min", "max", "std"]))
    print(
        "matching genes",
        [
            (k, sorted(set(s) - set(raw["14509", "0"][0]) | set(s) - set(raw["14509", "0"][1])))
            for k, s in sets.items()
        ],
    )
    process(raw)


if __name__ == "__main__":
    get()
