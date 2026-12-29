"""Inline links from S215 treatment answers to their existing, public study tables."""

import json
from pathlib import Path
from hashlib import sha256
import subprocess

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / "HiMOHub_step199/public/agent65.js"


def _targets():
    """Only include public model identifiers and ordered gene symbols, no estimates."""
    path = HERE.parent / "leaders215/leaders.json"
    catalog = (HERE.parents[1] / "HiMOHub_step67/donors/catalog.json").read_bytes()
    index = json.loads(path.read_bytes())
    if index["version"] != 215 or sha256(catalog).hexdigest() != index["files"]["catalog.json"]:
        raise ValueError("Public study catalog is inconsistent with the treatment index")
    targets = {}
    for study in json.loads(catalog)["projects"].values():
        for c in study["contrasts"]:
            names = {}
            for model in c.get("models", []):
                key = model["key"]
                if key not in index["models"]:
                    continue
                row = index["models"][key]
                if (
                    not c["paired"]
                    or not key.startswith(c["key"] + "__")
                    or row["tested"] != model["genes"]
                ):
                    raise ValueError("Inconsistent treatment contrast")
                genes = sorted(
                    row["higher_genes"] + row["lower_genes"],
                    key=lambda x: (x["q"], x["p"], x["gene"]),
                )
                names[key.split("__", 1)[1]] = " ".join(
                    ("+" if x["effect"] > 0 else "-") + x["gene"] for x in genes
                )
            if names:
                targets[c["key"]] = [
                    study["id"],
                    study["project"],
                    c["case"],
                    c["ref"],
                    c["tissue"],
                    names,
                ]
    if not targets or sum(len(v[-1]) for v in targets.values()) != len(index["models"]):
        raise ValueError("Incomplete treatment targets")
    return json.dumps(targets, separators=(",", ":"), ensure_ascii=False)


def js(source):
    if "function choice219(" in source:
        return source
    before = " function render(out,q,data,older=false){"
    after = "   trim82(root,data,q,older,zh)"
    if source.count(before) != 1 or source.count(after) != 1:
        raise ValueError("Expected the S199 renderer")
    plugin = (HERE / "choice.js").read_text().replace("/*targets219*/null", _targets())
    return source.replace(before, plugin + "\n" + before).replace(
        after, after + "\n   choice219(root,data,zh)"
    )


def build(out):
    source = js(BASE.read_text())
    subprocess.run(["node", "--check"], text=True, input=source, check=True)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "agent65.js").write_text(source)


if __name__ == "__main__":
    build(HERE / "preview")
