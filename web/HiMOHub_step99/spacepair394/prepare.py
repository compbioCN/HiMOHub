"""Check the ordered panel hash for every public record, without reading expression matrices."""

from guard import *
from spacepair394.schema import metadata, make, stamp, ordered, require
import json, re

if __name__ == "__main__":
    signatures, meta = metadata()
    studies = make(meta)
    panels = {}
    sections = {}
    for project, item in studies.items():
        code = item["panel"]
        if code not in panels:
            genes, index = sp.features(code)
            require(
                len(genes) == len(index)
                and all(
                    re.fullmatch(r"[A-Z0-9][A-Z0-9_.-]{0,63}", g) or g == "THRA1/BTR" for g in index
                )
            )
            panels[code] = dict(size=len(genes), sha256=ordered(sp.DATA / code / "genes.npy"))
        for k in item["records"]:
            file = sp.DATA / k / "genes.npy"
            require(ordered(file) == panels[code]["sha256"])
            sections[k] = stamp(file)
        print(project, code, len(item["records"]), item["n_donors"], item["spots"])
    (D / "panels.json").write_text(
        json.dumps(
            dict(sources=signatures, panels=panels, sections=sections),
            sort_keys=True,
            separators=(",", ":"),
        )
        + "\n"
    )
