"""Section-level descriptive summaries within a single matching public assay."""

from pathlib import Path
import threading
from urllib.parse import parse_qs

D = Path(__file__).resolve().parent
ROOT = D.parents[1]
gate = threading.BoundedSemaphore(2)


def related(sp, d):
    import panel322, across253

    _, m = sp.get_id(d)
    key = m["id"]
    cohort = across253.cohort(m)
    panel = across253.INDEX[key]
    all_ids = sorted(i for i, row in sp.META.items() if across253.cohort(row) == cohort)
    chosen = [i for i in all_ids if across253.INDEX[i] == panel]
    # S253 groups these only after hashing the entire ordered gene array and its dtype.
    common = sp.features(key)
    rows = []
    for i in chosen:
        data = panel322.query(sp, dict(d, id=i, view="panel322"), common)
        data["condition"] = sp.META[i]["condition"]
        rows.append(data)
    return dict(
        id=key,
        project=m["project"],
        tissue=m["tissue"],
        platform=m["platform"],
        unit=m["unit"],
        panel_size=len(common[0]),
        excluded=len(all_ids) - len(chosen),
        sections=rows,
    )


def reply(h, sp, u, web):
    raw = parse_qs(u.query, max_num_fields=4, keep_blank_values=True)
    if set(raw) != {"view", "id", "genes"} or any(len(v) != 1 for v in raw.values()):
        raise ValueError("Choose a section and gene symbols.")
    with gate:
        response = related(sp, {k: v[0] for k, v in raw.items()})
        return web.deliver(h, web.object_data(web.encode(response)), "application/json")


def server_patch(src, once):
    anchor = "     if d.get('view')=='panel322':"
    return once(
        src,
        anchor,
        """     if d.get('view')=='multi325':
      import multi325
      return multi325.reply(self,sp,u,web69)
"""
        + anchor,
    )


def build(out, folder=None):
    if folder is None:
        folder = ROOT / "HiMOHub_step322/public"
    out = Path(out)
    src = (folder / "spatial30.js").read_text()
    hook = "      }catch{\n        if(current()){info.textContent='Comparison unavailable."
    assert src.count(hook) == 1
    (out / "spatial30.js").write_text(src.replace(hook, (D / "matched.js").read_text() + hook))
    (out / "spatial30.css").write_text(
        (folder / "spatial30.css").read_text() + "\n" + (D / "matched.css").read_text()
    )
