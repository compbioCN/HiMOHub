"""Render matched-column checks supplied by the S291 API."""

from pathlib import Path
import subprocess

D = Path(__file__).resolve().parent


def build(out):
    source = (D.parents[1] / "agent_sensitivity/public/bk31.js").read_text()
    anchor = "        function display288(resp){"
    point = "              (moved?'<div>Complete observations changed. Check the number present in both analyses.</div>':'')+"
    original = "            const moved=rows.some(r=>r.common!==r.before_n||r.common!==r.after_n||r.changed)"
    end = "Holm correction is applied separately within each set of group tests.</div></details>'"
    for target in [anchor, point, original, end]:
        if source.count(target) != 1:
            raise ValueError("Unexpected S288 source " + target)
    source = source.replace(anchor, (D / "columns.js").read_text() + anchor)
    source = source.replace(original, original + "\n            const common291=matched291(rows)")
    source = source.replace(
        point, point.replace("(moved?", "(common291||(moved?").replace(":'')+", ":''))+")
    )
    source = source.replace(
        end,
        "Holm correction is applied separately within each set of group tests.</div>'+"
        "(common291?'<div>The matched check shows groups with changed columns. Within each unit, both scores and the measured feature use only columns complete in both analyses. Standardization still uses the full matrix. Each Holm correction includes all estimable groups for that score. The P values test each correlation separately.</div>':'')+'</details>'",
    )
    subprocess.run(["node", "--check", "-"], input=source, text=True, check=True)
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    (out / "bk31.js").write_text(source)
