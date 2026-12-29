"""Expose public, pre-verified cross-stratum estimates in the two relevant studies only."""

from pathlib import Path
from effects286 import install

D = Path(__file__).resolve().parent


def build(out):
    s = (D.parents[1] / "agent_pathgroups/public/matrix44.js").read_text()
    anchor = "   let ticket=0,first='',second='',custom=[new Set(),new Set()]"
    assert s.count(anchor) == 1
    s = s.replace(
        anchor,
        anchor
        + "\n   if(['m1073_700da58c89f0','m1366_a640176abfc2'].includes(p.key))biopsies286(host,p)\n",
    )
    hook = " return async function matrix44("
    assert s.count(hook) == 1
    style = (D / "plot.css").read_text()
    code = (D / "forest.js").read_text().replace("__STYLE__", " ".join(style.splitlines()))
    (out / "matrix44.js").write_text(s.replace(hook, code + "\n" + hook))
