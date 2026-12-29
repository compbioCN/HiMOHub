"""Use current public selectors, not the cached evidence or user history."""

from pathlib import Path
import subprocess

D = Path(__file__).resolve().parent
S260 = D.parents[1] / "HiMOHub_step260/public"


def build(out):
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)

    def make(name, edits):
        data = (S260 / name).read_text()
        for a, b in edits:
            if data.count(a) != 1:
                raise ValueError("Unexpected S260 " + name + " anchor " + a)
            data = data.replace(a, b)
        subprocess.run(["node", "--check"], text=True, input=data, check=True)
        (out / name).write_text(data)

    make(
        "chat66.js",
        [
            (
                " function chartKey82(chart){",
                (D / "history.js").read_text() + " function chartKey82(chart){",
            ),
            (
                "job.ctl.signal,history,chart);",
                "job.ctl.signal,history,request265(chart,previous));",
            ),
        ],
    )
    make(
        "spatial30.js",
        [
            (
                "       if(focus260&&valid260()){",
                (D / "changes.js").read_text() + "       if(focus260&&valid260()){",
            ),
            (
                "         const node=selected||target",
                '         const node=query("[data-changes265]")||selected||target',
            ),
        ],
    )
