from pathlib import Path
from shared289 import install

D = Path(__file__).resolve().parent


def build(out):
    s = (D.parents[1] / "HiMOHub_step286/public/matrix44.js").read_text()

    def add(anchor, text):
        nonlocal s
        assert s.count(anchor) == 1
        s = s.replace(anchor, text + anchor)

    add("   function display(){", (D / "overlap.js").read_text() + "\n")
    add("   }\n   async function fetchGene(){", "     link289(output,z,rows,url)\n")
    (out / "matrix44.js").write_text(s)
