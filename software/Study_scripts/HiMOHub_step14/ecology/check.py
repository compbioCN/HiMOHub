from qa_pdf import audit
from pathlib import Path

for nm in ("F10", "S16"):
    a, b, c = audit(nm, Path("../output"))
    print(nm, len(a), "issues")
    print(a[:12])
    assert not a
