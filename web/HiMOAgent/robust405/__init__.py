"""A second baseline statistic using the same samples as the displayed Welch test."""

from pathlib import Path
from workflows356 import replace
import visit401, rank405, retention401
from types import SimpleNamespace

# Include S401 studies without an eligible contrast so the JSON can say unavailable.
resource = SimpleNamespace(
    supports=retention401.supports, query=rank405.query, download=rank405.download
)
D = Path(__file__).resolve().parent


def endpoint(h, u, quality):
    return visit401.endpoint(h, u, quality, audit=resource, prefix="/api/rank405/")


def server_patch(src, once):
    tag = "   if p.startswith('/api/retention401/'):"
    return once(
        src,
        tag,
        "   if p.startswith('/api/rank405/'):\n    import robust405\n    return robust405.endpoint(self,u,quality252)\n"
        + tag,
    )


def build(out):
    src = (D.parents[1] / "agent_retention/public/bk31.js").read_text()
    tag = "                   add(result401,'div','Leaving out one incomplete record"
    src = replace(src, tag, (D / "ranks.js").read_text() + "\n" + tag)
    (out / "bk31.js").write_text(src)
