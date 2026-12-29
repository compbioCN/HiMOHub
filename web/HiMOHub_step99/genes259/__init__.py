"""S259. Negotiate the compact format solely in the public model finder."""

from pathlib import Path

D = Path(__file__).resolve().parent
BASE = D.parents[1] / "HiMOHub_step254/public/models243.js"


def once(s, a, b):
    if s.count(a) != 1:
        raise ValueError(a[:120])
    return s.replace(a, b)


def server_patch(src, once=once):
    if "from genes259 import public259" in src:
        return src
    assert "def quality252(" in src and "def bytes252(" in src
    return once(
        src,
        "   if p=='/api/donors70':return web71.donors(self,u)",
        """   if p=='/api/donors70':
    if 'X-HiMOHub-Models' in self.headers:
     from genes259 import public259
     return public259.send(self,u,quality252,bytes252)
    return web71.donors(self,u)""",
    )


def js(src):
    if "async function lookup259(" in src:
        return src
    src = once(
        src,
        " async function lookupGene(initial){",
        (D / "lookup259.js").read_text() + " async function lookupGene(initial){",
    )
    return once(
        src,
        """   const query=fetch('/api/donors70?'+new URLSearchParams({gene:ask}),{signal:controller.signal}).then(r=>{
    if(!r.ok)throw Error()
    return r.json()
   })
   const [index,data]=await Promise.all([manifest(),query])
   if(serial!==pending)return
   hits=checked(ask,data,Object.hasOwn(index,ask)?index[ask]:0)""",
        """   const matches=await lookup259([ask],controller.signal)
   if(serial!==pending)return
   hits=matches.get(ask)""",
    )


def build(out, src=None):
    text = js(BASE.read_text() if src is None else src)
    assert js(text) == text
    folder = Path(out)
    folder.mkdir(exist_ok=True, parents=True)
    (folder / "models243.js").write_text(text)


if __name__ == "__main__":
    build(D / "public")
