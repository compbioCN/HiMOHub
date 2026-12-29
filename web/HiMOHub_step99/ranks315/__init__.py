"""Fetch the first three pages without serializing an entire section."""

from pathlib import Path
import numpy as np

D = Path(__file__).resolve().parent


def head(sp, id):
    p, m = sp.get_id(dict(id=id))
    g, _ = sp.features(m["id"])
    with np.load(p / "svg.npz") as z:
        indices = z["index"]
        size = len(indices)
        if size != m["svg"]:
            raise ValueError("Unexpected ranking size.")
        rows = [
            dict(
                gene=str(g[i]),
                positive=int(n),
                I=round(float(I), 7),
                p=max(1e-300, float(pv)),
                q=max(1e-300, float(qv)),
            )
            for i, n, I, pv, qv in zip(
                indices[:33], z["freq"][:33], z["I"][:33], z["p"][:33], z["q"][:33]
            )
        ]
    if len(rows) != min(33, size):
        raise ValueError("Incomplete ranking.")
    return dict(rows=rows, total=size)


def server_patch(src, once):
    anchor = "     if (self.command=='GET' and d.get('view')=='svg' and d.keys()=={'view','id'}"
    return once(
        src,
        anchor,
        """     if (self.command=='GET' and d.get('view')=='svg' and d.get('first')=='33'
         and d.keys()=={'view','id','first'} and len(u.query.split('&'))==3 and d['id'] in sp.META):
      import ranks315
      return self.js(ranks315.head(sp,d['id']))
"""
        + anchor,
    )


def js(src):
    def once(old, new):
        nonlocal src
        if src.count(old) != 1:
            raise ValueError("Unexpected grid marker " + old[:60])
        src = src.replace(old, new)

    once(
        "const z=await api({view:'svg',id});if(n!==token)return",
        """const section315=id
      const z=await api({view:'svg',id,first:33});if(n!==token)return
      if(z.total!=null&&z.total!==m.svg)throw Error('Reload the section to refresh gene ranks.')""",
    )
    once(
        "'svg',row=>{gene=row.gene;map({layer:'gene',gene})})",
        "'svg',row=>{gene=row.gene;map({layer:'gene',gene})},z.total,section315,n)",
    )
    once(
        "function grid(rows,cols,names,v,choose){",
        "function grid(rows,cols,names,v,choose,total=rows.length,section=null,job=null){",
    )
    a = src.index("   function render(){", src.index("function grid(rows,cols"))
    b = src.index("   render()\n }", a)
    original = src[a:b]
    render, handlers = original.split("     $('pager').firstChild.onclick")
    render = render.replace(
        "let z=r.slice", "const length=complete?r.length:total\n     let z=r.slice"
    )
    render = render.replace("fmt(r.length)", "fmt(length)").replace("*11>=r.length", "*11>=length")
    # Preserve the original comparison function and click/hover template.
    filt = handlers[
        handlers.index("   function filter()") : handlers.index("   $('filter').oninput")
    ]
    js = (D / "ranks.js").read_text()
    once(original, js.replace("/*render*/", render).replace("/*filter*/", filt))
    return src


def build(out, src=None):
    if src is None:
        src = D.parents[1] / "HiMOHub_step301/public"
    (Path(out) / "spatial30.js").write_text(js((Path(src) / "spatial30.js").read_text()))
