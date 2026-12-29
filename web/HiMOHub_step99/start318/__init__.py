"""Request just the spatial catalogue and the associated public record IDs."""

from pathlib import Path

D = Path(__file__).resolve().parent
ROOT = D.parents[1]


def studies(data, catalog):
    # Never select an arbitrary study for an ambiguous ID.
    lookup = {}
    for row in catalog["rows"]:
        if row.get("assay") == "Spatial RNA":
            project = row["project"]
            lookup[project] = None if project in lookup else row["idx"]
    return dict(data, projects=[dict(r, idx=lookup.get(r["project"])) for r in data["projects"]])


def server_patch(src, once):
    anchor = "     if u.query=='view=list':return catalog203(self,u,sp.query(d))"
    return once(
        src,
        anchor,
        """     if u.query=='view=list&studies=1':
      import start318
      return catalog203(self,u,start318.studies(sp.query({'view':'list'}),public_cat))
"""
        + anchor,
    )


def once(s, a, b):
    if s.count(a) != 1:
        raise ValueError("Spatial entry " + a[:60])
    return s.replace(a, b)


def main(s):
    start = " if(path==='/spatial'||path==='/survival'){"
    end = " if(path==='/analysis'&&par.get('tool')==='tissue')return window.tissue81()"
    old = s[s.index(start) : s.index(end, s.index(start))]
    s = once(
        s,
        old,
        """ if(path==='/survival'){
  start30('Clinical outcomes','','<div id="result">Loading results…</div>')
  await load30('extra30');par.set('tab','survival')
  return window.extra30($('#result'),par)
 }
""",
    )
    hook = "async function entry30(){"
    return once(
        s,
        hook,
        hook
        + """
 if(path==='/spatial'){
   start30('Spatial atlas',window.himo46.menu('rna'),'<div id="result" role="status">Loading sections…</div>')
   const root=$('#result')
   try{
     const [data]=await Promise.all([get('/api/spatial30?view=list&studies=1'),load30('sp31'),load30('spatial30')])
     if(!Array.isArray(data?.projects)||!Array.isArray(data?.samples))throw Error('Missing sections.')
     // A page opened during a release may still have the earlier spatial module or list.
     if(window.spatial30.length<3||data.projects.some(p=>!Object.hasOwn(p,'idx')))await catalog69()
     return window.spatial30(root,par,data)
   }catch{
     root.innerHTML='<p role="alert">Spatial atlas unavailable. <button class="b30" type="button">Retry</button></p>'
     root.querySelector('button').onclick=()=>location.reload()
     root.removeAttribute('role')
     return
   }finally{root.removeAttribute('role')}
 }
""",
    )


def spatial(s):
    s = once(
        s, "window.spatial30=async(root,params)=>", "window.spatial30=async(root,params,index318)=>"
    )
    s = once(
        s, " const data=await api({view:'list'})", " const data=index318||await api({view:'list'})"
    )
    s = once(
        s,
        "   const r=cat.rows.find(t=>t.project===proj&&t.assay==='Spatial RNA')",
        """   const project318=projects.find(t=>t.project===proj)
   const r=project318&&Object.hasOwn(project318,'idx')
      ? (Number.isInteger(project318.idx)?project318:null)
      : cat?.rows?.find(t=>t.project===proj&&t.assay==='Spatial RNA')""",
    )
    return s


def build(out, src=None):
    if src is None:
        src = (ROOT / "HiMOHub_step315/public/spatial30.js").read_text()
    (Path(out) / "spatial30.js").write_text(spatial(src))
    (Path(out) / "main.js").write_text(main((ROOT / "HiMOHub_step271/public/main.js").read_text()))
