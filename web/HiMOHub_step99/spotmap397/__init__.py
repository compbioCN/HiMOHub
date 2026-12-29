from pathlib import Path
from workflows356 import replace

D = Path(__file__).resolve().parent


def server_patch(src, once):
    key = "   if p.startswith('/api/spacepair394/'):"
    return once(
        src,
        key,
        "   if p.startswith('/api/spotmap397/'):\n    from spotmap397 import points\n    import spatial_service30 as sp397\n    return points.endpoint(self,sp397,u,quality252)\n"
        + key,
    )


def build(out, assets=None):
    base = D.parents[1] / "HiMOHub_step394/public"

    def read(name):
        return Path((assets or {}).get(name, base / name)).read_text()

    js = read("spatial30.js")
    start = js.index(" function spot394(job,key){")
    stop = js.index(" function panel322(job,key){", start)
    part = js[start:stop]
    part = replace(
        part, "   let active,first=true", "   let active,first=true,trace397=null,resume397=false"
    )
    part = replace(
        part, "   function clear(){", "   function clear(){\n     trace397?.dispose();trace397=null"
    )
    part = replace(
        part,
        "     add(nav,'a',d.x+' + '+d.y+' ↗').href=target",
        "     const share=add(nav,'a',d.x+' + '+d.y+' ↗');share.href=target",
    )
    first = part.index("     const anchor=d.sections.find")
    end = part.index("     add(output,'div','A spot may contain", first)
    part = part[:first] + "     trace397=mount397({d,output,fold,add,job,key,share})\n" + part[end:]
    part = replace(
        part,
        "            for(const rid of s.ids)add(ids,'a',rid+' ↗').href='/spatial?'+new URLSearchParams({id:rid,view:'expression',gene:d.x,other394:d.y})",
        "            for(const rid of s.ids)trace397.bind(add(ids,'a',rid),rid)",
    )
    part = replace(part, "fetch(path+'pairs.json?'+", "fetch('/api/spotmap397/pairs.json?'+")
    part = replace(
        part,
        "      }\n   }\n   fold.ontoggle=()=>{",
        "      }finally{if(active===req)active=null}\n   }\n   fold.ontoggle=()=>{\n     trace397?.toggle(fold.open)",
    )
    part = replace(
        part,
        "     if(!fold.open){active?.abort();status.textContent='';return}",
        "     if(!fold.open){resume397=!!active&&!active.signal.aborted;active?.abort();status.textContent='';return}\n     if(resume397){resume397=false;form.requestSubmit();return}",
    )
    js = js[:start] + (D / "viewer.js").read_text() + "\n" + part + js[stop:]
    js = replace(
        js, " async function show(){", " async function show(){\n   main397=null;panel397=null"
    )
    js = replace(
        js,
        " async function map(opt){",
        " async function map(opt){\n   main397=null;panel397?.sync()",
    )
    mark = "       if(drawn){coords=drawn.coords;space227=drawn.space227}"
    js = replace(js, mark, mark + "\n       if(drawn)register397(r,coords,c)")
    tag = "     c.onpointerleave=()=>{$('read').textContent=readDefault}"
    old = "     }\n" + tag
    js = replace(
        js,
        old,
        "       if(j>=0&&panel397&&main397?.canvas===c)$('read').textContent+=panel397.inspect(r.xy[j])\n"
        + old,
    )
    out = Path(out)
    (out / "spatial30.js").write_text(js)
    (out / "spatial30.css").write_text(
        read("spatial30.css") + "\n" + (D / "viewer.css").read_text()
    )
    return {name: out / name for name in ("spatial30.js", "spatial30.css")}
