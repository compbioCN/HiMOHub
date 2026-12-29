"""Keep full-section scales and count every selected position before drawing."""

import subprocess
from pathlib import Path

D = Path(__file__).resolve().parent


def selected(sp, d, tsv=False):
    import numpy as np

    p, s, m = sp.get(d)
    kind = d.get("kind", "mix")
    bounds = np.asarray(d.get("box", "").split(","), float)
    if (
        bounds.shape != (4,)
        or not np.isfinite(bounds).all()
        or bounds[0] >= bounds[2]
        or bounds[1] >= bounds[3]
    ):
        raise ValueError("Invalid area coordinates.")
    xy, a, labels = sp.mapdata(p, s, m, d, True)
    x, y, b, c = bounds
    idx = np.flatnonzero((xy[:, 0] >= x) & (xy[:, 0] <= b) & (xy[:, 1] >= y) & (xy[:, 1] <= c))
    if not len(idx):
        raise ValueError("No positions selected.")
    if len(xy) != len(a) or len(a) != m["n"]:
        raise ValueError("Inconsistent section size.")
    if tsv:
        key = m["id"]
        item = ""
        suffix = ""
        if kind in ("family", "pair"):
            j = int(d.get(kind, "0"))
            suffix = "_" + str(j)
            if kind == "family":
                item = m["families"][j]["name"]
            else:
                with np.load(p / "tracks.npz") as z:
                    item = " → ".join(z["names"][j].tolist())
        coords = bounds.tolist()

        def rows():
            yield [
                "position",
                "x",
                "y",
                *labels,
                "section_id",
                "layer",
                "selection",
                "x_min",
                "y_min",
                "x_max",
                "y_max",
                "selected_n",
                "section_n",
            ]
            for i in idx:
                yield [
                    int(i),
                    *xy[i].tolist(),
                    *a[i].tolist(),
                    key,
                    kind,
                    item,
                    *coords,
                    len(idx),
                    m["n"],
                ]

        return (
            f"HiMOHub_{key}_{kind}{suffix}_region.tsv",
            "text/tab-separated-values",
            sp.lines(rows()),
        )
    cap = 1700 if kind == "mix" else 24500
    draw = (
        idx
        if len(idx) <= cap
        else np.sort(np.random.default_rng(31).choice(idx, cap, replace=False))
    )
    scale = []
    for col in a.T:
        t = col[col > 0]
        scale.append(float(np.quantile(t, 0.98)) if len(t) else 1)
    positive = (a[idx] > 0).sum(axis=0).tolist()
    out = dict(
        id=m["id"],
        xy=xy[draw].astype("d").round(4).tolist(),
        values=a[draw].astype("d").round(7).tolist(),
        labels=labels,
        scale=scale,
        positive=positive,
        section_positive=(a > 0).sum(axis=0).tolist(),
        total=len(a),
        selected=len(idx),
        shown=len(draw),
        area=bounds.tolist(),
    )
    if kind == "pair":
        out.update(
            states=np.bincount(a[idx, 2].astype(int), minlength=4).tolist(),
            section_states=np.bincount(a[:, 2].astype(int), minlength=4).tolist(),
        )
    if kind == "domain":
        out.update(
            frequencies=np.bincount(
                a[idx, 0].astype(int), minlength=len(m["domains"]) + 1
            ).tolist()[1:]
        )
    return out


def install(sp):
    original, stream = sp.query, sp.download

    def query(d):
        if d.get("view") == "map" and d.get("focus236") == "1" and d.get("box"):
            return selected(sp, d)
        return original(d)

    def download(d):
        if d.get("view") == "region236":
            return selected(sp, d, True)
        return stream(d)

    sp.query = query
    sp.download = download


def server_patch(src, once):
    point = "static37.install(assets30,service_sp31)"
    # Load after the project directory has been added to the module search path.
    anchor = "import latency190\nlatency190.install(assistant65)"
    assert point in src
    return once(src, anchor, "import focus236\nfocus236.install(service_sp31)\n" + anchor)


def build(out):
    src = (D.parents[1] / "agent_evidence/public/sp31.js").read_text()

    def edit(a, b):
        nonlocal src
        if src.count(a) != 1:
            raise ValueError(a)
        src = src.replace(a, b)

    edit(
        " const urlState=(extra)=>root.isConnected&&history.replaceState(null,'',jump(view,extra))",
        (D / "focus.js").read_text(),
    )
    edit(
        "   let sub=layer,region='',drawId=0",
        """   let sub=level236===null?layer:Number(level236),region=focus236,drawId=0""",
    )
    edit(
        "     const r=await req('map',{kind,...args,box:region})",
        """     let r
     const parts=region.split(',')
     if(region&&(parts.length!==4||parts.some(k=>!k.trim()||!Number.isFinite(Number(k)))||Number(parts[0])>=Number(parts[2])||Number(parts[1])>=Number(parts[3])))throw Error('Invalid area coordinates.')
     r=await req('map',{kind,...args,...(region?{box:region,focus236:1}:{})})""",
    )
    edit(
        "     const X=r.xy.map",
        """     if(!list.some(([k])=>k===sub))sub=layer
     if(region&&(!r.area||r.area.length!==4||r.area.some((v,i)=>v!==+parts[i])))throw Error('Reopen the area to verify its coordinates.')
     const X=r.xy.map""",
    )
    edit(
        """<button data-zoom>Reset</button>'+link('All positions','map',{kind,...args})""",
        """'+(touch236?'<button data-area236 style="touch-action:manipulation" aria-pressed="'+drag236+'">Select region</button>':'')+'<button data-zoom>Reset</button>'+link('All positions','map',{kind,...args})+(region?link('Region TSV','region236',{kind,...args,box:region}):'')""",
    )
    edit(
        "in section. Drag across the map to enlarge a region.</div>'",
        """in section.'+(region?' Counts in the map legend use all selected positions.':touch236?'':' Drag across the map to enlarge a region.')+'</div>'""",
    )
    edit("     const rad=Math.min", "     if(touch236)drag236=false\n     const rad=Math.min")
    edit(
        "     range.onchange=()=>draw()",
        """     range.value=String(size236)
     range.onchange=()=>{size236=+range.value;draw()}
     const toggle=host.querySelector('[data-area236]')
     if(toggle)toggle.onclick=()=>{drag236=!drag236;toggle.setAttribute('aria-pressed',String(drag236));toggle.textContent=drag236?'Drag on map':'Select region';toggle.style.background=drag236?'#164f80':'';toggle.style.color=drag236?'#fff':'';chart.querySelector('svg').style.touchAction=drag236?'none':'pan-y pinch-zoom'}""",
    )
    edit(
        "        const pie=isPie",
        """        if(ticket!==mapkey||!host.isConnected)return
        focus236=region;level236=sub
        state236={...(region?{area:r.area.join(',')}:{}),...(sub===layer?{}:{channel:sub}),...(size236===100?{}:{size:size236})}
        sync236()
        const pie=isPie""",
    )
    edit(
        "status?l+' ('+fmt(r.states[j])+')':l",
        "status?l+' ('+fmt(r.states[j])+')':dom&&r.frequencies?l+' ('+fmt(r.frequencies[j])+')':l",
    )
    edit(
        "+' positive</span></div>'",
        """+' positive</span>'+(region?'<span>Scale · full section</span>':'')+'</div>'""",
    )
    edit(
        "        let begin=null",
        """        sv.style.touchAction=drag236?'none':'pan-y pinch-zoom'
        let begin=null,pointer=null
        const cancel=ev=>{if(pointer===ev.pointerId){pointer=null;begin=null;sv.querySelector('[data-selection]')?.remove()}}
        sv.onpointercancel=sv.onlostpointercapture=cancel""",
    )
    edit(
        "ev=>{begin=coords(ev);sv.setPointerCapture(ev.pointerId)}",
        """ev=>{if(!drag236||!ev.isPrimary||ev.button!==0)return;pointer=ev.pointerId;begin=coords(ev);sv.setPointerCapture(ev.pointerId)}""",
    )
    edit(
        "          if(begin){",
        """          if(begin&&pointer!==ev.pointerId)return
          if(begin){""",
    )
    edit("          if(!begin)return", """          if(!begin||pointer!==ev.pointerId)return""")
    edit(
        "          run().catch(ex=>{tip.textContent=ex.message})",
        """          const last=drawId+1
          run().catch(ex=>{if(drawId===last&&ticket===mapkey){region=focus236;tip.textContent=ex.message}})""",
    )
    edit(
        "        host.querySelector('[data-vector]').onclick=()=>dl(",
        """        host.querySelector('[data-vector]').onclick=()=>{
          const image=sv.cloneNode(true)
          image.querySelector('[data-selection]')?.remove()
          const info=document.createElementNS('http://www.w3.org/2000/svg','metadata')
          info.textContent=JSON.stringify({section:id,view,kind,...args,title,channel:sub,size:size236,area:r.area||null,shown:r.shown,selected:r.selected,total:r.total,scale:r.scale,labels:labs,states:r.states,positive:r.positive,frequencies:r.frequencies,path:jump(view,{...outer236,...state236})})
          image.prepend(info)
          dl(""",
    )
    edit(
        "+'_'+sub+'.svg',sv.outerHTML,'image/svg+xml')",
        """+'_'+sub+(region?'_region':'')+'.svg',image.outerHTML,'image/svg+xml')
        }""",
    )
    edit(
        "   await run()\n }",
        """   try{await run()}catch(ex){
     if(ticket!==mapkey)return
     if(!region)throw ex
     host.innerHTML='<p role="alert"></p><button>Open full section</button>'
     host.querySelector('p').textContent=ex.message
     host.querySelector('button').onclick=()=>{region='';run().catch(onerr)}
   }
 }""",
    )
    edit("Contribution by domain", "Full section · contribution by domain")
    edit("<h3>Domain '+cell.domain", "<h3>Full section · domain '+cell.domain")
    edit("+' with contacts</h3>", "+' with contacts in section</h3>")
    edit("'<div>Strength '", "'<div>Section strength '") if "'<div>Strength '" in src else edit(
        "</div><div>Strength ", "</div><div>Section strength "
    )
    edit(
        "      z=await req('role',{family})\n      if(job!==seq)return",
        """      const next=await req('role',{family})
      if(job!==seq)return
      z=next""",
    )
    subprocess.run(["node", "--check"], input=src, text=True, check=True)
    (out / "sp31.js").write_text(src)
