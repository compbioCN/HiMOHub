"""Section-relative rectangular selections on existing public spatial maps."""

from pathlib import Path
import subprocess

D = Path(__file__).resolve().parent


def region(sp, d, download=False):
    import numpy as np

    p, m = sp.get_id(d)
    rect = np.asarray(d.get("box", "").split(","), dtype=float)
    if (
        rect.shape != (4,)
        or not np.isfinite(rect).all()
        or rect[0] >= rect[2]
        or rect[1] >= rect[3]
    ):
        raise ValueError("Select a non-empty rectangular region.")
    xy, depth, rich, v, labels, title = sp.projection(p, m, d, True)
    a, b, c, e = rect
    selected = np.flatnonzero((xy[:, 0] >= a) & (xy[:, 0] <= c) & (xy[:, 1] >= b) & (xy[:, 1] <= e))
    size = len(selected)
    layer = d.get("layer", "depth")
    if download:

        def safe(s):
            return (
                "'" + s if isinstance(s, str) and s.lstrip().startswith(("=", "-", "+", "@")) else s
            )

        def rows():
            yield [
                "X",
                "Y",
                "counts",
                "detected_genes",
                safe(title),
                "section",
                "section_row_1based",
                "region_positions",
                "section_positions",
                "x_min",
                "y_min",
                "x_max",
                "y_max",
            ]
            for j in selected:
                value = (safe(labels[int(v[j])]) if v[j] >= 0 else "") if labels else float(v[j])
                yield [*xy[j], depth[j], rich[j], value, m["id"], int(j) + 1, size, m["n"], *rect]

        return f"HiMOHub_{m['id']}_{layer}_region.tsv", "text/tab-separated-values", sp.tsv(rows())
    ix = (
        selected
        if size <= 35000
        else np.sort(np.random.default_rng(17).choice(selected, 35000, replace=False))
    )
    result = dict(
        id=m["id"],
        layer=layer,
        n=m["n"],
        region=size,
        xy=xy[ix].round(3).tolist(),
        depth=depth[ix].tolist(),
        rich=rich[ix].tolist(),
        title=title,
        labels=labels,
        area227=rect.tolist(),
    )
    local = v[selected]
    if labels:
        result.update(
            values=v[ix].astype(int).tolist(),
            counts=np.bincount(local[local >= 0], minlength=len(labels)).tolist(),
            unassigned227=int(np.count_nonzero(local < 0)),
        )
    else:
        positive = v[v > 0]
        result.update(
            values=v[ix].astype("d").round(6).tolist(),
            max=float(np.max(v)),
            scale=float(np.quantile(positive, 0.98)) if len(positive) else 1.0,
        )
        if layer == "gene":
            result.update(
                gene=title,
                detected=int(np.count_nonzero(local)),
                mean=float(local.mean()) if size else None,
            )
    return result


def server_patch(src, once):
    call = "      return self.stream(*sp.download(d))"
    src = once(
        src,
        call,
        """      if d.get('view')=='map' and d.get('area227')=='1':
       import box227
       return self.stream(*box227.region(sp,d,True))
"""
        + call,
    )
    call = (
        "     if d.get('view')=='tissue221' or (d.get('view')=='map' and d.get('image221')=='1'):"
    )
    return once(
        src,
        call,
        """     if d.get('view')=='map' and d.get('area227')=='1':
      import box227
      return web69.deliver(self,web69.object_data(web69.encode(box227.region(sp,d))),'application/json')
"""
        + call,
    )


def build(out, preview=None):
    src = (preview or D.parents[1] / "spatial_display/public/spatial30.js").read_text()

    def edit(a, b):
        nonlocal src
        if src.count(a) != 1:
            raise ValueError((a, src.count(a)))
        src = src.replace(a, b)

    edit(
        "const r=await api({...p,image221:1});if(s!==serial)return",
        """const r=await api({...p,image221:1,...(opt.box?{area227:1}:{})});if(s!==serial)return
     if(opt.box&&!r.area227)throw Error('Reload the section to select a region.')""",
    )
    edit(
        "$('hits').textContent=fmt(r.detected)",
        "$('hits').textContent=(opt.box?'Region · ':'')+fmt(r.detected)",
    )
    edit(
        "     if(r.sources){",
        """     if(opt.box&&opt.layer==='pair')$('hits').textContent='Section-wide neighbor scores at selected positions'
     if(r.sources){""",
    )
    edit(
        """<button id="st-save">Save PNG</button>'+link({...p,box:''},'All positions')""",
        """<button id="st-box227" aria-pressed="false">Select region</button><button id="st-save">Save PNG</button>'+(opt.box?link({...p,area227:1},'Region TSV'):'')+link({...p,box:''},'All positions')""",
    )
    edit("let coords=[],avoid=new Set(),pal=0", "let coords=[],avoid=new Set(),pal=0,space227=null")
    edit(
        "     $('read').textContent=readDefault\n     if(!r.values.length)",
        """     if(opt.box)readDefault='Region · '+fmt(r.region)+' of '+fmt(r.n)+' '+m.unit+(r.region>r.values.length?' · '+fmt(r.values.length)+' displayed':'')+(r.unassigned227?' · '+fmt(r.unassigned227)+' unassigned':'')
     $('box227').disabled=!r.values.length
     $('save').disabled=!r.values.length
     $('read').textContent=readDefault
     if(!r.values.length)""",
    )
    edit(
        "       ctx.fillStyle='white';ctx.fillRect(0,0,w,h)",
        """       space227=overlay?null:([x,y])=>[x0+(x-left)/sc,y0+(y-top)/sc]
       ctx.fillStyle='white';ctx.fillRect(0,0,w,h)""",
    )
    edit(
        "+' (98th percentile of positive values)'",
        "+(opt.box?' (section 98th percentile)':' (98th percentile of positive values)')",
    )
    edit(
        "opt.layer+(r.gene?'_'+r.gene:'')",
        "opt.layer+(r.gene?'_'+r.gene:'')+(opt.box?'_region':'')",
    )
    old = src[
        src.index("     let start=null\n     c.onpointerdown=") : src.index(
            "     c.onpointermove=e=>{\n       let [x,y]=local(e)"
        )
    ]
    if len(old) > 460:
        raise ValueError("unexpected controls")
    edit(old, (D / "controls.js").read_text())
    edit(
        "       let [x,y]=local(e)",
        "       if(!e.isPrimary||start&&activePointer!==e.pointerId)return\n       let [x,y]=local(e)",
    )
    old = src[
        src.index("       if(!start)return\n       const [u,v]=start") : src.index(
            "\n     }\n   }catch(e){if(s===serial)el.innerHTML=err(e)}"
        )
    ]
    if len(old) > 1000:
        raise ValueError("unexpected region")
    edit(
        old,
        """       if(!start||e.pointerId!==activePointer||!space227)return
       const [u,v]=start,[x,y]=local(e)
       release227()
       if(Math.min(Math.abs(x-u),Math.abs(y-v))<24)return
       const a=space227([u,v]),b=space227([x,y])
       const rect=[Math.min(a[0],b[0]),Math.min(a[1],b[1]),Math.max(a[0],b[0]),Math.max(a[1],b[1])]
       if(opt.box){
         const previous=opt.box.split(',').map(Number)
         for(let j=0;j<4;j++)rect[j]=(j<2?Math.max:Math.min)(previous[j],rect[j])
       }
       if(rect[0]>=rect[2]||rect[1]>=rect[3])return
       map({...opt,box:rect.join(',')})""",
    )
    subprocess.run(["node", "--check"], input=src, text=True, check=True)
    (out / "spatial30.js").write_text(src)
