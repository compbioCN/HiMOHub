"""Independent immutable transport for the public, registered tissue raster."""

import hashlib
from functools import lru_cache
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / "HiMOHub_step68/public/spatial30.js"


@lru_cache(maxsize=4)
def raster(path, size, stamp):
    body = path.read_bytes()
    if not body.startswith(b"\x89PNG\r\n\x1a\n"):
        raise FileNotFoundError
    return body, body, 'W/"' + hashlib.sha256(body).hexdigest()[:24] + '"'


def png(sp, d):
    p, m = sp.get_id(d)
    if not m["image"]:
        raise FileNotFoundError
    path = p / "tissue.png"
    st = path.stat()
    return raster(path, st.st_size, st.st_mtime_ns)


def reply(h, sp, d, web):
    if d.get("view") == "tissue221":
        if set(d) - {"view", "id", "v69"}:
            raise ValueError("Select a section.")
        item = png(sp, d)
        if d.get("v69") != item[2][3:-1]:
            raise FileNotFoundError
        return web.deliver(h, item, "image/png", query="v69=" + d["v69"])
    record = sp.query(d)
    if record.get("histology"):
        record["histology"] = True
        record["image221"] = png(sp, d)[2][3:-1]
    return web.deliver(h, web.object_data(web.encode(record)), "application/json")


def server_patch(src, once):
    anchor = "     if u.query=='view=list':return catalog203(self,u,sp.query(d))"
    return once(
        src,
        anchor,
        """     if d.get('view')=='tissue221' or (d.get('view')=='map' and d.get('image221')=='1'):
      import spatial221
      return spatial221.reply(self,sp,d,web69)
"""
        + anchor,
    )


def build(out):
    s = BASE.read_text()

    def edit(a, b):
        nonlocal s
        if s.count(a) != 1:
            raise ValueError(a)
        s = s.replace(a, b)

    edit(
        "const r=await api(p);if(s!==serial)return",
        "const r=await api({...p,image221:1});if(s!==serial)return",
    )
    edit("const readDefault=fmt(r.values.length)", "let readDefault=fmt(r.values.length)")
    edit(
        """if(im){im.onload=()=>{if(serial===s)draw()};im.src='data:image/png;base64,'+r.histology;$('image').onchange=draw}""",
        """if(im){
       const cb=$('image'),save=$('save')
       let ready=false
       cb.onchange=()=>{save.disabled=cb.checked&&!ready;draw()}
       save.disabled=true
       im.onload=()=>{if(serial!==s)return;ready=true;draw();save.disabled=false}
       im.onerror=()=>{
         if(serial!==s)return
         cb.checked=false;cb.closest('label').hidden=true
         readDefault=fmt(r.values.length)+' of '+fmt(r.region)+' '+m.unit+' · Tissue image unavailable. Drag to select a region.'
         $('read').textContent=readDefault;draw();save.disabled=false
       }
       im.src=r.histology===true?url({view:'tissue221',id:r.id,v69:r.image221}):'data:image/png;base64,'+r.histology
     }""",
    )
    subprocess.run(["node", "--check"], input=s, text=True, check=True)
    (out / "spatial30.js").write_text(s)
