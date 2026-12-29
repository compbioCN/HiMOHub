"""Study-to-study directional comparison. No pooling between regional designs."""

import json, re
from pathlib import Path
from hashlib import sha256
from urllib.parse import parse_qsl
import consistency382 as table
from workflows356 import replace

D = Path(__file__).resolve().parent
API = "/api/ileal382/"


def endpoint(h, u, quality):
    try:
        parts = parse_qsl(u.query, keep_blank_values=True, strict_parsing=True, max_num_fields=7)
        picks = dict(parts)
        name = u.path[len(API) :]
        if len(picks) != len(parts) or u.fragment:
            raise ValueError
        pos = picks.pop("offset", None)
        if picks.keys() - {"criterion", "direction", "scope", "support", "search", "sort"}:
            raise ValueError
        picks.setdefault("criterion", "both")
        picks.setdefault("sort", "atlas")
        with h.server.throttle:
            if name == "comparison.json":
                if pos is not None and not re.fullmatch(r"[0-9]{1,5}", pos):
                    raise ValueError
                result = table.query(**picks, offset=int(pos or "0"), limit=15)
                return h.js(result)
            if name != "comparison.tsv" or pos is not None:
                raise ValueError
            zip_ok, plain = quality(h.headers)
            if not (zip_ok or plain):
                return h.send(406, "Select a supported encoding.")
            size, chunks = table.download(**picks)
            if zip_ok:
                from transport370 import compress

                chunks = compress(chunks)
            title = (
                "HiMOHub_GSE134809_GSE266616_"
                + picks["criterion"]
                + "_"
                + picks.get("scope", "all")
                + ".tsv"
            )
            return h.stream(
                title,
                "text/tab-separated-values; charset=utf-8",
                chunks,
                encoding370="gzip" if zip_ok else "identity",
            )
    except ValueError:
        return h.send(400, "Select valid study filters.")


def server_patch(src, once):
    at = "   if p.startswith('/api/paired376/'):"
    src = once(
        src,
        at,
        "   if p.startswith('/api/ileal382/'):\n    import cross382\n    return cross382.endpoint(self,u,quality252)\n"
        + at,
    )
    return once(
        src,
        " def stream(self,filename,mime,chunks):\n  encoding370=None",
        " def stream(self,filename,mime,chunks,encoding370=None):",
    )


def build(out):
    js = (D.parents[1] / "HiMOHub_step376/public/study44.js").read_text()
    at = "const start376=location.hash==='#regional374'"
    part = replace(
        (D / "view.js").read_text(), "__STYLE382__", json.dumps((D / "style.css").read_text())
    )
    (out / "cross382.js").write_text(part)
    module = replace(
        (D / "entry.js").read_text(), "VERSION382", sha256(part.encode()).hexdigest()[:12]
    )
    js = replace(
        js,
        at,
        module
        + "\nconst start376=(location.hash==='#regional374'||location.hash.startsWith('#cross382'))",
    )
    js = replace(
        js,
        " if(box.isConnected)history.replaceState(null,'',link376(gene))",
        " if(box.isConnected)history.replaceState(null,'',link376(gene).replace('#regional374',scope382.open&&location.hash.startsWith('#cross382')?location.hash:'#regional374'))",
    )
    js = replace(
        js,
        " input.value=par.get('gene')||'S100A8'",
        """ const scope382=studies382(box,out,load)
 input.value=par.get('gene')||'S100A8'""",
    )
    js = replace(
        js,
        "else {current?.abort();if(location.hash==='#regional374')history.replaceState",
        "else {current?.abort();scope382.open=false;if(location.hash==='#regional374'||location.hash.startsWith('#cross382'))history.replaceState",
    )
    js = replace(
        js,
        "if(start376)requestAnimationFrame(()=>box.isConnected&&box.scrollIntoView",
        "if(start376&&!scope382.open)requestAnimationFrame(()=>box.isConnected&&box.scrollIntoView",
    )
    (out / "study44.js").write_text(js)
