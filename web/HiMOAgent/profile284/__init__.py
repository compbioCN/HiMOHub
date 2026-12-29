"""Short-lived, server-derived receipts for visible public grouped correlations."""

from pathlib import Path
from datetime import datetime, timezone
from collections import OrderedDict
from threading import Lock
from functools import wraps
from urllib.parse import urlencode
import re, time, secrets
from .answer import describe, intent

D = Path(__file__).resolve().parent
lock = Lock()
store = OrderedDict()
TTL = 3600
MAX = 1024


def issue(svc, d, z):
    k = d.get("key")
    if k not in svc.INDEX or not z.get("by_arm") or len(z["by_arm"]) > 100:
        return
    r = svc.INDEX[k]
    if str(r.get("idx")) != str(d.get("idx")) or r.get("kind") != "bk":
        return
    x, y = [d.get(t, "").strip() for t in ("gene", "gene2")]
    if not all(s and len(s) <= 150 and not re.search(r"[\x00-\x1f]", s) for s in [x, y]):
        return
    score = x.startswith("SET.")
    field = z["field274"]
    args = dict(idx=r["idx"], key=k, mode="score" if score else "expression", field=field, gene2=y)
    if score:
        args["signature"] = x[4:]
    else:
        args["gene"] = x
    if "unassigned275" in z:
        args["pair275"] = "1"
    labels = list(z["labels"])
    if len(labels) != 2 or not z["units274"]:
        return
    rows = []
    for g in z["by_arm"]:
        row = {
            t: g.get(t) for t in ("arm", "n", "rho", "p", "holm", "exact", "trials", "reason281")
        }
        row["unit"] = g.get("unit") or z["units274"][0]["unit"]
        row["omitted"] = len(g.get("omitted", ()))
        rows.append(row)
    project = svc.bulk.index((svc.bulk.W / "index.json").stat().st_mtime_ns)[str(r["idx"])].get(
        "project", ""
    )
    shared = False
    if score:
        meta = svc.bulk.resolve(d)[2]
        members = meta["scores"][int(x[4:])]["genes"]
        shared = labels[1].split(" · ")[0].upper() in {gene.upper() for gene in members}
    rec = dict(
        labels=labels,
        field=field,
        project=project,
        rows=rows,
        shared=shared,
        paired=z.get("paired274", False),
        outside=z.get("unassigned275", 0),
        url="/assay?" + urlencode(args),
    )
    token = secrets.token_urlsafe(24)
    with lock:
        now = time.monotonic()
        while store and (len(store) >= MAX or next(iter(store.values()))[0] <= now):
            store.popitem(last=False)
        store[token] = (now + TTL, rec)
    return token


def respond(q, history, chart, kind):
    zh = bool(re.search(r"[\u3400-\u9fff]", q))
    token = chart.get("token", "")
    rec = None
    if set(chart) == {"kind", "token"} and type(token) is str and re.fullmatch(r"[\w-]{32}", token):
        with lock:
            deadline, item = store.get(token, (0, None))
            if deadline > time.monotonic():
                rec = item
    title = "核对组内相关" if zh else "Open group correlations"
    if rec:
        text, proof, stats = describe(rec, zh, kind)
        title += " · " + rec["project"]
    else:
        text = (
            "请回到表达图重新绘制，再点击解释相关性。"
            if zh
            else "Replot the two profiles and choose Explain correlations again."
        )
    fid = "V1"
    ev = [dict(id=fid, label=title, text=proof, url=rec["url"])] if rec else []
    records = (
        [
            dict(
                id=fid,
                title=title,
                kind="Within-group associations",
                url=rec["url"],
                finding=proof,
                stats=stats,
            )
        ]
        if rec
        else []
    )
    result = dict(
        version="HiMOAgent 284",
        date=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        scope=dict(zh=zh, genes=[], diseases=[], programs=[], populations=[]),
        records=records,
        memory=dict(topic=title, available=len(history), intent="chart", reset=True),
        trace=[dict(role="Group correlations", status="ok", count=len(records))],
        literature=dict(status="off", items=[]),
        result=dict(
            mode="records" if rec else "no_match",
            answer=text,
            next="",
            evidence=ev,
            ids=[fid] if rec else [],
        ),
    )
    if rec:
        result.update(chart=chart, view71=dict(url=rec["url"], label=title))
    return result


def install(cached, agent):
    if hasattr(agent, "_profile284"):
        return
    svc = cached.svc
    bulk = svc.bulk
    old = bulk.query

    def query(d):
        z = old(d)
        if d.get("view") == "trace" and "by_arm" in z:
            token = issue(svc, d, z)
            if token:
                z = dict(z, profile284=token)
        return z

    previous = agent.run

    @wraps(previous)
    def run(question, online=False, emit=None, history=(), chart=None):
        if type(chart) is dict and chart.get("kind") == "profile284":
            kind = intent(question)
            if kind:
                return respond(question, history or (), chart, kind)
            chart = None
        return previous(question, online, emit, history, chart)

    bulk.query = query
    agent.run = run
    agent._profile284 = True


def build(out, *, assets=None):
    """Read base assets by filename from the supplied mapping or local inputs/."""
    def overwrite(asset, changes):
        s = Path((assets or {}).get(asset, D / "inputs" / asset)).read_text()
        for anchor, after in changes:
            assert s.count(anchor) == 1, anchor
            s = s.replace(anchor, after)
        (out / asset).write_text(s)

    anchor = "     if(!score)example281($('draw'),params,z)"
    overwrite("bk31.js", [(anchor, anchor + "\n" + (D / "explain.js").read_text())])
    overwrite("chat66.js", [(" const fields82={", " const fields82={profile284:'token',")])
    hook = "window.askSections260=first273=>{"
    overwrite(
        "view71.js",
        [
            ("const titleFor={", "const titleFor={profile284:'Within-group correlations',"),
            (
                "const prompt={",
                "const prompt={profile284:'How many complete observations are there in each group?',",
            ),
            (
                "second.textContent=state.view.kind==='sections'",
                "second.textContent=state.view.kind==='profile284'?'Group sizes':state.view.kind==='sections'",
            ),
            (
                hook,
                """window.askProfile284=token=>{
  const state=selected()
  if(!ui||state?.view.kind!=='profile284'||state.view.token!==token)return
  if(!scopeEnabled||ui.mode.disabled||ui.input.value.trim()){
    if(document.getElementById('panel37').hidden)document.getElementById('open37').click()
    ui.input.focus()
    return
  }
  askCurrent('Explain these correlations.')
}
"""
                + hook,
            ),
        ],
    )
    hook = "       root.querySelector('.extra68').prepend(tsv)\n     }\n     root.querySelector('[data-md]')"
    overwrite(
        "agent65.js",
        [
            (
                hook,
                """       if(chart79.kind==='profile284'&&data.version==='HiMOAgent 284'&&Array.isArray(data.records[0].stats.arms)){
         const s=data.records[0].stats
         tsv.textContent=tr('Correlations TSV','组内相关 TSV')
         tsv.onclick=()=>saveRows('HiMOHub_correlations',s.arms.map(r=>({
           project:s.project,x:s.labels[0],y:s.labels[1],grouping:s.grouping,
           group:r.arm,unit:r.unit,n:r.n,spearman_rho:r.rho,P:r.p,Holm_P:r.holm,
           exact:r.exact,permutations:r.trials,omitted:r.omitted,reason:r.reason281,
           paired_groups:s.paired,view:data.view71.url
         })))
       }
"""
                + hook,
            )
        ],
    )
