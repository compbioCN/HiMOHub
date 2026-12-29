"""S398. Locally auditable contributions to paired ileal co-detection."""

from pathlib import Path
from functools import wraps
from hashlib import sha256
from workflows356 import replace
from . import scope, response

D = Path(__file__).resolve().parent


def install(a):
    old = a.run
    if getattr(a, "_split398_installed", False) or getattr(old, "_split398", False):
        return

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if chart is None:
            state = scope.resolve(question, history)
            if state:
                return response.answer(a, question, history, state, online, emit)
        return old(question, online, emit, history, chart)

    run._split398 = True
    a.run = run
    a._split398_installed = True


def server_patch(src, once):
    tag = "import ask391\nask391.install(assistant65)"
    return once(src, tag, tag + "\nimport ask398\nask398.install(assistant65)")


def agent(js):
    js = replace(js, "&&!d.joint391)return", "&&!d.joint391&&!d.split398)return")
    js = replace(js, "'harmonize383','joint391']", "'harmonize383','joint391','split398']")
    js = replace(js, "|383|391)$/.test(d.version)", "|383|391|398)$/.test(d.version)")
    tag = "   if(d.joint391){"
    js = replace(
        js,
        tag,
        """   if(d.split398){
      const r=d.split398
      return {...fields,task:'ileal_codetection_split',mode:r.mode,threshold:r.cutoff,
       public_question:r.x+' + '+r.y+' · '+r.label+' · '+r.cutoff+' · '+r.mode,
       direction_rule:'Inflamed minus adjacent | Involved minus uninvolved. Percentage points of overall co-detection, equal weight per donor.',
       test_basis:'Components are descriptive. Only overall P values are reported here. Holm correction covers '+r.holm_tests+' eligible contrasts across both studies and all populations.',
       full_table:new URL(r.details,location.origin).href,
       donor_table:new URL(r.pairs,location.origin).href,
       summary_table:new URL(r.summary,location.origin).href}
   }
"""
        + tag,
    )
    tag = "   if(info.task==='ileal_codetection'){"
    js = replace(
        js,
        tag,
        r"""   if(info.task==='ileal_codetection_split'){
      const r=d.split398,m=r.method
      lines.push(r.strict?m.sensitivity:m.support,m.averaging,m.missing)
      if(r.mode==='leave')lines.push('Omit one donor pair at a time. Each average uses n − 1 remaining donors.')
      lines.push(info.full_table,info.donor_table,info.summary_table)
      for(const v of d.records)lines.push([v.title,v.finding,new URL(v.url,location.origin).href,v.stats.source_url].join('\n'))
      return lines.join('\n\n')
   }
"""
        + tag,
    )
    tag = "     if(data.joint391&&data.records?.length){"
    js = replace(
        js,
        tag,
        """     if(data.split398&&data.records?.length){
       const v=data.split398
       const nav=document.createElement('div')
       nav.dataset.split398=''
       nav.style.cssText='display:flex;gap:.45rem .85rem;flex-wrap:wrap;line-height:1.55;margin:.5rem 0'
       const file=v.lineage==='all'?v.pairs:v.details
       for(const [href,title,download]of [[data.records[0].url,tr('Review contributions','核对分解')+' ↗'],[file,tr('Donors','供者')+' TSV ↓',1],[v.summary,tr('Lineages','谱系')+' TSV ↓',1]]){
         const a=document.createElement('a')
         a.href=href
         if(download)a.download=''
         else{a.target='_blank';a.rel='noopener noreferrer'}
         a.textContent=title
         nav.append(a)
       }
       details.before(nav)
     }
"""
        + tag,
    )
    return js


def pair(js):
    # Fragment fields are private to the display. The co-detection API never
    # receives the split mode or a lineage from a different control.
    tag = " const status=make(root,'div')"
    js = replace(
        js,
        tag,
        tag
        + """
 const choice398=args.get('split398'), target398=args.get('pop398')
 if(args.getAll('split398').length>1||args.getAll('pop398').length>1||
    (choice398!==null&&!['main','strict'].includes(choice398))||
    (target398!==null&&(!choice398||!Object.hasOwn(meta.lineages,target398)))){
   status.textContent='Check the contribution threshold and cell type.'
   return
 }
 args.delete('split398')
 args.delete('pop398')""",
    )
    js = replace(
        js,
        " async function run(){\n   clear()",
        " async function run(restore398=false){\n   clear()",
    )
    js = replace(
        js, " await run()\n if(root.isConnected)", " await run(true)\n if(root.isConnected)"
    )
    js = replace(
        js,
        "     history.replaceState(history.state,'','/study?id='+id+'&tab=genes#codetect388?'+full)",
        """     const focus398={choice:restore398?choice398:null,lineage:restore398&&target398||d.lineage}
     const sync398=()=>{
        if(local.signal.aborted||!root.isConnected)return
        const params=new URLSearchParams(full)
        if(focus398.choice){
           params.set('split398',focus398.choice)
           if(focus398.lineage!==d.lineage)params.set('pop398',focus398.lineage)
        }
        const next='/study?id='+id+'&tab=genes#codetect388?'+params
        if(location.pathname+location.search+location.hash!==next)history.replaceState(history.state,'',next)
     }
     sync398()""",
    )
    js = replace(
        js,
        "                input.value='Paired ileal co-detection of '+d.x+' and '+d.y+' in '+meta.lineages[d.lineage]+'?'",
        """                const fold=output.querySelector('[data-split393]')
                const settings=fold?.querySelectorAll('select')
                const active=fold?.open
                const cell=active?settings?.[0]?.value||focus398.lineage:d.lineage
                const which=settings?.length===2?(settings[1].value?'strict':'main'):focus398.choice||'main'
                const body=d.x+' and '+d.y+' in '+meta.lineages[cell]
                input.value=active?'Decompose paired ileal co-detection of '+body+' at the '+which+' threshold?':'Paired ileal co-detection of '+body+'?'""",
    )
    js = replace(
        js,
        "     decompose393(output,d,local.signal)",
        "     decompose393(output,d,local.signal,focus398,sync398)",
    )
    js = replace(
        js,
        "function decompose393(output,d,signal){",
        "function decompose393(output,d,signal,focus398,sync398){",
    )
    js = replace(
        js, "||r.lineage===d.lineage)", "||r.lineage===d.lineage||r.lineage===focus398.lineage)"
    )
    js = replace(
        js,
        "...groups.map(g=>[g.lineage,g.label])],d.lineage)",
        "...groups.map(g=>[g.lineage,g.label])],focus398.lineage)",
    )
    js = replace(
        js,
        "40 cells · 20,000 mapped counts']],'')",
        "40 cells · 20,000 mapped counts']],focus398.choice==='strict'?'strict_':'')",
    )
    tag = "     const tag=cutoff.value,all=pop.value==='all'"
    js = replace(
        js,
        tag,
        tag
        + """
     focus398.choice=tag?'strict':'main'
     focus398.lineage=pop.value
     sync398()""",
    )
    js = replace(
        js,
        " details.ontoggle=()=>{if(!details.open)req?.abort();else if(!ready)run()}",
        """ details.ontoggle=()=>{
   if(signal.aborted||!details.isConnected)return
   if(!details.open){req?.abort();focus398.choice=null;sync398()}
   else if(!ready)run()
   else{
      const [pop,cutoff]=host.querySelectorAll('select')
      focus398.choice=cutoff.value?'strict':'main'
      focus398.lineage=pop.value
      sync398()
   }
 }
 if(focus398.choice)details.open=true""",
    )
    return js


def build(out, *, assets=None):
    """Read base assets by filename from the supplied mapping or local inputs/."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)

    def read(name):
        return Path(
            (assets or {}).get(name, D / "inputs" / name)
        ).read_text()

    digest = lambda src: sha256(src.encode()).hexdigest()[:12]
    origin = read("pair388.js")
    changed = pair(origin)
    oldlink = "/v30/pair388.js?v=" + digest(origin)
    study = replace(read("study44.js"), oldlink, "/v30/pair388.js?v=" + digest(changed))
    files = {
        "agent65.js": agent(read("agent65.js")),
        "pair388.js": changed,
        "study44.js": study,
    }
    for k, v in files.items():
        (out / k).write_text(v)
    return {k: out / k for k in files}
