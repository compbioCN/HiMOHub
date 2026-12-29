"""S403. Spatial same-spot detection, grounded in S394 and S397."""

from functools import wraps
from pathlib import Path
from workflows356 import replace
from . import scope, response

D = Path(__file__).resolve().parent


def install(a):
    old = a.run
    if getattr(a, "_spot403_installed", False) or getattr(old, "_spot403", False):
        return

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if chart is None:
            state = scope.resolve(question, history)
            if state:
                return response.answer(a, question, history, state, online, emit)
        return old(question, online, emit, history, chart)

    run._spot403 = True
    a.run = run
    a._spot403_installed = True


def server_patch(src, once):
    tag = "import ask398\nask398.install(assistant65)"
    return once(src, tag, tag + "\nimport ask403\nask403.install(assistant65)")


def agent(js):
    js = replace(js, "&&!d.split398)return", "&&!d.split398&&!d.spot403)return")
    js = replace(js, "'joint391','split398']", "'joint391','split398','spot403']")
    js = replace(js, "|391|398)$/.test(d.version)", "|391|398|403)$/.test(d.version)")
    tag = "   if(d.split398){"
    js = replace(
        js,
        tag,
        """   if(d.spot403){
      const r=d.spot403
      const public_question=r.x+' + '+r.y+' · '+r.mode+' · '+d.records.map(v=>v.title).join(' / ')
      if(!rows.length)return {...fields,task:'unavailable',public_question,model_status:r.issue||'no_records'}
      const point=rows[0].point
      return {...fields,task:'spatial_codetection',mode:r.mode,
        public_question:public_question+(point?' · spot '+point.spot_row:''),
        direction_rule:rows[0].section?r.rules.joint_pct:[rows.some(s=>s.design==='paired')?r.rules.paired:'',
                                     rows.some(s=>s.design==='independent')?r.rules.independent:''].filter(Boolean).join(' | '),
        test_basis:r.method}
   }
"""
        + tag,
    )
    tag = "   if(info.task==='ileal_codetection_split'){"
    js = replace(
        js,
        tag,
        r"""   if(info.task==='spatial_codetection'){
      const r=d.spot403
      lines.push(r.rules.marginal_product_pct,r.rules.excess_pp)
      if(!d.records[0].stats.section)lines.push(r.mode.startsWith('blocks')?r.rules.blocks:r.rules.records)
      if(r.mode.endsWith('leave'))lines.push(r.rules.omissions)
      for(const v of d.records){
         const urls=Object.values(v.stats.tables).map(link=>new URL(link,location.origin).href)
         lines.push([...new Set([v.title,v.finding,new URL(v.url,location.origin).href,v.stats.source_url,...urls])].join('\n'))
      }
      return lines.join('\n\n')
   }
"""
        + tag,
    )
    tag = "     if(data.split398&&data.records?.length){"
    js = replace(
        js,
        tag,
        """     if(data.spot403&&data.records?.length){
       const nav=document.createElement('div'),done=new Set()
       nav.dataset.spot403=''
       const labels={donors:tr('Donors','供者'),blocks:tr('Blocks','组织块'),sections:tr('Records','记录'),spots:tr('Spots','位点')}
       for(const r of data.records){
         const s=r.stats
         if(done.has(s.project))continue
         done.add(s.project)
         const row=document.createElement('div')
         row.style.cssText='display:flex;flex-wrap:wrap;gap:0 .85rem;line-height:1.5;margin:.35rem 0'
         const link=(href,title,download=false)=>{
            const a=document.createElement('a')
            a.href=href
            if(download)a.download=''
            else{a.target='_blank';a.rel='noopener noreferrer'}
            a.style.cssText='display:inline-flex;align-items:center;min-height:34px'
            a.textContent=title;row.append(a)
         }
         const name=s.project.startsWith('HCA/')?'HCA':s.project.slice(4)
         if(!s.unmeasured.length){
            const local=data.records.filter(item=>item.stats.project===s.project)
            for(const item of local){
               const x=item.stats
               const text=x.point?x.anchor+' #'+x.point.spot_row:x.section?x.anchor:name+' · '+x.anchor
               link(item.url,text+' ↗')
               row.lastChild.title=item.title
            }
         }else{
            const text=document.createElement('span')
            text.textContent=name;text.style.alignSelf='center'
            row.append(text)
         }
         for(const file of (s.section?['spots','sections']:s.weighting==='blocks'?['blocks','donors']:['donors','sections'])){
            link(s.tables[file],labels[file]+' TSV ↓',true)
         }
         nav.append(row)
       }
       details.before(nav)
     }
"""
        + tag,
    )
    return js


def build(out, *, assets=None):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    name = "agent65.js"
    origin = Path((assets or {}).get(name, D.parents[1] / "HiMOHub_step398" / "public" / name))
    (out / name).write_text(agent(origin.read_text()))
    return {name: out / name}
