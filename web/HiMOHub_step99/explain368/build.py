from pathlib import Path
import json
from workflows356 import replace

D = Path(__file__).resolve().parent


def build(out):
    js = (D.parents[1] / "HiMOHub_step363/public/agent65.js").read_text()
    js = replace(js, "&&!d.paired363)return", "&&!d.paired363&&!d.pieces368)return")
    tag = "   if(d.paired363){"
    js = replace(
        js,
        tag,
        """   if(d.pieces368){
       const r=d.pieces368
       return {...fields,task:'ileum_components',model_status:r.status,
         public_question:'GSE266616 · '+(r.gene||'Composition')+(r.task==='neut'?' · Neutrophils':'')+' · inflamed vs adjacent terminal ileum',
         direction_rule:'Inflamed minus adjacent tissue, 11 paired donors',test_basis:'Holm, 19 observed proportions or six selected components. Separate BH family for pseudobulk.'}
   }
"""
        + tag,
    )
    js = replace(js, "'donors358','paired363']", "'donors358','paired363','pieces368']")
    js = replace(
        js,
        "if(info.task==='ileum_regions'){",
        "if(info.task==='ileum_regions'||info.task==='ileum_components'){",
    )
    tag = "     if(data.paired363&&data.records?.length){"
    js = replace(js, tag, (D / "agent.js").read_text() + tag)
    (out / "agent65.js").write_text(js)
    s = (D.parents[1] / "HiMOHub_step367/public/study44.js").read_text()
    tag = " const pieces=pieces367(wrap)"
    s = replace(
        s, tag, " style.textContent+=" + json.dumps((D / "mobile.css").read_text()) + "\n" + tag
    )
    tag = " let current='',view='gene',cached=null,composition=null,request=null"
    s = replace(
        s,
        tag,
        tag
        + """
 const opening=initial368
 initial368=''
 const heading=()=>box.querySelectorAll('.wrap367 tr[data-type]').forEach(row=>{
    const head=row.closest('table').tHead.rows[0]
    Array.from(row.cells).forEach((cell,i)=>{if(i)cell.dataset.label=head.cells[i].textContent})
 })
 if(opening){
    view=opening==='#proportions368'?'composition':'gene'
    box.open=true
    if(location.hash!==opening)history.replaceState(null,'',location.pathname+location.search+opening)
    requestAnimationFrame(()=>requestAnimationFrame(()=>{if(box.isConnected)box.scrollIntoView({block:'start'})}))
 }""",
    )
    tag = " async function draw(){\n    request?.abort()"
    s = replace(
        s,
        tag,
        """ function draw(){
    const fragment=view==='composition'?'#proportions368':'#components368'
    if(box.isConnected&&wrap.open&&['','#regional362','#proportions368','#components368'].includes(location.hash)){
      const goal=box.open?fragment:'#regional362'
      if(location.hash!==goal)history.replaceState(null,'',location.pathname+location.search+goal)
    }
    redraw().then(heading)
 }
 async function redraw(){
    request?.abort()""",
    )
    s = replace(
        s,
        "let start362=location.hash==='#regional362'&&",
        """let initial368=['#proportions368','#components368'].includes(location.hash)?location.hash:''
let start362=(!!initial368||location.hash==='#regional362')&&""",
    )
    s = replace(
        s,
        "else if(location.hash===mark)history.replaceState",
        "else if([mark,'#proportions368','#components368'].includes(location.hash))history.replaceState",
    )
    s = replace(
        s,
        "if(!current)view='composition';else if(!composition&&!cached)view='gene';draw()",
        "if(!current)view='composition';else if(!composition&&!cached&&opening!=='#proportions368')view='gene';draw()",
    )
    s = replace(
        s,
        "if(first&&wrap.open)requestAnimationFrame",
        "if(first&&wrap.open&&!wrap.querySelector('.pieces367').open)requestAnimationFrame",
    )
    s = replace(
        s,
        "#regional362 .pieces367{margin:.6rem 0;",
        "#regional362 .pieces367{scroll-margin-top:7rem;margin:.6rem 0;",
    )
    (out / "study44.js").write_text(s)
