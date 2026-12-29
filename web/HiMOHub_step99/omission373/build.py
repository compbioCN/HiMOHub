from pathlib import Path
from workflows356 import replace

ROOT = Path(__file__).resolve().parents[2]


def build(out):
    agent = (ROOT / "HiMOHub_step369/public/agent65.js").read_text()
    at = "       return {...fields,task:'ileum_components'"
    agent = replace(
        agent,
        at,
        """       if(r.task==='omit')return {...fields,task:'ileum_omit_pair',model_status:r.status,
         public_question:'GSE266616 · '+r.gene+' · '+r.lineage+' · '+(r.pair||'all omissions'),
         direction_rule:'Inflamed minus adjacent terminal ileum, 11 paired donors',
         test_basis:'Mean change per 10,000 per cell, retaining 10 pairs. Descriptive sensitivity, no model refit.'}
"""
        + at,
    )
    agent = replace(
        agent,
        "||info.task==='ileum_components'",
        "||info.task==='ileum_components'||info.task==='ileum_omit_pair'",
    )
    at = "           if(r.stats.lineage||r.stats.method){"
    agent = replace(
        agent,
        at,
        """           if(data.pieces368.task==='omit'){
              const v=document.createElement('div')
              v.textContent=r.finding
              panel.append(v)
           }else if(r.stats.lineage||r.stats.method){""",
    )
    (out / "agent65.js").write_text(agent)
    js = (ROOT / "HiMOHub_step371/public/study44.js").read_text()
    js = replace(
        js,
        "let initial368=['#proportions368','#components368']",
        "let initial368=['#proportions368','#components368','#omit373','#neut373']",
    )
    js = replace(js, "function omit371(box,panel){", "function omit371(box,panel,entry){")
    js = replace(
        js, "const audit371=omit371(box,panel)", "const audit371=omit371(box,panel,opening)"
    )
    js = replace(
        js,
        "    download.dataset.href=endpoint+",
        """    if(gene&&(entry==='#omit373'||entry==='#neut373')){
       cell.value=entry==='#neut373'?'Neutrophil':'All'
       measure.value='total'
       view.open=true
       entry=''
    }
    download.dataset.href=endpoint+""",
    )
    js = replace(
        js,
        " view.ontoggle=fetchData\n cell.onchange=fetchData",
        """ function update373(){
    if(!box.open||!box.isConnected||!gene||!box.closest('#regional362')?.open)return
    const hash=view.open&&measure.value==='total'?(cell.value==='All'?'#omit373':cell.value==='Neutrophil'?'#neut373':'#components368'):'#components368'
    if(['#components368','#omit373','#neut373'].includes(location.hash)&&location.hash!==hash)
       history.replaceState(null,'',location.pathname+location.search+hash)
 }
 view.ontoggle=()=>{
   update373()
   if(!view.open){request?.abort();request=null;data=null}
   else if(!request)fetchData()
 }
 cell.onchange=()=>{update373();fetchData()}""",
    )
    js = replace(js, " measure.onchange=render", " measure.onchange=()=>{update373();render()}")
    js = replace(
        js,
        "    download.dataset.href=endpoint+",
        "    update373()\n    download.dataset.href=endpoint+",
    )
    js = js.replace(
        "'#regional362','#proportions368','#components368']",
        "'#regional362','#proportions368','#components368','#neut373','#omit373']",
    ).replace(
        "[mark,'#proportions368','#components368']",
        "[mark,'#proportions368','#components368','#neut373','#omit373']",
    )
    (out / "study44.js").write_text(js)
