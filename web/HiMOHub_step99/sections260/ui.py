"""Add one View71 kind using the existing in-tab public selection handoff."""

from pathlib import Path
import subprocess

D = Path(__file__).resolve().parent
W = D.parents[1]


def build(out, spatial=None):
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)

    def make(src, name, edits):
        for start, replace in edits:
            if src.count(start) != 1:
                raise ValueError("Expected one " + name + " anchor " + start)
            src = src.replace(start, replace)
        subprocess.run(["node", "--check"], input=src, text=True, check=True)
        (out / name).write_text(src)

    make(
        (W / "HiMOHub_step246/public/chat66.js").read_text(),
        "chat66.js",
        [
            (" const fields82={", " const fields82={\n   sections:'id gene a b floor condition',"),
            (
                "if(!['gene','tissue','region'].includes(base.kind)",
                "if(!['gene','tissue','region','sections'].includes(base.kind)",
            ),
            (
                "   if(base.kind==='gene'){",
                """   if(base.kind==='sections'){
     if(!['1','5','10','25'].includes(next.floor))return false
     test.floor=base.floor
   }else if(base.kind==='gene'){""",
            ),
            (
                "   if(chart.category==='healthy'||chart.evidence85",
                """   if(chart.kind==='sections')options.push((zh?'每侧 ≥ ':'Per side ≥ ')+chart.floor)
   if(chart.category==='healthy'||chart.evidence85""",
            ),
        ],
    )
    make(
        (W / "HiMOHub_step240/public/view71.js").read_text(),
        "view71.js",
        [
            ("  const titleFor={", "  const titleFor={sections:'Spatial RNA sections',"),
            (
                "  const prompt={",
                "  const prompt={sections:'Does the direction change with the minimum positions per side?',",
            ),
            (
                "second.textContent=state.view.kind==='region'",
                "second.textContent=state.view.kind==='sections'?'Compare cutoffs':state.view.kind==='region'",
            ),
            (
                "function askCurrent(question83){",
                """window.askSections260=()=>{
  if(selected()?.view.kind!=='sections'||!ui)return
  const mode=ui.mode
  if(mode.disabled||ui.input.value.trim()||!scopeEnabled){
    if(document.getElementById('panel37').hidden)document.getElementById('open37').click()
    ui.input.focus()
    return
  }
  askCurrent('How consistent is the direction across sections?')
}
function askCurrent(question83){""",
            ),
        ],
    )
    src = W / "HiMOHub_step257/public/spatial30.js"
    if not src.is_file():
        src = D.parent / "limits257/spatial30.js"
    make(
        spatial if spatial is not None else src.read_text(),
        "spatial30.js",
        [
            (
                "   let activeURL257=''",
                """   const safe260=!box231&&/^[A-Za-z][A-Za-z0-9._-]{0,59}$/.test(symbol)
   let activeURL257='',selected260=null,focus260=initial&&params.get('focus260')
   const valid260=()=>!!(box.isConnected&&box.open&&!box231&&view==='expression'&&anchor===id&&symbol===gene)
   function sync260(){
     if(!safe260||!selected260)return
     if(!box.open){window.View71?.sync();return}
     if(!valid260())return
     const {a,b,condition,floor}=selected260
     const caption=[anchor,symbol,a+' − '+b,'n ≥ '+floor,condition].filter(Boolean).join(' · ')
     window.View71?.set(box,selected260,caption,valid260)
   }""",
            ),
            ("     if(started)track257()", "     if(started){track257();sync260()}"),
            (
                "       activeURL257=link253(anchor,true)",
                """       selected260={kind:'sections',id:anchor,gene:symbol,a:a.value,b:b.value,floor:min.value,condition:which}
       sync260()
       activeURL257=link253(anchor,true)""",
            ),
            (
                ">Link to comparison</a></div>",
                """>Link to comparison</a>'+(safe260?'<button type="button" data-ask260>Ask HiMOAgent</button>':'')+'</div>""",
            ),
            (
                "       for(const button of target.querySelectorAll('[data-floor257]')){",
                """       if(safe260)query('[data-ask260]').onclick=()=>{if(valid260())window.askSections260?.()}
       if(focus260&&valid260()){
         const focus=focus260
         focus260=''
         if(focus==='limits')query('[data-limits257]').open=true
         const row=ordered.findIndex(x=>x.q.id===focus)
         const selected=row>=0?target.querySelectorAll('.st-scroll tbody tr')[row]:null
         if(selected){
           selected.style.outline='2px solid #126394'
           selected.style.outlineOffset='-2px'
         }
         const node=selected||target
         requestAnimationFrame(()=>{if(valid260()&&node.isConnected)node.scrollIntoView({block:'center',behavior:'instant'})})
       }
       for(const button of target.querySelectorAll('[data-floor257]')){""",
            ),
        ],
    )
