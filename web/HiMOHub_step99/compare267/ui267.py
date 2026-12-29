from links258 import once
import json
from pathlib import Path

CLIENT = r"""
// Recorded rows and significance families stay unchanged by text and library filters.
const updates267=__UPDATED267__
const size267=c=>Number.isInteger(c.case)&&c.case>0?
 (Number.isInteger(c.ref)&&c.ref>0?fmt(c.case)+' vs '+fmt(c.ref):'Reported n = '+fmt(c.case))+' ('+esc(c.unit)+')':'Group sizes unavailable'
const note267=(c,path)=>{
 const obj=updates267[c.key]
 if(!obj)return ''
 const text=obj.updated?'Gene labels were added after this comparison. The archive had no mapped background.':
   obj.noP?'The deposited comparison contains fold changes without P values.':'No eligible gene sets were archived for this comparison.'
 if(!path&&!obj.updated&&!obj.noP)return ''
 const more=!obj.updated?'':obj.url?
    ' <a data-current267 href="'+esc(obj.url)+'">Run current gene analysis</a> · Same samples, separate gene-level tests.':
    ' The original groups are tissue-specific. Current preset groups combine tissues.'
 return '<div data-note267 style="line-height:1.5;overflow-wrap:anywhere;margin:.35rem 0">'+text+more+'</div>'
}
function recall267(){
 if(!location.hash.startsWith('#review267?'))return true
 const parts=new URLSearchParams(location.hash.slice(11))
 const section=parts.get('section'),id=parts.get('de'),q=parts.get('term')||'',lib=parts.get('library')||'',method=parts.get('rank')||''
 const ok=[...parts.keys()].every(key=>['section','de','term','library','rank'].includes(key)&&parts.getAll(key).length===1)
 const address=new URL(location.href)
 const loc=address.searchParams
 if(!ok||!['de','pathways'].includes(section)||!root.querySelector('[data-panel="'+section+'"]')||
    !data.comparisons.some(c=>c.key===id)||q.length>256||/[\r\n]/.test(q)||
    (section==='de'&&(lib||method))||(lib&&!data.libraries.includes(lib))||!['','ora'].includes(method)||
    loc.getAll('idx').length!==1||loc.get('idx')!==idx||loc.getAll('key').length>1||(loc.get('key')||'')!==k){
   $('body').innerHTML=err(Error('This comparison or filter is unavailable. Choose a study view above.'))
   return false
 }
 de=id;tab=section;custom=false;term=q;library=lib;rank=method
 return true
}
function release267(){
 if(!location.hash.startsWith('#review267?'))return
 const u=new URL(location.href);u.hash='';history.replaceState(null,'',u)
}
function review267(p,z){
 if(!['de','pathways'].includes(p.view)||p.de==='custom'||p.term.trim().length>256)return ''
 const params={section:p.view,de:p.de,term:p.term.trim()}
 if(p.view==='pathways')Object.assign(params,{rank:p.rank,library:p.library})
 if(location.hash.startsWith('#review267?')){
   const address=new URL(location.href);address.hash='review267?'+new URLSearchParams(params)
   history.replaceState(null,'',address)
 }
 const url='/api/bk31/download?'+new URLSearchParams({view:'review267',idx:p.idx,key:p.key,...params})
 const title=fmt(z.n)+' of '+fmt(z.total)+' rows · all matches, source and filters'
 return ' <a data-review267 download href="'+esc(url)+'" title="'+esc(title)+'">'+(z.n?'Results ZIP':'Search record ZIP')+'</a>'
}
"""


def js(s):
    if "function recall267()" in s:
        return s
    basis = json.loads((Path(__file__).parent / "basis.json").read_text())
    changes = {
        k: dict(updated=bool(a.get("changed")), url=a.get("current_url"), noP=a["finite_p"] == 0)
        for k, a in basis.items()
        if not a["sets"]
    }
    s = once(
        s,
        " async function open(key){",
        CLIENT.replace("__UPDATED267__", json.dumps(changes, separators=(",", ":")))
        + " async function open(key){",
    )
    s = once(s, "state251=null\n  pick111=null", "state251=null\n  pick111=null;rank=''")
    anchor = "tab=btn.dataset.panel;term='';paint()"
    assert s.count(anchor) == 2
    s = s.replace(anchor, "release267();tab=btn.dataset.panel;term='';paint()")
    s = once(
        s,
        "}});paint();return\n   }\n   custom=!de",
        "}});if(recall267())paint();return\n   }\n   custom=!de",
    )
    s = once(
        s,
        "   paint()\n  }catch(e){if(ticket===seq)root.innerHTML=err(e)}",
        "   if(recall267())paint()\n  }catch(e){if(ticket===seq)root.innerHTML=err(e)}",
    )
    s = once(s, "r.name+' ('+r.case+' vs '+r.ref+')'", "r.name+' · '+size267(r)")
    s = once(s, "+c.case+' vs '+c.ref+' ('+esc(c.unit)+')'))", "+size267(c))+note267(c,path))")
    s = once(
        s,
        "+' of '+fmt(z.n):'No matching rows')",
        "+' of '+fmt(z.n):path&&z.total===0?'No archived enrichment':'No matching rows')",
    )
    s = once(
        s,
        "'Download filtered TSV')+'</div>'+table(z.columns,z.rows)",
        "'Download filtered TSV')+review267(p,z)+'</div>'+table(z.columns,z.rows)",
    )
    s = once(
        s,
        "if($('de')){\n   $('de').parentElement",
        "if($('de')){\n   $('term').maxLength=256\n   $('de').parentElement",
    )
    return s
