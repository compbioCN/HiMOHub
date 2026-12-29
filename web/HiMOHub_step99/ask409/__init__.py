"""Study-specific spatial donor review. Install after S403."""

from functools import wraps
from pathlib import Path
from workflows356 import replace
from ask403 import response as prior
from . import scope, response

D = Path(__file__).resolve().parent


def install(a):
    old = a.run
    if getattr(a, "_donor409_installed", False) or getattr(old, "_donor409", False):
        return

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if chart is None:
            state = scope.resolve(question, history)
            if isinstance(state, scope.Donor):
                return response.answer(a, question, history, state, emit)
            if state:
                return prior.answer(a, question, history, state, False, emit)
        return old(question, online, emit, history, chart)

    run._donor409 = True
    a.run = run
    a._donor409_installed = True


def server_patch(src, once):
    tag = "import ask403\nask403.install(assistant65)"
    return once(src, tag, tag + "\nimport ask409\nask409.install(assistant65)")


def agent(js):
    js = replace(js, "&&!d.spot403)return", "&&!d.spot403&&!d.donor409)return")
    js = replace(js, "'split398','spot403']", "'split398','spot403','donor409']")
    js = replace(js, "|398|403)$/.test(d.version)", "|398|403|409)$/.test(d.version)")
    tag = "   if(d.spot403){"
    js = replace(
        js,
        tag,
        """   if(d.donor409){
     const r=d.donor409
     const public_question=d.records[0]?.title||r.x+' + '+r.y+' · spatial donor records'
     if(!rows.length)return {...fields,task:'unavailable',public_question,model_status:r.issue||'no_records'}
     return {...fields,task:'spatial_donor_records',mode:r.mode,public_question,
         direction_rule:rows[0].choices.length?'Lesional median minus nonlesional median across all records of this donor.':'Same-donor record values only.',
         test_basis:'Record choices describe one donor. A spot can contain multiple cells. No paired test across sections.'}
   }
"""
        + tag,
    )
    tag = "   if(info.task==='spatial_codetection'){"
    js = replace(
        js,
        tag,
        r"""   if(info.task==='spatial_donor_records'){
     const z=d.records[0].stats
     lines.push(z.source_url,new URL(z.tables.sections,location.origin).href)
     for(const s of z.sections)lines.push([s.id,s.source,s.condition,
        s.both===null?'Not measured':s.both+'/'+s.jointly_measured+' ('+num(s.joint_pct)+'%)',
        new URL(s.url,location.origin).href,new URL(s.spots_url,location.origin).href].join(' · '))
     for(const pair of z.choices)lines.push([pair.case,pair.ref,num(pair.delta_pp)+' pp',new URL(pair.url,location.origin).href].join(' · '))
     return lines.join('\n\n')
   }
"""
        + tag,
    )
    tag = "     if(data.spot403&&data.records?.length){"
    js = replace(js, tag, (D / "donor.js").read_text() + tag)
    return js


def build(out, *, assets=None):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    name = "agent65.js"
    origin = Path((assets or {}).get(name, D.parents[1] / "HiMOHub_step403" / "public" / name))
    (out / name).write_text(agent(origin.read_text()))
    return {name: out / name}
