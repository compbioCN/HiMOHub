"""Literature access is a per-question choice or an explicit per-chat opt-in."""

import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE.parents[1] / "HiMOHub_step71/public"

# Shared with the client. Bound all gaps, and keep denials ahead of positive requests.
_OFFLINE = (
    r"\b(?:off[ -]?line|no (?:web|internet|network)|(?:local|database|hi[ ]?mohub|(?:on[ -]?)?platform) (?:data |results |evidence )?only)\b",
    r"\b(?:no|not|never|don'?t|do not|cannot|can'?t|won'?t|without|skip|avoid|disable|stop|exclude|omit|turn off|opt out of|refrain from)\b.{0,54}\b(?:web|internet|network|online|external|pubmed|europe ?pmc|papers?|publications?|articles?|literature|brows\w*|search\w*|look ?up|retriev\w*)\b",
    r"\b(?:web|internet|network|online|external|pubmed|europe ?pmc|literature)(?: search| lookup)? (?:off|disabled|not needed)\b",
    r"\b(?:only|just|limit(?:ed)? to|stick to|stay (?:within|in)|solely)\b.{0,24}\b(?:hi[ ]?mohub|local|(?:this |the )?(?:database|platform)|internal|on[ -]?site)\b",
    r"(?:不(?!同|足|一致|均|等|平衡)|别|无须|无需|免去|跳过|禁止|关闭|停用|取消|禁用|停止|避免|拒绝|切勿|勿|不要|不用|无).{0,20}(?:联网|上网|连网|外网|网络|网页|站外|外部|在线|文献|论文|检索|搜索|查网|pubmed|europe ?pmc)",
    r"(?:仅[限用看查]?|只(?:需|用|查|看|想|在|从|要|根据|考虑|基于|使用|依赖|参考|分析)|限于|限定在).{0,14}(?:本地|本库|本站|本平台|站内|本数据库|数据库|平台内|已有数据|现有数据|本身数据|hi[ ]?mohub|当前数据库|当前平台|当前图|库内)",
    r"(?:离线|断网|(?:联网|网络|在线|文献|论文|pubmed)(?:检索|搜索|查询)?(?:模式)?(?:关掉|关闭|取消|停用|禁用|不要|不用|不需要))",
)
NEG = "(?:" + "|".join(_OFFLINE) + ")"
_DENY = re.compile(NEG, re.I)
# Only direct requests opt in for a single turn. A question about what papers
# exist, a DOI, or a PubMed link alone is not an instruction to go online.
POS = (
    r"(?:^|[，。！？,;.!?；:\n])\s*(?:(?:please|can you|could you|would you|please also|also|then|now)\s+){0,3}"
    r"(?:search|look up|find|retrieve|check|consult|browse|query|fetch)\b[^?.!;\n]{0,55}\b(?:papers?|pubmed|literature|publications?|articles?|europe ?pmc|the web|online)\b"
    r"|(?:^|[，。！？,;.!?；:\n])\s*(?:(?:请|帮我|麻烦|再|也|同时|能否|可以|继续|另外|现在|并|用|去|在|一下|顺便)){0,6}"
    r"(?:(?:查|找|搜|检索|查询|搜索|调阅|查阅)[^。？！；\n]{0,40}(?:文献|论文|pubmed|europe ?pmc)|"
    r"(?:联网|上网|在线|pubmed|europe ?pmc)(?:去|帮我|中|上)?(?:查|找|搜|检索|查询|搜索|调阅|查阅)|(?:文献|论文)(?:检索|搜索|查询))"
)


def offline(q):
    import unicodedata

    clean = unicodedata.normalize("NFKC", q).replace("’", "'").replace("‘", "'").replace("ʼ", "'")
    return bool(_DENY.search(re.sub(r"\s+", " ", clean)))


def install(agent):
    """Never turn a false API flag on. Even a stale true flag loses to an explicit denial."""
    old = agent.run
    if getattr(old, "privacy81", False):
        return

    def run(question, online=False, emit=None, history=(), chart=None):
        return old(question, online is True and not offline(question), emit, history, chart)

    run.privacy81 = True
    agent.run = run


def once(s, a, b):
    if s.count(a) != 1:
        raise ValueError((a[:80], s.count(a)))
    return s.replace(a, b)


def put(out, name, s):
    p = out / name
    if p.exists() and p.read_text() == s:
        return
    q = p.with_suffix(".tmp.js")
    q.write_text(s)
    q.replace(p)


def build(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    s = (SRC / "memory66.js").read_text()
    s = once(s, "const fresh=(online=false)=>", "const fresh=()=>")
    s = once(
        s,
        "title:'New chat',turns:[],draft:'',online",
        "title:'New chat',turns:[],draft:'',online:false",
    )
    s = once(
        s,
        "      storage=window.sessionStorage;",
        """      storage=window.sessionStorage;
      // An opener can copy its entire sessionStorage into a new same-origin tab.
      const tabKey='himohub.research81.tab'
      let token=storage.getItem(tabKey)
      if(window.opener&&window.opener!==window){
        try{
          if(window.opener.sessionStorage.getItem(tabKey)===token){
            forget();token=null
          }
        }catch{}
      }
      if(!token)storage.setItem(tabKey,fresh().id)""",
    )
    s = once(
        s,
        "({...c,turns:c.turns.filter(valid)",
        "({...c,online:c.online&&c.optIn81===c.id,turns:c.turns.filter(valid)",
    )
    s = once(
        s,
        "online:input.online});",
        "online:input.online&&input.optIn81===active().id,optIn81:input.optIn81});",
    )
    s = once(
        s,
        "    if(typeof fields.online==='boolean')c.online=fields.online;",
        """    if(typeof fields.online==='boolean'){
      c.online=fields.online&&fields.optIn81===true
      c.optIn81=c.online?c.id:null
    }""",
    )
    s = once(s, "draft:c.draft,online:c.online", "draft:c.draft,online:c.online,optIn81:c.optIn81")
    s = once(s, "    const online=active().online;\n", "")
    s = once(s, "chats=[fresh(online)]", "chats=[fresh()]")
    s = once(s, "chats=[fresh(active().online)]", "chats=[fresh()]")
    s = once(s, "newChat:()=>select(fresh(active().online))", "newChat:()=>select(fresh())")
    s = once(
        s,
        "    if(!active().online)save();\n    else if(state!=='memory')state='session';",
        "    save();",
    )
    put(out, "memory66.js", s)

    s = (SRC / "chat66.js").read_text()
    s = once(
        s,
        " let pending=null;",
        """ let pending=null;
 const deny81=new RegExp("""
        + json.dumps(NEG)
        + """,'i')
 const request81=new RegExp("""
        + json.dumps(POS)
        + """,'i')
 const clean81=q=>q.normalize('NFKC').replace(/[’‘ʼ]/g,"'").replace(/\\s+/g,' ')""",
    )
    s = once(
        s,
        "   if(form.id==='rq'){\n     const box=",
        """   online.autocomplete='off'
   online.title='Search publications with public keywords for this chat'
   function setLiterature81(value){
     memory.update({online:value,optIn81:value})
     online.checked=value
     viewActions(other=>{if(other!==v)other.mirror()})
   }
   if(form.id==='rq'){
     const box=""",
    )
    s = once(
        s,
        "memory.update({draft:q.value,online:online.checked});",
        "memory.update({draft:q.value});",
    )
    s = once(
        s,
        "online.addEventListener('change',input);",
        "online.addEventListener('change',()=>setLiterature81(online.checked));",
    )
    s = once(
        s,
        "if(seed&&research())memory.update(seed);",
        """if(seed&&research()){
     // A shared URL may supply a draft but cannot grant an online permission.
     memory.update({draft:seed.draft,...(seed.online===false?{online:false}:{})})
   }""",
    )
    s = once(
        s,
        "     const job=pending=",
        """     const clean=clean81(question),denied=deny81.test(clean)
     if(denied&&memory.active().online)setLiterature81(false)
     const queryOnline=!denied&&(request81.test(clean)||memory.active().online)
     const job=pending=""",
    )
    a = s.index("question,!/(?:不要")
    b = s.index(",job.ctl.signal,history,chart)", a)
    s = s[:a] + "question,queryOnline" + s[b:]
    put(out, "chat66.js", s)
