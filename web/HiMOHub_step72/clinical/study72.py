"""Stable public links for the /api/compare44 gene comparison shown on /study."""

import re
from urllib.parse import urlencode


def link(args, gene=""):
    """Return the public page for one validated compare44 selection.

    Accept the query as parsed by parse_qs or a flat parameter mapping. The
    current caller already validated the selection against the study index.
    Ignore unrelated display properties and never copy arbitrary parameters.
    """

    def scalar(key, default=""):
        value = args.get(key, default)
        if isinstance(value, (tuple, list)):
            if len(value) != 1:
                raise ValueError("Expected one value for " + key)
            value = value[0]
        return str(value)

    def number(key):
        value = scalar(key)
        if not re.fullmatch("[0-9]{1,8}", value):
            raise ValueError("Invalid " + key)
        return int(value)

    if scalar("view", "genes") not in ("genes", "enrichment"):
        raise ValueError("Not a gene comparison")
    params = {"id": number("id"), "tab": "genes"}
    reverse = scalar("reverse", "0")
    if reverse not in ("0", "1"):
        raise ValueError("Invalid direction")
    model = scalar("model")
    if model:
        if not re.fullmatch("[A-Za-z0-9_.-]{1,190}", model):
            raise ValueError("Invalid model")
        params.update(model=model, reverse71=reverse)
    else:
        by = scalar("by")
        pop = scalar("population")
        if not re.fullmatch("[A-Za-z0-9_]{1,80}", by):
            raise ValueError("Invalid metadata field")
        a, b = number("a"), number("b")
        if a == b:
            raise ValueError("A comparison requires two distinct groups")
        if reverse == "1":
            a, b = b, a
        params.update(by=by, a=a, b=b)
        if pop:
            if not re.fullmatch(r"(?:lineage|local|subtype):[0-9]{1,8}", pop):
                raise ValueError("Invalid population")
            params["population"] = pop
    if gene:
        if not re.fullmatch("[A-Za-z0-9._-]{1,60}", gene):
            raise ValueError("Invalid symbol")
        params["gene"] = gene
    return "/study?" + urlencode(params)


def patch(js):
    """Patch only the published study comparison form, never its statistics."""

    def change(key, value):
        nonlocal js
        if js.count(key) != 1:
            raise ValueError("Unexpected study44.js near " + key[:60])
        js = js.replace(key, value, 1)

    # An explicit model and direction survive changes to a menu's ordering.
    # For legacy links, preserve the group order if it belongs to this model.
    change(
        "if(menu.key!==par.get('by')||model(menu,a,b)!==contrast)",
        "if(par.has('reverse71')||menu.key!==par.get('by')||model(menu,a,b)!==contrast)",
    )
    change(
        "const selected=[prev,par.get('population'),par.get('model'),abundance&&par.get('group')]",
        "const selected=[prev,par.get('model'),par.get('population'),abundance&&par.get('group')]",
    )
    change(
        """else if(c)u.population.innerHTML=opts(c.models.map(r=>[r.key,r.label+'  ('+[r.n_case,r.n_ref][+flip]+' vs '+[r.n_ref,r.n_case][+flip]+' donors)']))""",
        """else if(c)u.population.innerHTML=opts(c.models.map(r=>{
   const n=c.paired?fmt(r.n_case)+' donor pairs':fmt(flip?r.n_ref:r.n_case)+' vs '+fmt(flip?r.n_case:r.n_ref)+' donors'
   return [r.key,r.label+'  ('+n+')']
  }))""",
    )
    change(
        " let first=true\n async function run(){",
        """ let query72=(par.get('gene')||'').split(/[ ,]/)[0]
 function canRestore72(){
   if(abundance)return true
   const {m,a,b,c}=state()
   const model=par.get('model'),pop=par.get('population')
   if(par.has('reverse71')&&(!c||!['1','0'].includes(par.get('reverse71'))))return false
   if(model)return !!c&&u.population.value===model
   if(pop&&pop!==u.population.value)return false
   if(c&&pop)return true
   return (!par.has('by')||par.get('by')===m.key)&&(!par.has('a')||par.get('a')===String(a))&&(!par.has('b')||par.get('b')===String(b))
 }
 async function run(){""",
    )
    change(
        """  const search=first?(par.get('gene')||'').split(/[ ,]/)[0]:''
  first=false""",
        """  if(c&&!abundance)Object.assign(params,{model:population,reverse71:+flip})
  const search=query72""",
    )
    # Store only exact public symbols, never arbitrary text from a table filter.
    change(
        """   if(isFit&&search)View71.study""",
        """   const searchBox72=body.querySelector('.table44 input[type=search]')
   if(searchBox72)searchBox72.addEventListener('input',()=>{
     const query=searchBox72.value.trim().toUpperCase()
     const symbol=/^[A-Z0-9._-]{1,60}$/.test(query)&&d.rows.some(r=>r.gene===query)?query:''
     if(query72===symbol)return
     query72=symbol
     const url=new URL(location.href)
     if(symbol)url.searchParams.set('gene',symbol)
     else url.searchParams.delete('gene')
     history.replaceState(null,'',url.pathname+url.search+url.hash)
   })
   if(isFit&&search)View71.study""",
    )
    change(
        " if(state().c||cat.studies[id].n<=80000||par.has('a'))await run()",
        """ if(!canRestore72()){
  body.textContent='This comparison is unavailable. Choose groups and select Compare.'
  return
 }
 if(state().c||cat.studies[id].n<=80000||par.has('a'))await run()""",
    )
    return js
