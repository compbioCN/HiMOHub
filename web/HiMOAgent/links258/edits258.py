"""Small source transforms. Abort if an upstream anchor stops being unique."""

SOURCE = r"""
// A comparison may use a project-level model or another matrix. Never infer its
// sample group from the currently selected expression matrix.
window.bkSource258=(context,id)=>{
 const source=context?.links?.[id],matrices=context?.matrices||[]
 const j=matrices.findIndex(r=>r.key===source?.matrix),row=matrices[j]
 const platform=source?.platform||''
 const suffix=platform&&!row?.label?.includes(platform)?' · '+platform:''
 if(!row)return {label:'Study level',note:'Study-level result'+suffix+' · No verified expression matrix',match:false}
 const match=row.key===context.matrix
 const name='Matrix '+(j+1)
 const columns=source.evidence==='profile_other_columns'?' · '+source.samples+' saved columns vs '+row.n+' matrix columns':
               source.evidence==='legacy_file'?' · Source file match':''
 const text=name+' · '+row.label.trim()+suffix+' · '+row.key+columns
 const link=match?'':' · <a href="/assay?'+esc(new URLSearchParams({idx:context.idx,key:row.key}))+'">Open source matrix</a>'
 return {label:name,match,note:(match?'':'<b>Other matrix</b> · ')+esc(text)+link}
}
"""
SOURCE = SOURCE.replace("note:'Study-level result'+suffix", "note:'Study-level result'+esc(suffix)")
INFO = r"""   const before258=root.study258,route=data.result258
   const approved=route&&route.saved.length===t.tables.length&&route.saved.every(id=>t.tables.includes(id))
   root.study258={idx,matrix:k||'',matrices:data.matrices,links:approved?route.links:{},focus:approved?route.focus:''}
   const labelled=id=>window.bkSource258(root.study258,id)
   const match258=data.comparisons.find(c=>labelled(c.key).match)
   de=data.comparisons.find(c=>c.key===key)?.key||match258?.key||data.comparisons[0]?.key||''
   if(key&&key!==k&&!labelled(key).match)gene=''
   if(before258){
    const address=new URL(location.href)
    address.searchParams.set('idx',idx);address.searchParams.set('key',k)
    for(const name of ['gene','gene2','field','de'])address.searchParams.delete(name)
    address.hash='';history.replaceState(null,'',address)
    root.dispatchEvent(new CustomEvent('matrix258'))
   }"""
START = r"""let m=await aux30(),k=par.get('key'),t=cat.byId[par.get('idx')??cat.bykey[k]??/^m(\d+)_[0-9a-f]{12}(?:c\d+)?$/.exec(k||'')?.[1]],g=par.get('gene')||''"""
SAVED = r""" const bk258=$('#bk31')
 if(list.length&&products31[t.idx]?.bk){
  const initial=bk258.study258||{links:{},matrices:[]}
  const params=location.hash.startsWith('#result?')?new URLSearchParams(location.hash.split('?')[1]):null
  const fromHash=params?.get('result')||params?.get('key')
  const direct=t.tables.includes(k)
  const hashKey=!direct&&t.tables.includes(fromHash)&&(!k||(!g&&initial.matrix===k))?fromHash:''
  const matching=(ctx,id)=>!!ctx?.matrix&&ctx.links[id]?.matrix===ctx.matrix
  const best=ctx=>{
   const candidates=list.filter(x=>matching(ctx,x.key))
   return (candidates.find(x=>x.source==='profiles')||candidates[0]||list[0]).key
  }
  selkey=direct?k:hashKey||best(initial)
  // A requested saved result owns its explicit query. A matrix identifier can
  // supply a feature only after exact validation in that specific source table.
  let applied=direct&&g?g:(direct&&fromHash===k||hashKey&&(!k||matching(initial,hashKey)))?params?.get('feature')||'':
              initial.focus===selkey&&matching(initial,selkey)?g.trim():''
  if(applied.length>80)applied=''
  const saved=el('details','<summary>Saved study results</summary>','source47')
  saved.id='saved47';$('#bulk').before(saved)
  const source=el('div','','origin258')
  source.style.cssText='line-height:1.5;overflow-wrap:anywhere;margin:.45rem 0'
  saved.append(source,$('#bulk'),$('#assay'))
  saved.open=!!applied||!!direct||!!hashKey||location.hash==='#saved47'
  const write=(id,term,manual)=>{
   const u=new URL(location.href)
   if(manual){
    u.searchParams.set('idx',t.idx)
    if(bk258.study258?.matrix)u.searchParams.set('key',bk258.study258.matrix)
    else u.searchParams.delete('key')
    u.searchParams.delete('gene');u.searchParams.delete('gene2')
   }
   u.hash='result?result='+enc(id)+(term?'&feature='+enc(term):'')
   history.replaceState(null,'',u)
  }
  if(applied)write(selkey,applied,false)
  const context={result:selkey,feature:applied}
  const refresh=()=>{
   const ctx=bk258.study258||initial
   const choose=$('#assay .a14key')
   if(!choose)return
   const info=window.bkSource258?.(ctx,choose.value)
   source.innerHTML=info?.note||'Study-level result'
   const any=list.some(x=>matching(ctx,x.key))
   saved.querySelector('summary').textContent='Saved study results'+(!any?' · Study level':info?.match?'':' · Other source')
   for(const option of choose.options){
    option.dataset.original258??=option.text
    const label=window.bkSource258?.(ctx,option.value)?.label||'Study level'
    option.text=label+' · '+option.dataset.original258
   }
  }
  const loading=assay14($('#assay'),list,context)
  const select=$('#assay .a14key')
  refresh()
  if(select){
   let revision=0
   const showBulk=async(term='')=>{
    const key=select.value,ticket=++revision
    $('#bulk').replaceChildren()
    if(m[key]?.source!=='bulk')return
    if(!window.bulk30)await load30('bulk30')
    if(ticket===revision)await window.bulk30($('#bulk'),key,term)
   }
   const reset=()=>{
    select.value=best(bk258.study258)
    select.dispatchEvent(new CustomEvent('change',{detail:'matrix258'}))
   }
   select.addEventListener('change',ev=>{
    refresh()
    if(ev.detail!=='matrix258')write(select.value,'',true)
    showBulk().catch(x=>err30($('#bulk'),x))
   })
   context.update=(id,text)=>write(id,text,true)
   bk258.addEventListener('matrix258',reset)
   const boot=showBulk(applied)
   await Promise.all([loading,boot])
  }else await loading
 }else if(list.length){
  if($('#bk31').childElementCount||$('#mx31').childElementCount){"""
patches = {
    "bk31.js": [
        (
            "  const draw111=array107&&pick111?featurePicker111():null",
            """  if($('de')){
   $('de').parentElement.style.cssText='min-width:0;max-width:100%;flex-wrap:wrap'
   $('de').style.cssText='min-width:0;max-width:100%;text-overflow:ellipsis'
  }
  const draw111=array107&&pick111?featurePicker111():null""",
        ),
        (
            "window.bk31=async function(root,par,t){",
            SOURCE + "window.bk31=async function(root,par,t){",
        ),
        (
            "try{data=await get({view:'info',key,idx});if(ticket!==seq)return",
            "try{const payload258=await get({view:'info',key,idx,resolve258:1,...(gene&&gene.length<=80&&/^m\\d+_/.test(key)?{feature258:gene}:{})});if(ticket!==seq)return;data=payload258",
        ),
        (
            "   de=data.comparisons.find(c=>c.key===key)?.key||data.comparisons.find(c=>c.matrix===k||m.comparisons.includes(c.key))?.key||data.comparisons[0]?.key||''",
            INFO,
        ),
        (
            "sel('de','Project comparison',data.comparisons.map(r=>opt(r.key,r.key+' · '+r.name",
            "sel('de','Project comparison',data.comparisons.map(r=>opt(r.key,window.bkSource258(root.study258,r.key).label+' · '+r.key+' · '+r.name",
        ),
        (
            "note('Stored comparisons use the indicated project cohort and scale. ')",
            "'<div data-origin258 style=\"overflow-wrap:anywhere;margin:.45rem 0;line-height:1.5\">'+window.bkSource258(root.study258,de).note+'</div>'",
        ),
        ("if(!custom)de=v;paint()", "if(!custom)de=v;term='';paint()"),
    ],
    "main.js": [
        (
            "let m=await aux30(),k=par.get('key'),t=cat.byId[par.get('idx')??cat.bykey[k]],g=par.get('gene')||''",
            START,
        ),
        (
            " if(list.length){\n  if($('#bk31').childElementCount||$('#mx31').childElementCount){",
            SAVED,
        ),
    ],
    "assay14.js": [
        (
            "async function assay14(dest,list){",
            "async function assay14(dest,list,context258=null){",
        ),
        (
            "const params=new URLSearchParams(location.hash.split('?')[1])",
            "const params=new URLSearchParams(context258||location.hash.split('?')[1])",
        ),
        (
            " select.onchange=()=>{input.value='';search()}",
            " select.onchange=()=>{input.value='';field='';remember();load(0)}",
        ),
        (
            "function search(){field=input.value.trim();remember();load(0)}",
            "function search(){field=input.value.trim();remember();context258?.update?.(select.value,field);load(0)}",
        ),
    ],
}
