"""Show a single all-matches archive alongside the unmodified page-only TSV."""

from links258 import once


def js(s):
    if "const review264=" in s:
        return s
    before = """ select.value=pick.key;input.value=initial"""
    s = once(
        s,
        before,
        before
        + """
 const review264=document.createElement('a')
 review264.className='review264'
 review264.style.cssText='white-space:nowrap;align-self:center;font-weight:600'
 review264.download='';review264.hidden=true
 const archive264=(z,count,term)=>{
  const ctx=document.querySelector('#bk31')?.study258
  if(!context258||!ctx?.matrix||!Object.hasOwn(ctx.links,z.key))return
  review264.textContent=count?'Results ZIP':'Search record ZIP'
  review264.title=(count?fmt(count)+' matching rows across all pages':'Zero matches')+' · source and filter details'
  review264.setAttribute('aria-label',review264.textContent+' · '+review264.title)
  review264.href='/api/bk31/download?'+new URLSearchParams({view:'review264',idx:ctx.idx,key:ctx.matrix,result:z.key,q:term})
  review264.hidden=false
 }
 if(context258)save.after(review264)""",
    )
    s = once(
        s,
        "prev.disabled=next.disabled=save.disabled=true",
        "prev.disabled=next.disabled=save.disabled=true\n  review264.hidden=true;review264.removeAttribute('href')",
    )
    return once(
        s,
        "const n=d.rows.length;offset=page",
        "const n=d.rows.length;offset=page\n   archive264(z,d.count,field)",
    )
