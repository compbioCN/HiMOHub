def sync(s, old):
    def sub(src, a, b):
        assert src.count(a) == 1, a
        return src.replace(a, b)

    s = sub(s, " let idx=String(t.idx),seq=0", " let carry274=null\n let idx=String(t.idx),seq=0")
    s = sub(
        s,
        "state251=null\n  pick111=null;rank=''",
        "state251=null;carry274=null\n  pick111=null;rank=''",
    )
    s = sub(
        s,
        "group=par.get('field')\n     second=par.get('gene2')",
        """group=par.get('field')
     if(m.strata274?.includes(group))carry274={field:group}
     second=par.get('gene2')""",
    )
    s = sub(
        s,
        "bind('group',group,v=>{group=v;draw()})",
        """bind('group',group,v=>{
    group=v
    if(m.strata274?.includes(v))carry274={field:v}
    else if(carry274)carry274=v?{field:v}:null
    draw()
   })""",
    )
    s = sub(
        s,
        "  if(form&&pick111){",
        """  if(form&&m.strata274){
   const f=form.elements.field.value
   if(m.strata274.includes(f)||Object.hasOwn(m.fields,f)){
    if(m.strata274.includes(f)||m.strata274.includes(group))group=f
    carry274={field:f,a:form.elements.a?.value,b:form.elements.b?.value}
   }else carry274=null
  }
  if(form&&pick111){""",
    )
    s = sub(
        s,
        "new Set(pick111?.picks.keys()),pick111)",
        "new Set(pick111?.picks.keys()),pick111,carry274)",
    )
    old = sub(
        old, "chosen=new Set(),pick111=null){", "chosen=new Set(),pick111=null,carry274=null){"
    )
    anchor = "if(scoped111&&(scoped111.local||chosen.size)){"
    old = sub(
        old,
        anchor,
        """if(carry274&&categories.includes(carry274.field)){
 const {field:f,a,b}=carry274
 const unchanged=scoped111?.groups?.field===f&&a&&b&&scoped111.groups.a===a&&scoped111.groups.b===b
 if(!unchanged||!(scoped111.local||chosen.size)){
  field.value=f
  if(a&&a!==b&&[a,b].every(t=>Object.hasOwn(data.fields[f],t))){first=a;second=b;controls()}
  else change()
  return
 }
}
"""
        + anchor,
    )
    return s, old
