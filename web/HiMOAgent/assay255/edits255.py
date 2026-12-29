"""Small edits to the verified probe browser probe pane only."""

EDITS = [
    (
        "let state251=null",
        """const panels255=__CARDS255__
Object.assign(catalog251,panels255)
let state251=null""",
    ),
    ("spot:'Spot ID'}", "spot:'Spot ID',taqman:'TaqMan assay ID'}"),
    (
        " const options=rna?",
        """ const extra=panels255[k],taq=card.platform==='GPL19162',circ=card.platform==='GPL19978'
 const names={...fields251,...(taq?{target:'miRNA ID'}:circ?{target:'circRNA ID'}:extra?{source:'miRNA ID'}:{})}
 const options=extra?['any',...extra.fields]:rna?""",
    ),
    (" const examples=rna?", " const examples=extra?extra.examples:rna?"),
    (" const countTitle=rna?", " const countTitle=taq?'RT pre-amp pool':rna?"),
    (
        " sel('where251','Search by',options.map(v=>opt(v,fields251[v])).join(''))+",
        " (options.length>2?sel('where251','Search by',options.map(v=>opt(v,names[v])).join('')):'')+",
    ),
    (
        " sel('kind251',countTitle,opt('',rna?'All types':'All repertoires')+Object.entries(card.kinds).map(([v,n])=>opt(v,v+' ('+fmt(n)+')')).join(''))+",
        """ (Object.keys(card.kinds).length?sel('kind251',countTitle,opt('',taq?'All pools':rna?'All types':'All repertoires')+Object.entries(card.kinds).map(([v,n])=>opt(v,(v==='unlisted'?'Unspecified':v)+' ('+fmt(n)+')')).join('')):'')+""",
    ),
    ("  $('where251').value=state.field", "  if($('where251'))$('where251').value=state.field"),
    ("  $('kind251').value=state.kind", "  if($('kind251'))$('kind251').value=state.kind"),
    ("row.matched.map(x=>fields251[x])", "row.matched.map(x=>names[x])"),
    ("  const label=rna?", "  const label=taq?'miRNA ID':circ?'circRNA ID':extra?'Target':rna?"),
    (
        "  const facts=rna?",
        "  const facts=taq?['TaqMan '+row.taqman,row.pool?'Pool '+row.pool:'Pool unspecified']:circ?[row.build]:extra?[]:rna?",
    ),
    ("  const extras=rna?", "  const extras=extra?[]:rna?"),
    (
        "   '<div class=\"detail251\"><span>'+label+",
        "   (row.target===row.source&&extra?'<div class=\"detail251\">miRNA ID</div>':'<div class=\"detail251\"><span>'+label+",
    ),
    ("+more(extras)+'</div>'+", "+more(extras)+'</div>')+"),
    ("  state.field=$('where251').value", "  state.field=$('where251')?.value||'any'"),
    ("  state.kind=$('kind251').value", "  state.kind=$('kind251')?.value||''"),
    (
        "+button('next251','Next'):'')+'<a href=",
        """+button('next251','Next'):'')+link({...base(),view:'original251',term,field,kind,scope},'Probe list XLSX')+'<a href=""",
    ),
    (
        "    (rna?'':'<div>Aliases",
        """    (taq&&!n&&/^[0-9]{1,5}$/.test(term)?'<div>TaqMan IDs use all six digits, including leading zeros.</div>':'')+
    (rna||extra?'':'<div>Aliases""",
    ),
    (" $('kind251').onchange=search", " if($('kind251'))$('kind251').onchange=search"),
    (" $('where251').onchange=()=>", " if($('where251'))$('where251').onchange=()=>"),
    (
        "description.textContent=[row.alias?",
        "description.textContent=[row.taqman?'TaqMan '+row.taqman:'',row.build,row.alias?",
    ),
    (
        '\'<div class="bk-line"><label>Exact identifier<input',
        """'<div class="bk-line"><label>'+(extra&&!taq&&!circ?'Exact miRNA ID':'Exact identifier')+'<input""",
    ),
]
