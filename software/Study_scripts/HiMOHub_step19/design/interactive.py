"""Build the self-contained browser for Figure 1B from aggregate public counts."""

import csv, json
from pathlib import Path

D = Path(__file__).resolve().parent


def read(name):
    with (D / "public" / f"{name}.tsv").open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


regions = read("clusterRegions")
classes = read("classes")
clusters = {r["cluster"]: r for r in read("clusters")}
wheel = read("wheel")
names = dict(
    zip(
        "T MonoMac Epithelial Neuron B Fibroblast NK Plasma Oligodendrocyte Endothelial Mural Astrocyte OPC Microglia DC Neutrophil Hepatocyte Adipocyte Mast Platelet Melanocyte Eosinophil ILC Erythroid Chondrocyte Mesothelial Basophil Cholangiocyte Glia HSPC Cardiomyocyte Stellate Odontoblast".split(),
        "T cells|Monocytes and macrophages|Epithelial cells|Neurons|B cells|Fibroblasts|NK cells|Plasma cells|Oligodendrocytes|Endothelial cells|Mural cells|Astrocytes|OPCs|Microglia|Dendritic cells|Neutrophils|Hepatocytes|Adipocytes|Mast cells|Platelets and megakaryocytes|Melanocytes|Eosinophils|ILCs|Erythroid cells|Chondrocytes|Mesothelial cells|Basophils|Cholangiocytes|Other glia|HSPCs|Cardiomyocytes|Stellate cells|Odontoblasts".split(
            "|"
        ),
    )
)
lookup = {x["lineage"]: x for x in classes}
data = {}
for i, w in enumerate(wheel):
    id = w["cluster"]
    r = clusters[id]
    L = w["lineage"]
    a = lookup[L]
    assert (
        r["lineage"] == L
        and abs(float(w["degrees_clockwise_from_top"]) - (i + 0.5) * 360 / 258) < 1e-5
    )
    obj = data.setdefault(
        L,
        dict(
            name=names[L],
            id=L,
            c=int(a["cell"]),
            n=int(a["nucleus"]),
            sources=int(a["source_groups"]),
            start=i,
            k=[],
        ),
    )
    site = {}
    for z in regions:
        if int(z[id]):
            site.setdefault(z["region"], [0, 0])[int(z["modality"] == "nucleus")] = int(z[id])
    c = int(r["cell"])
    n = int(r["nucleus"])
    assert (
        [sum(v[j] for v in site.values()) for j in (0, 1)]
        == [c, n]
        == [int(w["cells"]), int(w["nuclei"])]
    )
    obj["k"].append(
        dict(
            id=id,
            name=r["name"],
            c=c,
            n=n,
            sources=int(r["source_groups"]),
            site=site,
            mode=w["composition"],
        )
    )
assert len(data) == 33 and len(clusters) == len(wheel) == 258
for L, q in data.items():
    assert len(q["k"]) == int(lookup[L]["named_clusters"])
    for key in "cn":
        assert sum(r[key] for r in q["k"]) == q[key]
assert sum(q["c"] + q["n"] for q in data.values()) == 23031807
page = """<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none';script-src 'unsafe-inline';style-src 'unsafe-inline'">
<title>HiMOHub | Cells and nuclei by cluster</title>
<style>
*{box-sizing:border-box}body{font:15px/1.4 Arial,sans-serif;margin:0;background:#f3f6f8;color:#101724}header{background:#191e3a;color:white;padding:13px 3vw;display:flex;align-items:center;gap:14px}header b{font-size:20px}header span{border-left:1px solid #92a3ba;padding-left:14px}main{max-width:1650px;margin:auto;padding:18px 2.3vw}h1{font-size:clamp(22px,2.1vw,34px);margin:0 0 12px}h2{margin:0;font-size:20px}h3{font-size:16px;margin:14px 0 5px}p{margin:5px 0 9px}.columns{display:grid;grid-template-columns:1.4fr 1fr;gap:16px;align-items:start}section{background:white;padding:16px;border:1px solid #d9e2e8;border-radius:9px;min-width:0}.key{display:flex;gap:11px 21px;flex-wrap:wrap;font-weight:bold}.key b{display:inline-block;width:13px;height:13px;border-radius:2px;vertical-align:-1px;margin-right:6px}.scroll{overflow:auto;max-height:232px;border-bottom:1px solid #d8e4e7}svg{width:100%;display:block;min-width:590px}svg text{font:14px Arial;fill:#101724}.center text{font-weight:bold;font-size:16px;text-anchor:middle}.focus text,.sector:hover text{font-weight:bold}.focus .edge,.sector:is(:hover,:focus) .edge{stroke:#19294b;stroke-width:2;fill-opacity:.15}.sector,.tick,tbody tr[data-id]{cursor:pointer}.tick:hover,.tick.picked{stroke:#101724;stroke-width:1.3}input,select{font:inherit;border:1px solid #9fb6c2;width:100%;padding:8px;border-radius:4px;background:white;color:#101724}.controls{display:grid;grid-template-columns:1fr 1.28fr;gap:10px;margin-bottom:12px}label{font-weight:bold}label>*{margin-top:4px;font-weight:normal}table{width:100%;font-size:14px;border-collapse:separate;border-spacing:0;font-variant-numeric:tabular-nums}td,th{padding:6px 5px;text-align:right;border-top:1px solid #dfe6ea;vertical-align:middle}th{background:#eff4f6;position:sticky;top:0;z-index:1}td:first-child,th:first-child{text-align:left}tr[data-id]:hover,tr.sel{background:#e6f4f1}button{padding:0;text-align:left;border:0;background:none;color:#133f72;font:inherit;cursor:pointer}button:hover{text-decoration:underline}.strip{background:#726BAE;min-width:50px;display:block;height:9px}.strip b{height:100%;background:#60A897;display:block}.details{margin-top:16px;border-top:3px solid #60A897;padding-top:11px}#selname{font-size:18px}#sub{background:#f2f5fa;padding:5px 10px;text-align:center;border-radius:3px;min-height:31px}.guide{border-top:1px solid #dce5ed;padding-top:8px;font-size:14px}.guide p{margin:5px 0}.wide{overflow:auto}#sites{max-height:166px}#classcount,#stats{font-size:14px}#chosen{width:100%;display:flex;height:10px;margin:9px 0 7px}#chosen button{height:100%;border-right:2px solid white;flex:1}#chosen .current{outline:2px solid #172647;outline-offset:1px}button:focus-visible,select:focus-visible,input:focus-visible{outline:2px solid #11659b}@media(max-width:1120px){.columns{grid-template-columns:1fr}.scroll{max-height:280px}}@media(max-width:530px){.controls{grid-template-columns:1fr}header{font-size:13px}section{padding:10px}.key{font-size:14px}}@media print{body{background:white}header{background:none;color:black}.columns{display:block}.scroll{max-height:none}svg{min-width:0}section{break-inside:avoid}}
</style>
<header><b>HiMOHub</b><span>Human inflammation atlas &nbsp; / &nbsp; Figure 1B</span></header>
<main><h1>23,031,807 profiles across 33 cell classes</h1>
<div class="columns">
<section><div class="key"><span><b style="background:#60A897"></b>18,770,949 cells</span><span><b style="background:#726BAE"></b>4,260,858 nuclei</span><span>258 named clusters</span></div>
<div class="wide"><svg id="plot" viewBox="0 0 770 422" role="group" aria-label="Cell classes and named clusters. Select a sector to explore its clusters."></svg></div>
<p id="sub">Select a class or an outer tick to explore its profiles.</p>
<div class="guide"><p><b>Inner ring</b> &nbsp; All profiles split into cells and nuclei.</p>
<p><b>Class sectors</b> &nbsp; Wider sectors contain more named clusters. The radial lengths give cell and nuclear fractions within each class. Labels give total profiles.</p>
<p><b>Outer ticks</b> &nbsp; Each tick represents one cluster. Ticks run clockwise from low to high nuclear fraction within each class.</p>
<div class="key"><span><b style="background:#60A897"></b>Cells &gt;90% (167)</span><span><b style="background:#726BAE"></b>Nuclei &gt;90% (76)</span><span><b style="background:#F5BC6E"></b>Both ≥10% (15)</span></div></div></section>
<section>
<div class="controls"><label>Cell class<select id="classes"></select></label><label>Find a cluster<input id="search" type="search" placeholder="e.g. LYVE1, goblet or T.03" autocomplete="off"></label></div>
<h2 id="heading"></h2><p id="classcount"></p><div id="chosen" aria-label="Expanded cluster ticks"></div>
<div class="scroll" id="results"></div>
<div class="details" aria-live="polite"><h2 id="selname"></h2><p id="stats"></p>
<h3>Cluster profiles by anatomical source</h3><div class="scroll" id="sites"></div></div>
</section></div>
<p class="guide">Counts describe sampling in the integrated atlas. A profile represents a cell or nucleus. A participant can contribute many profiles. Source groups combine related projects. Unspecified sites are retained in totals.</p>
</main><script>
'use strict';
const data=__DATA__, list=Object.values(data), all=list.flatMap(q=>q.k.map(r=>({...r,L:q.id}))), $=id=>document.getElementById(id);
const color={Cell:'#60A897',Nucleus:'#726BAE',Mixed:'#F5BC6E'},C=color.Cell,N=color.Nucleus;
const fmt=x=>x.toLocaleString('en-US'), esc=s=>String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;');
const xy=(r,t)=>[385+r*Math.sin(t*Math.PI/180),211-r*Math.cos(t*Math.PI/180)];
function arc(a,b,i,o,fill,attr=''){
 if(b-a<.000001||o-i<.000001)return '';
 const big=b-a>180?1:0;
 return '<path d="M'+xy(o,a)+' A'+o+' '+o+' 0 '+big+' 1 '+xy(o,b)+' L'+xy(i,b)+' A'+i+' '+i+' 0 '+big+' 0 '+xy(i,a)+' Z" fill="'+fill+'" '+attr+'/>';
}
function draw(){
 const step=360/258, split=360*18770949/23031807;
 let html=arc(0,split,57,68,C)+arc(split,360,57,68,N)+'<g class="center"><text x="385" y="206">33 cell</text><text x="385" y="226">classes</text></g>';
 let seen=0;
 for(const q of list){
  const right=q.start<129, sign=right?1:-1, row=right?seen:32-seen;
  const a=q.start*step,b=a+step*q.k.length,r=74+86*q.c/(q.c+q.n);
  const y=17+388*row/(right?15:16), x=385+sign*(199-35*((y-211)/194)**2);
  const name=({MonoMac:'Mono./macrophages',Platelet:'Platelets/MKs',Oligodendrocyte:'Oligodendrocytes'})[q.id]||q.name;
  html+='<g class="sector" data-l="'+q.id+'" id="sec'+q.id+'" tabindex="0" role="button" aria-label="'+q.name+'"><title>'+q.name+' · '+fmt(q.c)+' cells · '+fmt(q.n)+' nuclei</title>';
  html+=arc(a+.2,b-.2,74,r,C)+arc(a+.2,b-.2,r,160,N)+arc(a+.12,b-.12,72,161,'#132848','class="edge" fill-opacity="0"');
  html+='<polyline points="'+xy(183,(a+b)/2)+' '+x+','+y+'" fill="none" stroke="#507391"/>';
  html+='<text text-anchor="'+(right?'start':'end')+'" x="'+(x+sign*5)+'" y="'+(y+5)+'">'+name+' '+fmt(q.c+q.n)+'</text>';
  q.k.forEach((t,i)=>{html+='<g data-id="'+t.id+'"><title>'+esc(t.name)+' · '+fmt(t.c+t.n)+'</title>'+arc(a+(i+.065)*step,a+(i+.935)*step,165,181,color[t.mode],'class="tick" id="tick'+t.id+'"')+'</g>'});
  html+='</g>';seen++;
 }
 $('plot').innerHTML=html;
 $('classes').innerHTML=list.slice().sort((a,b)=>a.name.localeCompare(b.name)).map(q=>'<option value="'+q.id+'">'+q.name+'</option>').join('');
}
function row(name,c,n,id=''){
 return '<tr '+(id?'data-id="'+id+'"':'')+'><td>'+name+'</td><td>'+fmt(c)+'</td><td>'+fmt(n)+'</td><td><span class="strip" title="'+(100*n/(c+n)).toFixed(2)+'% nuclei"><b style="width:'+100*c/(c+n)+'%"></b></span></td></tr>';
}
function table(col,rows){
 return '<table><thead><tr><th>'+col+'</th><th>Cells</th><th>Nuclei</th><th>Split</th></tr></thead><tbody>'+rows+'</tbody></table>';
}
function select(id,query='',scroll=true){
 const r=all.find(t=>t.id===id),q=data[r.L], rows=query?matches(query):q.k;
 document.querySelector('.details').hidden=false;$('chosen').hidden=false;
 $('classes').value=q.id;
 document.querySelectorAll('.picked,.focus').forEach(el=>el.classList.remove('picked','focus'));
 $('sec'+q.id).classList.add('focus');$('tick'+id).classList.add('picked');
 $('heading').textContent=q.name;
 $('classcount').textContent=fmt(q.c)+' cells · '+fmt(q.n)+' nuclei · '+q.k.length+' clusters · '+q.sources+' source groups';
 $('chosen').innerHTML=q.k.map(t=>'<button class="'+(t.id===id?'current':'')+'" style="background:'+color[t.mode]+'" data-id="'+t.id+'" aria-label="'+esc(t.name)+'" title="'+t.id+' · '+esc(t.name)+'"></button>').join('');
 $('results').innerHTML=table(query?rows.length+' search results':'Named cluster',rows.map(t=>row('<button>'+esc(t.name)+'<br><b>'+t.id+'</b></button>',t.c,t.n,t.id)).join(''));
 $('results').scrollTop=0;
 const current=$('results').querySelector('[data-id="'+id+'"]');
 if(current){current.classList.add('sel');if(scroll)$('results').scrollTop=Math.max(0,current.getBoundingClientRect().top-$('results').getBoundingClientRect().top-55);}
 $('selname').textContent=r.name+' ('+id+')';
 $('stats').textContent=fmt(r.c+r.n)+' profiles · '+fmt(r.c)+' cells · '+fmt(r.n)+' nuclei · '+(100*r.n/(r.c+r.n)).toFixed(2)+'% nuclei';
 const sites=Object.entries(r.site).sort((a,b)=>(b[1][0]+b[1][1])-(a[1][0]+a[1][1]));
 $('sites').innerHTML=table('Source',sites.map(([s,[c,n]])=>row(esc(s==='No site'?'Unspecified':s),c,n)).join(''));$('sites').scrollTop=0;
 $('sub').textContent=q.name+' · '+fmt(q.c+q.n)+' profiles · '+(100*q.n/(q.c+q.n)).toFixed(2)+'% nuclei';
}
function first(q){return q.k.slice().sort((a,b)=>b.c+b.n-a.c-a.n)[0].id}
function choose(id){$('search').value='';select(id)}
function matches(s){return all.filter(t=>[t.name,t.id,data[t.L].name].join(' ').toLowerCase().includes(s.toLowerCase()))}
$('classes').onchange=()=>choose(first(data[$('classes').value]));
$('search').oninput=()=>{let s=$('search').value.trim(),hits=matches(s);if(!s)choose(first(data[$('classes').value]||data.MonoMac));else if(hits.length)select(hits[0].id,s,false);else {$('results').textContent='No matching clusters. Try a marker or a cluster ID.';$('results').scrollTop=0;document.querySelector('.details').hidden=true;$('chosen').innerHTML='';$('heading').textContent='Search all clusters';$('classcount').textContent='';$('classes').selectedIndex=-1}};
$('results').onclick=e=>{const row=e.target.closest('[data-id]');if(row)choose(row.dataset.id)};
$('chosen').onclick=e=>{if(e.target.dataset.id)choose(e.target.dataset.id)};
$('plot').onclick=e=>{let t=e.target.closest('[data-id]'),g=e.target.closest('[data-l]');if(t)choose(t.dataset.id);else if(g)choose(first(data[g.dataset.l]))};
$('plot').onkeydown=e=>{if(e.target.dataset.l&&['Enter',' '].includes(e.key)){e.preventDefault();choose(first(data[e.target.dataset.l]))}};
draw();choose('MonoMac.13');
</script></html>"""
out = D.parent / "release" / "Atlas_clusters_19.html"
assert not out.is_symlink()
out.write_text(
    page.replace("__DATA__", json.dumps(data, separators=(",", ":")).replace("<", "\\u003c"))
)
print(out, out.stat().st_size)
