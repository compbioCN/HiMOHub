from info import *
from scipy.stats import t as dist, false_discovery_control

p = R / "core/evidence.py"
s = p.read_text()
s = s.replace(
    "def eight():",
    """def dots(a,z):
 for i in range(len(z)):
  for j in range(len(z.columns)):
   if z.iloc[i,j]<.05:a.text(j,i,'*',ha='center',va='center',weight='bold',size=10,path_effects=[pe.withStroke(linewidth=1.2,foreground='white')])
def corner(a,q,key='q',x=1):
 a.text(x,1.025,f'{key} = {q:.2g}',va='bottom',ha='right',transform=a.transAxes,size=9)
def eight():""",
)
s = s.replace(
    "L.append(('hits2.tsv.gz','All selected",
    "corner(a,m.adj.iloc[0]);L.append(('hits2.tsv.gz','q tests recurrence across diagnoses. All selected",
)
s = s.replace(
    "L.append(('hits2.tsv.gz','STAT1",
    "dots(a,hits[hits.gene=='STAT1'].pivot(index='dx',columns='cluster',values='q').rename(index=dx,columns=short).reindex_like(h));L.append(('hits2.tsv.gz','Asterisks indicate within-contrast BH q < 0.05. STAT1",
)
s = s.replace(
    "  for j,k in enumerate(syms):",
    "  a.text(.99,1.03,'q < 0.05',transform=a.transAxes,ha='right')\n  for j,k in enumerate(syms):",
)
s = s.replace("  h=hits[hits.cluster==other];", "  h=hits[hits.cluster==other];").replace(
    " for i,(ge,cl,title)",
    "  dots(a,h.pivot(index='gene',columns='dx',values='q').rename(columns=dx).reindex_like(w))\n for i,(ge,cl,title)",
)
s = s.replace(
    "forest(a,h.logFC,h.lo,h.hi,h.dx.map(dx),np.where(h.logFC>0,RED,BLUE))",
    "forest(a,h.logFC,h.lo,h.hi,h.dx.map(dx),np.where(h.logFC>0,RED,BLUE));corner(a,h.adj.iloc[0])",
)
s = s.replace(
    "def eleven():",
    """def eleven():
 from scipy.stats import t as dist,false_discovery_control as bh
 for c,m,l0,h0,df in [('all','before','l0','h0',u.retained),('omit','after','lo','hi',u.retained-1)]:
  tstat=np.abs(u[m])*2*dist.ppf(.975,df)/(u[h0]-u[l0]);u[c+'_p']=2*dist.sf(tstat,df);u[c+'_q']=bh(u[c+'_p'])
 save(u,'omission_p.tsv')""",
)
s = s.replace(
    "  L.append(('recomputed.tsv',", "  corner(a,w.p.iloc[0],'Full P');L.append(('recomputed.tsv',"
)
s = s.replace(
    "  L.append((D/'effects.tsv',",
    "  a.set_yticks(np.arange(len(t)),[id[4:]+(' *'if prob<.05 else '')for id,prob in zip(t.project,t.p)]);L.append((D/'effects.tsv',",
).replace("Held-out effects,", "Asterisks denote nominal two-sided P < 0.05. Held-out effects,")
s = s.replace(
    "  L.append((D/'omission_check.tsv',",
    "  a.text(.5,1.02,f'P {t.all_p:.2g} / {t.omit_p:.2g}',ha='center',transform=a.transAxes);L.append(('omission_p.tsv',",
).replace(
    "Equal-source average", "Two-sided t test P before and after deletion. Equal-source average"
)
s = (
    s.replace("Recompute',(10,10,3,14)", "Recompute',(11,11,3,14)")
    .replace("ge,(15,8,3,13)", "ge,(15,11,3,13)")
    .replace("short(cl),(11,8,3,13)", "short(cl),(11,10,3,13)")
    .replace("'PLAC8 in MNPs',(16,9,3,15)", "'PLAC8 in MNPs',(16,11,3,15)")
    .replace("ge+' · '+title,(14.5,9,3.5,13)", "ge+' · '+title,(14.5,11,3.5,13)")
)
p.write_text(s)
p = R / "core/twelve.py"
s = p.read_text().replace(
    "p=Page(",
    """def bound(a,v,s='q'):
 a.text(.98,1.03,('q < 0.05' if v is None else s+' ≤ '+format(float(v),'.2g') if float(format(float(v),'.2g'))>=v else s+' ≤ '+format(float(v),'.7g')),ha='right',transform=a.transAxes)
p=Page(""",
)
s = s.replace("a.set(xlabel='Array (SD)'", "bound(a,None);a.set(xlabel='Array (SD)'")
s = s.replace("'Multicohort tissue programs'", "'Tissue programs at q < 0.05'").replace(
    "'Concordant platforms'", "'Both platforms at q < 0.05'"
)
s = (
    s.replace(" if i==3:key(a,['Array','RNA'],[PURPLE,TEAL],2,(.5,.999))", " bound(a,None)")
    .replace("(19,8,4,12)", "(19,11,4,12)")
    .replace("(23,8,4,11)", "(23,11,4,11)")
    .replace(" r=g[g.lead==k]", " bound(a,None);r=g[g.lead==k]")
    .replace("a.scatter(r.healthy,", "bound(a,None);a.scatter(r.healthy,")
    .replace("'Control labels',(14,8,3,12)", "'Control labels',(14,11,3,12)")
    .replace("t,(13.2,9,3.3,11)", "t,(13.2,11,3.3,11)")
    .replace(" v=r[r.both", " bound(a,None);v=r[r.both")
)
s = s.replace("Paired assay means", "Purple, microarray. Teal, sequencing. Paired assay means")
p.write_text(s)
