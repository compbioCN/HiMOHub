from load28 import *
sys.path.insert(0,str(B/'regulatory_evidence/spatial'))
import extract as v
v.M=P/'space';v.M.mkdir(exist_ok=True)
g=pd.read_table(D.parent/'endotypes28/public/Gradient28_tree.tsv')
g=g[g.branch.notna()|g.program.eq('IFN response')]
v.genes=sorted(set('|'.join(g.genes).split('|')+(' '.join(v.proxy)).split()+panels['Shared']))
for k in ['347797','202011','318039','277435']:v.ten(k)
v.skin();v.gland()
