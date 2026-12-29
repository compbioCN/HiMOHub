from base import *
import sys
sys.path.insert(0,str(V/'clinical28'))
import extract as ms
def prep():
 t,_,m,_,u=pd.read_pickle(V/'clinical28/private/inputs.pkl')
 _,x=pd.read_pickle(R/'cellular_landscape/phenotype/private/IBD.pkl');x=x.loc[t.index]
 en=pd.read_table(R/'reference_atlas/core/ensembl.tsv').drop_duplicates('gene',keep=False).set_index('gene').id
 keep={en[k]:k for k in genes if k in en}
 y=ms.counts(ms.P/next(iter(ms.files)),keep).loc[m.index]
 blood=ms.counts(ms.paths[ms.blood],keep)
 blood.index=blood.index.str.extract('^MSCCR_reGRID_([0-9]+)$',expand=False)
 blood=blood.loc[u.index]
 t['site']=t.tissue.str.replace('ileum neoterminal','ileum')
 m['visit_key']=m.pid;m['injury']=m.nancy/4
 print(t.dx.value_counts(),m.dx.value_counts(),x.shape,y.shape,blood.shape)
 print('sites',t.site.value_counts(),m.site.value_counts())
 pd.to_pickle((t,m,x.loc[:,x.columns.intersection(genes)].copy(),y,blood),P/'clinical.pkl')
if __name__=='__main__':prep()
