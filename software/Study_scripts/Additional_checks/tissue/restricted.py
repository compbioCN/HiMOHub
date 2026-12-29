"""Additional comparisons in Supplementary Table 2. Run beside direct_test.py on Supplementary Fig. 20 aggregate inputs."""
from direct_test import compare,pd,O
from scipy.stats import false_discovery_control
def restrictions():
 p=pd.read_table(O/'programs.tsv')
 s=pd.read_table(O/'direct_scores.tsv')
 out=[]
 for desc,z in [('Outside the epithelial theme',p.theme.ne('Epithelium')),('Coordinated',p.coordinated),('Bulk recurrent',p.bulk_pan_q<.05)]:
  for j in ['Matched','Additional']:
   x=compare(s[s.program.isin(p.short[z])],j)
   x.insert(0,'programs',int((z & p.short.isin(s.program)).sum()))
   x.insert(0,'selection',desc)
   out.append(x)
 t=pd.concat(out,ignore_index=True)
 i=t.measure.str.contains('-')
 t.loc[i,'q_contrast18']=false_discovery_control(t.loc[i,'p'].values)
 return t
def paired():
 import numpy as np
 from scipy.stats import norm
 p=pd.read_table(O/'programs.tsv')
 s=pd.read_table(O/'direct_scores.tsv')
 out=[]
 for panel in ['Matched','Additional']:
  def paired_drops(mask):
   u=[]; t=compare(s[s.program.isin(p.short[mask])],panel,u)
   return t['drop'].values[-3:],u
  orig,j=paired_drops(p.short.notna())
  for label,z in [('Coordinated',p.coordinated),('Bulk recurrent',p.bulk_pan_q<.05)]:
   val,j2=paired_drops(z)
   dif=val-orig
   var=np.zeros(3)
   for a,b in zip(j,j2):
    m=len(a);t=(b-a)[:,-3:]
    var+=(m-1)/m*((t-t.mean(0))**2).sum(0)
   for m,d,se in zip(['E-M','E-T','M-T'],dif,np.sqrt(var)):
    out.append([panel,label,m,d,se,d-1.95996398454*se,d+1.95996398454*se,2*norm.sf(abs(d/se))])
 t=pd.DataFrame(out,columns=['panel','selection','contrast','change_from_full','se','lo','hi','p'])
 t['q_contrast12']=false_discovery_control(t.p)
 return t
def omit():
 p=pd.read_table(O/'programs.tsv')
 s=pd.read_table(O/'direct_scores.tsv')
 out=[]
 for j in ['Matched','Additional']:
  for name in p.short[p.bulk_pan_q<.05]:
   x=compare(s[s.program.isin(p.short[(p.bulk_pan_q<.05)&(p.short!=name)])],j)
   out.append([j,name,x['drop'].values[-1]])
 return pd.DataFrame(out,columns=['panel','omitted','M_minus_T'])
if __name__=='__main__':
 for name,f in [('rankchecks',restrictions),('paired',paired),('omit',omit)]:
  f().to_csv(O/(name+'.tsv'),sep='\t',index=False,float_format='%.12g')
