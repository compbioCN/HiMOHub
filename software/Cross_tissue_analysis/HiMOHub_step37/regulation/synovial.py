from shared import *
import sys, os, scipy.sparse as sp
work=Path.cwd()
sys.path.insert(0,str(ext.resolve()))
os.chdir(ext)
import multiome
os.chdir(work)
counts=sp.load_npz(ext/'tables/synovium_counts.npz').toarray()
peaks=read(ext/'tables/synovium_peaks.tsv.gz').peak.to_numpy()
y,n=multiome.collapse(peaks,counts)
m=read(ext/'tables/synovium_atac.tsv')
x=pd.DataFrame(y[:,n>0],index=m['sample'],columns=multiome.gen[n>0])
for j in (ext/'input').glob('scATAC_243917_*'):
 a=x.loc[read(j/'design.tsv')['sample'],read(j/'features.tsv').symbol]
 np.testing.assert_array_equal(a.values,read(j/'matrix.tsv.gz',header=None).T.values)
x.to_csv('synovium.tsv.gz',sep='\t')
print(x.shape)
