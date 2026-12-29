from analyze import *
import gzip,csv,re
def metadata():
    manifest=pd.read_table(D.parents[1]/'source_registry/tables/manifest.tsv')
    f=manifest.loc[manifest.path.str.endswith('/GSE283945_series_matrix.txt.gz'),'path'].iloc[0]
    rows=list(csv.reader(gzip.open(f,'rt'),delimiter='\t'))
    md={}
    for r in rows:
        if not r:continue
        if r[0] in ['!Sample_title','!Sample_geo_accession']:md[{'!Sample_title':'sample','!Sample_geo_accession':'field'}[r[0]]]=r[1:]
        if r[0]=='!Sample_characteristics_ch1':md[r[1].split(': ')[0]]=[z.split(': ',1)[1] for z in r[1:]]
    a=pd.DataFrame(md)
    b=read('visium_inventory').query('study=="GSE283945"')
    x=b[['field','unit']].merge(a,on='field',how='left',validate='1:1')
    assert x.disease.eq('CD').all()
    x['specimen']=x['sample'].str.replace('TIP535_1','TIP535').str.replace('TIP535_2','TIP535')
    save(x,'cd_metadata')
if __name__=='__main__':metadata()

def crosswalk():
    import hashlib,sys
    source=Path(sys.argv[1]) if len(sys.argv)>1 else Path('spatial55_suppl.xlsx')
    assert hashlib.sha256(source.read_bytes()).hexdigest()=='a3f40ac9255d3b04b744268e33d285e83f12319f9a256551be6526ee91512d20'
    meta=pd.read_excel(source,sheet_name='CLINICAL_METADATA',header=1)
    vis=meta.loc[meta.Experiment.eq('10X Visium (Spatial Transcriptomics)')].copy()
    vis=vis.rename(columns={'Hashing Code or Slide ID (ST)':'slide','Study Code':'code'})
    def number(t):return re.sub('[^0-9]','',str(t))
    def cross(row):
        if '/' in row['sample'] and row['sample'].startswith('BAY'):return 'mixed specimen',None,None
        nm=number(row['sample'])
        y=vis.loc[vis.code.map(number).eq(nm) | vis.code.map(lambda z:re.split('[_ ]',str(z))[-2] if '_' in str(z) and len(re.split('[_ ]',str(z)))>=3 else '').eq(nm)]
        if len(y)!=1:return 'no unique match',None,None
        r=y.iloc[0]
        if vis.slide.eq(r.slide).sum()!=1:return 'shared slide code',r.slide,None
        if r.Disease!='CD':return 'other diagnosis',None,None
        return 'retained',r.slide,r['Epithelial Status']
    a=read('cd_metadata')
    a[['status','slide','epithelial_status']]=[cross(r) for _,r in a.iterrows()]
    assert a[a.status.eq('retained')].slide.is_unique
    save(a[['field','unit','fistula type','slide','status','epithelial_status']],'cd_crosswalk')
if __name__=='__main__':crosswalk()
