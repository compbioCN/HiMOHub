from scores import *
import hashlib
m=pd.read_table('materials.tsv').set_index('contrast')
v=pd.read_table('final_programs.tsv').drop_duplicates('contrast').set_index('contrast')
records=[]
for k in m.index:
 fn='methylation_'+k
 local=Path('regions')/(fn+'.db')
 db=local if local.exists() else SRC/(fn+'.db')
 record=json.loads(db.with_suffix('.json').read_text())
 opt=record['details']
 assert int(opt['n1'])==v.loc[k,'n_case'] and int(opt['n2'])==v.loc[k,'n_ref'],k
 assert opt['adjustment']==v.loc[k,'adjust'],k
 with closing(sqlite3.connect(db.resolve().as_uri()+'?mode=ro&immutable=1',uri=True)) as con:
  assert con.execute('pragma quick_check').fetchone()==('ok',)
  num,sig,minp,maxp,minq,maxq=con.execute('select count(*),sum(q<0.05),min(p),max(p),min(q),max(q) from results').fetchone()
  assert num==record['dataset']['n']==m.loc[k,'bins'] and 0<=minp<=maxp<=1 and 0<=minq<=maxq<=1
  p,q=np.array(con.execute('select p,q from results').fetchall()).T
  assert np.max(np.abs(q-st.false_discovery_control(p)))<1e-12
 records.append(dict(contrast=k,n_case=opt['n1'],n_ref=opt['n2'],adjust=opt['adjustment'],bins_fdr05=sig,revision=opt.get('revision',''),db=str(db),sha256=hashlib.sha256(db.read_bytes()).hexdigest()))
r=pd.DataFrame(records);assert len(r)==95 and sum(r.revision!='')==9
new=m.drop(columns=['n_case','n_ref','adjust','bins_fdr05','max_effect_error']).reset_index().merge(r,on='contrast',validate='one_to_one')
write(new,'final_materials')
for name in ['final_programs','final_ifn_vs_s100']:
 df=pd.read_table(name+'.tsv').drop(columns=['bins_fdr05','max_effect_error']).merge(r[['contrast','bins_fdr05']],on='contrast',validate='many_to_one')
 assert np.isfinite(df.loc[df.eligible,['p','q','se','effect']]).all().all()
 assert np.max(np.abs(df.loc[df.eligible,'q']-st.false_discovery_control(df.loc[df.eligible,'p'].values)))<1e-8
 write(df,name)
print(len(new),new.bins.sum(),new.bins_fdr05.sum())
