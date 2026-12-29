import openpyxl as o,pandas as pd,numpy as np
s=o.load_workbook('proteome.xlsx',read_only=True,data_only=True)['All proteins']
d=pd.DataFrame([list(x[:5])+[x[7],x[9],x[18]] for x in s.iter_rows(min_row=9,values_only=True)],columns=['author_hit','ratio','neglog_p','measured','coverage','symbols','majority','z_difference'])
d['row']=d.index+9
d.to_csv('all.tsv',sep='\t',index=False)
print(d.shape,d.coverage.value_counts(),d.author_hit.value_counts(),d.measured.value_counts().head())
print(d[d.symbols.str.contains('S100A8|S100A9|S100A12|IFIT|STAT1|OASL|CXCL10',na=False)].drop(columns=['majority']).to_string(index=False))
