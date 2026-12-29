"""Review direct links to discovery or screening studies and to other selected studies."""
from select55 import *
A=R/'source_registry/tables'
a=read(O/'source_audit.tsv')
d=read(O/'source_means.tsv').query('primary')
b=read(A/'studies.tsv').set_index('project')
s=pd.read_table(A/'geo_samples.tsv.gz',usecols=['project','sample_id','biosample','sra_experiment'],keep_default_na=False)
q=read(A/'overlap_pairs.tsv')
bulk=set(read(R/'figure_drawing/work/recurrence/bulk.tsv').project)|set(read(C/'bulk_context_sources.tsv').project)|set(read(C/'bulk_split_sources.tsv').project)
atlas=set(a[a.discovery_or_screen].project)
base=bulk|atlas
other=set(d.project)
def tokens(frame, key):
    return set('|'.join(frame[key].astype(str)).split('|'))-{''}
out=[]
for r in d.itertuples():
    ref=base|(other-{r.project})
    raw=b.loc[[r.project]]
    x=b.loc[b.index.isin(ref)]
    y=s[s.project==r.project]
    z=s[s.project.isin(ref)]
    direct=set(q[q.project_a==r.project].project_b)|set(q[q.project_b==r.project].project_a)
    keys=['bioproject','pmid','doi','aliases']
    metadata=set.union(*(tokens(raw,k) for k in keys),{r.project.split('/')[-1]})
    comparator=set.union(*(tokens(x,k) for k in keys),{k.split('/')[-1] for k in ref})
    vals=dict(project=r.project,discovery_and_screen_accessions=len(base),with_registry_record=len(set(x.index)&base),BioProject=raw.bioproject.iloc[0],accession_or_metadata_matches='|'.join(sorted(metadata&comparator)),linked_sources='|'.join(sorted(direct&ref)),article_links=a.loc[a.project==r.project,'links'].iat[0])
    for k in ['sample_id','biosample','sra_experiment']:
        vals[k+'_available']=len(tokens(y,k))
        vals[k+'_matches']=len(tokens(y,k)&tokens(z,k))
    out.append(vals)
audit=pd.DataFrame(out);save(audit,'registration_check')
print(audit.drop(columns='article_links').to_string(index=False))
assert not audit.accession_or_metadata_matches.any() and not audit.linked_sources.any() and not audit.filter(regex='_matches$').iloc[:,1:].values.any()
