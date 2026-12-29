"""Generate the disclosure-safe Supplementary Table 7 workbook and verify every exported cell."""
from pathlib import Path
import math, os, re, zipfile, numbers
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
from openpyxl import Workbook,load_workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.utils import get_column_letter
from openpyxl.styles import Font,PatternFill,Alignment
from openpyxl.worksheet.hyperlink import Hyperlink
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'release'/'Program_evidence.xlsx'
OUT.parent.mkdir(exist_ok=True)
def table(name,fields=None):
    a=pd.read_table(ROOT/(name+'.tsv'),keep_default_na=False,na_values=['','NA'])
    return a[fields.split()].copy() if fields else a
def check_q(frame,num):
    a=frame.dropna(subset=['p'])
    assert len(a)==num==frame.q.count()
    assert np.allclose(a.q,false_discovery_control(a.p.to_numpy()),rtol=1e-6,atol=1e-14)
def numeric(x):
    return isinstance(x,numbers.Real) and not isinstance(x,bool)

NAVY='132E4E'; BLUE='20639B'; MINT='00736E'; PLUM='774E85'; DARK='142F46'
def build():
    labels=dict(cluster='Cell population',program='Program',subset='Study subset',endpoint='Endpoint',sources='Source groups',positive='Positive estimates',mean='Mean effect',lo='95% CI lower',hi='95% CI upper',p='P',p_sign='Sign test P',q='BH q',q_by_subset_cell='BH q within subset and cell type',modality='Assay',project='Project',source_id='Source group',contrast='Contrast',case='Case group',reference='Reference group',tissue='Tissue or material',n1='Case donors',n2='Control donors',n_case='Case n',n_ref='Reference n',added='New linkage',discovery='Program discovery',previous_multicell='Prior coordination',origin_prior='Prior source mapping',pooled_prior='Prior pooled analysis',legacy_DE_source='Prior donor DE',genes='Gene symbols',symbols='Gene symbols',gse='GEO series',eligible='Eligible',ci_low='95% CI lower',ci_high='95% CI upper',se='Standard error',df='Residual df',scale='Matrix scale',adjust='Model adjustment',adjustment='Model adjustment',tested='CpGs tested',bins='Eligible regions',bins_fdr05='Regions with q < 0.05',promoter_cpg='TSS CpGs',promoter_genes='TSS genes',covered_genes='Genes covered',total_genes='Genes in list',n_background='Background genes',n_probes='Panel probes',effect='Effect',raw_effect='Raw effect',background_effect='Background effect',IFN_genes='IFN genes',S100_genes='S100 genes',ifn='IFN effect',s100='S100 effect',n_ifn='IFN genes',n_s100='S100 genes',context_1='Compartment 1',context_2='Compartment 2',effect1='Effect in 1',effect2='Effect in 2',n_shared_probes='Shared CpGs',shared_probes='Shared CpGs',loo_min='Omission minimum',loo_max='Omission maximum',methylation='Methylation series',genes_IFN='IFN genes',genes_S100='S100 genes',nonzero_IFN='IFN genes detected',nonzero_S100='S100 genes detected',delta_IFN='Δ IFN',delta_S100='Δ S100',delta='Δ (IFN − S100)',p_exact='Permutation P',terms='HC3 model terms',hc3_delta='HC3 effect',hc3_lo='HC3 95% CI lower',hc3_hi='HC3 95% CI upper',hc3_p='HC3 P',hc3_q='HC3 BH q',n='Analysis units',odds_ratio='Geometric mean OR',odds_ratio_lo='OR 95% CI lower',odds_ratio_hi='OR 95% CI upper',record='Analysis unit',group_code='Specimen context',num='MH numerator',den='MH denominator',log2odds='Log₂ OR',test='RNA target',n_genes='Assay genes',common_genes='Shared genes',fluorescence_cells='Fluorescence cells',rna_cells='RNA cells',matched='Linked cells',used='Retained cells',n_fields='Retained fields',units='Analysis units',r='Association estimate',target='Fluorescence channel',family='Correction family',weights='Gene weighting',fields='Fields',weight='Reference weight',gene='Gene symbol',n_pairs='Twin pairs',n_lineages='Cell fractions')
    endpoints={'IFN_intensity':'Δ IFN intensity','S100_intensity':'Δ S100 intensity','IFN_allocation':'Δ IFN myeloid weight','S100_allocation':'Δ S100 myeloid weight','IFN_M':'Δ IFN in myeloid cells','IFN_T':'Δ IFN in T cells','S100_M':'Δ S100 in myeloid cells','S100_T':'Δ S100 in T cells','gap':'Δ weight gap','average_gap':'Mean weight gap','IFN_overall':'IFN weight','S100_overall':'S100 weight','gap_overall':'Mean weight gap','gap_case':'Case weight gap','gap_ref':'Control weight gap','gap_interaction':'Δ weight gap'}
    labels.update(endpoints)
    pages=[]
    survey=table('donor/summary')
    contrasts=table('donor/matched_contrasts','project case reference tissue modality n1 n2 source_id added IFN_intensity S100_intensity IFN_allocation S100_allocation IFN_M S100_M IFN_T S100_T average_gap gap discovery previous_multicell origin_prior pooled_prior')
    weights=table('donor/source_weights','subset source_id IFN_overall S100_overall gap_overall gap_case gap_ref gap_interaction')
    mpanel=table('methyl/final_programs','gse contrast program tissue eligible covered_genes total_genes n_probes n_background scale effect ci_low ci_high p q se df raw_effect background_effect genes')
    mfocus=table('methyl/final_ifn_vs_s100','gse contrast tissue case reference n_case n_ref scale eligible IFN_genes S100_genes effect ci_low ci_high p q se ifn s100 adjust')
    mint=table('methyl/matched_interactions','gse context_1 context_2 case reference program n_case n_ref eligible scale effect ci_low ci_high p q se df effect1 effect2 shared_probes covered_genes total_genes n_background n_probes adjustment genes')
    matched=table('donor/matched_effects')
    x=table('donor/crosscheck').drop(columns=['id','key'])
    allocation=table('spatial/allocation');group=table('spatial/allocation_specimens')
    summary=table('spatial/summary');specimens=table('spatial/specimens')
    linkage=table('spatial/linkage')
    for d,n in [(survey,4595),(matched,30),(x,6),(mpanel,4505),(mfocus,93),(mint,510),(allocation,9)]:
        check_q(d,n)
    assert len(mpanel)==8075 and mpanel.gse.nunique()==64 and mpanel.contrast.nunique()==95
    assert linkage.used.sum()==847698 and linkage.n_fields.sum()==541 and linkage.units.sum()==24
    assert len(group)==93 and len(contrasts)==54 and len(weights.query("subset=='All'"))==42
    src={s:f'R{i:02d}' for i,s in enumerate(sorted(set(contrasts.source_id)),1)}
    assert set(weights.source_id)==set(src)
    roster=table('donor/contrasts','project case reference tissue modality class_design paired case_donors reference_donors profiles models source_id added discovery previous_multicell control_design eligible_source')
    assert roster.project.nunique()==83 and len(roster)==131
    for a in sorted(set(roster.source_id)-set(src)):
        src[a]=f'R{len(src)+1:02d}'
    assert len(src)==76
    for col in ['paired','added']:roster[col]=roster[col].astype(bool)
    roster['matched']=roster[['project','case','reference','tissue','modality']].apply(tuple,axis=1).isin(set(contrasts[['project','case','reference','tissue','modality']].apply(tuple,axis=1)))
    assert roster.matched.sum()==54
    labels.update({'class_design':'Design','case_donors':'Case donors','reference_donors':'Reference donors','profiles':'Cells or nuclei','models':'Population models','control_design':'Case–control design','eligible_source':'Source retained'})
    # Only study-level IDs and generated table-specific codes are published.
    contrasts['added']=contrasts.added.astype(bool)
    summary['analysis']=summary.analysis.replace({'skin LS minus NL':'Lesional minus nonlesional'})
    def add(name,d,blurb,color,custom=None):
        t=d.copy()
        for col,ds in {'source_id':src,'endpoint':endpoints,'subset':{'Added unused':'Added outside primary rosters','Additional donor comparisons outside the discovery and tissue analyses':'Added outside all four rosters','Added':'New clinical linkage','Earlier':'Earlier comparisons'},'cluster':{'MonoMac':'Monocytes and macrophages','Total':'All captured populations','B':'B cells','T':'T cells','DC':'Dendritic cells','ILC':'Innate lymphoid cells','NK':'Natural killer cells','OPC':'Oligodendrocyte precursors'},'modality':{'cell':'scRNA-seq','nucleus':'snRNA-seq'},'test':{'pair':'S100A8 and S100A9'}}.items():
            if col in t:t[col]=t[col].replace(ds)
        if 'record' in t:
            t['record']=['U%02d'%int(v) for v in t.record]
        if 'group_code' in t:
            t['group_code']=t.group_code.map({'HC':'Non-IBD colon','UC':'UC colon','CD':'Crohn disease colon','LS':'Lesional skin','NL':'Nonlesional skin','Failure':'UC colon','Non_failure':'UC colon'})
            assert t.group_code.notna().all()
        colnames={**labels,**(custom or {})}
        names=[colnames.get(k,k.replace('_',' ').capitalize()) for k in t]
        assert len(names)==len(set(names)),name
        pages.append((name,t,names,blurb,color))
    add('RNA matched',matched,'Donor-matched T cells and monocytes or macrophages. BH across 30 source-level tests.',BLUE)
    add('RNA contrasts',contrasts,'Fifty-four contrasts. Each donor contributes both lineages. R codes join to RNA sources.',BLUE)
    add('RNA sources',weights,'Weights by source and subset. Select All for 42 nonduplicated source groups.',BLUE)
    add('RNA designs',roster,'All 131 donor contrasts. Sample sizes precede selection for paired lineages.',BLUE,{'matched':'Both lineages analyzed'})
    add('RNA survey',survey,'Case versus study control. All 85 programs, with BH across 4,595 tests from ≥5 sources.',BLUE)
    add('RNA by assay',table('donor/assays'),'Full IFN and S100 programs by assay. BH across ten tests from ≥5 source groups.',BLUE)
    add('RNA genes',table('donor/signatures'),'Eighty-five full programs and two additional disjoint panels used in RNA matched.',BLUE)
    add('RNA TSS',x,'Six RNA comparisons restricted to promoter-represented genes. Separate BH for six primary and six HC3 tests.',BLUE)
    add('RNA TSS genes',table('donor/crosscheck_genes'),'Independent intersections by biological context. All listed symbols were measured in RNA.',BLUE,{'n':'Gene count'})
    omitted=table('donor/crosscheck_omissions').merge(table('donor/crosscheck','key project cluster'),on='key',validate='many_to_one')
    add('RNA omissions',omitted[['context','project','cluster','panel','omitted_gene','nonzero_donors','gene_delta','gap_after_omission']],'RNA TSS sensitivity to omitting each transcript. Each estimate uses the same donors.',BLUE,{'gene_delta':'Gene expression Δ','gap_after_omission':'Δ (IFN − S100) after omission'})
    add('DNA studies',table('methyl/final_materials','gse contrast tissue case reference n_case n_ref scale adjust tested bins bins_fdr05 promoter_cpg promoter_genes'),'Ninety-five methylation comparisons across 64 GEO series. Contrast identifies the model.',MINT)
    add('DNA methylation',mpanel,'All 8,075 contrast–program combinations. BH across 4,505 eligible promoter tests.',MINT)
    add('DNA IFN and S100',mfocus,'Relative promoter methylation of IFN minus S100. BH across 93 eligible comparisons.',MINT)
    add('DNA shared panel',table('methyl/shared_panel'),'Four selected comparisons restricted to 66,425 shared CpGs. Post hoc P values are unadjusted.',MINT)
    add('DNA omissions',table('methyl/shared_genes'),'Individual gene effects and the shared panel estimate after removing that gene.',MINT,{'omitted_effect':'Effect after omission'})
    add('DNA interactions',mint,'Case–reference effect in compartment 1 minus that in compartment 2. BH across 510 tests.',MINT)
    add('DNA twins',table('methyl/cotwin_mean'),'Four sorted fractions averaged within each twin. Twelve discordant pairs. Separate BH family.',MINT)
    add('Spatial linkage',linkage,'Cell matching and denominators for three CosMx studies. Retained cells passed joint QC.',PLUM)
    add('Spatial allocation',allocation,'S100 transcript allocation across fluorescence gates. BH across nine sign-flip tests.',PLUM,{'effect':'Mean log₂ OR','lo':'Log₂ OR 95% CI lower','hi':'Log₂ OR 95% CI upper'})
    add('Spatial sites',table('spatial/paired_site'),'Lesional versus nonlesional ratios of transcript odds ratios. Two-sided sign flips with BH across three paired tests.',PLUM)
    add('Spatial specimens',group,'Specimen-level transcript allocation. Paired skin sites share the same U code.',PLUM)
    add('Spatial associations',summary,'Transcript scores versus fluorescence within cells or among neighbors. See Definitions.',PLUM)
    add('Spatial estimates',specimens,'Field-averaged associations by specimen. U codes join to Spatial specimens.',PLUM)
    add('Spatial genes',table('spatial/genes'),'The common panel included 11 IFN genes and 11 S100 program genes.',PLUM)
    add('Spatial full panels',table('spatial/panel_allocation'),'Sensitivity using all measured S100 genes per study. Separate BH across nine tests.',PLUM,{'effect':'Mean log₂ OR','lo':'Log₂ OR 95% CI lower','hi':'Log₂ OR 95% CI upper'})
    return pages
def glossary():
    return [
    ('General','Scientific scope','The analyses link inflammatory RNA programs to promoter methylation and spatial fluorescence. They use public human data and do not establish causation.'),
    ('General','Rows and accessions','A project is a study accession. Repeated comparisons, cell populations and specimen types may reuse participants. Never sum sample sizes to count people.'),
    ('General','P, BH q, CI','P denotes a two-sided test. BH q is a Benjamini–Hochberg adjusted P value within the stated family. Confidence intervals are nominal 95% intervals.'),
    ('General','Blanks and lists','Blank cells indicate missing, inapplicable or untested values. Zero is numeric. Vertical bars separate gene symbols or accessions.'),
    ('RNA','Project and source group','An R code groups linked projects within this workbook. We averaged contrasts within each project and then projects within each source. Each source contributes equally.'),
    ('RNA','Source subsets','New clinical linkage denotes additional donor comparisons in the same atlas. Earlier comparisons and new linkages can be pooled. Blood and tissue subsets can share sources.'),
    ('RNA','Design eligibility','Both lineages analyzed indicates inclusion in RNA matched. Case–control contrasts exclude at-risk donors as cases. GSE171213 was set aside for possible overlap.'),
    ('RNA','Prior rosters','Primary rosters cover program discovery, prior coordination and prior source mapping. The fourth roster covers exploratory pooled lineage analyses. We also excluded earlier donor comparisons from these restricted sets.'),
    ('RNA','Δ and expression units','Δ means case minus reference. We averaged log₂(1 + counts per million) across covered genes. Donor pseudobulks use high-confidence named cells or nuclei. A score needs ≥80% coverage.'),
    ('RNA','Matched expression','IFN denotes the interferon response. The matched comparison excludes ANKRD22 from both programs and UTY from S100. Myeloid cells are pooled monocytes and macrophages.'),
    ('RNA','Intensity and weight','Intensity is the equal mean of myeloid and T-cell scores in the same donor. Myeloid weight is the myeloid score divided by their sum. It does not estimate cell abundance.'),
    ('RNA','Weight gap','The gap is S100 weight minus IFN weight. Mean gap averages cases and study controls equally. Δ weight gap subtracts the control gap from the case gap.'),
    ('RNA','Source tests','A two-sided one-sample t test compares the source mean with zero. Sign test P uses an exact binomial test among nonzero source estimates. Positive counts refer to source groups.'),
    ('RNA','Survey correction','BH q covers all eligible survey tests. The final column gives separate adjustment within the specified subset and cell population. The survey uses the 85 full panels.'),
    ('RNA','TSS subset','TSS denotes the transcription start site. Each panel contains symbols with eligible promoter probes in both methylation cohorts of that context. The RNA comparisons involve separate study samples.'),
    ('RNA','TSS statistics','Each donor contributes the IFN score minus the S100 score. Two-sided Welch tests compare donors. HC3 denotes heteroscedasticity-consistent model errors. Exact P enumerates assignments for fewer than 20 donors.'),
    ('RNA','SLE and UC','SLE is systemic lupus erythematosus. UC is ulcerative colitis. RNA across captured populations and methylation in whole mucosa represent different cell mixtures. The UC epithelial analysis reuses one study.'),
    ('DNA','Regional eligibility','Eligible 1-kb genomic bins contain at least three tested CpGs. Region counts use BH within each contrast. Regional significance was not required for promoter analysis.'),
    ('DNA','Promoter score','We averaged autosomal TSS200 and TSS1500 CpG measurements per gene. Background genes were matched by probe number and CpG island fraction. Each covered gene contributed equally.'),
    ('DNA','Effect and scale','Effect is the case–reference difference in relative promoter methylation. Raw minus background gives the adjusted program effect. Only beta-scale results can be converted to percentage points.'),
    ('DNA','Models and sample counts','Models used the listed adjustments and fixed effects for matched pairs. Case and reference n count observations in the fit. A participant can contribute to several contrasts.'),
    ('DNA','Eligibility','Program tests require at least five genes and at least half the panel. IFN minus S100 tests omit ANKRD22 and require at least 15 genes in each panel. Tests use residual t distributions.'),
    ('DNA','Shared probes','The shared-panel effects are IFN minus S100. Omission bounds span the estimates after removing one gene at a time. The two UC studies were reported in one publication.'),
    ('DNA','Matched interaction','The interaction tests a difference of case–reference effects across two compartments from the same participants, using their common probes. Positive values favor the first compartment.'),
    ('Spatial','Study units','GSE234713 has nine colon specimens. GSE283625 includes eight participants with UC. GSE314158 has paired lesional and nonlesional skin from seven participants with psoriasis. U codes are local to these tables.'),
    ('Spatial','RNA and fluorescence','The common assay measured 849 transcript targets. CD45 and pan-cytokeratin (PanCK) define relative fluorescence. The IFN and S100 scores measure RNA rather than protein abundance.'),
    ('Spatial','Allocation and OR','OR is the field-stratified Mantel–Haenszel odds ratio. The target transcript count is contrasted with the other nine S100 genes in PanCK-high versus CD45-high gates. OR > 1 favors the PanCK-high gate.'),
    ('Spatial','MH terms','For counts a and b in the PanCK-high gate and c and d in the CD45-high gate, MH numerator = Σ(ad/n) and denominator = Σ(bc/n). n is the four-count total per field.'),
    ('Spatial','Specimens and sources','We averaged log₂ ORs across paired skin sites within participants and then across units within each study. Exponentiating the mean and t interval gives the geometric OR and interval.'),
    ('Spatial','Association estimates','Within-field partial correlations adjust for transcript depth, cell area, DAPI, local density and position. Program differences subtract correlations. Fields receive equal weight within each specimen.'),
    ('Spatial','Near minus distant','The neighborhood measure contrasts the six nearest neighbors with ranks 19–24 and adjusts for index-cell channels. Rank is not an absolute distance.'),
    ('Spatial','Inference','Exact two-sided sign flips use source units within each study. Pooled and paired-site analyses have separate BH families for the CD45 minus PanCK contrast and individual channels, split by gene weighting.'),
    ('Spatial','Sensitivity','Full-panel allocation uses the measured genes specific to each study. It compares the target with all measured S100 genes except S100A8 and S100A9 on the same cells.')]
def clean(x):
    if pd.isna(x):return None
    if hasattr(x,'item'):x=x.item()
    if isinstance(x,str):
        if len(x)>32000 or re.search(r'(?:/home/|/tmp/|/storage/|\bGSM\d+|\bsc_[0-9a-f]{6,}|@|^=)',x):
            raise ValueError('Non-public or unsafe text')
    if isinstance(x,float):assert np.isfinite(x)
    return x
def make(pages):
    b=Workbook(write_only=True)
    b.properties.creator='HiMOHub'
    b.properties.title='Supplementary Table 7 and source data for Supplementary Fig. 34'
    b.properties.subject='Inflammatory gene programs across assays'
    def sheet(title,color,freeze='B2'):
        w=b.create_sheet(title)
        w.sheet_view.showGridLines=False;w.sheet_view.zoomScale=90
        w.sheet_properties.pageSetUpPr.fitToPage=True
        w.sheet_properties.tabColor=color
        w.freeze_panes=freeze;w.print_title_rows='1:1'
        w.page_setup.orientation='landscape';w.page_setup.fitToWidth=1;w.page_setup.fitToHeight=0
        return w
    def template(w,bg,fg=DARK,size=11,bold=False,wrap=True,fmt='General',under=None):
        z=WriteOnlyCell(w)
        z.font=Font(name='Arial',size=size,color=fg,bold=bold,underline=under)
        z.fill=PatternFill('solid',fgColor=bg)
        z.alignment=Alignment(vertical='center',wrap_text=wrap)
        z.number_format=fmt
        return z._style
    def cell(w,val,sty):
        z=WriteOnlyCell(w,value=val)
        if isinstance(val,str):z.data_type='s'
        z._style=sty
        return z
    guide=sheet('Read me',NAVY,'B5')
    for k,width in zip('ABC',[30,14,109]):guide.column_dimensions[k].width=width
    title=template(guide,NAVY,'FFFFFF',14,True)
    subtitle=template(guide,'E4EFF7',NAVY,11,True)
    for i,v in enumerate(['Supplementary Table 7  |  Evidence for inflammatory programs across assays','Source data for Supplementary Fig. 34  •  HiMOHub','Select a worksheet name below. Definitions lists the units, model terms and correction families.'],1):
        guide.merged_cells.add(f'A{i}:C{i}')
        guide.row_dimensions[i].height=31 if i==1 else 25
        guide.append([cell(guide,v,title if i==1 else subtitle)])
    guide.append([cell(guide,x,template(guide,NAVY,'FFFFFF',11,True)) for x in ['Worksheet','Rows','Contents']])
    guide.row_dimensions[4].height=24
    defs=pd.DataFrame(glossary(),columns=['Assay','Term','Interpretation'])
    pages=[('Definitions',defs,list(defs),'Scientific definitions and limits of interpretation.',NAVY)]+pages
    for j,(name,d,columns,description,color) in enumerate(pages,5):
        bg='F1F6FA' if j%2 else 'FFFFFF'
        link=cell(guide,name,template(guide,bg,color,11,True,under='single'))
        link.hyperlink=Hyperlink(ref=f'A{j}',location=f"'{name}'!A1",display=name)
        guide.append([link,cell(guide,len(d),template(guide,bg,fmt='#,##0')),cell(guide,description,template(guide,bg))])
        guide.row_dimensions[j].height=34
        s=sheet(name,color,'C2' if len(columns)>5 else 'B2')
        s.auto_filter.ref=f'A1:{get_column_letter(len(columns))}{len(d)+1}'
        s.row_dimensions[1].height=45
        s.sheet_format.defaultRowHeight=21
        head=template(s,color,'FFFFFF',11,True)
        arrangements=[]
        for idx,(key,text) in enumerate(zip(d,columns),1):
            text_col=d[key].dtype=='object'
            width=max(15,min(26,len(text)+3))
            if text_col:width=max(width,min(43,int(d[key].str.len().max())+3))
            if key in ['genes','symbols']:width=84
            if key=='project' and name.startswith('RNA'):width=52
            if key=='Interpretation':width=103
            if key=='Term':width=34
            if key=='contrast':width=47
            s.column_dimensions[get_column_letter(idx)].width=width
            arrangements.append((text_col,width))
        s.append([cell(s,key,head) for key in columns])
        styles={}
        for ii,row in enumerate(d.itertuples(index=False,name=None),2):
            line=[];lines=1;shade=ii%2
            for k,z in enumerate(row):
                v=clean(z)
                if v is None:line.append(None);continue
                fmt='General'
                if numeric(v):
                    if isinstance(v,int):fmt='#,##0'
                    elif 0<abs(v)<0.001:fmt='0.000E+00'
                    else:fmt='0.0000'
                if isinstance(v,str):
                    lines=max(lines,math.ceil(len(v)/(arrangements[k][1]*.84)))
                sk=(shade,fmt,isinstance(v,str),k==0)
                if sk not in styles:
                    styles[sk]=template(s,'F2F6FA' if shade else 'FFFFFF',color if k==0 else DARK,10,k==0,sk[2],fmt)
                line.append(cell(s,v,styles[sk]))
            if lines>1:s.row_dimensions[ii].height=min(200,16*lines+11)
            s.append(line)
    return b,pages
def validate(path,pages):
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        for k in z.namelist():
            if k.endswith('.rels'):assert b'TargetMode="External"' not in z.read(k)
        for i in range(2,len(pages)+2):
            xml=z.read(f'xl/worksheets/sheet{i}.xml')
            assert b'<autoFilter' in xml and b'state="frozen"' in xml and b'<f>' not in xml
    check=load_workbook(path,read_only=True,data_only=True)
    assert check.sheetnames==['Read me']+[z[0] for z in pages]
    for name,d,names,_,_ in pages:
        rows=check[name].iter_rows(values_only=True)
        assert tuple(names)==next(rows),name
        for i,original in enumerate(d.itertuples(index=False,name=None),2):
            observed=next(rows)
            for j,x in enumerate(original):
                x=clean(x);y=observed[j] if j<len(observed) else None
                assert (x==y or (numeric(x) and numeric(y) and math.isclose(x,y,rel_tol=1e-12))),(name,i,j,x,y)
        assert next(rows,None) is None
    check.close()
    print(f'Validated {len(pages)+1} sheets, {sum(len(d) for _,d,*_ in pages):,} rows, {path.stat().st_size:,} bytes')
if __name__=='__main__':
    book,pages=make(build())
    tmp=OUT.with_name('.Program_evidence.pending.xlsx')
    book.save(tmp)
    validate(tmp,pages)
    os.replace(tmp,OUT)
