source_text=readLines('model.R');eval(parse(text=source_text[1:(grep('^for\\(code',source_text)[1]-1)]))
x=rd('renal_key_qc.tsv')
ambiguous=x$unit[as.integer(x$participant_labels)>1]
orig=rd
rd=function(s){
 t=orig(s)
 if(s=='profiles_kidney.tsv')t$n[t$unit%in%ambiguous]='0'
 t
}
for(code in c('07.03','01.12','07.02'))fit('kidney',switch(code,'07.03'='GBM','01.12'='ANCA','07.02'='SLE'),'Cntrl',code,'kidney','patient_sample','ambiguous_removed',20,1000)
wr(rbindlist(ev),'renal_strict.tsv.gz')
