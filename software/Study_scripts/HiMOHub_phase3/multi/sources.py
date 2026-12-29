from hlib import *

info = [
    ("methyl", "GSE173081_series_matrix.txt.gz"),
    ("rna", "GSE173078_rnaseq_raw_counts.txt.gz"),
    ("space", "GSE206391_Preprocessed_data.h5"),
    ("protein", "aifi_altra_sound-life_olink.csv"),
]
out = []
for key, fn in info:
    (r,) = rows("select projects,name,file_id,url from manifest where name=?", fn)
    out.append([key, *r])
write("sources.tsv", "code project filename file_id url", out)
