import pandas as pd, numpy as np, sys
from pathlib import Path
D=Path(__file__).resolve().parent;R=D.parents[1];V=R/'HiMOHub_step21'
m=pd.read_pickle(V/'follow/private/meta.pkl')
src=pd.read_table(R/'HiMOHub_phase1/tables/file_index.tsv')
ids='112366 92415 172188 198520 225731 24742 45867 97165 115390 266616 93698 15602'.split()
