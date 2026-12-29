"""Check SupFig20.xlsx from the released lineage and allocation scores, keeping inputs unchanged."""
import sys,subprocess,tempfile,shutil
from pathlib import Path
import pandas as pd

if not __debug__:
    raise SystemExit("Checks require assertions. Run without the -O option.")

O=Path(__file__).resolve().parent
X=pd.ExcelFile(sys.argv[1])
def check(sheet,frame):
    obs=X.parse(sheet)
    pd.testing.assert_frame_equal(frame.reset_index(drop=True)[list(obs)],obs,check_dtype=False,check_exact=False,rtol=2e-7,atol=1e-13)
    print(sheet,len(obs),'rows passed',flush=True)
with tempfile.TemporaryDirectory() as tmp:
    tmp=Path(tmp)
    for name in ['geometry.py','differences.py','programs.tsv','allocation.tsv',
                 'restricted.py','direct_test.py','direct_scores.tsv','direct_lineage.tsv']:
        shutil.copyfile(O/name,tmp/name)
    def read(k):return pd.read_table(tmp/(k+'.tsv'))
    d=read('allocation')
    g=read('programs')
    check('Programs',g)
    check('Weights',d)
    direct=read('direct_scores')
    # Each direct score uses the same eligible source, donor count and program
    # as the corresponding paired ratio. Source averages are not donor records.
    keys=['panel','source','tissue','program','donors','scored']
    assert len(direct)==len(d)==4261 and direct.source.nunique()==59
    pd.testing.assert_frame_equal(direct[keys].sort_values(keys).reset_index(drop=True),
                                  d[keys].sort_values(keys).reset_index(drop=True),check_dtype=False)
    check('Direct scores',direct)
    check('Direct ranks',read('direct_lineage'))
    for script in ['direct_test.py','restricted.py','geometry.py','differences.py']:
        subprocess.run([sys.executable,'-B',script],cwd=tmp,check=True,stdout=subprocess.DEVNULL)
    check('Pairs',read('pairs'))
    check('Concordance',read('estimates'))
    check('Coordinated',d[d.program.isin(g[g.coordinated].short)].groupby(['panel','tissue','program'],as_index=False)[['E','T']].mean())
    check('Tissue contrasts',read('contrasts'))
    check('Restricted ranks',read('rankchecks'))
    check('Set differences',read('paired'))
    check('Omission',read('omit'))
