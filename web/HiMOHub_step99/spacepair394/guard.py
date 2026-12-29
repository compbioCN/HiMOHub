from pathlib import Path
import os, sys

D = Path(__file__).resolve().parent
ROOT = D.parents[1]
os.environ["TMPDIR"] = str(D)
for k in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[k] = "1"
sys.path[:0] = [str(D.parent)]
sys.path[:0] = [str(ROOT / "HiMOHub_step30/spatial30"), str(ROOT / "HiMOHub_step30/spatial31")]
import spatial_service30 as sp

sp.DATA = ROOT / "HiMOHub_step30/spatial31/sections"
sp.reload()
