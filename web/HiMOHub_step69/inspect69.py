import os, sys, json, inspect
from pathlib import Path

D = Path(__file__).resolve().parent
os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, str(D.parent / "HiMOHub_step30/portal31"))
import server31 as s
