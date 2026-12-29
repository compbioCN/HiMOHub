"""Current public queries with literature and external services disabled."""

import sys, json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "HiMOHub_step30/portal31"))
import server31 as c

a = c.assistant65
