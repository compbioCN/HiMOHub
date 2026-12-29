"""Run a stage with transparent huge pages disabled on Linux, as in the original run."""

import os, sys, ctypes

if sys.platform.startswith("linux"):
    ctypes.CDLL(None).prctl(41, 1, 0, 0, 0)
os.execvp(sys.argv[1], sys.argv[1:])
