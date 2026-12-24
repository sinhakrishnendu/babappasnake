"""Alignment-aware branch-site tests with neutral twins."""
import os

# Genes are analysed in parallel by processes (--jobs).  Threads inside NumPy would only slow the small matrices down and make
# the last digits depend on the computer.  This must run before NumPy is loaded.
for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
os.environ.setdefault("OMP_NUM_THREADS", "1")
