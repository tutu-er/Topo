"""Budgeted symmetric design for one disputed feeder segment."""
import os

# Before NumPy is imported, fix the BLAS threading for small dense factorizations.
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"
