"""Collect only historical Xiao Gaia-substitution positions for §5.1."""
import os
from groups import gaia_window

if __name__=='__main__':
    assert __debug__ and os.environ.get('SLURM_JOB_ID')
    gaia_window()
