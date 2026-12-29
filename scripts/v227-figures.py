"""Alias for the final full-footprint renderer. Accept the usual optional output path."""
from pathlib import Path
import runpy
if __name__=='__main__':
    runpy.run_path(str(Path(__file__).with_name('v227-wide-figures.py')),run_name='__main__')
