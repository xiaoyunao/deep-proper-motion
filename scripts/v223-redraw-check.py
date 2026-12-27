"""Rebuild the released plots and four linked tables in memory, without writing into the checkout."""
from pathlib import Path
from unittest.mock import patch
import io
import json
import re
import runpy
import subprocess
import sys


def normalize(raw, ext):
    # Matplotlib writes a generation timestamp into PDF metadata.
    if ext == 'pdf':
        return re.sub(rb"/CreationDate\s*\(D:[^)]*\)", b"/CreationDate", raw)
    return raw


def compare(script):
    from matplotlib.figure import Figure
    import matplotlib as mpl
    original = Figure.savefig
    names = set()

    def picture(figure, path, **options):
        path = Path(path)
        ext = path.suffix[1:]
        assert ext in ('png', 'pdf')
        buf = io.BytesIO()
        original(figure, buf, format=ext, **options)
        assert normalize(buf.getvalue(), ext) == normalize(path.read_bytes(), ext), path.name
        names.add(path.name)

    def table(path, contents, *args, **kwargs):
        if path.suffix == '.json':
            assert json.loads(contents) == json.loads(path.read_text()), path.name
        else:
            assert path.read_text() == contents, path.name
        names.add(path.name)
        return len(contents)

    with patch.object(Figure, 'savefig', picture), patch.object(Path, 'write_text', table):
        runpy.run_path(str(Path(__file__).with_name(script)), run_name='__main__')
    print(mpl.__version__, script, len(names), 'matched', flush=True)
    return names


if __name__ == '__main__':
    assert __debug__
    scripts = ['v223-'+s+'.py' for s in ('tables','figures','external-figures','motion-report','quality-figures')]
    if len(sys.argv) == 1:
        for s in scripts:
            subprocess.run([sys.executable, '-B', __file__, s], check=True)
    else:
        assert len(sys.argv) == 2 and sys.argv[1] in scripts
        s = sys.argv[1]
        names = compare(s)
        assert len([n for n in names if n.endswith('.png')]) == len([n for n in names if n.endswith('.pdf')])
        assert len(names) == [1, 8, 10, 4, 20][scripts.index(s)], names
