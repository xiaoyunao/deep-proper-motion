"""Select the public diagnostics from the aggregate readout; never read targets."""
import json
from pathlib import Path

root=Path('results/summary')
path=root/'v215_science.json'
summary=json.loads(path.read_text())
audit=json.loads((root/'v215_centered.json').read_text())
assert summary['fit']==audit['fit']
summary['direction']={k:v for k,v in summary['direction'].items() if k in ('test','test_new')}
summary['qso_direction']='Use v215_centered.json only. Pre-rotation QSO centering verified on frozen visits.'
path.write_text(json.dumps(summary,ensure_ascii=False,allow_nan=False,indent=2)+'\n')
