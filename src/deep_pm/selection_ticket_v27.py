"""Version the physical target policy, including the historical label and native readers."""
from pathlib import Path
from hashlib import sha256
import json
from .io import digest


def signature(source,reference_map,model, *, dependencies=(), extra=None):
    package=Path(__file__).parent
    config=package.parents[1]/"configs/target_selection_v27.toml"
    default=["unified_selection_v27.py","normalize.py","sdss_sas.py","nsc_measurement_identity.py",
        "allband_qso.py","precision_v03.py","coordinate_metric.py","standard_motion.py","astrometry.py",
        "stereographic.py","full_coordinate_catalogue.py","selection_ticket_v27.py"]
    content=dict(policy=config.read_text(),native_input_receipt=source,physical_group_map=reference_map,
        model=model,implementation={name:digest(package/name) for name in [*default,*dependencies]}, extra=extra)
    return dict(content=content,sha256=sha256(json.dumps(content,sort_keys=True,separators=(",",":")).encode()).hexdigest())
