"""Use the first complete cold region for the stellar-field demonstration.

Only seven original partitions are read. The public release digest refers to the
whole current catalogue. Historical tests retain their own signed input tables.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path

from .catalogue_v227 import Catalogue
from .groups_v227 import examples, history


def _region(records):
    names = tuple(sorted(k for k in records if k.startswith(('0000-', '0001-', '0005-'))))
    cells = sorted(int(c) for k in names for c in records[k]['cells'])
    n = sum(int(records[k]['n']) for k in names)
    digest = hashlib.sha256(','.join(map(str, cells)).encode()).hexdigest()
    if (len(cells) != 58 or n != 1_033_384 or
            digest != 'ad952749716101c05bcb996a67b58fb38adce9c6798f0c716a1d827a7f899a58'):
        raise ValueError('first three retained batches do not reproduce the 58-cell parent')
    return dict(parts=names, cells=cells, n=n, cell_sha256=digest)


class _ColdRegion(Catalogue):
    """Restrict both the initial scan and follow-up ID and sky queries."""
    def __init__(self, entry):
        super().__init__(entry)
        self.domain = _region(self.records)

    def iter_parts(self, *args, partitions=None, **kwargs):
        allowed = self.domain['parts']
        requested = allowed if partitions is None else tuple(map(str, partitions))
        if not set(requested).issubset(allowed):
            raise ValueError('outside registered stellar-field demonstration')
        yield from super().iter_parts(*args, partitions=requested, **kwargs)


def run(entry):
    cat = _ColdRegion(entry)
    prod = examples(cat)
    if prod['single'] + prod['multiple'] != prod['candidates'] or prod['cross']['partitions'] < 2:
        raise ValueError('stellar-field denominator or seam not recovered')
    prod['domain'] = cat.domain
    past = history(cat.root.parent)
    if Catalogue(entry).signature != cat.signature:
        raise ValueError('release changed during readout')
    return dict(release=cat.signature, production=prod, history=past)


def main():
    if not os.environ.get('SLURM_JOB_ID') or not __debug__:
        raise RuntimeError('use a compute allocation with assertions enabled')
    root = Path(os.environ['PSCRATCH'])/'deep-proper-motion/v2.27'
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('entry', type=Path, nargs='?', default=root/'release.json')
    parser.add_argument('output', type=Path, nargs='?')
    args = parser.parse_args()
    result = run(args.entry)
    path = args.output or args.entry.parent/'public/groups.json'
    tmp = path.with_suffix('.writing')
    tmp.write_text(json.dumps(result, default=lambda x: x.tolist(), allow_nan=False, indent=2)+'\n')
    tmp.replace(path)
    print('groups verified', result['production']['candidates'], result['history']['Gaia']['projection'], flush=True)


if __name__ == '__main__':
    main()
