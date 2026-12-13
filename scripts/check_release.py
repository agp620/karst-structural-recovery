"""Check distributed inputs and optionally compare regenerated score tables."""
from pathlib import Path
from hashlib import sha256
import sys
H=Path(__file__).absolute().parents[1]
items=(H/'SHA256SUMS').read_text('utf8').splitlines()
for x in items:
    digest,name=x.split('  ',1)
    if sha256((H/name).read_bytes()).hexdigest()!=digest:raise ValueError(name)
print(len(items),'files verified')
if '--results' in sys.argv:
    import pandas as pd
    expected=sorted((H/'expected/tables').glob('*.csv'))
    assert len(expected)==21
    for p in expected:
        a,b=[pd.read_csv(s) for s in [p,H/'results/tables'/p.name]]
        pd.testing.assert_frame_equal(a,b,check_dtype=False,check_exact=False,atol=2e-6,rtol=1e-9)
    print(len(expected),'tables verified')
