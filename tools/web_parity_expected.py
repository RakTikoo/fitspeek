"""Generate expected checker results (CPython) for the web parity run.

Usage: python3 tools/web_parity_expected.py > /tmp/fitspeek-expected.json
The Node script tools/web_parity.mjs runs the same files through the
browser package (docs/py/, via Pyodide) and compares exactly.

The web checker is fitspeek's header check (fitspeek.headercheck):
headers only, never image data. Corpus: every FITS file under
examples/, plus generated files in /tmp/fitspeek-parity/ — a corrupt
file, a truncated file, a table-only file and a zero-size-primary
multi-extension file — so each headercheck rule is parity-covered.
This is also the Astropy version-gap check: CPython runs the suite's
Astropy (8.0.3), Pyodide 0.27.7 carries Astropy 7.0.0.
"""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np  # noqa: E402
from astropy.io import fits  # noqa: E402

from fitspeek.headercheck import check_header_bytes  # noqa: E402

GEN = Path("/tmp/fitspeek-parity")
if GEN.exists():
    shutil.rmtree(GEN)
GEN.mkdir(parents=True)

rng = np.random.default_rng(7)
field = rng.normal(100, 5, (10, 12))
fits.writeto(GEN / "gen_plain.fits", field, overwrite=True)
table = fits.BinTableHDU.from_columns(
    [fits.Column(name="x", format="J", array=[1, 2])])
fits.HDUList([fits.PrimaryHDU(), table]).writeto(GEN / "gen_table_only.fits")
fits.HDUList([fits.PrimaryHDU(data=np.empty((0, 0))),
              fits.ImageHDU(data=field)]).writeto(GEN / "gen_zero_primary.fits")
(GEN / "gen_corrupt.fits").write_bytes(b"this is not a FITS file at all\n" * 40)
full = (GEN / "gen_plain.fits").read_bytes()
(GEN / "gen_truncated.fits").write_bytes(full[: len(full) // 2])

files = sorted(str(p) for p in Path("examples").rglob("*.fits")) \
    + sorted(str(p) for p in GEN.glob("*.fits"))
out = []
for name in files:
    out.append(check_header_bytes(Path(name).read_bytes(), Path(name).name)
               | {"file": name})
print(json.dumps(out))
