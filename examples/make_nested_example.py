"""Build three synthetic frames for the recursive scan in the README.

Run with: python examples/make_nested_example.py
"""

from pathlib import Path

import numpy as np
from astropy.io import fits

from make_examples import star_field

OUT = Path(__file__).parent / "nested"


def main() -> None:
    rng = np.random.default_rng(19)
    for name, target in (
        ("field.fits", "Field"),
        ("m31/raw.fits", "M31"),
        ("m42/raw.fits", "M42"),
    ):
        path = OUT / name
        path.parent.mkdir(parents=True, exist_ok=True)
        header = fits.Header()
        header["OBJECT"] = target
        data = star_field(rng, shape=(40, 50), n_stars=10).astype(np.float32)
        fits.writeto(path, data, header, overwrite=True)
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
