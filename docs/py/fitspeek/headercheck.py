"""Header-only checking for fitspeek.

The web checker cannot honestly promise fitspeek's full verdict: the
full tool reads every image's pixels (an all-NaN plane, or one with no
finite values, is skipped even though its header looks fine). What can
be decided from the headers alone — and what this module decides — is:

- whether the file opens as a FITS file at all,
- whether some image HDU declares image data of at least two
  dimensions with a non-zero size (the header side of the full tool's
  "no image HDU with data" skip),
- whether an image HDU declares a zero-size image,
- whether the file is shorter than the data its headers declare
  (truncation, computed from header cards only; not applied to
  gzip-compressed files, whose byte length says nothing).

Image data is never read. The stamp fields (target, date, filter,
exposure) are read from the chosen image HDU's header with the same
keyword spellings as :func:`fitspeek.core.stamp_line`.
"""

from __future__ import annotations

import io
import warnings

from astropy.io import fits

__all__ = ["check_header_bytes", "check_header_file"]

_GZIP_MAGIC = b"\x1f\x8b"

OBJECT_KEYS = ("OBJECT", "TARGET", "OBJNAME")
FILTER_KEYS = ("FILTER", "FILTER1", "FILTER2")
EXPOSURE_KEYS = ("EXPTIME", "EXPOSURE")


def _image_shape(header):
    """Pixel dimensions of an HDU from its header cards, or None."""
    naxis = header.get("NAXIS", 0)
    if not naxis:
        return []
    return [int(header.get(f"NAXIS{i}", 0)) for i in range(1, naxis + 1)]


def _data_size(header):
    """Declared data size in bytes (before 2880-block padding)."""
    shape = _image_shape(header)
    if not shape:
        return 0
    size = 1
    for axis in shape:
        size *= axis
    bitpix = abs(int(header.get("BITPIX", 8)))
    gcount = int(header.get("GCOUNT", 1))
    pcount = int(header.get("PCOUNT", 0))
    return (bitpix // 8) * gcount * (pcount + size)


def _stamp(header):
    """The header facts fitspeek stamps on a thumbnail, as a dict."""
    out = {"object": "", "date_obs": "", "filter": "", "exposure": ""}
    for key in OBJECT_KEYS:
        value = header.get(key)
        if value and str(value).strip():
            out["object"] = str(value).strip()
            break
    dateobs = header.get("DATE-OBS")
    if dateobs:
        out["date_obs"] = str(dateobs).strip()
    plain = header.get("FILTER")
    if plain and str(plain).strip():
        out["filter"] = str(plain).strip()
    else:
        wheels = [str(header[key]).strip() for key in FILTER_KEYS[1:]
                  if header.get(key)]
        if wheels:
            out["filter"] = "+".join(wheels)
    for key in EXPOSURE_KEYS:
        value = header.get(key)
        if value is None:
            continue
        try:
            out["exposure"] = f"{float(value):g}s"
        except (TypeError, ValueError):
            out["exposure"] = f"{value}s"
        break
    return out


def check_header_bytes(data: bytes, name: str) -> dict:
    """Check one FITS file's headers from its bytes. Never raises.

    Returns a dict: {file, ok, findings, hdus, image_hdu, stamp}.
    ``ok`` is True only when an image HDU with declared data exists and
    no error finding was produced. ``findings`` is a list of
    {level, rule, message} dicts, level "error" or "warning".
    ``hdus`` is a list of {index, type, dimensions, has_data} dicts,
    dimensions in NAXIS order (x first). ``stamp`` holds the target /
    date / filter / exposure read from the image HDU's header, or None
    when there is no image HDU with data.
    """
    findings = []
    result = {"file": name, "ok": False, "findings": findings,
              "hdus": [], "image_hdu": None, "stamp": None}
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            hdul = fits.open(io.BytesIO(data), memmap=False)
    except Exception as exc:  # corrupt or not a FITS file at all
        findings.append({
            "level": "error", "rule": "unreadable",
            "message": f"unreadable file ({type(exc).__name__})",
        })
        return result
    expected_len = 0
    with hdul:
        for index, hdu in enumerate(hdul):
            header = hdu.header
            shape = _image_shape(header)
            size = _data_size(header)
            is_image = isinstance(hdu, (fits.PrimaryHDU, fits.ImageHDU))
            has_data = size > 0
            result["hdus"].append({
                "index": index,
                "type": type(hdu).__name__,
                "dimensions": " × ".join(str(axis) for axis in shape),
                "has_data": bool(has_data),
            })
            expected_len += len(header.tostring())
            expected_len += ((size + 2879) // 2880) * 2880 if size else 0
            if not is_image:
                continue
            if len(shape) >= 2 and has_data:
                if result["image_hdu"] is None:
                    result["image_hdu"] = index
                    result["stamp"] = _stamp(header)
            elif has_data or len(shape) >= 1:
                if not has_data:
                    findings.append({
                        "level": "warning", "rule": "zero_size_image",
                        "message": (f"HDU {index} declares a zero-size "
                                    "image; fitspeek would skip it and "
                                    "look for image data in a later HDU."),
                    })
    if result["image_hdu"] is None:
        findings.append({
            "level": "error", "rule": "no_image_hdu_with_data",
            "message": "no image HDU with data",
        })
    if not data.startswith(_GZIP_MAGIC) and len(data) < expected_len:
        findings.append({
            "level": "error", "rule": "truncated",
            "message": (f"the file is shorter ({len(data)} bytes) than "
                        f"the data its headers declare ({expected_len} "
                        "bytes); it appears truncated."),
        })
    result["ok"] = not any(f["level"] == "error" for f in findings)
    return result


def check_header_file(path) -> dict:
    """check_header_bytes for a file on disk."""
    from pathlib import Path

    path = Path(path)
    return check_header_bytes(path.read_bytes(), path.name)
