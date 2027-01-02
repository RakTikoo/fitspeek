# fitspeek — turn a folder of FITS images into contact-sheet PNGs

[![Ask DeepWiki](https://deepwiki.com/badge.svg)](https://deepwiki.com/RakTikoo/fitspeek)

Turn a pile of FITS image files into contact-sheet PNGs — a grid of thumbnails with the key header info stamped on each — so you can triage a night's images at a glance instead of opening files one by one.

Astropy ships `fits2bitmap`, which converts one file at a time. fitspeek does the whole folder: one command, tiled sheets, a compass on every frame whose WCS carries a CD/PC matrix or CDELT/CROTA, and an index that maps each thumbnail back to its source file.

**Quick install:** `pip install fitspeek` (Python 3.10+; Astropy, NumPy, Matplotlib). Details under [Install](#install).


![fitspeek terminal demo](docs/demo.gif)

## Demo

Synthetic sample data (generate it with `python examples/make_examples.py` — one WCS image, one plain image, one cube, one large 2100×1100 image, one table-only file):

```console
$ fitspeek make examples/sample --out sheets --cols 2
skipped: table_only.fits — no image HDU with data
Rendered: 4 images
Skipped: 1 (1 no image HDU with data)
Sheets: 1 written to sheets/ (plus index.csv)
```

That writes `sheets/sheet_001.png` — a 2×2 sheet where each tile is stamped with its filename plus OBJECT · DATE-OBS · filter · exposure time when the header has them — and `sheets/index.csv`:

```csv
source_file,sheet,tile,status,reason
examples/sample/cube.fits,sheet_001.png,1,rendered,
examples/sample/large_frame.fits,sheet_001.png,2,rendered,
examples/sample/m42_wcs.fits,sheet_001.png,3,rendered,
examples/sample/plain_field.fits,sheet_001.png,4,rendered,
examples/sample/table_only.fits,,,skipped,no image HDU with data
```

Some instruments write the object name in `TARGET`. Run `fitspeek make examples/target_only --out target_sheets` to see a frame without `OBJECT`. The first tile shows `M31` below `target.fits`, and `target_sheets/index.csv` points to that tile.

Two subfolders in `examples/nested` each contain a frame named `raw.fits`.
With `--recursive`, the index lists them as `m31/raw.fits` and `m42/raw.fits`.
Leave off the flag to render only the top-level `field.fits`.

```console
$ fitspeek make examples/nested --out nested_sheets --recursive
Rendered: 3 images
Skipped: 0
Sheets: 1 written to nested_sheets/ (plus index.csv)
```

**Web page:** https://raktikoo.github.io/tools/fitspeek/

## Install

```console
$ pip install fitspeek
```

From source: `pip install git+https://github.com/RakTikoo/fitspeek`

Needs Python 3.10+; depends on Astropy, NumPy and Matplotlib.

Or install the wheel straight from this repo's release assets (no package
registry involved):

```sh
pip install https://github.com/RakTikoo/fitspeek/releases/download/v0.1.0/fitspeek-0.1.0-py3-none-any.whl
```

Or install from the git repo with pipx or uv:

```sh
pipx install git+https://github.com/RakTikoo/fitspeek.git@v0.1.0
uv tool install --from git+https://github.com/RakTikoo/fitspeek.git@v0.1.0 fitspeek
```

With Homebrew (macOS/Linux):

```sh
brew tap RakTikoo/tools
brew install RakTikoo/tools/fitspeek
```

With Scoop (Windows):

```powershell
scoop bucket add RakTikoo https://github.com/RakTikoo/scoop-bucket
scoop install fitspeek
```

**For agent users:** this repository ships a `SKILL.md` for AI agents. Install it with `npx skills add RakTikoo/fitspeek`.

## Usage

```console
$ fitspeek make /data/night1 --out sheets/ --cols 3
$ fitspeek make frame001.fits frame002.fits --out sheets/ --cols 2
```

- Inputs can be folders (all FITS files directly inside are used), individual files, or a mix.
- `--recursive` makes folder inputs include every subfolder. With it, files found inside a folder are listed in `index.csv` relative to that folder (for example `m42/raw.fits`), so two files with the same name in different subfolders stay easy to tell apart. Without it, folders are scanned exactly as before.
- Each sheet holds `--cols` × `--cols` thumbnails (`sheet_001.png`, `sheet_002.png`, …).
- `--cols` ranges from 1 to 10.
- Every thumbnail uses a ZScale stretch (with a percentile fallback), and gets a north/east compass when the header carries a CD/PC matrix or CDELT/CROTA.
- The stamp shows the object name (`OBJECT`, then `TARGET`, then `OBJNAME`), `DATE-OBS`, the filter and the exposure when the header has them. The filter is read from `FILTER`, falling back to `FILTER1`/`FILTER2` (both wheels joined with `+` when only that pair is present); the exposure from `EXPTIME`, falling back to `EXPOSURE`.
- `index.csv` lists every FITS file collected from the inputs: which sheet and tile it landed on, or that it was skipped and why. (Non-FITS files inside a folder argument are not collected and do not appear.)

## How it treats your data

- The first HDU that holds image data is the one rendered.
- **Cubes are median-combined** across all planes into a single image before rendering.
- **Large images are downsampled** before the stretch: when either side exceeds 1024 px, the image is block-averaged (binned) by the smallest whole-number factor that brings both sides to 1024 px or below (a 4096×2048 frame renders from a 1024×512 array). Images at or below the limit are rendered exactly as before.
- Files with no image data, zero-size images, and all-NaN images are skipped with a printed reason and a `skipped` row in `index.csv`. Corrupt files are skipped the same way — one bad file never stops the batch.

## Honest limits

- Folder inputs are scanned **one level deep** by default — subfolders are only scanned when `--recursive` is given.
- The stamp reads the object name (`OBJECT`, then `TARGET`, then `OBJNAME`), `DATE-OBS`, the filter and the exposure. For the filter it takes `FILTER`, then `FILTER1`/`FILTER2` (both joined with `+`), and for the exposure `EXPTIME`, then `EXPOSURE`; other instrument variants are not normalised.
- The compass needs a CD/PC matrix or `CDELT1`/`CDELT2` (with optional `CROTA2`); a header with neither gets no compass.
- Sheets are for triage, not measurement: thumbnails are stretched for visibility, not photometrically faithful.
- Downsampling is a plain block average for display only; the binned array is what gets stretched, so fine detail in very large frames is averaged away in the thumbnail (the original file is untouched).
- Upper bound of `--cols` is 10 and any number greater than 10 doesn't generate sheets. 

## Tests

```console
$ python3 run_tests.py
```

## Use with an AI agent

This repo ships a [SKILL.md](SKILL.md) written to the Agent Skills open
standard. If your coding agent supports skills, point it at this repo and
it can install fitspeek, run it on your FITS files, and read the results
for you. The skill works as documented when the repo is cloned under its
real name (`fitspeek`) — the standard matches a skill to its folder name.

## License

MIT

## Shareable HTML report

`fitspeek make ... --report-html report.html` also writes one self-contained HTML report page — what was rendered, what was skipped and why, and the files that were checked, with the date and tool version. It has no scripts and no external resources, so it can be saved or shared as-is.
