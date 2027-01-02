"""Tests for fitspeek, using small synthetic FITS files."""

import csv
import math
import sys
import tempfile
import unittest
from unittest.mock import patch
from fitspeek.cli import main
from pathlib import Path

import numpy as np
from astropy.io import fits
from matplotlib import pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from fitspeek.core import (  # noqa: E402
    compass_vectors,
    downsample_large,
    load_image,
    make,
    stamp_line,
    stretch,
)


def write_image(path, data, **keywords):
    hdr = fits.Header()
    for key, value in keywords.items():
        hdr[key] = value
    fits.writeto(path, data, hdr, overwrite=True)


def read_index(out_dir):
    with open(Path(out_dir) / "index.csv", newline="") as fh:
        return list(csv.DictReader(fh))


class TestFitsPeek(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.indir = Path(self._tmp.name) / "in"
        self.indir.mkdir()
        self.outdir = Path(self._tmp.name) / "out"
        rng = np.random.default_rng(7)
        self.field = rng.normal(100, 5, (40, 50)) + 1000 * np.exp(
            -((np.arange(50) - 25) ** 2 + (np.arange(40)[:, None] - 20) ** 2) / 8.0
        )

    def test_sheets_and_index(self):
        # Three plain images -> one 2x2 sheet, index lists every input.
        names = []
        for i in range(3):
            name = f"img{i}.fits"
            write_image(self.indir / name, self.field, OBJECT=f"T{i}", EXPTIME=10.0)
            names.append(name)
        summary = make([str(self.indir)], str(self.outdir), cols=2)
        self.assertEqual(summary["rendered"], 3)
        self.assertEqual(summary["skipped"], 0)
        self.assertEqual(summary["sheets"], 1)
        sheet = self.outdir / "sheet_001.png"
        self.assertTrue(sheet.exists())
        self.assertGreater(sheet.stat().st_size, 5000)
        rows = read_index(self.outdir)
        self.assertEqual(len(rows), 3)
        self.assertEqual(
            sorted(Path(r["source_file"]).name for r in rows), sorted(names)
        )
        for row in rows:
            self.assertEqual(row["status"], "rendered")
            self.assertEqual(row["sheet"], "sheet_001.png")

    def test_table_only_skipped_batch_continues(self):
        write_image(self.indir / "good.fits", self.field, OBJECT="OK")
        table = fits.BinTableHDU.from_columns(
            [fits.Column(name="X", format="D", array=[1.0, 2.0])]
        )
        fits.HDUList([fits.PrimaryHDU(), table]).writeto(
            self.indir / "table_only.fits", overwrite=True
        )
        summary = make([str(self.indir)], str(self.outdir), cols=2)
        self.assertEqual(summary["rendered"], 1)
        self.assertEqual(summary["skipped"], 1)
        rows = {Path(r["source_file"]).name: r for r in read_index(self.outdir)}
        self.assertEqual(rows["table_only.fits"]["status"], "skipped")
        self.assertIn("no image HDU", rows["table_only.fits"]["reason"])
        self.assertEqual(rows["good.fits"]["status"], "rendered")
        self.assertTrue((self.outdir / "sheet_001.png").exists())

    def test_cube_renders(self):
        cube = np.stack([self.field * (1 + 0.1 * i) for i in range(4)])
        write_image(self.indir / "cube.fits", cube, OBJECT="CUBE")
        summary = make([str(self.indir)], str(self.outdir), cols=1)
        self.assertEqual(summary["rendered"], 1)
        self.assertEqual(summary["skipped"], 0)
        sheet = self.outdir / "sheet_001.png"
        self.assertTrue(sheet.exists())
        self.assertGreater(sheet.stat().st_size, 5000)

    def test_all_nan_skipped(self):
        write_image(self.indir / "good.fits", self.field, OBJECT="OK")
        write_image(
            self.indir / "nan.fits", np.full((20, 20), np.nan), OBJECT="BAD"
        )
        summary = make([str(self.indir)], str(self.outdir), cols=2)
        self.assertEqual(summary["rendered"], 1)
        self.assertEqual(summary["skipped"], 1)
        rows = {Path(r["source_file"]).name: r for r in read_index(self.outdir)}
        self.assertEqual(rows["nan.fits"]["status"], "skipped")
        self.assertIn("all-NaN", rows["nan.fits"]["reason"])

    def test_wcs_image_renders(self):
        hdr = {
            "OBJECT": "WCS",
            "CTYPE1": "RA---TAN",
            "CTYPE2": "DEC--TAN",
            "CRPIX1": 25.0,
            "CRPIX2": 20.0,
            "CRVAL1": 83.822,
            "CRVAL2": -5.391,
            "CD1_1": -0.00028,
            "CD1_2": 0.0,
            "CD2_1": 0.0,
            "CD2_2": 0.00028,
        }
        write_image(self.indir / "wcs.fits", self.field, **hdr)
        summary = make([str(self.indir)], str(self.outdir), cols=1)
        self.assertEqual(summary["rendered"], 1)
        self.assertTrue((self.outdir / "sheet_001.png").exists())

    def test_compass_vectors_from_cd_matrix(self):
        hdr = fits.Header()
        hdr["CTYPE1"] = "RA---TAN"
        hdr["CTYPE2"] = "DEC--TAN"
        hdr["CRPIX1"] = 25.0
        hdr["CRPIX2"] = 20.0
        hdr["CRVAL1"] = 83.822
        hdr["CRVAL2"] = -5.391
        hdr["CD1_1"] = -0.00028
        hdr["CD1_2"] = 0.0
        hdr["CD2_1"] = 0.0
        hdr["CD2_2"] = 0.00028
        vectors = compass_vectors(hdr, self.field.shape)
        self.assertIsNotNone(vectors)
        north, east = vectors
        # CD here is axis-aligned: north is +y on the image, east is -x.
        self.assertAlmostEqual(north[1], 1.0, places=5)
        self.assertAlmostEqual(east[0], -1.0, places=5)
        # A header with no WCS keywords gets no compass.
        self.assertIsNone(compass_vectors(fits.Header(), self.field.shape))

    def test_compass_vectors_from_cdelt_crota(self):
        import astropy.units as u
        from astropy.wcs import WCS

        for crota in (0.0, 30.0, -45.0):
            hdr = fits.Header()
            hdr["CTYPE1"] = "RA---TAN"
            hdr["CTYPE2"] = "DEC--TAN"
            hdr["CRPIX1"] = 25.0
            hdr["CRPIX2"] = 20.0
            hdr["CRVAL1"] = 83.822
            hdr["CRVAL2"] = -5.391
            hdr["CDELT1"] = -0.00028
            hdr["CDELT2"] = 0.00028
            if crota:
                hdr["CROTA2"] = crota
            vectors = compass_vectors(hdr, self.field.shape)
            self.assertIsNotNone(vectors)
            north, east = vectors
            # Expectation built directly from Astropy WCS, not fitspeek.
            wcs = WCS(hdr)
            ny, nx = self.field.shape
            cx, cy = (nx - 1) / 2.0, (ny - 1) / 2.0
            centre = wcs.pixel_to_world(cx, cy)
            for vec, pa in ((north, 0), (east, 90)):
                sky = centre.directional_offset_by(pa * u.deg, 1 * u.arcmin)
                px, py = wcs.world_to_pixel(sky)
                exp = [float(px) - cx, float(py) - cy]
                norm = (exp[0] ** 2 + exp[1] ** 2) ** 0.5
                self.assertAlmostEqual(vec[0], exp[0] / norm, places=5)
                self.assertAlmostEqual(vec[1], exp[1] / norm, places=5)

    def test_corrupt_file_skipped_no_crash(self):
        write_image(self.indir / "good.fits", self.field, OBJECT="OK")
        (self.indir / "corrupt.fits").write_bytes(b"this is not a FITS file" * 10)
        summary = make([str(self.indir)], str(self.outdir), cols=2)
        self.assertEqual(summary["rendered"], 1)
        self.assertEqual(summary["skipped"], 1)
        rows = {Path(r["source_file"]).name: r for r in read_index(self.outdir)}
        self.assertEqual(rows["corrupt.fits"]["status"], "skipped")
        self.assertTrue(rows["corrupt.fits"]["reason"])

    def test_truncated_file_skipped_batch_continues(self):
        # Header block intact but data missing: astropy raises only when
        # the data is touched. That must still be a skip, not a crash.
        write_image(self.indir / "good.fits", self.field, OBJECT="OK")
        write_image(self.indir / "aaa_trunc.fits", self.field, OBJECT="TRUNC")
        trunc = self.indir / "aaa_trunc.fits"
        trunc.write_bytes(trunc.read_bytes()[:2880])
        summary = make([str(self.indir)], str(self.outdir), cols=2)
        self.assertEqual(summary["rendered"], 1)
        self.assertEqual(summary["skipped"], 1)
        rows = {Path(r["source_file"]).name: r for r in read_index(self.outdir)}
        self.assertEqual(rows["aaa_trunc.fits"]["status"], "skipped")
        self.assertIn("unreadable", rows["aaa_trunc.fits"]["reason"])
        self.assertEqual(rows["good.fits"]["status"], "rendered")

    def test_zero_size_primary_valid_extension_renders(self):
        hdul = fits.HDUList(
            [fits.PrimaryHDU(data=np.empty((0, 0))), fits.ImageHDU(data=self.field)]
        )
        hdul.writeto(self.indir / "mef.fits", overwrite=True)
        summary = make([str(self.indir)], str(self.outdir), cols=1)
        self.assertEqual(summary["rendered"], 1)
        self.assertEqual(summary["skipped"], 0)

    def test_all_nan_primary_valid_extension_renders(self):
        hdul = fits.HDUList(
            [
                fits.PrimaryHDU(data=np.full((10, 10), np.nan)),
                fits.ImageHDU(data=self.field),
            ]
        )
        hdul.writeto(self.indir / "mef.fits", overwrite=True)
        summary = make([str(self.indir)], str(self.outdir), cols=1)
        self.assertEqual(summary["rendered"], 1)
        self.assertEqual(summary["skipped"], 0)

    def test_all_inf_reason_is_not_all_nan(self):
        write_image(self.indir / "inf.fits", np.full((10, 10), np.inf))
        summary = make([str(self.indir)], str(self.outdir), cols=1)
        self.assertEqual(summary["skipped"], 1)
        rows = read_index(self.outdir)
        self.assertIn("no finite pixels", rows[0]["reason"])

    def test_constant_image_renders_mid_grey_not_black(self):
        import matplotlib.image as mpimg

        write_image(self.indir / "flat.fits", np.full((40, 40), 42.0))
        summary = make([str(self.indir)], str(self.outdir), cols=1)
        self.assertEqual(summary["rendered"], 1)
        img = mpimg.imread(self.outdir / "sheet_001.png")
        centre = img[140:180, 140:180, 0]
        self.assertGreater(float(centre.mean()), 0.3)
        self.assertLess(float(centre.mean()), 0.7)

    def test_stretch_extreme_dynamic_range(self):
        out = stretch(np.array([[0.0, 1e308], [-1e308, 0.0]]))
        self.assertTrue(np.isfinite(out).all())
        self.assertGreater(float(out.max()), 0.9)
        self.assertLess(float(out.min()), 0.1)

    def test_make_rejects_bad_cols(self):
        write_image(self.indir / "a.fits", self.field)
        with self.assertRaises(ValueError):
            make([str(self.indir)], str(self.outdir), cols=0)

    def test_cli_rejects_cols_outside_range(self):
        for cols in [0, -1, 11, 100]:
            with self.subTest(cols=cols):
                with patch("fitspeek.cli.make") as mock_make:
                    with self.assertRaises(SystemExit) as cm:
                        main(["make", str(self.indir), "--cols", str(cols)])

                    self.assertEqual(cm.exception.code, 2)
                    mock_make.assert_not_called()

    def test_cli_accepts_cols_boundaries(self):
        for cols in [1, 10]:
            with self.subTest(cols=cols):
                with patch("fitspeek.cli.make") as mock_make:
                    result = main(["make", str(self.indir), "--cols", str(cols)])

                    self.assertEqual(result, 0)
                    mock_make.assert_called_once_with([str(self.indir)], "sheets", cols)

    def test_empty_directory_no_crash(self):
        summary = make([str(self.indir)], str(self.outdir), cols=3)
        self.assertEqual(summary["rendered"], 0)
        self.assertEqual(summary["skipped"], 0)
        self.assertEqual(summary["sheets"], 0)
        self.assertEqual(read_index(self.outdir), [])

    def test_nested_example(self):
        folder = Path(__file__).resolve().parent.parent / "examples" / "nested"
        recursive = self.outdir / "recursive"
        self.assertEqual(main(["make", str(folder), "--out", str(recursive), "--recursive"]), 0)
        rows = read_index(recursive)
        self.assertEqual(
            sorted(row["source_file"] for row in rows),
            ["field.fits", "m31/raw.fits", "m42/raw.fits"],
        )
        self.assertTrue(all(row["status"] == "rendered" for row in rows))

        flat = self.outdir / "flat"
        self.assertEqual(main(["make", str(folder), "--out", str(flat)]), 0)
        (row,) = read_index(flat)
        self.assertEqual(Path(row["source_file"]), folder / "field.fits")
        self.assertEqual(row["status"], "rendered")

    def test_target_only_example(self):
        folder = Path(__file__).resolve().parent.parent / "examples" / "target_only"
        frame = folder / "target.fits"
        header = fits.getheader(frame)
        self.assertNotIn("OBJECT", header)
        self.assertNotIn("OBJNAME", header)
        self.assertEqual(header["TARGET"], "M31")

        # Inspect the title on the saved figure without comparing PNG pixels.
        with patch("fitspeek.core.plt.close", wraps=plt.close) as close:
            summary = make([str(folder)], str(self.outdir), cols=1)
        self.assertEqual(summary["rendered"], 1)
        figure = close.call_args.args[0]
        self.assertEqual(figure.axes[0].get_title(), "target.fits\nM31")

        (row,) = read_index(self.outdir)
        self.assertEqual(Path(row["source_file"]), frame)
        self.assertEqual(row["status"], "rendered")
        self.assertTrue((self.outdir / row["sheet"]).is_file())

    def test_stamp_object_aliases(self):
        for key in ("TARGET", "OBJNAME"):
            with self.subTest(key=key):
                self.assertEqual(stamp_line(fits.Header({key: "M42"})), "M42")

    def test_stamp_object_precedence(self):
        hdr = fits.Header({"OBJECT": "M31", "TARGET": "M42", "OBJNAME": "M51"})
        self.assertEqual(stamp_line(hdr), "M31")
        del hdr["OBJECT"]
        self.assertEqual(stamp_line(hdr), "M42")

    def test_stamp_filter_falls_back_to_filter1(self):
        hdr = fits.Header()
        hdr["FILTER1"] = "R"
        self.assertIn("filter R", stamp_line(hdr))

    def test_stamp_filter_joins_both_wheels(self):
        hdr = fits.Header()
        hdr["FILTER1"] = "R"
        hdr["FILTER2"] = "B"
        self.assertIn("filter R+B", stamp_line(hdr))

    def test_stamp_filter_prefers_plain_filter(self):
        hdr = fits.Header()
        hdr["FILTER"] = "V"
        hdr["FILTER1"] = "R"
        hdr["FILTER2"] = "B"
        self.assertEqual(stamp_line(hdr), "filter V")

    def test_stamp_exposure_falls_back_to_exposure(self):
        hdr = fits.Header()
        hdr["EXPOSURE"] = 30
        self.assertIn("30s", stamp_line(hdr))

    def test_stamp_exposure_prefers_exptime(self):
        hdr = fits.Header()
        hdr["EXPTIME"] = 12.5
        hdr["EXPOSURE"] = 30
        self.assertIn("12.5s", stamp_line(hdr))
        self.assertNotIn("30s", stamp_line(hdr))

    def test_stamp_current_spellings_unchanged(self):
        hdr = fits.Header()
        hdr["OBJECT"] = "M31"
        hdr["DATE-OBS"] = "2026-12-15"
        hdr["FILTER"] = "V"
        hdr["EXPTIME"] = 10.0
        self.assertEqual(stamp_line(hdr), "M31 · 2026-12-15 · filter V · 10s")

    def test_large_image_downsampled_before_stretch(self):
        # 4096x2048 -> binned by 4 -> 1024x512, checked at the data level.
        big = np.full((2048, 4096), 100.0, dtype=np.float32)
        big[0:4, 0:4] = 200.0
        path = self.indir / "big.fits"
        write_image(path, big)
        data, _header = load_image(path)
        self.assertEqual(data.shape, (512, 1024))
        self.assertEqual(data[0, 0], 200.0)
        self.assertEqual(data[10, 10], 100.0)

    def test_image_at_or_below_limit_unchanged(self):
        img = np.arange(600 * 800, dtype=float).reshape(600, 800)
        path = self.indir / "small.fits"
        write_image(path, img)
        data, _header = load_image(path)
        self.assertEqual(data.shape, (600, 800))
        np.testing.assert_array_equal(data, img)
        np.testing.assert_array_equal(downsample_large(img), img)

    def test_downsample_partial_edge_blocks(self):
        # 1025 px on a side -> factor 2 -> 513 px; the last block is
        # one pixel wide and is averaged over what it contains.
        img = np.full((10, 1025), 4.0)
        img[:, -1] = 8.0
        out = downsample_large(img)
        self.assertEqual(out.shape, (5, 513))
        self.assertEqual(out[0, 0], 4.0)
        self.assertEqual(out[0, -1], 8.0)

    def test_large_cube_median_combined_then_downsampled(self):
        cube = np.stack([np.full((1200, 1200), v, dtype=np.float32)
                         for v in (10.0, 20.0, 60.0)])
        path = self.indir / "cube.fits"
        write_image(path, cube)
        data, _header = load_image(path)
        self.assertEqual(data.shape, (600, 600))
        self.assertTrue(np.all(data == 20.0))  # median plane, then binned

    def test_recursive_scans_subfolders_with_relative_paths(self):
        write_image(self.indir / "top.fits", self.field, OBJECT="TOP")
        (self.indir / "m42").mkdir()
        (self.indir / "ngc").mkdir()
        write_image(self.indir / "m42" / "dup.fits", self.field, OBJECT="M42")
        write_image(self.indir / "ngc" / "dup.fits", self.field, OBJECT="NGC")
        summary = make([str(self.indir)], str(self.outdir), cols=2, recursive=True)
        self.assertEqual(summary["rendered"], 3)
        self.assertEqual(summary["skipped"], 0)
        rows = read_index(self.outdir)
        self.assertEqual(
            sorted(r["source_file"] for r in rows),
            ["m42/dup.fits", "ngc/dup.fits", "top.fits"],
        )
        for row in rows:
            self.assertEqual(row["status"], "rendered")

    def test_non_recursive_tree_unchanged(self):
        write_image(self.indir / "top.fits", self.field, OBJECT="TOP")
        (self.indir / "sub").mkdir()
        write_image(self.indir / "sub" / "hidden.fits", self.field, OBJECT="SUB")
        summary = make([str(self.indir)], str(self.outdir), cols=1)
        self.assertEqual(summary["rendered"], 1)
        rows = read_index(self.outdir)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["source_file"], str(self.indir / "top.fits"))

    def test_recursive_skipped_subfolder_file_uses_relative_path(self):
        write_image(self.indir / "top.fits", self.field, OBJECT="TOP")
        good = self.indir / "a_sub"
        good.mkdir()
        write_image(good / "good.fits", self.field, OBJECT="GOOD")
        bad = self.indir / "z_bad"
        bad.mkdir()
        (bad / "bad.fits").write_bytes(b"not a FITS file" * 10)
        summary = make([str(self.indir)], str(self.outdir), cols=1, recursive=True)
        self.assertEqual(summary["rendered"], 2)
        self.assertEqual(summary["skipped"], 1)
        rows = read_index(self.outdir)
        # Rows keep collection order even though the skipped row is built first.
        self.assertEqual(
            [r["source_file"] for r in rows],
            ["a_sub/good.fits", "top.fits", "z_bad/bad.fits"],
        )
        by_name = {r["source_file"]: r for r in rows}
        self.assertEqual(by_name["z_bad/bad.fits"]["status"], "skipped")
        self.assertTrue(by_name["z_bad/bad.fits"]["reason"])

    def test_cli_recursive_flag_is_forwarded(self):
        with patch("fitspeek.cli.make") as mock_make:
            result = main(["make", str(self.indir), "--recursive"])
        self.assertEqual(result, 0)
        mock_make.assert_called_once_with(
            [str(self.indir)], "sheets", 3, recursive=True
        )


class TestLargeFrameExample(unittest.TestCase):
    SAMPLE_DIR = Path(__file__).resolve().parent.parent / "examples" / "sample"

    def test_sample_folder_renders_large_frame(self):
        with tempfile.TemporaryDirectory() as tmp:
            with patch("fitspeek.core.stretch", wraps=stretch) as spy:
                summary = make([str(self.SAMPLE_DIR)], tmp, cols=2)
            self.assertEqual(summary["rendered"], 4)
            self.assertEqual(summary["skipped"], 1)
            self.assertEqual(summary["sheets"], 1)
            self.assertTrue((Path(tmp) / "sheet_001.png").exists())
            rows = {Path(r["source_file"]).name: r for r in read_index(tmp)}
            self.assertEqual(rows["large_frame.fits"]["status"], "rendered")
            self.assertEqual(rows["large_frame.fits"]["sheet"], "sheet_001.png")
            self.assertEqual(rows["large_frame.fits"]["tile"], "2")
            self.assertEqual(rows["table_only.fits"]["status"], "skipped")
            # The thumbnail is stretched from the binned array, not the raw one.
            stretched_shapes = [call.args[0].shape for call in spy.call_args_list]
            self.assertIn((367, 700), stretched_shapes)
            self.assertNotIn((1100, 2100), stretched_shapes)

    def test_large_frame_downsampled_by_documented_factor(self):
        path = self.SAMPLE_DIR / "large_frame.fits"
        raw = fits.getdata(path)
        self.assertEqual(raw.shape, (1100, 2100))
        self.assertGreater(max(raw.shape), 1024)
        factor = math.ceil(max(raw.shape) / 1024)
        self.assertEqual(factor, 3)
        expected_shape = (
            math.ceil(raw.shape[0] / factor),
            math.ceil(raw.shape[1] / factor),
        )
        self.assertEqual(expected_shape, (367, 700))
        data, _header = load_image(path)
        self.assertEqual(data.shape, (367, 700))
        self.assertLessEqual(max(data.shape), 1024)
        np.testing.assert_allclose(data, downsample_large(np.asarray(raw, dtype=float)))


if __name__ == "__main__":
    unittest.main()


class TestHtmlReport(unittest.TestCase):
    def test_make_report_html(self):
        import tempfile
        from pathlib import Path as _P
        from fitspeek.cli import main as cli_main
        sample = _P(__file__).resolve().parent.parent / "examples" / "sample"
        with tempfile.TemporaryDirectory() as td:
            out = _P(td) / "report.html"
            code = cli_main(["make", str(sample), "--out",
                             str(_P(td) / "sheets"),
                             "--report-html", str(out)])
            self.assertEqual(code, 0)
            page = out.read_text(encoding="utf-8")
        self.assertTrue(page.startswith("<!DOCTYPE html>"))
        self.assertIn("fitspeek report", page)
        self.assertIn("Result: sheets built", page)
        self.assertIn("table_only.fits", page)
        self.assertIn("no image HDU with data", page)
        self.assertNotIn("<script", page)


class TestHeaderCheck(unittest.TestCase):
    """The header-only check behind the web checker: headers are all it
    may read, and its verdicts must agree with the full tool wherever
    the full tool's reason is itself a header fact."""

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.indir = Path(self._tmp.name)
        rng = np.random.default_rng(7)
        self.field = rng.normal(100, 5, (10, 12))

    def check(self, path):
        from fitspeek.headercheck import check_header_file

        return check_header_file(path)

    def test_plain_image_ok_with_stamp(self):
        path = self.indir / "plain.fits"
        write_image(path, self.field, OBJECT="M42",
                    DATE_OBS="2026-01-01T22:00:00", EXPTIME=30.0)
        result = self.check(path)
        self.assertTrue(result["ok"])
        self.assertEqual(result["findings"], [])
        self.assertEqual(result["image_hdu"], 0)
        self.assertEqual(result["stamp"]["object"], "M42")
        self.assertEqual(result["stamp"]["exposure"], "30s")

    def test_table_only_is_no_image_error(self):
        path = self.indir / "table.fits"
        table = fits.BinTableHDU.from_columns(
            [fits.Column(name="x", format="J", array=[1, 2])])
        fits.HDUList([fits.PrimaryHDU(), table]).writeto(path)
        result = self.check(path)
        self.assertFalse(result["ok"])
        self.assertEqual([f["rule"] for f in result["findings"]],
                         ["no_image_hdu_with_data"])

    def test_corrupt_file_is_unreadable(self):
        path = self.indir / "bad.fits"
        path.write_bytes(b"this is not a FITS file at all\n" * 40)
        result = self.check(path)
        self.assertFalse(result["ok"])
        self.assertEqual(result["findings"][0]["rule"], "unreadable")

    def test_truncated_file_is_flagged_from_headers(self):
        path = self.indir / "full.fits"
        write_image(path, self.field)
        data = path.read_bytes()
        cut = self.indir / "cut.fits"
        cut.write_bytes(data[: len(data) // 2])
        result = self.check(cut)
        self.assertFalse(result["ok"])
        self.assertIn("truncated", [f["rule"] for f in result["findings"]])

    def test_zero_size_primary_warns_but_extension_image_ok(self):
        path = self.indir / "ext.fits"
        primary = fits.PrimaryHDU(data=np.empty((0, 0)))
        image = fits.ImageHDU(data=self.field)
        fits.HDUList([primary, image]).writeto(path)
        result = self.check(path)
        self.assertTrue(result["ok"])
        self.assertEqual(result["image_hdu"], 1)
        self.assertIn("zero_size_image",
                      [f["rule"] for f in result["findings"]])
