"""Command-line interface for fitspeek."""

from __future__ import annotations

import argparse
import sys

from . import __version__
from .core import make
from .report import build_html_report


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        prog="fitspeek",
        description="Turn a pile of FITS image files into contact-sheet PNGs "
        "with header stamps, for quick triage.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    make_parser = sub.add_parser(
        "make", help="build contact sheets from FITS files or folders"
    )
    make_parser.add_argument(
        "inputs",
        nargs="+",
        help="FITS files and/or folders containing FITS files",
    )
    make_parser.add_argument(
        "--out",
        default="sheets",
        help="output folder for sheet PNGs and index.csv (default: sheets)",
    )
    make_parser.add_argument(
        "--cols",
        type=int,
        default=3,
        help="thumbnails per row and column on each sheet (default: 3)",
    )
    make_parser.add_argument(
        "--recursive",
        action="store_true",
        help="scan folder inputs including all subfolders",
    )
    make_parser.add_argument(
        "--report-html",
        default=None,
        metavar="PATH",
        help="also write one self-contained shareable HTML report page "
             "(what was rendered, what was skipped and why) to PATH",
    )

    args = parser.parse_args(argv)
    if args.command == "make":
        if args.cols < 1 or args.cols > 10:
            parser.error("--cols must be in the range 1 to 10")
        if args.recursive:
            summary = make(args.inputs, args.out, args.cols, recursive=True)
        else:
            summary = make(args.inputs, args.out, args.cols)
        if args.report_html:
            findings = []
            artefact_lines = []
            for row in summary["rows"]:
                artefact_lines.append(
                    f"{row['source_file']}: {row['status']}"
                    + (f" — {row['reason']}" if row["reason"] else "")
                    + (f" (sheet {row['sheet']}, tile {row['tile']})"
                       if row["sheet"] else ""))
                if row["status"] == "skipped":
                    findings.append(("warning", "skipped",
                                     f"{row['source_file']} — {row['reason']}"))
            page = build_html_report(
                tool="fitspeek", version=__version__,
                repo_url="https://github.com/RakTikoo/fitspeek",
                verdict_label="sheets built" if summary["rendered"] else "nothing rendered",
                verdict_class="valid" if summary["rendered"] else "cant_check",
                summary=(f"Rendered {summary['rendered']} image(s) into "
                         f"{summary['sheets']} contact sheet(s) in "
                         f"{summary['out_dir']}; skipped "
                         f"{summary['skipped']} file(s)."),
                findings=findings,
                artefact_label="Files rendered and skipped",
                artefact_text="\n".join(artefact_lines) or "(no files)")
            try:
                with open(args.report_html, "w", encoding="utf-8") as fh:
                    fh.write(page)
            except OSError as exc:
                print(f"fitspeek: cannot write HTML report: {exc}",
                      file=sys.stderr)
                return 2
            print(f"HTML report: {args.report_html}")
        return 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
