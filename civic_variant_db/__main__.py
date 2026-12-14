"""Command line entry point; all data processing is local."""

import argparse
import json
from pathlib import Path

from . import __version__
from .pipeline import build, prepare


def main(argv=None):
    parser = argparse.ArgumentParser(description="CIViC/VEP SNV database builder (research prototype)")
    parser.add_argument("--version", action="version", version=__version__)
    commands = parser.add_subparsers(dest="command", required=True)
    prep = commands.add_parser("prepare", help="Extract simple protein descriptions for external VEP")
    prep.add_argument("--evidence", type=Path, required=True)
    prep.add_argument("--outdir", type=Path, required=True)
    merge = commands.add_parser("build", help="Join VEP mappings to exact source molecular profiles")
    merge.add_argument("--evidence", type=Path, required=True)
    merge.add_argument("--vep", type=Path, required=True)
    merge.add_argument("--assembly", choices=["GRCh37", "GRCh38"], required=True)
    merge.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        if args.command == "prepare":
            result = prepare(args.evidence, args.outdir)
        else:
            result = build(args.evidence, args.vep, args.assembly, args.outdir)
    except (OSError, ValueError, UnicodeError) as exc:
        parser.exit(2, f"error: {exc}\n")
    print(json.dumps(result, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
