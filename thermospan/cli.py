"""CLI entrypoint for thermospan."""

from __future__ import annotations

import argparse
import json

from .scanner import scan_fasta
from .scorer import score_guide


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="thermospan", description="ThermoSpan: IS621 dual-strand thermodynamic guide & bacterial off-target scorer")
    sub = ap.add_subparsers(dest="cmd", required=True)

    sc = sub.add_parser("score", help="Score a 11-bp target/donor DNA and bridge RNA loop pair")
    sc.add_argument("--dna11", required=True)
    sc.add_argument("--loop11", required=True)
    sc.add_argument("--dna31", default=None)
    sc.add_argument("--mode", choices=("target", "donor"), default="target")

    sf = sub.add_parser("scan", help="Two-channel CT-core genomic off-target scan on FASTA")
    sf.add_argument("--fasta", required=True)
    sf.add_argument("--tbl14", required=True)
    sf.add_argument("--dbl14", default="ACAGTATCTTGTAT")
    sf.add_argument("--max-hamming", type=int, default=4)
    sf.add_argument("--workers", type=int, default=4)
    sf.add_argument("--extended-14bp", action="store_true", help="[Experimental: 7bp-RTG / 14bp programmed arms only; degrades 4bp-RTG WT IS621]")
    sf.add_argument("--top-k", type=int, default=20)
    sf.add_argument("--exclude-exact-tbl11", action="store_true", help="Exclude exact 11-bp TBL match (for 4bp-RTG constructs)")

    args = ap.parse_args(argv)
    if args.cmd == "score":
        print(json.dumps(score_guide(args.dna11, args.loop11, dna31=args.dna31, mode=args.mode), indent=2))
    else:
        print(json.dumps(scan_fasta(args.fasta, tbl14=args.tbl14, dbl14=args.dbl14, max_hamming=args.max_hamming, workers=args.workers, extended_14bp=args.extended_14bp, top_k=args.top_k, exclude_exact_tbl11=args.exclude_exact_tbl11), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
