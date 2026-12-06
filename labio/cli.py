"""Command-line interface and deterministic self-test for labio."""
from __future__ import annotations

import argparse
import json
import sys

from .core import _smoke, emf, hplc, integrate, melt, prism, trace


def run_selftest() -> int:
    print("== labio selftest ==")
    bad = 0
    for label, ok, info in _smoke():
        print(f"  {'PASS' if ok else 'FAIL'}  {label}" + ("" if ok else f" ({info})"))
        if not ok:
            bad += 1
    print(f"selftest: {3 - bad}/3 passed")
    return 1 if bad else 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="labio", description="Zero-GUI parsers for wet-lab instrument exports.")
    parser.add_argument("--selftest", action="store_true", help="Run offline smoke checks and exit.")
    sub = parser.add_subparsers(dest="cmd")

    p_pr = sub.add_parser("prism", help="Extract sheets and columns from a GraphPad .prism file.")
    p_pr.add_argument("path")

    p_me = sub.add_parser("melt", help="Extract parabolic trough Tm from LightCycler -dF/dT .txt export(s).")
    p_me.add_argument("path")
    p_me.add_argument("--lo", type=float, default=35.0)
    p_me.add_argument("--hi", type=float, default=65.0)

    p_hp = sub.add_parser("hplc", help="Parse Shimadzu LabSolutions PDA Peak Table and within-run conversion.")
    p_hp.add_argument("path")
    p_hp.add_argument("--channel", default="auto")
    p_hp.add_argument("--sub-rt", type=float, default=16.3)
    p_hp.add_argument("--win", type=float, default=0.7)

    p_tr = sub.add_parser("trace", help="Summarize Shimadzu chromatogram trace with SNIP baseline & MAD S/N peaks.")
    p_tr.add_argument("path")
    p_tr.add_argument("--channel", default="auto")
    p_tr.add_argument("--no-baseline", action="store_true")

    p_em = sub.add_parser("emf", help="Extract sample chromatograms directly from binary Windows .emf figure.")
    p_em.add_argument("path")
    p_em.add_argument("--t-offset", type=float, default=0.0)

    p_in = sub.add_parser("integrate", help="Integrate named RT windows across .txt/.emf traces.")
    p_in.add_argument("sources", nargs="+")
    p_in.add_argument("--window", action="append", nargs=3, metavar=("NAME", "RT_LO", "RT_HI"), required=True)
    p_in.add_argument("--channel", default="auto")

    args = parser.parse_args(argv)
    if args.selftest:
        return run_selftest()
    if args.cmd == "prism":
        res = prism(args.path)
    elif args.cmd == "melt":
        res = melt(args.path, lo=args.lo, hi=args.hi)
    elif args.cmd == "hplc":
        ch = "auto" if args.channel == "auto" else int(args.channel)
        res = hplc(args.path, ch=ch, sub_rt=args.sub_rt, win=args.win)
    elif args.cmd == "trace":
        ch = "auto" if args.channel == "auto" else int(args.channel)
        res = trace(args.path, ch=ch, baseline=not args.no_baseline)
    elif args.cmd == "emf":
        res = emf(args.path, t_offset=args.t_offset)
    elif args.cmd == "integrate":
        ch = "auto" if args.channel == "auto" else int(args.channel)
        wins = [[n, float(lo), float(hi)] for n, lo, hi in args.window]
        res = integrate(args.sources, wins, ch=ch)
    else:
        parser.print_help()
        return 0

    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0 if res.get("ok", True) else 1


if __name__ == "__main__":
    raise SystemExit(main())
