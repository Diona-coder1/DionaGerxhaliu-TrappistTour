"""Run the hybrid beam search (Algorithm 3) and store all complete tours.

usage: python scripts/run_beam.py --width 150 --root-width 245 --out results/runs/beam_main.pkl
"""
import argparse
import os
import pickle
import sys
import time

import numpy as np
from multiprocessing import Pool

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from trappist.beam import beam_search, entry_nodes, node_to_x
from trappist.hv import hypervolume
from trappist.problem import is_feasible, udp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--width", type=int, default=150)
    ap.add_argument("--root-width", type=int, default=245)
    ap.add_argument("--nu", type=int, default=24)
    ap.add_argument("--nv", type=int, default=7)
    ap.add_argument("--de-G", type=int, default=60)
    ap.add_argument("--no-de", action="store_true")
    ap.add_argument("--no-screen", action="store_true")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--offsets", type=float, nargs="*", default=[0.0],
                    help="entry-time offsets (days) w.r.t. the DV_init-optimal T0")
    ap.add_argument("--u-range", type=float, nargs=3, default=None, metavar=("LO", "HI", "N"),
                    help="dense grid of N entry directions u in [LO, HI] (instead of --nu)")
    ap.add_argument("--v-values", type=float, nargs="*", default=None,
                    help="explicit entry latitudes v (0.5 = plane of the planets)")
    ap.add_argument("--T0-scan", type=float, nargs=3, default=None, metavar=("LO", "HI", "STEP"),
                    help="use every entry time in [LO, HI] with DV_init ~ 0 (instead of --offsets)")
    ap.add_argument("--window-max", type=float, default=340.0,
                    help="longest leg allowed with --window-step (days)")
    ap.add_argument("--first-next", default=None,
                    help="planet(s) allowed after the first one, e.g. 'c' for b -> c tours")
    ap.add_argument("--first-window", type=float, nargs=3, default=None, metavar=("LO", "HI", "STEP"),
                    help="DE time windows for the first fly-by leg: from LO to HI days in steps of STEP")
    ap.add_argument("--window-step", type=float, default=None,
                    help="use DE time windows of this width (days) from 5 to 340 instead of the 7 default ones")
    ap.add_argument("--time-bucket", type=float, default=None,
                    help="apply --per-key separately per interval of elapsed time (days)")
    ap.add_argument("--lams", type=float, nargs="*", default=None,
                    help="DV-vs-time weights [m/s per day] of the beam selection (default 0 1 2 4 8 16)")
    ap.add_argument("--per-key", type=int, default=None,
                    help="max nodes per (visited set, current planet); default width // 20")
    ap.add_argument("--planets", default="bcdefgh",
                    help="allowed first planets, e.g. 'b' (default: all seven)")
    ap.add_argument("--out", default="results/runs/beam_main.pkl")
    a = ap.parse_args()

    t0 = time.time()
    roots = entry_nodes(n_u=a.nu, n_v=a.nv, T0_offsets=tuple(a.offsets),
                         planets=["bcdefgh".index(c) for c in a.planets],
                         us=np.linspace(a.u_range[0], a.u_range[1], int(a.u_range[2])) if a.u_range else None,
                         vs=a.v_values, T0_scan=a.T0_scan)
    print(f"{len(roots)} feasible entry nodes ({time.time() - t0:.1f}s)", flush=True)
    kw = dict(de_G=a.de_G, use_de=not a.no_de, use_screen=not a.no_screen, seed=a.seed)
    if a.window_step:
        edges = list(np.arange(5.0, a.window_max, a.window_step)) + [a.window_max]
        kw["windows"] = tuple((float(lo), float(hi)) for lo, hi in zip(edges[:-1], edges[1:]))
    first_kw = {}
    if a.first_next:
        first_kw["allowed_next"] = {"bcdefgh".index(c) for c in a.first_next}
    if a.first_window:
        lo, hi, st = a.first_window
        e = list(np.arange(lo, hi, st)) + [hi]
        first_kw["windows"] = tuple((float(x), float(y)) for x, y in zip(e[:-1], e[1:]))
        first_kw["max_children"] = 4 * len(first_kw["windows"])
    with Pool(a.workers) as pool:
        final = beam_search(roots, width=a.width, root_width=a.root_width, expand_kw=kw, pool=pool,
                            per_key=a.per_key, time_bucket=a.time_bucket, first_kw=first_kw, lams=a.lams,
                            log=lambda m: print(m, flush=True))
    sols = []
    for n in final:
        x = node_to_x(n)
        f = udp.fitness(x)
        if is_feasible(f):
            sols.append((x, f))
    pts = [f[:2] for _, f in sols]
    print(f"complete feasible tours: {len(sols)}   HV = {hypervolume(pts):,.0f}   "
          f"time {time.time() - t0:.0f}s", flush=True)
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with open(a.out, "wb") as fh:
        pickle.dump({"solutions": sols, "args": vars(a), "seconds": time.time() - t0}, fh)


if __name__ == "__main__":
    main()
