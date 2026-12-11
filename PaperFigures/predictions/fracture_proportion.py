"""Fig 3k, 3l and 3o: fracture proportion after a given number of heartbeats.

Reads the *_evolution.txt file written by hlMechanicalFractureModel and prints,
for each requested beat k, 1 - integD at t = k * 2*pi / frequency (linear
interpolation in time), as in the paper.

    python3 fracture_proportion.py <evolution.txt> --frequency 2.5 --beats 1 2 10
"""
import argparse

import numpy as np

INTEG_D = 14  # column of integD in the evolution file

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("evolution", help="*_evolution.txt file of one simulation")
parser.add_argument("--frequency", type=float, required=True, help="frequency used in the simulation")
parser.add_argument("--beats", type=int, nargs="+", default=[1], help="heartbeats at which to evaluate")
args = parser.parse_args()

data = np.loadtxt(args.evolution, comments="#")
time, integ_d = data[:, 1], data[:, INTEG_D]
period = 2 * np.pi / args.frequency
if time[-1] < max(args.beats) * period:
    raise SystemExit(f"{args.evolution} ends at t={time[-1]:.3f}, before beat {max(args.beats)}")

print("beat,time,fracture_proportion")
for k in args.beats:
    t = k * period
    print(f"{k},{t:.4f},{1.0 - np.interp(t, time, integ_d):.4f}")
