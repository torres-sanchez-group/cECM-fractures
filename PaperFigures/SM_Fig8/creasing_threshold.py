"""SM Fig 8: critical compression for creasing vs initial wall thickness.

The ring simulations (2607_CJHyperInstFinalCompression) were not kept. The
thresholds detected in them are published in the data record as
SM_Fig8/creasing_thresholds.csv; this script plots them with the same function
and options used for the paper. Experimental markers are defined in
Scripts/instability_plots.py.
"""
import os
import sys

import pandas as pd

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, ".."))
sys.path.insert(0, os.path.join(here, "..", "..", "Scripts"))
from data_paths import data
import instability_plots as ip

table = pd.read_csv(data("SM_Fig8", "creasing_thresholds.csv"))
by_material = {m: g.reset_index(drop=True) for m, g in table.groupby("material")}

# Read the thresholds from the CSV instead of the (deleted) simulation folders.
ip.buckling_vs_thickness = lambda directory, pattern, *a, **k: by_material[pattern].copy()

ip.plot_buckling_vs_thickness(
    ".", pattern=["neo-Hookean", "Ogden"],
    labels=["Creasing instability (neo-Hookean)", "Creasing instability (Ogden)"],
    show_sys_dias=True, show_sys_rest=False,
    title="Creasing instability (simulation)\nvs experimental systole-diastole compression",
    xlim=(0.09, 0.36), unstable_label_offset=(0.20, 0.13),
    thickness_regex=r"thickess_([0-9]*\.?[0-9]+)",
    png="creasing_neohookean_ogden_cyclic", show_points=False, show_grid=False, show=False)
print("wrote creasing_neohookean_ogden_cyclic.png")
