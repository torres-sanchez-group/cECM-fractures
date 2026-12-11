import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_paths import data
from projection_map_general import plotter_projection

folder = data("maps", "strain_map", "36hpf") + os.sep

A36 = (-72.65374966654123, -89.17778098805218, -26.46926601081723)
B36 = (-10.521409067488523, 94.01902308740051, 140.06184285566906)
E36 = (-67.74306989172854, -74.562085285394, -17.8162653469145)
O36 = (-60.27909469393437, -73.91083427574377, -73.91446245321387)
P36 = (87.17787076877218, 58.733111619075466, -47.386171119378666)

cases = [
    ("A36", "36hpf_A_strain.vtm", A36),
    ("B36", "36hpf_B_strain.vtm", B36),
    ("E36", "36hpf_E_strain.vtm", E36),
    ("O36", "36hpf_O_strain.vtm", O36),
    ("P36", "36hpf_P_strain.vtm", P36),
]

if len(sys.argv) > 1 and sys.argv[1] == "show":
    plotter_projection(folder, cases, field="J_maximum", vmin=1.0, vmax=2.15, reference_case=1)
else:
    plotter_projection(folder, cases, "strain_map_36hpf_cont", field="J_maximum", vmin=1.0, vmax=2.15, reference_case=1, show=False, interpolation_resolution = 300, smooth_sigma=6.0)
    plotter_projection(folder, cases, "strain_map_36hpf_disc12", n_colors=12, field="J_maximum", vmin=1.0, vmax=2.15, reference_case=1, show=False, interpolation_resolution = 300, smooth_sigma=6.0)