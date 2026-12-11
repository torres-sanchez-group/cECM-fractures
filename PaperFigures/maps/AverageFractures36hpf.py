import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_paths import data
from projection_map_general import plotter_projection

folder = data("maps", "fracture_maps", "36hpf") + os.sep

A36 = (-72.65374966654123, -89.17778098805218, -26.46926601081723)
B36 = (-10.521409067488523, 94.01902308740051, 140.06184285566906)
E36 = (-67.74306989172854, -74.562085285394, -17.8162653469145)
O36 = (-60.27909469393437, -73.91083427574377, -73.91446245321387)
P36 = (87.17787076877218, 58.733111619075466, -47.386171119378666)

cases = [
    ("A36", "cfR3_36hpf_A_last_systole.vtm", A36),
    ("B36", "cfR3_36hpf_B_last_systole.vtm", B36),
    ("E36", "cfR3_36hpf_E_last_systole.vtm", E36),
    ("O36", "cfR3_36hpf_O_last_systole.vtm", O36),
    ("P36", "cfR3_36hpf_P_last_systole.vtm", P36),
]

if len(sys.argv) > 1 and sys.argv[1] == "show":
    plotter_projection(folder, cases, n_colors=8, field="d", vmin=0.0, vmax=0.7, reference_case=1, op_use_type="both", value_threshold=0.55, smooth_sigma=6.0)
else:
    plotter_projection(folder, cases, "fracture_map_36hpf", field="d", vmin=0.0, vmax=0.7, reference_case=1, show=False, interpolation_resolution = 300, op_use_type="both", value_threshold=0.55, smooth_sigma=6.0)
    plotter_projection(folder, cases, "fracture_map_36hpf_dist8", n_colors=8, field="d", vmin=0.0, vmax=0.7, reference_case=1, show=False, interpolation_resolution = 300, op_use_type="both", value_threshold=0.55, smooth_sigma=6.0)
    #plotter_projection(folder, cases, "fracture_map_36hpf_damage", field="d", vmin=0.0, vmax=1.0, reference_case=1, show=False, interpolation_resolution = 300, op_use_type="both", value_threshold=0.0, smooth_sigma=2.5)