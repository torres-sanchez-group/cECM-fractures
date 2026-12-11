import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_paths import data
from projection_map_general import plotter_projection

folder = data("maps", "fracture_maps", "amhc") + os.sep

Aamhc = (12.01182136566243, 68.7707312091786, 115.67083544824821)
Bamhc = (51.03887276022928, 67.3785133157764, 146.29521261157373)
Camhc = (2.3915215859653545, 83.14436533745231, 84.43197330158392)
Oamhc = (-7.5000573226205605, 82.81879630011635, 84.00702873805334)
Pamhc = (-12.84768736367928, 68.84363791213411, 86.08085939834021)

cases = [
    ("Aamhc", "cfR3_amhc_A_last_systole.vtm", Aamhc),
    ("Bamhc", "cfR3_amhc_B_last_systole.vtm", Bamhc),
    ("Camhc", "cfR3_amhc_C_last_systole.vtm", Camhc),
    ("Oamhc", "cfR3_amhc_O_last_systole.vtm", Oamhc),
    ("Pamhc", "cfR3_amhc_P_last_systole.vtm", Pamhc),
]

if len(sys.argv) > 1 and sys.argv[1] == "show":
    plotter_projection(folder, cases, n_colors=8, field="d", vmin=0.0, vmax=0.7, reference_case=1, op_use_type="front", value_threshold=0.40, smooth_sigma=6.0)
else:
    plotter_projection(folder, cases, "fracture_map_amhc", field="d", vmin=0.0, vmax=0.7, reference_case=1, show=False, interpolation_resolution = 300, op_use_type="front", value_threshold=0.40, smooth_sigma=6.0)
    plotter_projection(folder, cases, "fracture_map_amhc_dist8", n_colors=8, field="d", vmin=0.0, vmax=0.7, reference_case=1, show=False, interpolation_resolution = 300, op_use_type="front", value_threshold=0.40, smooth_sigma=6.0)
    #plotter_projection(folder, cases, "fracture_map_amhc_damage", field="d", vmin=0.0, vmax=1.0, reference_case=1, show=False, interpolation_resolution = 300, op_use_type="front", value_threshold=0.00, smooth_sigma=2.5)