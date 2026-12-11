import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_paths import data
from projection_map_general import plotter_projection

folder = data("maps", "fracture_maps", "42hpf") + os.sep

A42 = (-81.24618528091372, 99.29910104526712, 149.5719262744819)
C42 = (-57.99082249738663, 75.65966388987232, 144.02729455206455)
D42 = (-72.03727034051717, 77.72377846919034, 153.47812042823892)
O42 = (-13.02554123985286, 83.2323490016929, 114.59954491610524)
P42 = (-54.604486961402564, -97.22968278030122, -64.88871641441851)

cases = [
    ("A42", "cfR3_42hpf_A_last_systole.vtm", A42),
    ("C42", "cfR3_42hpf_C_last_systole.vtm", C42),
    ("D42", "cfR3_42hpf_D_last_systole.vtm", D42),
    ("O42", "cfR3_42hpf_O_last_systole.vtm", O42),
    ("P42", "cfR3_42hpf_P_last_systole.vtm", P42),
]

if len(sys.argv) > 1 and sys.argv[1] == "show":
    plotter_projection(folder, cases, n_colors=8, field="d", vmin=0.0, vmax=0.7, reference_case=2, op_use_type="both", value_threshold=0.50, smooth_sigma=6.0)
else:
    plotter_projection(folder, cases, "fracture_map_42hpf", field="d", vmin=0.0, vmax=0.7, reference_case=2, show=False, interpolation_resolution = 300, op_use_type="front", value_threshold=0.50, smooth_sigma=6.0)
    plotter_projection(folder, cases, "fracture_map_42hpf_dist8", n_colors=8, field="d", vmin=0.0, vmax=0.7, reference_case=2, show=False, interpolation_resolution = 300, op_use_type="front", value_threshold=0.50, smooth_sigma=6.0)
    #plotter_projection(folder, cases, "fracture_map_42hpf_damage", field="d", vmin=0.0, vmax=1.0, reference_case=2, show=False, interpolation_resolution = 300, op_use_type="front", value_threshold=0.0, smooth_sigma=2.5)