import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_paths import data
from projection_map_general import plotter_projection

folder = data("maps", "fracture_maps", "48hpf") + os.sep

A48 = (-27.49713220342744, 102.82704635938002, 92.04636594627254)
B48 = (-26.410426259963767, 84.17663298490528, 94.60213154942369)
E48 = (7.581452083625584, 94.77178226330102, -89.26835512169775)
O48 = (-30.842628004759185, 85.26602572621988, -104.92568571830925)
P48 = (76.6098316260033, 15.691170658403262, 166.25940292298884)


cases = [
    ("A48", "cfR3_48hpf_A_last_systole.vtm", A48),
    ("B48", "cfR3_48hpf_Bc_last_systole.vtm", B48),
    ("E48", "cfR3_48hpf_E_last_systole.vtm", E48),
    ("O48", "cfR3_48hpf_O_last_systole.vtm", O48),
    ("P48", "cfR3_48hpf_P_last_systole.vtm", P48),
]

if len(sys.argv) > 1 and sys.argv[1] == "show":
    plotter_projection(folder, cases, n_colors=8, field="d", vmin=0.0, vmax=0.7, reference_case=2, op_use_type="front", value_threshold=0.50, smooth_sigma=6.0)
else:
    plotter_projection(folder, cases, "fracture_map_48hpf_l", field="d", vmin=0.0, vmax=0.7, reference_case=2, show=False, interpolation_resolution = 300, op_use_type="front", value_threshold=0.50, smooth_sigma=6.0)
    #plotter_projection(folder, cases, "fracture_map_48hpf_l_damage", field="d", vmin=0.0, vmax=1.0, reference_case=2, show=False, interpolation_resolution = 300, op_use_type="front", value_threshold=0.0, smooth_sigma=2.5)
    plotter_projection(folder, cases, "fracture_map_48hpf_dist8_l", n_colors=8, field="d", vmin=0.0, vmax=0.7, reference_case=2, show=False, interpolation_resolution = 300, op_use_type="front", value_threshold=0.50, smooth_sigma=6.0)
