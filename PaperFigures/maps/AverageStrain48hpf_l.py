import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_paths import data
from projection_map_general import plotter_projection

folder = data("maps", "strain_map", "48hpf") + os.sep

A48 = (-27.49713220342744, 102.82704635938002, 92.04636594627254)
B48 = (-26.410426259963767, 84.17663298490528, 94.60213154942369)
E48 = (7.581452083625584, 94.77178226330102, -89.26835512169775)
O48 = (-30.842628004759185, 85.26602572621988, -104.92568571830925)
P48 = (76.6098316260033, 15.691170658403262, 166.25940292298884)


cases = [
    ("A48", "48hpf_A_strain.vtm", A48),
    ("B48", "48hpf_B_strain.vtm", B48),
    ("E48", "48hpf_E_strain.vtm", E48),
    ("O48", "48hpf_O_strain.vtm", O48),
    ("P48", "48hpf_P_strain.vtm", P48),
]

if len(sys.argv) > 1 and sys.argv[1] == "show":
    plotter_projection(folder, cases, field="J_maximum", n_colors=12, vmin=1.0, vmax=2.15, reference_case=2, smooth_sigma=1.0)
else:
    plotter_projection(folder, cases, "strain_map_48hpf_cont_l", field="J_maximum", vmin=1.0, vmax=2.15, reference_case=2, show=False, interpolation_resolution = 300, smooth_sigma=6.0)
    plotter_projection(folder, cases, "strain_map_48hpf_d12_l", n_colors=12, field="J_maximum", vmin=1.0, vmax=2.15, reference_case=2, show=False, interpolation_resolution = 300, smooth_sigma=6.0)
