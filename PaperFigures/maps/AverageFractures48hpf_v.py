import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_paths import data
from projection_map_general import plotter_projection

folder = data("maps", "fracture_maps", "48hpf") + os.sep

A48 = (-70.81292075611914, 26.992404556303846, 20.368492764536132)
B48 = (-78.59571242162166, -141.4429933830447, -138.9046047905831)
E48 = (74.16081544439008, 36.437057164744786, -32.91086872243716)
O48 = (60.06385097317906, 157.2684577094985, -153.72040045714647)
P48 = (10.052513706027401, 90.15050802543321, 90.44143716515495)


cases = [
    ("A48", "cfR3_48hpf_A_last_systole.vtm", A48),
    ("B48", "cfR3_48hpf_Bc_last_systole.vtm", B48),
    ("E48", "cfR3_48hpf_E_last_systole.vtm", E48),
    ("O48", "cfR3_48hpf_O_last_systole.vtm", O48),
    ("P48", "cfR3_48hpf_P_last_systole.vtm", P48),
]

if len(sys.argv) > 1 and sys.argv[1] == "show":
    plotter_projection(folder, cases, n_colors=8, field="d", vmin=0.0, vmax=0.7, reference_case=2, op_use_type="both", value_threshold=0.5, smooth_sigma=6.0)
else:
    plotter_projection(folder, cases, "fracture_map_48hpf_v", field="d", vmin=0.0, vmax=0.7, reference_case=2, show=False, interpolation_resolution = 300, op_use_type="both", value_threshold=0.50, smooth_sigma=6.0)
    plotter_projection(folder, cases, "fracture_map_48hpf_dist8_v", n_colors=8, field="d", vmin=0.0, vmax=0.7, reference_case=2, show=False, interpolation_resolution = 300, op_use_type="both", value_threshold=0.50, smooth_sigma=6.0)
    #plotter_projection(folder, cases, "fracture_map_48hpf_v_damage", field="d", vmin=0.0, vmax=1.0, reference_case=2, show=False, interpolation_resolution = 300, op_use_type="both", value_threshold=0.00, smooth_sigma=2.5)