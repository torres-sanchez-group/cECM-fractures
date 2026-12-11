import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_paths import data
from projection_map_general import plotter_projection

folder = data("maps", "strain_map", "48hpf") + os.sep

A48 = (-70.81292075611914, 26.992404556303846, 20.368492764536132)
B48 = (-78.59571242162166, -141.4429933830447, -138.9046047905831)
E48 = (74.16081544439008, 36.437057164744786, -32.91086872243716)
O48 = (60.06385097317906, 157.2684577094985, -153.72040045714647)
P48 = (10.052513706027401, 90.15050802543321, 90.44143716515495)


cases = [
    ("A48", "48hpf_A_strain.vtm", A48),
    ("B48", "48hpf_B_strain.vtm", B48),
    ("E48", "48hpf_E_strain.vtm", E48),
    ("O48", "48hpf_O_strain.vtm", O48),
    ("P48", "48hpf_P_strain.vtm", P48),
]

if len(sys.argv) > 1 and sys.argv[1] == "show":
    plotter_projection(folder, cases, field="J_maximum", n_colors=12, vmin=1.0, vmax=2.15, reference_case=2, interpolation_resolution = 300, smooth_sigma=6.0)
else:
    plotter_projection(folder, cases, "strain_map_48hpf_cont_v", field="J_maximum", vmin=1.0, vmax=2.15, reference_case=2, show=False, interpolation_resolution = 300, smooth_sigma=6.0)
    plotter_projection(folder, cases, "strain_map_48hpf_d12_v", n_colors=12, field="J_maximum", vmin=1.0, vmax=2.15, reference_case=2, show=False, interpolation_resolution = 300, smooth_sigma=6.0)