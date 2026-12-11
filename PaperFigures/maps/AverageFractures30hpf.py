import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_paths import data
from projection_map_general import plotter_projection

folder = data("maps", "fracture_maps", "30hpf") + os.sep

D30 = (39.89594618591961, 47.961595764988246, 129.62884487791055)
O30 = (4.4671819922749885, 81.56521765338194, -95.25606624539044)

A30 = (40.070469783562594, 74.84417792610682, 106.82813282551056)
B30 = (-20.436753221412605, -99.87641390053194, -91.98796182333355)
P30 = (65.96607104163652, -73.8854889864194, 117.30790909267473)
Y130 = (-66.07498998620105, 106.4592152480219, 119.75156106320586)
Y230 = (-63.227404219319816, 60.96168666896724, 65.04010107209378)

cases = [
    ("A30", "cfR3_30hpf_A_last_systole.vtm", A30),
    ("B30", "cfR3_30hpf_B_last_systole.vtm", B30),
    #("D30", "cfR3_30hpf_D_last_systole.vtm", D30),
    #("O30", "cfR3_30hpf_O_last_systole.vtm", O30),
    ("P30", "cfR3_30hpf_P_last_systole.vtm", P30),
    ("Y130", "cfR3_30hpf_Y1_last_systole.vtm", Y130), # the Q in the folder
    ("Y230", "cfR3_30hpf_Y2_last_systole.vtm", Y230), # the R in the folder
]

if len(sys.argv) > 1 and sys.argv[1] == "show":
    plotter_projection(folder, cases, n_colors=8, field="d", vmin=0.0, vmax=0.7, reference_case=0, op_use_type="both", value_threshold=0.50, smooth_sigma=6.0)
else:
    plotter_projection(folder, cases, "fracture_map_30hpf", field="d", vmin=0.0, vmax=0.7, reference_case=0, show=False, interpolation_resolution = 300, op_use_type="both", value_threshold=0.40, smooth_sigma=6.0)
    plotter_projection(folder, cases, "fracture_map_30hpf_dist8", n_colors=8, field="d", vmin=0.0, vmax=0.7, reference_case=0, show=False, interpolation_resolution = 300, interpolation_radius=0.1, op_use_type="both", value_threshold=0.40, smooth_sigma=6.0)
    #plotter_projection(folder, cases, "fracture_map_30hpf_damage", field="d", vmin=0.0, vmax=1.0, reference_case=0, show=False, interpolation_resolution = 300, op_use_type="both", value_threshold=0.0, smooth_sigma=2.5)