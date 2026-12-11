import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_paths import data
from projection_map_general import plotter_projection

folder = data("maps", "fracture_maps", "tbx5a") + os.sep

Atbx5a = (-84.18176675968058, 0.12468348806841398, 12.419419164502678)
Btbx5a = (33.40862737509479, 74.20831420000859, -85.59079591639002)
Ctbx5a = (-22.98024780692378, -87.8109716944707, -95.93553493716135)
Otbx5a = (37.21075456093766, -99.49132811349948, 81.19107191251281)
Ptbx5a = (23.3631519103548, -78.31705105910541, 117.95678176566189)

cases = [
    ("Atbx5a", "cfR3_tbx5a_A_last_systole.vtm", Atbx5a),
    ("Btbx5a", "cfR3_tbx5a_B_last_systole.vtm", Btbx5a),
    ("Ctbx5a", "cfR3_tbx5a_C_last_systole.vtm", Ctbx5a),
    ("Otbx5a", "cfR3_tbx5a_O_last_systole.vtm", Otbx5a),
    ("Ptbx5a", "cfR3_tbx5a_P_last_systole.vtm", Ptbx5a),
]

if len(sys.argv) > 1 and sys.argv[1] == "show":
    plotter_projection(folder, cases, n_colors=8, field="d", vmin=0.0, vmax=0.7, reference_case=0, op_use_type="front", value_threshold=0.50, smooth_sigma=6.0)
else:
    plotter_projection(folder, cases, "fracture_map_tbx5a", field="d", vmin=0.0, vmax=0.7, reference_case=0, show=False, interpolation_resolution = 300, op_use_type="front", value_threshold=0.50, smooth_sigma=6.0)
    plotter_projection(folder, cases, "fracture_map_tbx5a_dist8", n_colors=8, field="d", vmin=0.0, vmax=0.7, reference_case=0, show=False, interpolation_resolution = 300, op_use_type="front", value_threshold=0.50, smooth_sigma=6.0)
    #plotter_projection(folder, cases, "fracture_map_tbx5a_damage", field="d", vmin=0.0, vmax=1.0, reference_case=1, show=False, interpolation_resolution = 300, op_use_type="front", value_threshold=0.0, smooth_sigma=2.5)