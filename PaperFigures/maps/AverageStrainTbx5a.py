import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_paths import data
from projection_map_general import plotter_projection

folder = data("maps", "strain_map", "tbx5a") + os.sep

Atbx5a = (-84.18176675968058, 0.12468348806841398, 12.419419164502678)
Btbx5a = (33.40862737509479, 74.20831420000859, -85.59079591639002)
Ctbx5a = (-22.98024780692378, -87.8109716944707, -95.93553493716135)
Otbx5a = (37.21075456093766, -99.49132811349948, 81.19107191251281)
Ptbx5a = (23.3631519103548, -78.31705105910541, 117.95678176566189)

cases = [
    ("Atbx5a", "tbx5a_A_strain.vtm", Atbx5a),
    ("Btbx5a", "tbx5a_B_strain.vtm", Btbx5a),
    ("Ctbx5a", "tbx5a_C_strain.vtm", Ctbx5a),
    ("Otbx5a", "tbx5a_O_strain.vtm", Otbx5a),
    ("Ptbx5a", "tbx5a_P_strain.vtm", Ptbx5a),
]

# if the first argument of the command line is shown, show=True
if len(sys.argv) > 1 and sys.argv[1] == "show":
    plotter_projection(folder, cases, n_colors=12, field="J_maximum", vmin=1.0, vmax=2.15, reference_case=0, interpolation_resolution = 300, smooth_sigma=6.)
else:
    plotter_projection(folder, cases, "strain_map_tbx5a_cont", field="J_maximum", vmin=1.0, vmax=2.15, reference_case=0, show=False, interpolation_resolution = 300, smooth_sigma=6.0)
    plotter_projection(folder, cases, "strain_map_tbx5a_dist12", n_colors=12, field="J_maximum", vmin=1.0, vmax=2.15, reference_case=0, show=False, interpolation_resolution = 300, smooth_sigma=6.0)