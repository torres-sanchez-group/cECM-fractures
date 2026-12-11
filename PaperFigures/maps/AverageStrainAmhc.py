import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_paths import data
from projection_map_general import plotter_projection

folder = data("maps", "strain_map", "amhc") + os.sep

Aamhc = (12.01182136566243, 68.7707312091786, 115.67083544824821)
Bamhc = (51.03887276022928, 67.3785133157764, 146.29521261157373)
Camhc = (2.3915215859653545, 83.14436533745231, 84.43197330158392)
Oamhc = (-7.5000573226205605, 82.81879630011635, 84.00702873805334)
Pamhc = (-12.84768736367928, 68.84363791213411, 86.08085939834021)

cases = [
    ("Aamhc", "amhc_A_strain.vtm", Aamhc),
    ("Bamhc", "amhc_B_strain.vtm", Bamhc),
    ("Camhc", "amhc_C_strain.vtm", Camhc),
    ("Oamhc", "amhc_O_strain.vtm", Oamhc),
    ("Pamhc", "amhc_P_strain.vtm", Pamhc),
]

# if the first argument of the command line is shown, show=True
if len(sys.argv) > 1 and sys.argv[1] == "show":
    plotter_projection(folder, cases, field="J_maximum", vmin=1.0, vmax=2.15, reference_case=1, n_colors=16, interpolation_resolution = 300, smooth_sigma=1.0)
else:
    plotter_projection(folder, cases, "strain_map_amhc_cont", field="J_maximum", vmin=1.0, vmax=2.15, reference_case=1, show=False, interpolation_resolution = 300, smooth_sigma=1.0)
    plotter_projection(folder, cases, "strain_map_amhc_disc12", n_colors=12,  field="J_maximum", vmin=1.0, vmax=2.15, reference_case=1, show=False, interpolation_resolution = 300, smooth_sigma=1.0)