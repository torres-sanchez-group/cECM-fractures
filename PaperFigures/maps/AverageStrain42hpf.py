import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_paths import data
from projection_map_general import plotter_projection

folder = data("maps", "strain_map", "42hpf") + os.sep

A42 = (-81.24618528091372, 99.29910104526712, 149.5719262744819)
C42 = (-57.99082249738663, 75.65966388987232, 144.02729455206455)
D42 = (-72.03727034051717, 77.72377846919034, 153.47812042823892)
O42 = (-13.02554123985286, 83.2323490016929, 114.59954491610524)
P42 = (-54.604486961402564, -97.22968278030122, -64.88871641441851)

cases = [
    ("A30", "42hpf_A_strain.vtm", A42),
    ("C30", "42hpf_C_strain.vtm", C42),
    ("D30", "42hpf_D_strain.vtm", D42),
    ("O30", "42hpf_O_strain.vtm", O42),
    ("P30", "42hpf_P_strain.vtm", P42),
]

if len(sys.argv) > 1 and sys.argv[1] == "show":
    plotter_projection(folder, cases, field="J_maximum", vmin=1.0, vmax=2.15, reference_case=2, n_colors=12, interpolation_resolution = 300, smooth_sigma=6.0)
else:
    plotter_projection(folder, cases, "strain_map_42hpf_cont", field="J_maximum", vmin=1.0, vmax=2.15, reference_case=2, show=False, interpolation_resolution = 300, smooth_sigma=6.0)
    #plotter_projection(folder, cases, "strain_map_42hpf_disc6", field="J_maximum", vmin=1.0, vmax=2.15, reference_case=2, show=False, interpolation_resolution = 300, smooth_sigma=1.0, n_colors=6)
    #plotter_projection(folder, cases, "strain_map_42hpf_disc8", field="J_maximum", vmin=1.0, vmax=2.15, reference_case=2, show=False, interpolation_resolution = 300, smooth_sigma=1.0, n_colors=8)
    #plotter_projection(folder, cases, "strain_map_42hpf_disc10", field="J_maximum", vmin=1.0, vmax=2.15, reference_case=2, show=False, interpolation_resolution = 300, smooth_sigma=1.0, n_colors=10)
    plotter_projection(folder, cases, "strain_map_42hpf_disc12", n_colors=12, field="J_maximum", vmin=1.0, vmax=2.15, reference_case=2, show=False, interpolation_resolution = 300, smooth_sigma=6.0)
