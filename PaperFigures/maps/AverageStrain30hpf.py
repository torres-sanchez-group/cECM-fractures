import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_paths import data
from projection_map_general import plotter_projection

folder = data("maps", "strain_map", "30hpf") + os.sep

#A30 = (60.59225922892785, 62.02612160249362, 116.94377009847554)
#B30 = (-40.34647136110002, -97.75907109143536, -91.34535537167181)
#D30 = (39.89594618591961, 47.961595764988246, 129.62884487791055)
#O30 = (4.4671819922749885, 81.56521765338194, -95.25606624539044)
#P30 = (65.1290735954092, -63.414502525190585, 115.9364406145632)

A30 = (40.070469783562594, 74.84417792610682, 106.82813282551056)
B30 = (-20.436753221412605, -99.87641390053194, -91.98796182333355)
P30 = (65.96607104163652, -73.8854889864194, 117.30790909267473)
Y130 = (-66.07498998620105, 106.4592152480219, 119.75156106320586)
Y230 = (-63.227404219319816, 60.96168666896724, 65.04010107209378)


cases = [
    ("A30", "30hpf_A_strain.vtm", A30),
    ("B30", "30hpf_B_strain.vtm", B30),
    ("P30", "30hpf_P_strain.vtm", P30),
    ("Y130", "30hpf_Y1_strain.vtm", Y130),
    ("Y230", "30hpf_Y2_strain.vtm", Y230),
]

# if the first argument of the command line is shown, show=True
if len(sys.argv) > 1 and sys.argv[1] == "show":
    plotter_projection(folder, cases, field="J_maximum", n_colors=12, vmin=1.0, vmax=2.15, reference_case=0)
else:
    plotter_projection(folder, cases, "strain_map_30hpf_cont", field="J_maximum", vmin=1.0, vmax=2.15, reference_case=0, show=False, interpolation_resolution = 300, smooth_sigma=1.0)
    plotter_projection(folder, cases, "strain_map_30hpf_disc12", n_colors=12, field="J_maximum", vmin=1.0, vmax=2.15, reference_case=0, show=False, interpolation_resolution = 300, smooth_sigma=1.0)