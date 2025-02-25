import PlotterCameras
import Plotter

import sys
import os


if len(sys.argv) < 4:
    print("Usage: python cECMPlotter.py <plot|video> <option> <case>")
    sys.exit(1)

pl_option = sys.argv[1]
option = sys.argv[2]
case = sys.argv[3]

if sys.argv[1] == 'plot':
    camera = PlotterCameras.get_camera(sys.argv[3])
    if sys.argv[2] == 'fracture':
        label =   case + os.sep + "cecm_fractures_evolution.txt"
        file_prefix, mode = Plotter.get_prefix_and_mode(label)
        plotter = Plotter.plot_3D(label, steps=[-1], camera=camera, scale_mesh=1.0/0.04, colormap="cj_blue")
        plotter.show(interactive=False)
        plotter.screenshot(case + os.sep + "cecm_fractures_last_step.png", scale=5.0)
    elif sys.argv[2] == 'strain':
        label = "strain_" + case + os.sep + "cecm_fractures_evolution.txt"
        step = Plotter.get_step_max_stress(label)
        plotter = Plotter.plot_3D_steps(label,  steps=[step], deformation="strain_def", camera=camera, colormap="plasma", vmin=1.0, vmax=2.2)
        plotter.show(interactive=False)
        plotter.screenshot(case + os.sep + "cecm_fractures_strain.png", scale=5.0)
elif sys.argv[1] == 'video':
    Plotter.plot_video_sim()

