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

if pl_option not in ['plot', 'screenshot', 'video'] or option not in ['fractures', 'strain']:
    print("Invalid options")
    print("Usage: python cECMPlotter.py <plot|screenshot|video> <fractures|strain> <case>")
    sys.exit(1)

camera = PlotterCameras.get_camera(sys.argv[3])

if sys.argv[1] in ['plot', 'screenshot']:
    if sys.argv[2] == 'fractures':
        folder = 'fractures_' + case + os.sep
        label = folder + "cecm_fractures_evolution.txt"
        plotter = Plotter.plot_3D(label, steps=[-1], camera=camera, scale_mesh=1.0/0.04, colormap="cj_blue")
        if sys.argv[1] == 'plot':
            plotter.show(interactive=True)
        else:
            plotter.show(interactive=False)
            plotter.screenshot(folder + "cecm_fractures_last_step.png", scale=5.0)
    elif sys.argv[2] == 'strain':
        folder = "strain_" + case + os.sep
        label = folder + "cecm_strain_time.txt"
        idx_max_J, _ = Plotter.get_step_max_stress(label)
        plotter = Plotter.plot_3D(label, steps=[idx_max_J], camera=camera, deformation="strain_ref", field="J", vmin=1.0, vmax=2.2)
        if sys.argv[1] == 'plot':
            plotter.show(interactive=True)
        else:
            plotter.show(interactive=False)
            plotter.screenshot(folder +  "cecm_strain_max.png", scale=5.0)
elif sys.argv[1] == 'video':
    if sys.argv[2] == 'fractures':
        folder = 'fractures_' + case + os.sep
        label = "cecm_fractures_evolution.txt"
        os.chdir(folder)
        Plotter.plot_video_sim(label, sim_fps=10, video_name= "fractures_" + case,
                   camera = camera, scale_mesh = 1.0/0.04,  colormap='cj_blue', vmin=0.0, vmax=1.0, png=False,
                   save_video_white=False, quality=1)
        os.chdir("..")
    elif sys.argv[2] == 'strain':
        folder = "strain_" + case + os.sep
        label = folder + "cecm_strain_time.txt"
        Plotter.plot_video_stress(label, folder + "cecm_strain_" + case + "_",
                          vspeed=0.6, deformation="strain_def", quality=5.0, camera=camera, save_video_white=False)


