import numpy as np
import argparse
from vedo import Plotter, Points, Arrow, show
import vedo
from NucleusCommon import compute_rotation_matrix, rotate_and_center_points, compute_major_axis, load_trayectory_data


def add_labels_to_points(points):
    labels = []
    for i, point in enumerate(points):
        label = vedo.Text3D(f"{i}", point+(0, 0, 1.0), s=1.0, c='red', justify='centered')  # s is the size, c is the color
        label.name = "label"
        #label.follow_camera()
        labels.append(label)
    return labels


def compute_beating_mapping(args, exp_data):
    if args.beating_type == "None":
        output_name = f"{args.prefix}_time.txt"
        with open(output_name, "w") as f:
            for i in range(len(exp_data)):
                f.write(f"{i} {args.prefix}_{i}.vtp\n")
        with open(f"{args.prefix}_params.txt", "w") as f:
            f.write("# Parameter structure description\n")
            f.write("## Real parameters: \n")
            f.write("lame1 = 1.0\n")
            f.write("lame2 = 1.0\n")
            f.write("bfs = ss  # options: [ss, lin, quad]\n")
            f.write(f"prefix = {args.prefix}\n")

        return list(range(0, len(exp_data)))

    mapping = []

    if args.beating_type == "temp":
        mapping = list(range(0, len(exp_data)))
        mapping = mapping[args.systole:] + mapping[:args.systole] + [args.systole]
        # print a file with the index and the output file name
        output_name = f"{args.prefix}_time.txt"
        with open(output_name, "w") as f:
            for i in range(len(mapping)):
                f.write(f"{i} {args.prefix}_{i}.vtp\n")
        with open(f"{args.prefix}_params.txt", "w") as f:
            f.write("# Parameter structure description\n")
            f.write("## Real parameters: \n")
            f.write("lame1 = 1.0\n")
            f.write("lame2 = 1.0\n")
            f.write("bfs = ss  # options: [ss, lin, quad]\n")
            f.write(f"prefix = {args.prefix}\n")

        return mapping

    if args.beating_type != "interp":
        raise ValueError(f"Invalid beating type: {args.beating_type}")

    curr_idx = args.diastole
    while True:
        mapping.append(curr_idx)

        if curr_idx == args.systole:
            break

        curr_idx += 1
        if curr_idx == len(exp_data):
            curr_idx = 0

    temporal = mapping.copy()
    temporal = temporal[::2]

    start = 1 if len(temporal) % 2 == 0 else 2
    for i in range(start, len(temporal)):
        mapping.insert(0, temporal[i])

    return mapping


playing = False
timer_id = None
plotter = None
rotate_data = False
beating_mapping = []


def main():
    global plotter, beating_mapping
    # Set up argument parser
    parser = argparse.ArgumentParser(description="Compute the major axis of a 3D point set from a CSV file.")
    parser.add_argument('-ft', '--file-traj', type=str, default=None,
                        help="Path to the file containing the 3D point trajectories")
    parser.add_argument('-tfp', '--traj-files-prefix', type=str, default=None,
                        help="Files with the time steps already processed")
    #parser.add_argument('-s', '--systole', type=int, required=True, help="Step that corresponds to systole (reference)")
    #parser.add_argument('-d', '--diastole', type=int, required=True, help="Step that corresponds to diastole (max)")
    parser.add_argument('-b', '--beating-type', type=str, default="None", help="Mode: none, interp, temp")
    parser.add_argument('-fs', '--file-systole', type=str, default=None, help="Use if systole is not a timestep but a loaded file")
    parser.add_argument('--flip-z', type=bool, default=False, help="Flip z-axis")
    parser.add_argument('-fm', '--file-mesh', type=str, required=True,
                        help="Path to the mesh in which interpolate the displacements")
    parser.add_argument('-p', '--prefix', type=str, default="output_beating", help="Prefix for the output files")
    parser.add_argument('-m', '--mode', default="points", type=str, help="Mode: cells / points")
    parser.add_argument('-r', '--radius-interp', type=float, default=50, help="Radius for the interpolation")
    parser.add_argument('-k', '--kernel-interp', type=str, default="gaussian",
                        help="Kernel for interpolation: gaussian, shepard, linear.")
    parser.add_argument('-save', '--save', type=bool, default=False)
    parser.add_argument('-png', '--png', type=bool, default=False)
    # Parse the command-line arguments
    args = parser.parse_args()

    # Load the data
    if args.file_traj is not None and args.traj_files_prefix is not None:
        print("Error both file trajectories and traj_files are not introduced")
        raise ValueError
    elif args.file_traj is None and args.traj_files_prefix is None:
        print("We need either file trajectories or traj_files to be introduced")
        raise ValueError
    elif args.file_traj is not None:
        print("Loading trajectories from ", args.file_traj)
        matrix_3d = load_trayectory_data(args.file_traj)
    elif args.traj_files_prefix is not None:
        print("Loading trajectories from files starting from: ", args.traj_files_prefix)

        matrix_3d = []
        import os
        import re
        files = os.listdir(".")
        files = [f for f in files if re.match(rf"{args.traj_files_prefix}.*\.ply", f)]
        files = sorted(files, key=lambda x: int(x.split('_')[2].split('.')[0]))
        for file in files:
            points_i = vedo.load(file).points()
            matrix_3d.append(points_i)

        matrix_3d = np.stack(matrix_3d, axis=0)
        print(matrix_3d.shape)
    else:
        print("Unexpected error")
        raise ValueError


    # Load the trayectories with the time steps already processed

    num_time_points, num_points, _ = matrix_3d.shape

    beating_mapping = compute_beating_mapping(args, matrix_3d)
    print("beating_mapping", beating_mapping)
    num_time_points = len(beating_mapping)
    #start_time = args.systole if args.beating_type == "None" else 0
    start_time = 0

    def filter_points(pts_a, pts_b):
        distances_a = np.linalg.norm(pts_a, axis=1)
        distances_b = np.linalg.norm(pts_b, axis=1)
        valid_indices = np.where((distances_a > 2e+1) & (distances_b > 2e+1))[0]
        filtered_pts_a = pts_a[valid_indices]
        filtered_pts_b = pts_b[valid_indices]
        return filtered_pts_a, filtered_pts_b

    def compute_max_displacement(full_dataset, systole_dataset):
        sys_points = systole_dataset

        max_dis = 0
        for i in range(full_dataset.shape[0]):
            points_current = full_dataset[i]
            fil_sys, fyl_curr = filter_points(sys_points, points_current)
            arrow_lengths = np.linalg.norm(fyl_curr - fil_sys, axis=1)
            max_dis = max(max_dis, np.max(arrow_lengths))
        return max_dis

    def update_plot(time_step):
        points_systole = systole_points
        points_current = matrix_3d[beating_mapping[time_step]]

        #np.save(f"points_systole_{time_step}", points_systole)
        #np.save(f"points_current_{time_step}", points_current)

        #point_cloud = vedo.Points(points_current, c='yellow', r=10)
        #vedo.write(point_cloud, f"exp_data_{time_step}.ply", binary=False)  #

        # filter points
        filtered_points_systole, filtered_points_current = filter_points(points_systole, points_current)
        arrow_lengths = np.linalg.norm(filtered_points_current - filtered_points_systole, axis=1)

        scatter_systole.vertices = points_systole
        plotter.remove("scatter_current")
        plotter.remove("dis_arrows")
        plotter.remove("label")
        plotter.remove("mesh")
        plotter.remove("mesh_arrows")

        # Point cloud
        point_cloud = vedo.Points(points_systole, c='yellow', r=10)
        point_cloud.name = "point_cloud"
        vedo.write(point_cloud, "systole.ply")  #
        point_cloud.pointdata["displacements"] = points_current-points_systole

        plotter.add(point_cloud)

        if data_button.status() == "Show data":
            colors = vedo.colors.color_map(arrow_lengths, name="viridis", vmin=0.0, vmax=max_displacement)
            arrows = vedo.Arrows(start_pts=filtered_points_systole, end_pts=filtered_points_current, c=colors)
            arrows.name = "dis_arrows"

            plotter.add(arrows)

            scatter_current = vedo.Spheres(points_current, c='blue', r=1)
            scatter_current.name = "scatter_current"
            plotter.add(scatter_current)
            labels = add_labels_to_points(points_current)
            plotter.add(labels)

        if mesh_button.status() == "Show mesh":
            if mesh.pointdata is not None and "displacements" in mesh.pointdata.keys():
                mesh.pointdata.remove("displacements")

            if args.mode == "points":
                mesh.interpolate_data_from(point_cloud, radius=args.radius_interp, kernel=args.kernel_interp, on='points')
                mesh_arrows = vedo.Arrows(start_pts=mesh.vertices, end_pts=mesh.vertices+mesh.pointdata["displacements"], c='purple')
                mesh.pointdata["Ux"] = mesh.pointdata["displacements"][:, 0]
                mesh.pointdata["Uy"] = mesh.pointdata["displacements"][:, 1]
                mesh.pointdata["Uz"] = mesh.pointdata["displacements"][:, 2]
            else:
                mesh.interpolate_data_from(point_cloud, radius=args.radius_interp, kernel=args.kernel_interp, on='cells')
                mesh_arrows = vedo.Arrows(start_pts=mesh.cell_centers, end_pts=mesh.cell_centers+mesh.celldata["displacements"], c='purple')
                mesh.celldata["Ux"] = mesh.celldata["displacements"][:, 0]
                mesh.celldata["Uy"] = mesh.celldata["displacements"][:, 1]
                mesh.celldata["Uz"] = mesh.celldata["displacements"][:, 2]
                #mesh.map_cells_to_points()
                print(mesh.pointdata.keys())
                #mesh.pointdata["Ux"] = mesh.pointdata["displacements"][:, 0]
                #mesh.pointdata["Uy"] = mesh.pointdata["displacements"][:, 1]
                #mesh.pointdata["Uz"] = mesh.pointdata["displacements"][:, 2]

            mesh_arrows.name = "mesh_arrows"
            plotter.add(mesh_arrows)
            plotter.add(mesh)

        output_name = f"{args.prefix}_{time_step}.vtp"
        vedo.save(mesh, output_name)
        pc_output_name = f"{args.prefix}_pointcloud_{time_step}.vtp"
        vedo.save(point_cloud, pc_output_name)

        if not args.save:
            plotter.render()
        if args.png:
            plotter.screenshot(f"{args.prefix}_{time_step}.png")

    def update_plot_current():
        time_step = int(slider.value)
        update_plot(time_step)

    # Initial points for the first time step
    if args.file_systole is not None:
        systole_pc = vedo.load(args.file_systole)
        systole_points = systole_pc.points()
    else:
        systole_points = matrix_3d[args.systole]

    scatter_systole = vedo.Points(systole_points, r=10, c='blue', alpha=0.1)

    max_displacement = compute_max_displacement(matrix_3d, systole_points)

    plotter = vedo.Plotter()

    slider = plotter.add_slider(
        lambda widget, event: update_plot_current(),            # The function to call when the slider is moved
        0,                # Min value of the slider (first time step)
        num_time_points - 1,    # Max value of the slider (last time step)
        value=start_time,                # Initial value of the slider
        pos=[(0.1, 0.9), (0.7, 0.9)],         # Position of the slider in the plot
        title="Time Step"       # Title of the slider
    )

# Function to animate the slider
    def animate_slider():
        global playing, timer_id
        print("animate_slider: called", "playing: ", playing, "timer_id: ", timer_id)
        if not playing:
            plotter.timer_callback("stop", timer_id)  # Stop the timer if not playing
            return

        i = int(slider.value)
        i = (i + 1) % num_time_points
        slider.value = i
        update_plot(i)
        plotter.render()

    # Function to start/stop the movie
    def toggle_movie(widget, event):
        global timer_id
        plotter.timer_callback("destroy", timer_id)
        if "Play" in movie_button.status():
            # instruct to call handle_timer() every 10 msec:
            timer_id = plotter.timer_callback("create", dt=300)
        movie_button.switch()

    def toggle_rotation(widget, event):
        global rotate_data
        print("State", rotation_button.status())
        if "Rotate" in rotation_button.status():
            rotate_data = False
        else:
            rotate_data = True
        print("Toggle Rotation: ", rotate_data)
        rotation_button.switch()
        update_plot_current()

    def handle_timer(event):
        print("handle_timer: called", event.time)
        i = int(slider.value)
        i = (i + 1) % num_time_points
        slider.value = i
        update_plot(i)
        plotter.render()

    def toggle_data(widget, event):
        data_button.switch()
        update_plot_current()

    def toggle_mesh(widget, event):
        mesh_button.switch()
        update_plot_current()

    # Add a button to start/stop the movie
    movie_button = plotter.add_button(
        toggle_movie,           # Function to call when button is clicked
        pos=[0.9, 0.9],         # Position of the button in the plot
        states=["Play", "Stop"],  # Text on the button
    )

    rotation_button = plotter.add_button(
        toggle_rotation,           # Function to call when button is clicked
        pos=[0.9, 0.8],         # Position of the button in the plot
        states=["Rotate", "Not Rotate"],  # Text on the button
        bc=['red', 'red']
    )

    data_button = plotter.add_button(
        toggle_data,           # Function to call when button is clicked
        pos=[0.9, 0.7],         # Position of the button in the plot
        states=["Show data", "Hide data"],  # Text on the button
        bc=['red', 'red']
    )

    mesh_button = plotter.add_button(
        toggle_mesh,           # Function to call when button is clicked
        pos=[0.9, 0.6],         # Position of the button in the plot
        states=["Show mesh", "Hide mesh"],  # Text on the button
        bc=['red', 'red']
    )

    evntid = plotter.add_callback("timer", handle_timer, enable_picking=False)


    mesh = vedo.load(args.file_mesh).tomesh()
    mesh.clean()

    #mesh.vertices = rotate_and_center_points(mesh.vertices, rotation_matrix, mean)

    filtered_cells = []
    for index, cell in enumerate(mesh.cells):
        #print(index, cell)
        if len(cell) < 2:  # Line cells will have only 2 points
            filtered_cells.append(index)
    #print(filtered_cells)
    mesh.delete_cells(filtered_cells)

    mesh.color("green", alpha=0.5)
    mesh.name = "mesh"

    update_plot_current()

    if args.save:
        for i in range(len(beating_mapping)):
            update_plot(i)
    else:
        plotter.show("3D Points Visualization", axes=1, viewup='z')


if __name__ == "__main__":
    main()
