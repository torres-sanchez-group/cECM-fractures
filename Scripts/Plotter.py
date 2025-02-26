from datetime import datetime
import IPython
import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import os
from scipy.signal import argrelmin, argrelmax
import shutil
import sys
import time
import vedo
from zoneinfo import ZoneInfo

def compute_eigenproblem(comp_mesh, deformation):
    if deformation == "strain_ref" or deformation == "both":
        mat_xx = comp_mesh.pointdata["strain_ref_xx"]
        mat_xy = comp_mesh.pointdata["strain_ref_xy"]
        mat_xz = comp_mesh.pointdata["strain_ref_xz"]
        mat_yy = comp_mesh.pointdata["strain_ref_yy"]
        mat_yz = comp_mesh.pointdata["strain_ref_yz"]
        mat_zz = comp_mesh.pointdata["strain_ref_zz"]
    elif deformation == "strain_def":
        mat_xx = comp_mesh.pointdata["strain_def_xx"]
        mat_xy = comp_mesh.pointdata["strain_def_xy"]
        mat_xz = comp_mesh.pointdata["strain_def_xz"]
        mat_yy = comp_mesh.pointdata["strain_def_yy"]
        mat_yz = comp_mesh.pointdata["strain_def_yz"]
        mat_zz = comp_mesh.pointdata["strain_def_zz"]
    elif deformation == "none":
        return None
    else:
        raise "Error: deformation must be stress, strain_ref or strain_def"

    matrices = np.array([[[mat_xx[i], mat_xy[i], mat_xz[i]],
                          [mat_xy[i], mat_yy[i], mat_yz[i]],
                          [mat_xz[i], mat_yz[i], mat_zz[i]]] for i in range(len(comp_mesh.vertices))])

    eigenproblem_result = np.linalg.eig(matrices)

    all_eigenvalues_a = eigenproblem_result[0][:, 0]
    all_eigenvalues_b = eigenproblem_result[0][:, 1]
    all_eigenvalues_c = eigenproblem_result[0][:, 2]
    all_eigenvectors_a = eigenproblem_result[1][:, :, 0]
    all_eigenvectors_b = eigenproblem_result[1][:, :, 1]
    all_eigenvectors_c = eigenproblem_result[1][:, :, 2]

    return all_eigenvalues_a, all_eigenvalues_b, all_eigenvalues_c, \
        all_eigenvectors_a, all_eigenvectors_b, all_eigenvectors_c

def compute_major_axis(points):
    # Centralizing the data (subtract the mean of each column)
    mean = np.mean(points, axis=0)
    centralized_points = points - mean

    # Calculating the covariance matrix
    cov_matrix = np.cov(centralized_points, rowvar=False)

    # Performing eigenvalue decomposition
    eigenvalues, eigenvectors = np.linalg.eigh(cov_matrix)

    # Identifying the major axis (eigenvector corresponding to the largest eigenvalue)
    major_axis = eigenvectors[:, np.argmax(eigenvalues)]

    return major_axis, centralized_points, mean


def find_all_evolution_files(folder_path, substr="", prefix=""):
    # Check if the given folder path exists and is a directory
    if not os.path.isdir(folder_path):
        raise ValueError(f"The provided path '{folder_path}' is not a valid directory.")

    # Get a list of all files in the folder that end with '_evolution.txt'
    if len(prefix) > 0 and len(substr) == 0:
        evolution_files = [f for f in os.listdir(folder_path) if f.startswith(prefix) and f.endswith('_evolution.txt')]
    elif len(substr) > 0 and len(prefix) == 0:
        evolution_files = [f for f in os.listdir(folder_path) if substr in f and f.endswith('_evolution.txt')]
    elif len(substr) == 0 and len(prefix) == 0:
        evolution_files = [f for f in os.listdir(folder_path) if f.endswith('_evolution.txt')]
    else:
        evolution_files = [f for f in os.listdir(folder_path) if f.startswith(prefix) and substr in f and f.endswith('_evolution.txt')]

    return evolution_files

def find_evolution_files_group(folder_path, filter_option=None, substr="", prefix=""):
    # Check if the given folder path exists and is a directory
    if not os.path.isdir(folder_path):
        raise ValueError(f"The provided path '{folder_path}' is not a valid directory.")

    # Get a list of all files in the folder that end with '_evolution.txt'
    evolution_files = find_all_evolution_files(folder_path, substr, prefix)

    # If filter option is provided, group the files based on the specified parameter
    if filter_option:
        grouped_files = {}
        for file_name in evolution_files:
            # Extract values for the given filter option using regular expressions
            match = re.search(rf'{filter_option}_([0-9\.]+)', file_name)
            if match:
                key = match.group(1)
                if key not in grouped_files:
                    grouped_files[key] = []
                grouped_files[key].append(file_name)

        # Convert the grouped files to a list of lists
        return list(grouped_files.values())

    # Return the list of matching files if no filter option is provided
    return evolution_files

def plot_stress_in_mesh(plotter, mesh, deformation, samplelen=0.08, larrow=10.0, warrow=0.08, harrow=0.15, carrow="black"):
    if "sigXX" not in mesh.pointdata.keys() and deformation == "stress":
        raise "Loaded mesh does not have stress computed: sigXX, sigYY, sigZZ, sigXY, sigXZ, sigYZ"
    if "strain_ref_xx" not in mesh.pointdata.keys() and deformation == "strain_ref":
        raise "Loaded mesh does not have strain computed: strain_ref_XX, strain_ref_YY, strain_ref_ZZ, strain_ref_XY, strain_ref_XZ, strain_ref_YZ"
    if "strain_def_xx" not in mesh.pointdata.keys() and deformation == "strain_def":
        raise "Loaded mesh does not have strain computed: strain_def_XX, strain_def_YY, strain_def_ZZ, strain_def_XY, strain_def_XZ, strain_def_YZ"

    all_eigenvalues_a, all_eigenvalues_b, all_eigenvalues_c, \
        all_eigenvectors_a, all_eigenvectors_b, all_eigenvectors_c = compute_eigenproblem(mesh, deformation)

    #if args.autoscale:
    #    max_eigenvalue = max([np.max(all_eigenvalues_a), np.max(all_eigenvalues_b), np.max(all_eigenvalues_c)])
    #    all_eigenvalues_a = all_eigenvalues_a/max_eigenvalue
    #    all_eigenvalues_b = all_eigenvalues_b/max_eigenvalue
    #    all_eigenvalues_c = all_eigenvalues_c/max_eigenvalue
    #    scale_factor = max_eigenvalue
    #    max_eigenvalue = 1

    mesh.add_ids()

    sample_points_ids = mesh.clone().subsample(samplelen).pointdata['PointID']

    eigenvalues_a = all_eigenvalues_a[sample_points_ids]
    eigenvalues_b = all_eigenvalues_b[sample_points_ids]
    eigenvalues_c = all_eigenvalues_c[sample_points_ids]
    eigenvectors_a = all_eigenvectors_a[sample_points_ids]
    eigenvectors_b = all_eigenvectors_b[sample_points_ids]
    eigenvectors_c = all_eigenvectors_c[sample_points_ids]
    eigenvalues_ar = eigenvalues_a[:, np.newaxis]
    eigenvalues_br = eigenvalues_b[:, np.newaxis]
    eigenvalues_cr = eigenvalues_c[:, np.newaxis]
    eigenvalues_ar = np.where(eigenvalues_ar < 0, 0, eigenvalues_ar)
    eigenvalues_br = np.where(eigenvalues_br < 0, 0, eigenvalues_br)
    eigenvalues_cr = np.where(eigenvalues_cr < 0, 0, eigenvalues_cr)
    print("Max eigenvalue: ", max(np.max(eigenvalues_ar), np.max(eigenvalues_br), np.max(eigenvalues_cr)))

    pts = mesh.vertices[sample_points_ids] #if deformation != "strain_ref" else mesh.vertices[sample_points_ids] - u[sample_points_ids]
    mesh.compute_normals()
    plotter += vedo.Arrows(pts, pts + larrow * eigenvalues_ar * eigenvectors_a, shaft_radius=warrow,
                  head_radius=harrow, c=carrow)
    plotter += vedo.Arrows(pts, pts - larrow * eigenvalues_ar * eigenvectors_a, shaft_radius=warrow,
                  head_radius=harrow, c=carrow)
    plotter += vedo.Arrows(pts, pts + larrow * eigenvalues_br * eigenvectors_b, shaft_radius=warrow,
                  head_radius=harrow, c=carrow)
    plotter += vedo.Arrows(pts, pts - larrow * eigenvalues_br * eigenvectors_b, shaft_radius=warrow,
                  head_radius=harrow, c=carrow)
    plotter += vedo.Arrows(pts, pts + larrow * eigenvalues_cr * eigenvectors_c, shaft_radius=warrow,
                  head_radius=harrow, c=carrow)
    plotter += vedo.Arrows(pts, pts - larrow * eigenvalues_cr * eigenvectors_c, shaft_radius=warrow,
                  head_radius=harrow, c=carrow)

def is_running_in_notebook():
    try:
        from IPython import get_ipython
        if get_ipython() is not None:
            return True
    except ImportError:
        pass
    return False

if is_running_in_notebook():
    vedo.settings.default_backend = '2d'

plt.rcParams['axes.formatter.useoffset'] = False


def generate_evolution_file(label):
    if label.endswith("_evolution.txt"):
        return label
    elif label.endswith("_time.txt"):
        return label
    return label + "_evolution.txt"


def generate_labels(files, prefix=""):
    labels = []
    for data in files:
        temp = prefix + data.replace("_evolution.txt", "")
        labels.append(temp)
    return labels


def truncate_colormap(cmap, minval=0.0, maxval=1.0, n=100):
    new_cmap = colors.LinearSegmentedColormap.from_list(
        'trunc({n},{a:.2f},{b:.2f})'.format(n=cmap.name, a=minval, b=maxval),
        cmap(np.linspace(minval, maxval, n)))
    return new_cmap


def plot_evolutions(files, labels=None, title=None, folder=None, end=None, start=None, ymin=None, ymax=None,
                    field='dmin', x_axis='time', tfactors=None):
    all_data = []
    for i, file in enumerate(files):
        file_path = generate_evolution_file(file) if folder is None else folder + os.sep + generate_evolution_file(file)
        try:
            all_data.append(np.loadtxt(file_path, comments='#'))
        except ValueError as e:
            all_data.append(np.loadtxt(file_path, comments='#', usecols=range(0, 13)))
        except Exception as e:
            print("Error loading file: " + file_path)
            print("Error:", e)
            continue

        minutes_ago = (time.time() - os.path.getmtime(file_path)) / 60
        date_format = "%Y-%m-%d %H:%M"
        local_dt = datetime.fromtimestamp(os.path.getmtime(file_path), ZoneInfo('Europe/Berlin')).strftime(date_format)
        print("%s: file: %s last updated: %.0f minutes ago (%s)" % (labels[i], file, minutes_ago, local_dt))

    if labels is None or len(labels) != len(files):
        labels = files

    # Plotting
    fig, ax1 = plt.subplots(figsize=(10, 5))
    if x_axis == 'time':
        ax1.set_xlabel('t')
    elif x_axis == 'step':
        ax1.set_xlabel('step')
    elif x_axis == 'u':
        ax1.set_xlabel('u')
    else:
        raise "Wrong x_axis"

    if field == 'dmin':
        ax1.set_ylabel('min d')
    elif field == 'dave':
        ax1.set_ylabel('average d')
    elif field == 'u':
        ax1.set_ylabel('u')
    elif field == 'r':
        ax1.set_ylabel('r')
    elif field == 'd':
        ax1.set_ylabel('d (range)')
    elif field == 'areaFrac0.2':
        ax1.set_ylabel('area fraq (threshold 0.2)')
    elif field == 'areaFrac0.1':
        ax1.set_ylabel('area fraq (threshold 0.1)')
    elif field == 'areaFrac0.05':
        ax1.set_ylabel('area fraq (threshold 0.05)')
    elif field == 'integD':
        ax1.set_ylabel('integ d')
    else:
        raise "Wrong field"

    cmap = matplotlib.pyplot.cm.gist_rainbow  # Or choose another colormap like plt.cm.tab10
    for i, data in enumerate(all_data):
        if len(data.shape) < 2:
            print("plot_evolutions: file not valid: ", files[i])
            continue

        # Extract columns
        if x_axis == 'time':
            time_dat = data[:, 1]
        elif x_axis == 'step':
            time_dat = data[:, 0]
        elif x_axis == 'u':
            time_dat = data[:, 4]
        else:
            raise "Wrong x_axis"

        if tfactors is not None:
            if len(files) != len(tfactors):
                print("len tfactors different from len(files), ignoring...")
            else:
                time_dat = time_dat * tfactors[i]

        field_dat2 = None
        if field == 'dmin':
            field_dat = data[:, 2]
        elif field == 'dave':
            field_dat = data[:, 6]
        elif field == 'u':
            field_dat = data[:, 4]
        elif field == 'r':
            field_dat = data[:, 8]
        elif field == 'd':
            field_dat = data[:, 2]
            field_dat2 = data[:, 5]
        elif field == 'areaFrac0.2':
            field_dat = data[:, 11]
        elif field == 'areaFrac0.1':
            field_dat = data[:, 12]
        elif field == 'areaFrac0.05':
            field_dat = data[:, 13]
        elif field == 'integD':
            field_dat = data[:, 14]
        else:
            raise "Wrong field"

        if end is not None:
            field_dat = field_dat[time_dat < end]
            if field_dat2 is not None:
                field_dat2 = field_dat2[time_dat < end]
            time_dat = time_dat[time_dat < end]

        color = cmap(i / len(labels))  # Normalize i to [0, 1] for the colormap
        ax1.plot(time_dat, field_dat, label=labels[i], color=color)
        if field_dat2 is not None:
            ax1.plot(time_dat, field_dat2, label=None, color=color)
            plt.fill_between(time_dat, field_dat, field_dat2, where=(field_dat < field_dat2), color=color, alpha=0.5,
                             label=None)

        start = 0.0 if start is None else start
        ax1.set_xlim(start, None)

        if end is not None:
            ax1.set_xlim(None, end)
        else:
            i_max_value = np.max(time_dat)
            curr_limits = ax1.get_xlim()
            if i_max_value > curr_limits[1]:
                ax1.set_xlim(None, i_max_value)

        # ax1.set_ylim(ymin, ymax)

        ax1.tick_params(axis='y')
        ax1.legend(loc='upper right')

    if end is None:
        plt.title(title)
    else:
        plt.title(title + " at [0:" + str(end) + "]")
    fig.tight_layout()
    plt.savefig(title.replace(" ", "") + ".png")
    plt.show()


def plot_slice(file_path, title=""):
    meshes = vedo.load(file_path)

    # Iterate over each block in the VTM file
    for block_mesh in meshes:
        # Calculate the middle y value of the current block
        y_min, y_max = block_mesh.ybounds()
        middle_y = (y_min + y_max) / 2

        # Create a slice of the mesh at a constant x index and the middle y value
        slice_mesh = block_mesh.cutPlane(origin=(0, middle_y, 0), normal=(1, 0, 0))

        # Plot the slice
        plt.figure(figsize=(8, 6))
        slice_mesh.imshow()
        plt.title(f'Constant X Slice at Middle Y')
        plt.xlabel('Y Index')
        plt.ylabel('Z Index')
        plt.colorbar(label='Scalar Value')
        plt.show()


def load_last_step(file_evol):
    try:
        data = np.loadtxt(file_evol, comments='#')
    except:
        print("Error loading file: " + file_evol)
        return
    return int(data[-1, 0])


def find_extrema_U_idx(file_evol):
    try:
        data = np.loadtxt(file_evol, comments='#')
    except ValueError as e:
        print("find_extrema_U_idx: Error loading file: " + file_evol)
        print(e)
        return None

    if len(data.shape) < 2:
        print("File not valid, probably have few steps computed: ", file_evol)
        return None

    max_u = data[:, 4]

    try:
        idx_min = argrelmin(max_u)[0][-1]
        idx_max = argrelmax(max_u)[0][-1]
    except ValueError as e:
        print("Error finding extremes at ", file_evol)
        print(e)
        print("Plotting last step")
        idx_min = int(data[0, 0])
        idx_max = int(data[-1, 0])

    step_min = data[idx_min, 0]
    step_max = data[idx_max, 0]
    print(step_min, step_max)

    return [int(step_min), int(step_max)]


def find_time_steps(file_evol, timestamps):
    try:
        data = np.loadtxt(file_evol, comments='#')
    except (ValueError, TypeError) as e:
        print("find_time_steps: Error loading file: " + file_evol)
        print(e)
        return None

    if len(data.shape) < 2:
        print("File not valid, probably have few steps computed: ", file_evol)
        return None

    if len(timestamps) == 0:
        print("No timestamps to find")
        return None

    steps = data[:, 0].astype(int)  # First column as integers (step index)
    time_steps = data[:, 1]  # Second column as floats (timestamps)
    closest_steps = [steps[np.argmin(np.abs(time_steps - t))] for t in timestamps]

    return closest_steps


def find_time_steps_from_dmins(file_evol, dmins):
    try:
        data = np.loadtxt(file_evol, comments='#')
    except ValueError as e:
        print("find_time_steps_from_dmins: Error loading file: " + file_evol)
        print(e)
        return None

    if len(data.shape) < 2:
        print("File not valid, probably have few steps computed: ", file_evol)
        return None

    if len(dmins) == 0:
        print("No dmins to find")
        return None

    steps = data[:, 0].astype(int)  # First column as integers (step index)
    # time_steps = data[:, 1]  # Second column as floats (timestamps)
    dmins_data = data[:, 2]
    timesteps_for_dmins = []

    for dmin in dmins:
        index = np.where(dmins_data < dmin)[0]

        if index.size > 0:
            timestep = steps[index][0]
            timesteps_for_dmins.append(timestep)
        else:
            print("Fail to get timestep for dmin")

    return timesteps_for_dmins

def find_last_step(file_evol):
    try:
        data = np.loadtxt(file_evol, comments='#')
    except ValueError as e:
        print("find_last_step: Error loading file: " + file_evol)
        print(e)
        return None
    return data[-1, 0].astype(int)

def get_prefix_and_mode(temporal_file):
    if temporal_file.endswith("_evolution.txt"):
        file_prefix = temporal_file.replace("evolution.txt", "")
        mode = "evolution"
    elif temporal_file.endswith("_time.txt"):
        file_prefix = temporal_file.replace("time.txt", "")
        mode = "time"
    else:
        print("Error: file_evol must be evolution.txt or time.txt")
        return None, None
    return file_prefix, mode

def get_file_step(file_prefix, step):
    file_step = file_prefix + str(step) + ".vtm"
    if not os.path.exists(file_step):
        file_step = file_prefix + str(step).zfill(8) + ".vtm"
    if not os.path.exists(file_step):
        file_step_noz = file_prefix + str(step) + ".vtm"
        print("Warning: file not found: " + file_step + " , " + file_step_noz)
        raise "Error: step file not found: " + file_step + " , " + file_step_noz
    return file_step

def get_default_camera(file_data, step_as_max=None, ref_z_rot = 0.0):
    file_prefix,_ = get_prefix_and_mode(file_data)
    if step_as_max is None:
        data_to_plot = find_data_to_plot_tinterp(file_data)
        data_max_u = choose_max_U(data_to_plot)
        file_step = data_max_u.file
    else:
        file_step = get_file_step(file_prefix, step_as_max)

    mesh = merge_mesh(vedo.load(file_step))
    axis,_,_ = compute_major_axis(mesh.vertices)
    dummy_plotter = vedo.Plotter(offscreen=True, interactive=False, title="caca")

    dummy_plotter.show(mesh, viewup=tuple(axis), interactive=False)

    point = dummy_plotter.camera.GetPosition()
    point_str = vedo.Point(point)
    point_rot = point_str.rotate(ref_z_rot, axis).vertices[0]
    dummy_plotter.camera.SetPosition(point_rot[0], point_rot[1], point_rot[2])

    dummy_plotter.show(mesh, interactive=False)

    return dummy_plotter.camera

def compute_right_vector(camera):
    right_vec =  np.cross(np.array(camera.GetViewUp()), np.array(camera.GetPosition()))
    return right_vec / np.linalg.norm(right_vec)

def get_total_timesteps(file_evol):
    try:
        data = np.loadtxt(file_evol, comments='#', usecols=[0])
    except ValueError as e:
        print("get_total_steps: Error loading file: " + file_evol)
        print(e)
        return None
    return len(data)

def plot_3D(file_evol, timestamps=None, steps=None, step_inter=None, dmins=None, vmin=0.0, vmax=1.0,
            shift=3.0, camera=None, png=None, displ='U', colormap='plasma', field='d', scale_mesh=1.0,
            deformation = "none", arrows_samplelen=0.08, arrows_larrow=10.0, arrows_warrow=0.08,
            arrows_harrow=0.15, arrows_carrow="black", quality=1.0):

    if deformation not in ["none", "stress", "strain_ref", "strain_def", "both"]:
        print("Error: deformation must be None or Project")
        return

    file_evol = generate_evolution_file(file_evol)
    file_prefix, mode = get_prefix_and_mode(file_evol)

    if mode == "time" and (timestamps is not None or steps is None or dmins is not None or step_inter is not None):
        raise "Error: for deformation data, only steps option is allowed"

    if not os.path.exists(file_evol):
        print(f"{file_evol} does not exists")
        return

    steps_to_plot = []
    if timestamps is None and steps is None and dmins is None and step_inter is None:
        steps_to_plot = find_extrema_U_idx(file_evol)
        if steps_to_plot is None:
            print("Error computing extrema: ", file_evol)
            return
    elif isinstance(timestamps, float) or isinstance(timestamps, int):
        steps_to_plot = find_time_steps(file_evol, [float(timestamps)])
    elif isinstance(timestamps, list):
        steps_to_plot = find_time_steps(file_evol, timestamps)
    elif isinstance(steps, int):
        if steps < 0:
            data = np.loadtxt(file_evol, comments='#')
            steps_to_plot = [int(data[-1, 0]) + steps + 1]
        else:
            steps_to_plot = [steps]
    elif isinstance(steps, list):
        if -1 in steps:
            if mode == "evolution":
                data = np.loadtxt(file_evol, comments='#')
            elif mode == "time":
                data = np.loadtxt(file_evol, comments='#', usecols=[0])
                #duplicate column to have the same shape as evolution file
                data = np.column_stack((data, data))
            last_step = int(data[-1, 0])
            steps_to_plot = [last_step + x + 1 if x < 0 else x for x in steps]
        else:
            steps_to_plot = steps
    elif isinstance(dmins, float) or isinstance(dmins, int):
        steps_to_plot = find_time_steps_from_dmins(file_evol, [float(dmins)])
    elif isinstance(dmins, list):
        steps_to_plot = find_time_steps_from_dmins(file_evol, dmins)
    elif isinstance(step_inter, int):
        data = np.loadtxt(file_evol, comments='#')
        last_step = len(data[:, 0]) - 1
        steps_to_plot = np.linspace(0, last_step, step_inter, dtype=int).tolist()
        steps_to_plot = data[steps_to_plot, 0].astype(int).tolist()
        #print(steps_to_plot)

    if steps_to_plot is None or len(steps_to_plot) == 0:
        print("No plotting ", file_evol, ": no files to plot.")
        return

    minutes_ago = (time.time() - os.path.getmtime(file_evol)) / 60
    date_format = "%Y-%m-%d %H:%M"
    local_dt = datetime.fromtimestamp(os.path.getmtime(file_evol), ZoneInfo('Europe/Berlin')).strftime(date_format)
    print("Plotting from: %s :  Last: %s Last updated: %.0f minutes ago (%s)" % (
    file_evol, find_last_step(file_evol), minutes_ago, local_dt))

    file_steps = []
    for idx, step in enumerate(steps_to_plot):
        file_steps.append(get_file_step(file_prefix, step))

    if camera is None:
        camera = get_default_camera(file_evol, ref_z_rot=0.0) if mode == "evolution" else get_default_camera(file_evol, step_as_max=steps_to_plot[0], ref_z_rot=0.0)

    return plot_3D_steps(file_steps, vmin=vmin, vmax=vmax, shift=shift, camera=camera, png=png,
                        displ=displ, colormap=colormap, field=field, scale_mesh=scale_mesh,
                        deformation=deformation, arrows_samplelen=arrows_samplelen, arrows_larrow=arrows_larrow,
                        arrows_warrow=arrows_warrow, arrows_harrow=arrows_harrow, arrows_carrow=arrows_carrow,
                        quality=quality)

def get_reference_mesh_filename(file_path):
    directory, base_name = os.path.split(file_path)
    prefix, number_ext = base_name.rsplit('_', 1)
    new_base_name = f"{prefix}_ref_{number_ext}"
    return os.path.join(directory, new_base_name)

def plot_3D_steps(file_steps, vmin=0.0, vmax=1.0,
            shift=3.0, camera=None, png=None, displ='U', colormap='plasma', field='d', scale_mesh=1.0,
            deformation = "None", arrows_samplelen=0.08, arrows_larrow=10.0, arrows_warrow=0.08, arrows_harrow=0.15, arrows_carrow="black",
            quality=1.0, plotter=None):
    # if camera is a dict, convert to camera object
    if isinstance(camera, dict):
        try:
            camera = vedo.camera_from_dict(camera)
        except:
            camera = cecm_camera_from_dict(camera)

    vedo.settings.screenshot_transparent_background = True

    if png is not None or is_running_in_notebook():
        if plotter is None:
            plotter = vedo.Plotter(offscreen=True, interactive=False, title="Plot", axes=0)
        else:
            plotter.clear()
    else:
        if plotter is None:
            plotter = vedo.Plotter(offscreen=False, interactive=True, title="Plot", axes=0)
        else:
            plotter.clear()

    for idx, file_step in enumerate(file_steps):
        #print("Plotting: ", file_step)
        mesh = merge_mesh(vedo.load(file_step))
        mesh.scale(scale_mesh)

        trans_mesh = mesh.clone(deep=True) if deformation == "both" else None

        if deformation == "strain_ref" or deformation == "both":
            ux = mesh.pointdata['Ux']
            uy = mesh.pointdata['Uy']
            uz = mesh.pointdata['Uz']
            u = np.stack((ux, uy, uz), axis=-1)
            mesh.coordinates = mesh.coordinates - u

        right_vector = compute_right_vector(camera)
        # I want shift_x to be centered at zero
        shift_x = -0.5 * (len(file_steps) - 1) * shift + (idx * shift)
        mesh.shift(shift_x*right_vector[0], shift_x*right_vector[1], shift_x*right_vector[2])

        mesh.shift(-mesh.center_of_mass())

        if deformation in ["strain_ref", "strain_def", "both"]:
            plot_stress_in_mesh(plotter, mesh, deformation, arrows_samplelen, arrows_larrow,
                            arrows_warrow, arrows_harrow, arrows_carrow)
            max_J = np.max(mesh.pointdata['J'])
            min_J = np.min(mesh.pointdata['J'])
            print(file_step, "Max J: ", max_J, " Min J: ", min_J)

        if field == 'd':
            scalars = mesh.pointdata['d']  # Ensure scalars is a NumPy array
            linspace = np.linspace(0, 1, 100)  # Generate linearly spaced values
            lower_bound = 0.0# threshold - threshold_smooth
            upper_bound = 0.0# threshold + threshold_smooth

            alphas = np.zeros(len(linspace))  # Initialize with zeros
            transition_indices = (linspace >= lower_bound) & (linspace < upper_bound)
            alphas[linspace < lower_bound] = 0.0
            alphas[linspace >= upper_bound] = 1.0
            alphas[transition_indices] = (linspace[transition_indices] - lower_bound) / (upper_bound - lower_bound)
            mesh.cmap(get_colormap(colormap), scalars, vmin=vmin, vmax=vmax, alpha=alphas)
        elif field == 'U':
            ux = mesh.pointdata['Ux']
            uy = mesh.pointdata['Uy']
            uz = mesh.pointdata['Uz']
            u = np.sqrt(ux * ux + uy * uy + uz * uz)
            mesh.cmap(get_colormap(colormap), u)
        elif field == 'J':
            mesh.cmap(get_colormap(colormap), 'J', vmin=vmin, vmax=vmax)
        else:
            raise "Error, field not recognized"

        plotter.add(mesh)

        if deformation == "both":
            cdm_ref = mesh.center_of_mass()
            cdm_trans = trans_mesh.center_of_mass()
            trans_mesh.shift(cdm_ref - cdm_trans)
            trans_mesh.scale(0.98)
            trans_mesh.color(c='white', alpha=0.25)
            plotter.add(trans_mesh)

    if png is None:
        if is_running_in_notebook():
            png_filename = ".vedo_plotting.png" if png is None else png + ".png"
            plotter.show(camera=camera)
            plotter.screenshot(png_filename, scale=10.0)
            IPython.display.display(IPython.display.Image(filename=png_filename))
            plotter.close()
        else:
            if png is None:
                plotter.show(interactive=False, camera=camera)
                return plotter
    else:
        plotter.show(interactive=False, camera=camera)
        file_name = png if png.endswith(".png") else png + ".png"
        plotter.screenshot(file_name, scale=quality)

    return None

def get_step_max_stress(file_evol):
    total_stress_steps = get_total_timesteps(file_evol)
    file_prefix, mode = get_prefix_and_mode(file_evol)
    max_j = -100
    idx_max_j = -1
    for i in range(total_stress_steps):
        file_step = get_file_step(file_prefix, i)
        mesh = merge_mesh(vedo.load(file_step))
        if not "J" in mesh.pointdata.keys():
            raise("Error: J not found in file: ", file_step)

        max_j_step = np.max(mesh.pointdata['J'])
        if max_j_step > max_j:
            max_j = max_j_step
            idx_max_j = i

    return idx_max_j, max_j


import argparse
def parse_strain_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("-m", "--mode", type=str, default="video", help="show, video, max")
    parser.add_argument("-g", "--graphics", type=str, default="t1", help="t1 or t2")
    parser.add_argument("-f", "--folder", type=str, default="/Users/dsantos/biocosas/data/cardiac-jelly/paper/data_strain/", help="folder")
    parser.add_argument("-c", "--case", type=str, default="all", help="all, A30, B30, C30")
    parser.add_argument("-s", "--speed-video", type=float, default=0.6, help="speed of the video")
    parser.add_argument("-d", "--deformation", type=str, default="strain_def", help="strain_def / strain_ref / both")
    parser.add_argument("-q", "--quality", type=float, default=5.0, help="quality")
    return parser.parse_args()

def default_strain_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("-m", "--mode", type=str, default="video", help="show, video, max")
    parser.add_argument("-g", "--graphics", type=str, default="t1", help="t1 or t2")
    parser.add_argument("-f", "--folder", type=str, default="/Users/dsantos/biocosas/data/cardiac-jelly/paper/data_strain/", help="folder")
    parser.add_argument("-c", "--case", type=str, default="all", help="all, A30, B30, C30")
    parser.add_argument("-s", "--speed-video", type=float, default=0.6, help="speed of the video")
    parser.add_argument("-d", "--deformation", type=str, default="strain_def", help="strain_def / strain_ref / both")
    parser.add_argument("-q", "--quality", type=float, default=5.0, help="quality")
    return parser.parse_args(args=[])


def process_stress_data(args, folder, cases):
    if args.graphics == 't0':
        samplelen = 0.06
        larrow = 3.0
        subfix="t0_"
    elif args.graphics == 't1':
        samplelen = 0.05
        larrow = 5.0
        subfix="t1_"
    elif args.graphics == 't2':
        samplelen = 0.075
        larrow = 10.0
        subfix="t2_"
    else:
        print("Invalid graphics mode")
        sys.exit()

    if args.mode == 'show':
        if args.case == "all":
            for case in cases:
                label = folder + "embryo" + case[0] + "_r40_smooth_stress_time.txt"
                camera=case[1]
                idx_max_J, _ = get_step_max_stress(label)
                plotter = plot_3D(label, steps=[idx_max_J], deformation=args.deformation, field="J", vmin=1.0, vmax=2.2,
                                          arrows_samplelen=samplelen, arrows_larrow=larrow, camera=camera, quality=args.quality)
                plotter.show(interactive=True)
        else:
            case = next(case for case in cases if ((case[0] == args.case) and len(case) <= 2) or (len(case) > 2 and case[2]) == args.case)
            camera = case[1]
            files_name=case[0]
            label = folder + "embryo" + files_name + "_r40_smooth_stress_time.txt"
            idx_max_J, _ = get_step_max_stress(label)
            plotter = plot_3D(label, steps=[idx_max_J], deformation=args.deformation, field="J", vmin=1.0, vmax=2.2,
                                      arrows_samplelen=samplelen, arrows_larrow=larrow, camera=camera, quality=args.quality)
            plotter.show(interactive=True)
    elif args.mode == 'video':
        if args.case == "all":
            for case in cases:
                files_name=case[0]
                video_name=case[0] + "hpf" if len(case) <= 2 else case[2]
                label = folder + "embryo" + files_name + "_r40_smooth_stress_time.txt"
                camera=case[1]
                plot_video_stress(label, video_name + "_strain_" + subfix,
                                  vspeed=args.speed_video, deformation=args.deformation, quality=args.quality,
                                  arrows_samplelen=samplelen, arrows_larrow=larrow, camera=camera)
        else:
            case = next(case for case in cases if ((case[0] == args.case) and len(case) <= 2) or (len(case) > 2 and case[2]) == args.case)
            camera = case[1]
            files_name=case[0]
            video_name=case[0] + "hpf" if len(case) <= 2 else case[2]
            label = folder + "embryo" + files_name + "_r40_smooth_stress_time.txt"
            plot_video_stress(label, video_name + "_strain_" + subfix,
                              vspeed=args.speed_video, deformation=args.deformation, quality=args.quality,
                              arrows_samplelen=samplelen, arrows_larrow=larrow, camera=camera)
    elif args.mode == 'max':
        if args.case == "all":
            for case in cases:
                label = folder + "embryo" + case[0] + "_r40_smooth_stress_time.txt"
                camera=case[1]
                idx_max_J, _ = get_step_max_stress(label)
                plotter = plot_3D(label, steps=[idx_max_J], deformation=args.deformation, field="J", vmin=1.0, vmax=2.2,
                                  arrows_samplelen=samplelen, arrows_larrow=larrow, camera=camera)
                name=case[0] + "hpf" if len(case) <= 2 else case[2]
                name = name + "_strain_" + subfix + "max_stress.png"
                plotter.screenshot(name, scale=args.quality)
        else:
            case = next(case for case in cases if ((case[0] == args.case) and len(case) <= 2) or (len(case) > 2 and case[2]) == args.case)
            camera = case[1]
            files_name=case[0]
            label = folder + "embryo" + files_name + "_r40_smooth_stress_time.txt"
            idx_max_J, _ = get_step_max_stress(label)
            plotter = plot_3D(label, steps=[idx_max_J], deformation=args.deformation, field="J", vmin=1.0, vmax=2.2,
                              arrows_samplelen=samplelen, arrows_larrow=larrow, camera=camera)
            name=case[0] + "hpf" if len(case) <= 2 else case[2]
            name = name + "max_stress.png"
            plotter.screenshot(name, scale=args.quality)

try:
    import yaml
    def read_param_from_config(cfile, param: str):
        """Read a parameter from a YAML config file safely."""
        try:
            with open(cfile, "r") as file:
                data = yaml.safe_load(file)  # Load YAML as dictionary
                return data.get(param, default)  # Use `.get()` to avoid KeyError
        except FileNotFoundError:
            print(f"Error: File '{cfile}' not found.")
        except yaml.YAMLError as e:
            print(f"Error: Invalid YAML format in '{cfile}': {e}")
        except Exception as e:
            print(f"Unexpected error: {e}")

        return default  # Return default if something goes wrong
except ImportError:
    print("Problem importing yaml")
    def read_param_from_config(cfile, param: str):
        print("Warning: Yaml not available")
        return ""


def plot_systole(file_evol, index):
    file_prefix, mode = get_prefix_and_mode(file_evol)
    total_stress_steps = get_total_timesteps(file_evol)




def plot_video_stress(file_evol, prefix_output, vmin=1.0, vmax=2.2,
                      shift=3.0, camera=None, displ='U', colormap='plasma', field='J',
                      deformation = "None", arrows_samplelen=0.08, arrows_larrow=10.0, arrows_warrow=0.08,
                      arrows_harrow=0.15, arrows_carrow="black",
                      vspeed: float = 1.0,
                      save_video_white=True,
                      save_video_black=True,
                      quality=1):

    image_files = []
    file_prefix, mode = get_prefix_and_mode(file_evol)

    total_stress_steps = get_total_timesteps(file_evol)
    print("Processing", total_stress_steps, "step files.")
    start_time = time.time()
    for i in range(total_stress_steps):
        file_step = get_file_step(file_prefix, i)
        image_files.append(prefix_output + str(i).zfill(8) + ".png")
        plot_3D_steps([file_step], vmin=vmin, vmax=vmax,
                          shift=shift, camera=camera, png=image_files[-1], displ=displ, colormap=colormap, field=field,
                          deformation=deformation, arrows_samplelen=arrows_samplelen, arrows_larrow=arrows_larrow,
                          arrows_warrow=arrows_warrow, arrows_harrow=arrows_harrow, arrows_carrow=arrows_carrow,
                          quality=quality)

    # Save maximum stress step
    idx_max_j, _ = get_step_max_stress(file_evol)
    image_file_max = image_files[idx_max_j]
    shutil.copy(image_file_max, prefix_output + "diastole_stress.png")

    print("All timesteps generated, time: ", time.time() - start_time)

    gc.collect()
    video_name = prefix_output + "video"
    if save_video_black:
        start_time = time.time()
        generate_video(image_files, video_name + "_black", fps=int(vspeed * len(image_files)), white=False)
        gc.collect()
        print("Generated black video, time: ", time.time() - start_time)
    if save_video_white:
        start_time = time.time()
        generate_video(image_files, video_name + "_white", fps=int(vspeed * len(image_files)), white=True)
        gc.collect()
        print("Generated white video, time: ", time.time() - start_time)

def interpolate_evol(folder, evol_file, timesteps, field='integD'):
    file_evol = generate_evolution_file(folder + os.sep + evol_file)

    try:
        data = np.loadtxt(file_evol, comments='#')
    except ValueError as e:
        print("find_extrema_U_idx: Error loading file: " + file_evol)
        print(e)
        return None

    if len(data.shape) < 2:
        print("File not valid, probably have few steps computed: ", file_evol)
        return None

    xp = data[:, 1]

    if field == 'dmin':
        fp = data[:, 2]
    elif field == 'dmax':
        fp = data[:, 5]
    elif field == 'dave':
        fp = data[:, 6]
    elif field == 'u':
        fp = data[:, 4]
    elif field == 'r':
        fp = data[:, 8]
    elif field == 'areaFrac0.2':
        fp = data[:, 11]
    elif field == 'areaFrac0.1':
        fp = data[:, 12]
    elif field == 'areaFrac0.05':
        fp = data[:, 13]
    elif field == 'integD':
        fp = data[:, 14]
    else:
        raise "Wrong field"

    return np.interp(np.array(timesteps), xp, fp)

from dataclasses import dataclass
# from moviepy.editor import ImageSequenceClip
from IPython.display import Image as IPImage
from PIL import Image

@dataclass
class PointEvolData:
    step: int
    time: float
    min_d: float
    max_u: float
    max_d: float
    ave_d: float
    file: str
    file_ref: str
    file_png: str = ""


def find_data_to_plot(file_evol, num_fps=10):
    try:
        data = np.loadtxt(file_evol, comments='#')
    except ValueError as e:
        print("find_data_to_plot: Error loading file: " + file_evol)
        print(e)
        return

    file_prefix = file_evol.replace("evolution.txt", "")

    idx_min = int(data[0, 0])
    idx_max = int(data[-1, 0])

    fps_step = float(idx_max - idx_min) / float(num_fps)

    curr_idx: int = idx_min
    list_data = []
    while curr_idx <= idx_max:
        list_data.append(PointEvolData(curr_idx, data[curr_idx, 1], data[curr_idx, 3], data[curr_idx, 4],
                                       data[curr_idx, 5], data[curr_idx, 6], file_prefix + str(curr_idx) + ".vtm",
                                       file_prefix + "ref_" + str(curr_idx) + ".vtm"))

        curr_idx = int(curr_idx + fps_step)

    return list_data


def find_data_to_plot_tinterp(file_evol, fps=10, max_time: float = sys.float_info.max):
    try:
        data = np.loadtxt(file_evol, comments='#')
    except ValueError as e:
        print("find_data_to_plot: Error loading file: " + file_evol)
        print(e)
        return

    file_prefix = file_evol.replace("evolution.txt", "")
    dt = 1.0 / fps

    idx_min = int(data[0, 0])
    idx_max = int(data[-1, 0])
    row_min = 0
    row_max = len(data[:, 0]) - 1

    if idx_max == idx_min:
        print("Not enough files yet, come back later...")
        return

    if (data[1, 1] - data[0, 1]) > dt:
        sim_dt = data[1, 1] - data[0, 1]
        print(
            f"Simulation dt {sim_dt} (max fps: {1.0 / sim_dt} is not enough for this number of fps, please choose a smaller fps.")
        return

    curr_idx: int = row_min
    time_to_save: float = 0.0
    list_data = []
    while curr_idx <= row_max:
        curr_time = data[curr_idx, 1]
        if curr_time > max_time:
            break
        if curr_time >= time_to_save:
            list_data.append(PointEvolData(data[curr_idx, 0], data[curr_idx, 1], data[curr_idx, 3], data[curr_idx, 4],
                                           data[curr_idx, 5], data[curr_idx, 6],
                                           file_prefix + str(int(data[curr_idx, 0])) + ".vtm",
                                           file_prefix + "ref_" + str(int(data[curr_idx, 0])) + ".vtm"))
            time_to_save += dt
        curr_idx += 1

    print(f"Find data to plot: total frames: {len(list_data)}")

    return list_data


import matplotlib.colors as colors
def get_colormap(name: str):
    if name.startswith("hl_"):
        tokens = name.split("_")
        cmap_name = tokens[1]
        limit_cmap = float(tokens[2]) if len(tokens) > 2 else 0.5
    elif name == "cj_blue":
        list_colors = ["black", "#00eee4"]
        cmap = colors.LinearSegmentedColormap.from_list("cj_blue", list_colors)
        return cmap
    else:
        return plt.get_cmap(name)

    return truncate_colormap(plt.get_cmap(cmap_name), 0.0, limit_cmap)

def merge_mesh(mesh):
    if isinstance(mesh, list):
        mesh_temp = mesh[0].tomesh()
        for idx in range(1, len(mesh)):
            mesh_temp = vedo.merge(mesh_temp, mesh[idx].tomesh())
        return mesh_temp

    return mesh

import cv2
def generate_video(png_files, output_name, fps=30, white=False):
    # Get the size of the images
    first_image = cv2.imread(png_files[0], cv2.IMREAD_UNCHANGED)
    height, width = first_image.shape[:2]

    # Initialize the video writer
    fourcc = cv2.VideoWriter_fourcc(*'mp4v')  # 'mov' format uses 'mp4v' fourcc
    out = cv2.VideoWriter(output_name + '.mov', fourcc, fps, (width, height))

    for file in png_files:
        # Read the image with alpha channel
        img = cv2.imread(file, cv2.IMREAD_UNCHANGED)

        # Check if image has an alpha channel
        if img.shape[2] == 4:
            # Split the image into BGR and alpha channel
            bgr = img[:, :, :3]
            alpha = img[:, :, 3]

            # Create a white background image
            if white:
                white_layer = np.ones_like(bgr, dtype=np.uint8) * 255
                alpha_factor = alpha[:, :, np.newaxis] / 255.0
                img_bgr = bgr * alpha_factor + white_layer * (1 - alpha_factor)
                img_bgr = img_bgr.astype(np.uint8)
            else:
                alpha_factor = alpha[:, :, np.newaxis] / 255.0
                img_bgr = bgr * alpha_factor
                img_bgr = img_bgr.astype(np.uint8)
        else:
            img_bgr = img

        # Write the frame to the video
        out.write(img_bgr)

    # Release the video writer
    out.release()


def choose_max_U(array_data_to_plot, displ='U'):
    max_u = 0
    data_max_u = array_data_to_plot[0]
    for data_to_plot in array_data_to_plot:
        mesh = vedo.load(data_to_plot.file)
        for m in mesh:
            vertices = m.vertices
            if displ == 'endU':
                ux = m.pointdata['endUtx']
                uy = m.pointdata['endUty']
                uz = m.pointdata['endUtz']
            else:
                ux = m.pointdata['Ux']
                uy = m.pointdata['Uy']
                uz = m.pointdata['Uz']

            displacements = np.column_stack((ux, uy, uz))
            displacement_magnitudes = np.sqrt(ux ** 2 + uy ** 2 + uz ** 2)

            max_displacement = np.max(displacement_magnitudes)
            if max_displacement > max_u:
                max_u = max_displacement
                data_max_u = data_to_plot

    return data_max_u

def recreate_folder(folder):
    if os.path.exists(folder):
        for file_name in os.listdir(folder):
            if file_name.endswith(".png") or file_name.endswith(".mov"):
                file_path = os.path.join(folder, file_name)
                os.remove(file_path)
    else:
        # Create the folder if it doesn't exist
        os.makedirs(folder)

import gc
def plot_video_sim(file_evol, sim_fps=10, video_name=".temp_video", vspeed: float = 1.0,
                   camera = None, scale_mesh = 1.0,
                       max_time: float = sys.float_info.max, colormap='plasma', vmin=0.0, vmax=1.0,
                       save_video_white=True, save_video_black=True, field='d', displ='U', png=False,
                       quality=1):

    data_to_plot = find_data_to_plot_tinterp(file_evol, fps=sim_fps, max_time=max_time)
    image_files = []
    folder_name = "." + video_name + "_timesteps" if not png else video_name + "_timesteps"
    recreate_folder(folder_name)
    png_prefix = folder_name + os.sep + video_name
    plotter=None
    start_time = time.time()
    for data in data_to_plot:
        image_files.append(png_prefix + "_" + str(int(data.step)).zfill(8) + ".png")
        plot_3D_steps([data.file], vmin=vmin, vmax=vmax, scale_mesh= scale_mesh,
                camera=camera, png=image_files[-1], displ=displ, colormap=colormap, field=field,
                deformation='none', quality=quality, plotter=plotter)
    print("All timesteps generated, time: ", time.time() - start_time)
    gc.collect()
    if save_video_black:
        start_time = time.time()
        generate_video(image_files, video_name + "_black", fps=int(vspeed * sim_fps), white=False)
        gc.collect()
        print("Generated black video, time: ", time.time() - start_time)
    if save_video_white:
        start_time = time.time()
        generate_video(image_files, video_name + "_white", fps=int(vspeed * sim_fps), white=True)
        gc.collect()
        print("Generated white video, time: ", time.time() - start_time)

    gc.collect()

    if png:
        folder_video = folder_name + os.sep
        if save_video_black:
            shutil.move(video_name + "_black.mov", folder_video + video_name + "_black.mov")
        if save_video_white:
            shutil.move(video_name + "_white.mov", folder_video + video_name + "_white.mov")


import vtk
import numpy as np
def cecm_camera_from_dict(camera, modify_inplace=None) -> vtk.vtkCamera:
    """
    Generate a `vtkCamera` object from a python dictionary.

    Parameters of the camera are:
        - `position` or `pos` (3-tuple)
        - `focal_point` (3-tuple)
        - `viewup` (3-tuple)
        - `distance` (float)
        - `clipping_range` (2-tuple)
        - `parallel_scale` (float)
        - `thickness` (float)
        - `view_angle` (float)
        - `roll` (float)

    Exaplanation of the parameters can be found in the
    [vtkCamera documentation](https://vtk.org/doc/nightly/html/classvtkCamera.html).

    Arguments:
        camera: (dict)
            a python dictionary containing camera parameters.
        modify_inplace: (vtkCamera)
            an existing `vtkCamera` object to modify in place.

    Returns:
        `vtki.vtkCamera`, a vtk camera setup that matches this state.
    """
    if modify_inplace:
        vcam = modify_inplace
    else:
        vcam = vtk.vtkCamera()

    camera = dict(camera)  # make a copy so input is not emptied by pop()

    cm_pos         = camera.pop("position", camera.pop("pos", None))
    cm_focal_point = camera.pop("focal_point", camera.pop("focalPoint", None))
    cm_viewup      = camera.pop("viewup", None)
    cm_distance    = camera.pop("distance", None)
    cm_clipping_range = camera.pop("clipping_range", camera.pop("clippingRange", None))
    cm_parallel_scale = camera.pop("parallel_scale", camera.pop("parallelScale", None))
    cm_thickness   = camera.pop("thickness", None)
    cm_view_angle  = camera.pop("view_angle", camera.pop("viewAngle", None))
    cm_roll        = camera.pop("roll", None)

    if len(camera.keys()) > 0:
        vedo.logger.warning(f"in camera_from_dict, key(s) not recognized: {camera.keys()}")
    if cm_pos is not None:            vcam.SetPosition(cm_pos)
    if cm_focal_point is not None:    vcam.SetFocalPoint(cm_focal_point)
    if cm_viewup is not None:         vcam.SetViewUp(cm_viewup)
    if cm_distance is not None:       vcam.SetDistance(cm_distance)
    if cm_clipping_range is not None: vcam.SetClippingRange(cm_clipping_range)
    if cm_parallel_scale is not None: vcam.SetParallelScale(cm_parallel_scale)
    if cm_thickness is not None:      vcam.SetThickness(cm_thickness)
    if cm_view_angle is not None:     vcam.SetViewAngle(cm_view_angle)
    if cm_roll is not None:           vcam.SetRoll(cm_roll)
    return vcam

def cecm_camera_to_dict(vtkcam) -> dict:
    """
    Convert a [vtkCamera](https://vtk.org/doc/nightly/html/classvtkCamera.html)
    object into a python dictionary.

    Parameters of the camera are:
        - `position` (3-tuple)
        - `focal_point` (3-tuple)
        - `viewup` (3-tuple)
        - `distance` (float)
        - `clipping_range` (2-tuple)
        - `parallel_scale` (float)
        - `thickness` (float)
        - `view_angle` (float)
        - `roll` (float)

    Arguments:
        vtkcam: (vtkCamera)
            a `vtkCamera` object to convert.
    """
    cam = dict()
    cam["position"] = np.array(vtkcam.GetPosition())
    cam["focal_point"] = np.array(vtkcam.GetFocalPoint())
    cam["viewup"] = np.array(vtkcam.GetViewUp())
    cam["distance"] = vtkcam.GetDistance()
    cam["clipping_range"] = np.array(vtkcam.GetClippingRange())
    cam["parallel_scale"] = vtkcam.GetParallelScale()
    cam["thickness"] = vtkcam.GetThickness()
    cam["view_angle"] = vtkcam.GetViewAngle()
    cam["roll"] = vtkcam.GetRoll()
    return cam
