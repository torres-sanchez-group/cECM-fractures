import vedo
import numpy as np
from scipy.spatial.transform import Rotation
import os
from PIL import Image
from skimage.registration import optical_flow_tvl1
from skimage.transform import warp
from skimage.util import img_as_float
from scipy.ndimage import gaussian_filter

import sys

from vedo import camera_from_dict, camera_to_dict

print("sys.path:", sys.path)
script_folder = os.path.dirname(os.path.abspath(__file__))
plotter_path = os.path.abspath(os.path.join(script_folder, "../../Scripts"))
print(plotter_path)
sys.path.append(plotter_path)
try:
    import Plotter
except ImportError as e:
    raise ImportError("Error importing Plotter") from e

columns=6

default_camera = camera_from_dict({"position": (0.0, 0.0, 7.0), "focal_point": (0.0, 0.0, 0.0), "viewup": (0.0, 1.0, 0.0)})

class MeshProjData:
    def _init_mesh(self, path, rotation : np.ndarray):
        self.path = path
        self.rotation = rotation
        self.mesh = Plotter.merge_mesh(vedo.load(path))
        self.mesh.pointdata["mask"] = np.ones(self.mesh.npoints)
        if self.mesh is None:
            raise ValueError("Error loading mesh from path: " + path)
        mesh_scale_unity = 1.0/self.mesh.average_size()
        self.mesh.scale(mesh_scale_unity)
        self.mesh.shift(-self.mesh.center_of_mass())
        self.mesh.actor.SetOrientation(rotation)

    def __init__(self, path : str, rotation : np.ndarray, idx : int, name : str):
        self._init_mesh(path, rotation)
        self.idx = idx
        self.name = name
        self.plotPos_3D = idx*columns
        self.plotPos_proj2d = idx*columns + 1
        self.plotPos_plane2d = idx*columns + 2
        self.plotPos_contour2d = idx*columns + 3
        self.plotPos_trans2d = idx*columns + 4
        self.points2d_front = None
        self.points2d_back = None
        self.colour_front = None
        self.colour_back = None
        self.mask_front = None
        self.mask_back = None
        self.mesh2d_front = None
        self.mesh2d_back = None
        self.mesh2d = None
        self.density = None
        self.mask = None
        self.trans_density = None
        self.trans_mask = None

def generate_channels(plane, field, vmin, vmax, interpolation_resolution, op_show_channel):
    values = plane.pointdata[field]
    mask_pts = plane.pointdata["mask"]
    mask_values = (mask_pts >= 0.5).astype(np.uint8) * 255
    density_values = 255*np.clip((values - vmin) / (vmax - vmin), 0, 1)

    mask_channel = mask_values.reshape((interpolation_resolution + 1, interpolation_resolution + 1))
    density_channel = density_values.reshape((interpolation_resolution + 1, interpolation_resolution + 1))
    #zeros = np.zeros_like(mask_channel)

    return np.flipud(density_channel), np.flipud(mask_channel)

def transform_image(mesh_proj_data, mask_ref):
    flow = optical_flow_tvl1(mask_ref, mesh_proj_data.mask)
    src_density = mesh_proj_data.density
    src_mask = mesh_proj_data.mask
    # Check max/min

    v, u = flow  # vertical and horizontal flow
    nr, nc = mask_ref.shape
    row_coords, col_coords = np.meshgrid(np.arange(nr), np.arange(nc), indexing='ij')
    trans_density = warp(src_density, np.array([row_coords + v, col_coords + u]), mode='edge', preserve_range=True)
    trans_mask = warp(src_mask, np.array([row_coords + v, col_coords + u]), mode='edge', preserve_range=True)

    return trans_density, trans_mask

def get_file(file, folder):
    if file.endswith('.vtm') or file.endswith('.vtu') or file.endswith('.vtk'):
        index_ = file.rfind('_')  # Find the last occurrence of the character
        _file_step = folder + file
    else:
        file_evol = file
        file_prefix, mode = Plotter.get_prefix_and_mode(file_evol)
        step = Plotter.get_step_max_stress(folder+file_evol)[0]
        _file_step = Plotter.get_file_step(folder+file_prefix, step)
        print("file prefix: ", file_prefix)
        print("file step: ", _file_step)

    return _file_step

def plotter_projection(folder, cases, outname : str = None, field = 'd', vmin=None, vmax=None, reference_case=0, interpolation_radius = 0.1, interpolation_resolution = 100, show=True, op_use_type = "both", value_threshold = 0.0, smooth_sigma = 0.0, n_colors=None):
    num_cases = len(cases)
    rows = max(num_cases, 5)
    general_plotter = vedo.Plotter(shape=(rows, columns), sharecam=False)
    if outname is not None:
        screenshot_plotter = vedo.Plotter(title="Second")

    buttons_position = columns-1
    sliders_position = columns*2-1
    projection_image_position = columns*3 - 1
    projection_image_smooth_position = columns*4 - 1
    projection_mesh_position = columns*5 - 1

    op_show_channel = "RGB"

    if field == "J" or field == "J_maximum":
        vmin=1.5 if vmin is None else vmin
        vmax=2.2 if vmax is None else vmax
    elif field == "d":
        vmin=0.0 if vmin is None else vmin
        vmax=1.0 if vmax is None else vmax
    else:
        if vmin is None or vmax is None:
            raise ValueError("vmin and vmax must be specified for field " + field)

    def compute_flat_projection(mesh_proj_data : MeshProjData):
        mesh_proj_data.camera= camera_to_dict(general_plotter.renderers[mesh_proj_data.plotPos_3D].GetActiveCamera())

        mesh0 = mesh_proj_data.mesh.clone()
        mat = mesh_proj_data.mesh.actor.GetMatrix()
        M = np.array([[mat.GetElement(i, j) for j in range(4)] for i in range(4)])
        pts = mesh0.points
        pts_hom = np.c_[pts, np.ones(len(pts))]  # (n, 4)
        pts_trans = (M @ pts_hom.T).T[:, :3]     # (n, 3)

        mesh0.points = pts_trans
        mesh0.pointdata[field][mesh0.pointdata[field] < value_threshold] = 0.1

        #keep only points with z positive
        mesh_proj_data.points2d_front = mesh0.vertices[mesh0.vertices[:, 2] > 0]
        mesh_proj_data.points2d_front = np.delete(mesh_proj_data.points2d_front, 2, axis=1)
        mesh_proj_data.colour_front = mesh0.pointdata[field][mesh0.vertices[:, 2] > 0]
        mesh_proj_data.mask_front = mesh0.pointdata["mask"][mesh0.vertices[:, 2] > 0]
        mesh_proj_data.points2d_back = mesh0.vertices[mesh0.vertices[:, 2] < 0]
        mesh_proj_data.points2d_back = np.delete(mesh_proj_data.points2d_back, 2, axis=1)
        mesh_proj_data.colour_back = mesh0.pointdata[field][mesh0.vertices[:, 2] < 0]
        mesh_proj_data.mask_back = mesh0.pointdata["mask"][mesh0.vertices[:, 2] < 0]

    def update_plots():
        for j in range(0, num_cases):
            compute_flat_projection(projection_data[j])
        for _idx in range(0, num_cases):
            general_plotter.at(projection_data[_idx].plotPos_proj2d).clear(deep=True)
            general_plotter.at(projection_data[_idx].plotPos_plane2d).clear(deep=True)
            general_plotter.at(projection_data[_idx].plotPos_contour2d).clear(deep=True)
            general_plotter.at(projection_data[_idx].plotPos_trans2d).clear(deep=True)

            points_plot_i_front = vedo.Points(projection_data[_idx].points2d_front, r=10)
            points_plot_i_front.pointdata[field] = projection_data[_idx].colour_front
            points_plot_i_front.pointdata["mask"] = projection_data[_idx].mask_front
            points_plot_i_front.cmap("inferno", projection_data[_idx].colour_front, on="points", vmin=vmin, vmax=vmax)

            points_plot_i_back = vedo.Points(projection_data[_idx].points2d_back, r=10)
            points_plot_i_back.pointdata[field] = projection_data[_idx].colour_back
            points_plot_i_back.pointdata["mask"] = projection_data[_idx].mask_back
            points_plot_i_back.cmap("inferno", projection_data[_idx].colour_back, on="points", vmin=vmin, vmax=vmax)

            x_min_f, y_min_f, _ = points_plot_i_front.points.min(axis=0)
            x_max_f, y_max_f, _ = points_plot_i_front.points.max(axis=0)
            x_min_b, y_min_b, _ = points_plot_i_front.points.min(axis=0)
            x_max_b, y_max_b, _ = points_plot_i_front.points.max(axis=0)
            size = max(x_max_f - x_min_f, y_max_f - y_min_f, x_max_b - x_min_b, y_max_b - y_min_b) * 1.25

            projection_data[_idx].mesh2d_front = vedo.Plane(s=(size, size), res=(interpolation_resolution, interpolation_resolution))
            projection_data[_idx].mesh2d_front.interpolate_data_from(points_plot_i_front, radius=interpolation_radius, on='points')
            projection_data[_idx].mesh2d_back = vedo.Plane(s=(size, size), res=(interpolation_resolution, interpolation_resolution))
            projection_data[_idx].mesh2d_back.interpolate_data_from(points_plot_i_back, radius=interpolation_radius, on='points')

            projection_data[_idx].mesh2d = projection_data[_idx].mesh2d_back.clone()
            projection_data[_idx].mesh2d.cmap("inferno", field, on="points", vmin=vmin, vmax=vmax)

            if op_use_type == "both":
                #projection_data[_idx].mesh2d.pointdata[field] = 0.5 * (projection_data[_idx].mesh2d_front.pointdata[field] + projection_data[_idx].mesh2d_back.pointdata[field])
                projection_data[_idx].mesh2d.pointdata[field] = np.fmax(projection_data[_idx].mesh2d_front.pointdata[field], projection_data[_idx].mesh2d_back.pointdata[field])
                projection_data[_idx].mesh2d.pointdata["mask"] = np.fmax(projection_data[_idx].mesh2d_front.pointdata["mask"], projection_data[_idx].mesh2d_back.pointdata["mask"])
            elif op_use_type == "front":
                projection_data[_idx].mesh2d.pointdata[field] = projection_data[_idx].mesh2d_front.pointdata[field]
                projection_data[_idx].mesh2d.pointdata["mask"] = projection_data[_idx].mesh2d_front.pointdata["mask"]
            elif op_use_type == "back":
                projection_data[_idx].mesh2d.pointdata[field] = projection_data[_idx].mesh2d_back.pointdata[field]
                projection_data[_idx].mesh2d.pointdata["mask"] = projection_data[_idx].mesh2d_back.pointdata["mask"]
            else:
                print("Error in op_use_type")

            projection_data[_idx].mesh2d.cmap("inferno", field, on="points", vmin=vmin, vmax=vmax)

            #if op_show_pts[_idx]:
            general_plotter.add(points_plot_i_front, at=projection_data[_idx].plotPos_proj2d)
            general_plotter.add(points_plot_i_back, at=projection_data[_idx].plotPos_proj2d)
            general_plotter.add(projection_data[_idx].mesh2d, at=projection_data[_idx].plotPos_plane2d)

            ##general_plotter.show(bg="black", interactive=False, axes=1) FIXME
            general_plotter.show(bg="white", mode=1, interactive=False, at=projection_data[_idx].plotPos_proj2d, camera=default_camera, axes=0)
            general_plotter.show(bg="white", mode=1, interactive=False, at=projection_data[_idx].plotPos_plane2d, camera=default_camera, axes=0)

            #generate rgb image
            print(projection_data[_idx].mesh2d)
            density, mask = generate_channels(projection_data[_idx].mesh2d, field, vmin, vmax, interpolation_resolution, op_show_channel)
            projection_data[_idx].density = density
            projection_data[_idx].mask = mask
            zeros = np.zeros_like(mask)
            if op_show_channel == "RGB":
                rgb_array = np.stack([mask, density, zeros], axis=2)
            elif op_show_channel == "R":
                rgb_array = np.stack([mask, zeros, zeros], axis=2)
            elif op_show_channel == "G":
                rgb_array = np.stack([zeros, density, zeros], axis=2)
            else:
                raise ValueError("op_show_channel not recognized")

            image_actor = vedo.Image(rgb_array)
            general_plotter.add(image_actor, at=projection_data[_idx].plotPos_contour2d)
            general_plotter.at(projection_data[_idx].plotPos_contour2d).reset_camera()
            general_plotter.show(bg="white", at=projection_data[_idx].plotPos_contour2d, interactive=False, axes=0)

        for _idx in range(0, num_cases):
            trans_density, trans_mask = transform_image(projection_data[_idx], projection_data[reference_case].mask)
            projection_data[_idx].trans_density = trans_density
            projection_data[_idx].trans_mask = trans_mask
            zeros = np.zeros_like(projection_data[_idx].trans_mask)
            if op_show_channel == "RGB":
                rgb_array = np.stack([trans_mask, trans_density, zeros], axis=2)
            elif op_show_channel == "R":
                rgb_array = np.stack([trans_mask, zeros, zeros], axis=2)
            elif op_show_channel == "G":
                rgb_array = np.stack([zeros, trans_density, zeros], axis=2)
            else:
                raise ValueError("op_show_channel not recognized")

            image_actor = vedo.Image(rgb_array)
            general_plotter.add(image_actor, at=projection_data[_idx].plotPos_trans2d)
            general_plotter.at(projection_data[_idx].plotPos_trans2d).reset_camera()
            general_plotter.show(bg="white", at=projection_data[_idx].plotPos_trans2d, interactive=False, axes=0)

        density_average = np.zeros_like(projection_data[_idx].density)
        for _idx in range(0, num_cases):
            density_average += projection_data[_idx].trans_density

        density_average /= num_cases
        ref_mask = projection_data[reference_case].trans_mask
        zeros = np.zeros_like(ref_mask)
        rgb_array = np.stack([zeros, density_average, zeros], axis=2)

        image_actor = vedo.Image(rgb_array)
        general_plotter.clear(at=projection_image_position, deep=True)
        general_plotter.show(image_actor, bg="white", at=projection_image_position, interactive=False, axes=0, resetcam=True)

        smoothed_image = gaussian_filter(density_average, sigma=smooth_sigma)
        #print("shapes:", density_average.shape, smoothed_image.shape)
        image_actor = vedo.Image(np.flipud(smoothed_image))
        general_plotter.clear(at=projection_image_smooth_position, deep=True)
        general_plotter.show(image_actor, bg="white", at=projection_image_smooth_position, interactive=False, axes=0, resetcam=True)


        alpha_mask = np.flipud(projection_data[reference_case].mask).flatten()
        alpha_mask = (alpha_mask > 128).astype(np.float32)

        plane = vedo.Plane(s=(1, 1), res=(smoothed_image.shape[1]-1, smoothed_image.shape[0]-1))  # s = physical size, res = resolution
        plane.pointdata[field] = np.flipud(smoothed_image).flatten()
        cmap_n_colors = 256 if n_colors is None else n_colors
        plane.cmap("inferno", field, vmin=0, vmax=255, n_colors=cmap_n_colors)

        #lut = vedo.color_map(np.flipud(smoothed_image).flatten(), "inferno", vmin=0, vmax=255)  # Nx3 RGB array (0..255)
        #rgba = np.zeros((lut.shape[0], 4), dtype=np.uint8)
        #rgba[:, :3] = lut
        #rgba[:, 3] = (alpha_mask * 255).astype(np.uint8)
        #plane.pointdata["RGBA"] = rgba
        #plane.cmap("inferno", rgba, vmin=0, vmax=255, alpha=True)

        #overlay = plane.clone()
        ##overlay.pointdata[field] = np.flipud(projection_data[reference_case].mask).flatten()
        #overlay.cmap("Reds", "mask", vmin=0, vmax=255)

        general_plotter.clear(at=projection_mesh_position, deep=True)
        general_plotter.show(plane, bg="white", at=projection_mesh_position, interactive=False, axes=0, resetcam=True)

        if outname is not None:
            screenshot_plotter.clear()
            screenshot_plotter.show(plane, interactive=False)
            screenshot_plotter.reset_camera()
            screenshot_plotter.zoom(1.5)
            screenshot_plotter.screenshot(filename=outname, scale=5)

            plane = vedo.Plane(s=(1, 1), res=(smoothed_image.shape[1]-1, smoothed_image.shape[0]-1))  # s = physical size, res = resolution
            plane.pointdata["density"] = np.flipud(smoothed_image).flatten()
            plane.cmap("gray", "density", vmin=0, vmax=255)
            screenshot_plotter.clear()
            screenshot_plotter.show(plane, interactive=False)
            screenshot_plotter.reset_camera()
            screenshot_plotter.zoom(1.5)
            screenshot_plotter.screenshot(filename=outname+"_density", scale=5)

            alpha_mask = projection_data[reference_case].mask
            plane = vedo.Plane(s=(1, 1), res=(alpha_mask.shape[1]-1, alpha_mask.shape[0]-1))  # s = physical size, res = resolution
            plane.pointdata["mask"] = np.flipud(alpha_mask).flatten()
            plane.cmap("Greys", "mask", vmin=0, vmax=255)
            screenshot_plotter.clear()
            screenshot_plotter.show(plane, interactive=False)
            screenshot_plotter.reset_camera()
            screenshot_plotter.zoom(1.5)
            screenshot_plotter.screenshot(filename=outname+"_mask", scale=5)

        print("vmin: ", vmin, " vmax: ", vmax)
        comp_vmin = 1e10
        comp_vmax = -1e10
        for data in projection_data:
            mesh = data.mesh
            print(data.name, " min: ", np.min(mesh.pointdata[field]), " max: ", np.max(mesh.pointdata[field]))
            comp_vmin = min(comp_vmin, np.min(mesh.pointdata[field]))
            comp_vmax = max(comp_vmax, np.max(mesh.pointdata[field]))
        print("Data min: ", comp_vmin, " max: ", comp_vmax)

        print("Reference embryo: ", reference_case)
        print("Resolution: ", interpolation_resolution)
        print("Interpolation radius: ", interpolation_radius)

        for mesh_proj_data in projection_data:
            print(mesh_proj_data.name, "=", mesh_proj_data.mesh.actor.GetOrientation())

        #general_plotter.at(points_position).camera.SetPosition((0, 0, 8))
        #general_plotter.at(points_position).camera.SetViewUp((0, 1, 0))
        #general_plotter.show(points_plot, at=points_position, bg="white", interactive=False)

        #plane_interpolation = vedo.Plane(s=(4.0, 4.0), res=(interpolation_resolution, interpolation_resolution))
        #plane_interpolation.interpolate_data_from(points_plot, radius=interpolation_radius, on='points')
        #if global_smooth:
        #    plane_interpolation.smooth_data(niter=10, relaxation_factor=0.1)
        #plane_interpolation.cmap("inferno", "cmap",  on="points", vmin=vmin, vmax=vmax)

        #plane_interpolation = mesh2d_i[0].clone()
        #new_field_avg = np.zeros(plane_interpolation.npoints)
        #new_field_max = np.zeros(plane_interpolation.npoints)
        #active_meshes = 0
        #for i in range (0, num_cases):
        #    if op_use_in_proj[i]:
        #        active_meshes+=1
        #        data = mesh2d_i[i].pointdata["Scalars"]
        #        new_field_avg += data
        #        new_field_max = np.maximum(data, new_field_max)
        #if active_meshes > 0:
        #    new_field_avg /= active_meshes

        # Create a new plane using the same points as plane1 (or plane2)
        #plane_interpolation.pointdata["my_field_avg"] = new_field_avg
        #plane_interpolation.pointdata["my_field_max"] = new_field_max
        #plane_interpolation.cmap("inferno", new_field_avg)  # You can switch to new_field_max

        if show:
            general_plotter.interactive()

    def update_projections():
        update_plots()

    def update_use_type(widget):
        nonlocal op_use_type
        widget.switch()
        op_use_type = widget.status()
        update_projections()

    def update_show_channel(widget):
        nonlocal op_show_channel
        widget.switch()
        op_show_channel = widget.status()
        update_projections()

    def update_resolution_interpolation(value):
        nonlocal interpolation_resolution
        interpolation_resolution = int(value)
        update_plots()

    def update_reference_case(value):
        nonlocal reference_case
        reference_case = int(value)
        update_plots()

    def update_vmin(value):
        nonlocal vmin, projection_data
        vmin = float(value)
        for data in projection_data:
            data.mesh.cmap("inferno", field, on="points", vmin=vmin, vmax=vmax)
            general_plotter.clear(at=data.plotPos_3D, deep=True)
            general_plotter.show(data.mesh, at=data.plotPos_3D, camera=default_camera, bg="white", interactive=False)

        update_plots()

    def update_vmax(value):
        nonlocal vmax
        vmax = float(value)
        for data in projection_data:
            data.mesh.cmap("inferno", field, on="points", vmin=vmin, vmax=vmax)
            general_plotter.clear(at=data.plotPos_3D, deep=True)
            general_plotter.show(data.mesh, at=data.plotPos_3D, camera=default_camera, bg="white", interactive=False)
        update_plots()

    def update_interpolation_radius(value):
        nonlocal interpolation_radius
        interpolation_radius = value
        update_plots()

    def update_smooth_sigma(value):
        nonlocal smooth_sigma
        smooth_sigma = value
        update_plots()

    def update_threshold(value):
        nonlocal value_threshold
        value_threshold = value
        update_plots()

    projection_data = []
    for idx,case in enumerate(cases):
        case_file = case[1]
        rotation = case[2]
        file_step = get_file(case_file, folder)
        projection_data.append(MeshProjData(file_step, rotation, idx, case[0]))
        if field == "d":
            projection_data[idx].mesh.pointdata[field] = 1.0 - projection_data[idx].mesh.pointdata[field] + 0.05

        projection_data[idx].mesh.cmap("inferno", field, on="points", vmin=vmin, vmax=vmax)
        general_plotter.show(projection_data[idx].mesh, at=projection_data[idx].plotPos_3D, camera=default_camera, bg="white", interactive=False)

    general_plotter.at(buttons_position).add_button(fnc=lambda widget, event : update_plots(), states=["Update"], pos=(0.5, 0.9), size=25)
    general_plotter.at(buttons_position).add_button(fnc=lambda widget, event : update_use_type(widget), states=["both", "front", "back"], pos=(0.5, 0.7), size=25)
    general_plotter.at(buttons_position).add_button(fnc=lambda widget, event : update_show_channel(widget), states=["RGB", "R", "G"], pos=(0.5, 0.5), size=25)

    vmin_min_slider = vmin*0.5 if abs(vmin) > 1e-2 else 0
    vmin_max_slider = vmin*2.0 if abs(vmin) > 1e-2 else +0.5
    general_plotter.at(buttons_position).add_slider(lambda widget, event: update_vmin(widget.value), vmin_min_slider, vmin_max_slider,
                                                    value=vmin, pos=[(0.025, 0.05), (0.07, 0.05)], c='white', title="vmin", delayed=True, title_size=3)
    general_plotter.at(buttons_position).add_slider(lambda widget, event: update_vmax(widget.value), vmax*0.5, vmax*2.0,
                                                    value=vmax, pos=[(0.09, 0.05), (0.15, 0.05)], c='white', title="vmax", delayed=True, title_size=3)


    general_plotter.at(sliders_position).add_slider(lambda widget, event: update_reference_case(widget.value), 0, num_cases*0.99,
                                                    value=reference_case, pos=[(0.025, 0.15), (0.14, 0.15)], c='white', title="ref embryo", delayed=True, title_size=1)
    general_plotter.at(sliders_position).add_slider(lambda widget, event: update_resolution_interpolation(widget.value), 50, 500,
                                        value=interpolation_resolution, pos=[(0.025, 0.12), (0.14, 0.12)], c='white', title="resolution", delayed=True, title_size=1)
    general_plotter.at(sliders_position).add_slider(lambda widget, event: update_interpolation_radius(widget.value), 0.01, 0.5,
                                                    value=interpolation_radius, pos=[(0.025, 0.09), (0.14, 0.09)], c='white', title="interp. radius", delayed=True, title_size=1)
    general_plotter.at(sliders_position).add_slider(lambda widget, event: update_threshold(widget.value), vmin, vmax,
                                                    value=value_threshold, pos=[(0.025, 0.06), (0.14, 0.06)], c='white', title="threshold", delayed=True, title_size=1)
    general_plotter.at(sliders_position).add_slider(lambda widget, event: update_smooth_sigma(widget.value), 0.00, 10.0,
                                                    value=smooth_sigma, pos=[(0.025, 0.03), (0.14, 0.03)], c='white', title="smooth sigma", delayed=True, title_size=1)
    #general_plotter.at(sliders_position).add_slider(lambda widget, event: update_interpolation_radius(widget.value), 0.01, 0.5,
    #                                                value=interpolation_radius, pos=[(0.025, 0.06), (0.14, 0.06)], c='white', title="interp. radius", delayed=True, title_size=3)

    general_plotter.show(at=buttons_position, bg="black", interactive=False)
    general_plotter.show(at=sliders_position, bg="black", interactive=False)

    update_plots()

    if show:
        general_plotter.interactive().close()

