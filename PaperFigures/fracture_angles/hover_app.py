import os
"""Visualize scalar values interactively
by hovering the mouse on a mesh
Press c to clear the path"""
from vedo import precision, Arrow, Text2D, Plotter
import vedo
import numpy as np
import sys

def merge_mesh(mesh):
    if isinstance(mesh, list):
        mesh_temp = mesh[0].tomesh()
        for idx in range(1, len(mesh)):
            mesh_temp = vedo.merge(mesh_temp, mesh[idx].tomesh())
        return mesh_temp

    return mesh

previous_point_3d = None
previous_point_2d = None
output_points = ""

def func(evt):                       ### called every time mouse moves!
    msh = evt.object                 # get the mesh that triggered the event
    if not msh:
        return                       # mouse hits nothing, return.
    pt3d  = evt.picked3d               # 3d coords of point under mouse
    pt2d  = evt.picked2d               # 2d coords of point under mouse

    global previous_point_3d, previous_point_2d

    if previous_point_3d is None:
        plt.add(vedo.Point(pt3d, r=8, c='red5'))
        previous_point_3d = pt3d
        previous_point_2d = np.array(pt2d)
    else:
        plt.add(vedo.Point(pt3d, r=8, c='green5'))
        ar = Arrow(previous_point_3d, pt3d, s=0.002, c='orange5')
        plt.add(ar)
        up = plt.camera.GetViewUp()
        vec = pt3d - previous_point_3d
        angle_3d = np.degrees(np.arccos(np.clip(np.dot(up, vec), -1.0, 1.0)))
        v = pt2d - previous_point_2d
        angle_2d = np.degrees(np.atan2(v[0], v[1]))
        previous_point_3d = None
        previous_point_2d = None
        if angle_2d > 90:
            angle_2d = (angle_2d - 180)
        if angle_2d < -90:
            angle_2d = 180 + angle_2d

        txt =(
            f"Point:  {precision(pt3d[:2]  ,2)}\n"
            f"Point2D:  {pt2d[:2]}\n"
            f"ViewUp:  {precision(up,2)}\n"
            f"Angle:    {angle_3d}°"
            f"Angle2D:  {angle_2d}°"
        )
        msg.text(txt)
        global output_points
        output_points += f"{angle_2d}\n"



    plt.render()

msg = Text2D(pos='bottom-left', font="VictorMono") # an empty text

if len(sys.argv) < 2:
    print("Usage: python hover_app.py <mesh.vtm>")
    sys.exit(1)

mesh_path = sys.argv[1]

mesh = merge_mesh(vedo.load(mesh_path))

if mesh is None:
    raise RuntimeError("Could not load the mesh from ", mesh_path)

mesh.cmap("inferno", "d")

output_points += f"# {mesh_path}\n"

plt = Plotter(axes=1, bg2='lightblue')
plt.add_callback('right mouse click', func)
plt.add_callback('keyboard', lambda _: plt.remove("Arrow").render())
plt.show(mesh, msg, __doc__, viewup='z')
plt.close()

output_path = os.path.basename(mesh_path).replace('.vtm', '_fracture_angles.dat')
with open(output_path, 'w') as f:
    f.write(output_points)
print("Fracture angles saved to", output_path)
