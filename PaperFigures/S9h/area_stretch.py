"""S9h: relative area stretch of fractured vs intact (thick) cECM, 48 hpf in silico (embryos E, A, B, O, P).

Converted from StimateStretchFractures.ipynb. Prints the values plotted in S9h."""
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_paths import data

import numpy as np
import vedo

def merge_mesh(mesh):
    if isinstance(mesh, list):
        mesh_temp = mesh[0].tomesh()
        for idx in range(1, len(mesh)):
            mesh_temp = vedo.merge(mesh_temp, mesh[idx].tomesh())
        return mesh_temp

    return mesh

def compute_area_with_threshold(vtm_path, thr):
    mesh = merge_mesh(vedo.load(vtm_path))

    total_area = mesh.area()

    if "d" not in mesh.pointdata.keys():
        raise ValueError(f"'d' not found. Available arrays: {list(mesh.pointdata.keys())}")

    d = np.asarray(mesh.pointdata["d"])
    mask_v = d > thr

    # --- geometry ---
    pts = mesh.vertices
    faces = np.asarray(mesh.cells)  # (M,3) triangles

    # triangle areas
    p0 = pts[faces[:, 0]]
    p1 = pts[faces[:, 1]]
    p2 = pts[faces[:, 2]]
    tri_area = 0.5 * np.linalg.norm(np.cross(p1 - p0, p2 - p0), axis=1)

    mv = mask_v[faces]

    frac = mv.mean(axis=1)  # 0, 1/3, 2/3, 1
    filtered_area = (tri_area * frac).sum()

    return total_area, filtered_area


def study_stretching_embryo(embryo):
    file_systole=data("S9h", "files48hpf", "cfR3_48hpf_" + embryo + "_last_systole.vtm")
    file_diastole=data("S9h", "files48hpf", "cfR3_48hpf_" + embryo + "_last_diastole.vtm")
    sys_tot, sys_healthy = compute_area_with_threshold(file_systole, 0.25)
    dia_tot, dia_healthy = compute_area_with_threshold(file_diastole, 0.25)
    sys_frac=sys_tot-sys_healthy
    dia_frac=dia_tot-dia_healthy

    print(f"Embryo: {embryo}  fracture: {dia_frac/sys_frac:.2f}  cECM: {dia_healthy/sys_healthy:.2f}  total: {dia_tot/sys_tot:.2f} ")



if __name__ == "__main__":
    study_stretching_embryo("E")
    study_stretching_embryo("A")
    study_stretching_embryo("B")
    study_stretching_embryo("O")
    study_stretching_embryo("P")
