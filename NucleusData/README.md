# NucleusData

Raw experimental data behind the embryo geometries: the 3D positions (µm) of the tracked
myocardial nuclei over one heartbeat. `NucleusData/<stage>/E<k>/` holds the data of
`embryo-geometries/<stage>/E<k>`.

The geometries were not generated automatically from these files. Each surface was
reconstructed and cropped by hand from the nuclei positions at a reference frame, and the
nuclei displacements were then interpolated onto it. The files are included so that the raw
positions can be compared with the geometries.

Each folder has two files:
- the raw export (`.xlsx` or `.csv`), unmodified;
- `trajectories.csv`: the same nuclei, flipped in z, rotated and centred into the geometry frame.
  Columns `nucleus,step,raw_frame,x,y,z` (µm). Rows with `step == k` overlay on `embryo_r40_<k>`
  with its displacement applied; `raw_frame` is the matching time column of the raw file.
  In ParaView, open it with the CSV reader and apply Table To Points.

Exceptions: `48hpf/E1` has only the raw export (the interpolated nuclei of that embryo were not kept),
and in `48hpf/E2` the `raw_frame` column is empty (the frame mapping was not kept).
