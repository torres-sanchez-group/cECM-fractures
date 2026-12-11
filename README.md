# cECM Fractures

## Summary

This is a companion code for the article **_"Mechanical fractures in the extracellular matrix pattern the vertebrate heart"_**

The main components presented here are:
 - **Mechanical Fracture Model**: It implements a finite element program to simulate the mechanical fracture of the cECM.
 - **Strain Analysis**: It contains the code used to analyze the strain in the myocardium during a heartbeat using the reconstructed shapes.
 - **Hyperelastic Ring Instabilities**: It implements the idealized annulus models used to characterize the compression, necking and fracture instabilities of a hyperelastic ring.
 - **embryo-geometries**: It contains the geometries of the embryonic hearts used in the simulations/analysis.
 - **NucleusData**: It contains the raw nuclei positions from which the embryo geometries were reconstructed (see `NucleusData/README.md`).

The code is archived in Zenodo: [10.5281/zenodo.14931615](https://doi.org/10.5281/zenodo.14931615).

Most of the code included here is based on the hiperlife framework that can be found:
 - https://gitlab.com/hiperlife/hiperlife
 - https://doi.org/10.5281/zenodo.25087860 (release-5.0.0)


## Execution via Docker

The easiest way to run the code is by using the Docker image. Notice that for now, this option runs much slower than the native version but it can be executed in any OS supported by Docker, including GNU/Linux, Windows and MacOS.
This version can be run on any usual laptop or desktop.

To run the docker image you will need a working installation of Docker, one of the most commonly used is [Docker Desktop](https://www.docker.com/products/docker-desktop/).
Tested with Docker 29.4.0 but any currently supported version is expected to work.
Once you have that, you can download the docker image by running the following command: 
```
docker pull ghcr.io/torres-sanchez-group/cecm-fractures
```
The image is about 6 GB. Nothing else needs to be installed or compiled.

> **Number of cores and run times.** By default the container starts as many MPI processes as cores it sees.
> Set them explicitly with `-e CECM_NP=<cores>`, using the number of cores Docker can use (in Docker Desktop,
> Settings > Resources), for example `docker run --rm -e CECM_NP=6 -v $(pwd):/home/hl-user/output ...`.
> With one core the runs are much slower. As a guide, on a recent laptop with `CECM_NP=6` the strain analysis
> of one embryo takes 10 to 15 minutes, while a full run of the mechanical fracture model or of the ring
> instability models takes several days (we ran them on an HPC cluster). The minimal demo below takes a few minutes.

### Running the Mechanical Fracture Model
The mechanical fracture model can be run by running any of the following command:
```
docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run fractures 30hpf
docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run fractures 36hpf
docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run fractures 42hpf
docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run fractures 48hpf
docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run fractures amhc
docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run fractures tbx5a
```
each of them runs the mechanical fracture model for a different stage/mutants for the embryo shown in the main text of the paper.
The other repetitions of the stages/mutants used in the supplementary material can be also run by adding the embryo tag.
The possible values are E0,E1,E2,E3,E4. For example:
```
docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run fractures 48hpf E3
```

A full simulation takes several days, depending on the stage/mutant, the number of cores and the computer.
For example, 48hpf E0 on 4 cores takes about 19 s per step and needs at least 20,000 steps.

The run writes the folder
`fractures_<stage>_<embryo>`, containing:
- `cecm_fractures_config.txt`: every parameter used in the run.
- `cecm_fractures_<step>.vtm` and the accompanying `.vtu` files: the solution at the written steps,
  with the nodal fields `Ux`, `Uy`, `Uz` and the damage field `d`, where `d = 1` is intact cECM and
  `d = 0` fully fractured cECM.
- `cecm_fractures_last.vtm`: the last written step.
- `cecm_fractures_evolution.txt`: one row per step under the header
  `#Step Time min_dmin min_d max_U max_d ave_d max_V max_r sigH estErrV areaFrac0.2 areaFrac0.1 areaFrac0.05 integD`,
  where `ave_d` is the mean damage and the `areaFrac` columns are the fraction of the surface below
  the corresponding damage threshold, i.e. the fractured area.


Any solver parameter can be overridden on the command line, and appending `--help` lists every
parameter with its default value:
```
docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run fractures 48hpf --deltaT=1e-4
docker run ghcr.io/torres-sanchez-group/cecm-fractures run fractures 48hpf --help
```

If the execution complains about the number of slots available in the system, you can add the
option `-e CECM_NP=N` to run with a specific number of cores:
```
docker run --rm -e CECM_NP=4 -v "${PWD}:/home/hl-user/output" ghcr.io/torres-sanchez-group/cecm-fractures run fractures 48hpf
```

### Running the Strain Analysis

The strain analysis can be run by any of the following command:
```
docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run strain 30hpf
docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run strain 36hpf
docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run strain 42hpf
docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run strain 48hpf
docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run strain amhc
docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run strain tbx5a
```
each of them runs the strain analysis for a different stage/mutants.

> **Use all your cores.** Add `-e CECM_NP=<cores>`, for example
> `docker run --rm -e CECM_NP=6 -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run strain 48hpf`.
> With 6 cores on a recent laptop each time point takes about 30 s, so one embryo (17 to 31 time points)
> takes 10 to 15 minutes.

The output will be saved in the current directory, on a folder indicated the specific stage/mutant,
`strain_<stage>_<embryo>`, containing:
- `cecm_strain_config.txt`: every parameter used in the run.
- `cecm_strain_<index>.vtm` and the accompanying `.vtu` files: one file per analyzed time point, with
  the nodal fields `J`, `strain_ref_xx` ... `strain_ref_zz`, `strain_def_xx` ... `strain_def_zz`, `I`
  and `thickness`, together with the `Ux`, `Uy`, `Uz` and `d` fields carried over from the input.
- `cecm_strain_time.txt`: one row per time point, `<index> <file>.vtm`, listing the files in order.

As above, any solver parameter can be overridden on the command line, and appending `--help` lists
every parameter with its default value:
```
docker run ghcr.io/torres-sanchez-group/cecm-fractures run strain 48hpf --help
```

### Running the Ring Instability Models

These are idealized annulus simulations that build their own mesh, so they are independent of the
embryo geometries and take no stage/mutant argument. The case selects which instability to simulate:
```
docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run ring compression
docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run ring necking
docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run ring fracture
```
The output will be saved in the current directory, on a folder named after the case
(`ring_compression`, `ring_necking`, `ring_fracture`).

Each case writes all its output in that folder, containing:
- `ring_config.txt`: every parameter used in the run, including the overrides given on the command line.
- `ring_<step>.vtm` and the accompanying `ring_<step>.<rank>.vtu`: the solution at the written steps,
  with the nodal fields `Ux`, `Uy` and the damage field `d`.
- `ring_last.vtm`: the last written step, overwritten as the run advances.
- `ring_instability.csv`: one row per step with the border diagnostics, under the header
  `#step,time,stretch_ratio,rmean_inner,rmean_outer,eps_inner,eps_outer,ampl_inner,ampl_outer,mode_inner,mode_outer,lambda_inner,lambda_outer,class,min_quality,selfx_inner,selfx_outer,rel_peak,min_thickness,max_thickness`.

Any solver parameter can be overridden on the command line, for example to change the material
model or the ring thickness:
```
docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run ring necking --materialModel=Ogden --thickness=0.35
```
To list every parameter with its default value, append `--help` to any case:
```
docker run ghcr.io/torres-sanchez-group/cecm-fractures run ring necking --help
```
The model itself is described in [HyperelasticRingInstabilities/docs/modelling.md](HyperelasticRingInstabilities/docs/modelling.md).

## Minimal demo

The commands above reproduce the simulations of the paper and take from minutes to days each. To verify that
the installation works without waiting for a full run, the demo below solves the ring fracture model
on a coarser mesh and for a shorter simulated time. It is meant as a smoke test, not as a scientific
result: the mesh is too coarse for the values to be quantitatively meaningful.

### Demo data

No data needs to be downloaded, and no geometry file is required: the ring model generates its own
annulus mesh.

### Running the demo

```
docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run ring fracture --meshH=0.025 --maxTime=0.15 --outEvery=5
```
Natively, the equivalent command is:
```bash
mpirun -n X hlHyperelasticRingInstabilitiesFracture --meshH=0.025 --maxTime=0.15 --outEvery=5
```
The demo should finish in one or few minutes on a decent laptop or desktop computer. 
The output will be written in the current directory, in a folder named `ring_fracture`, and will contain the files described above.

The demo prints its progress to the terminal and ends without an error message.
If you open the generated VTM file with Paraview, the field `d` should show a ring with several fractures.


## Manual compilation

If you want to run the code natively, you can compile it by following the instructions below.
First you will need to download and compile the [hiperlife](https://gitlab.com/hiperlife/hiperlife) library, tag `release-5.0.0`.
Also you will need to have a working version of MPI installed, for example [OpenMPI](https://www.open-mpi.org/), and [CMake](https://cmake.org/).
Be aware that this is only available for GNU/Linux and MacOS systems. The application itself takes only few minutes to compile but hiperlife may take half hour or more to compile.
This application imposes no requirement of its own on the compiler, MPI or CMake versions: it works
with whichever versions hiperlife `release-5.0.0` works with, and its documentation is the
reference for them. It has been compiled and run on both GNU/Linux and MacOS.

The files under `embryo-geometries` are stored with [Git LFS](https://git-lfs.com/), so `git-lfs`
must be installed *before* cloning, otherwise the geometries are checked out as small text pointers
and the simulations will fail to read them. If the repository was already cloned without it, running
`git lfs pull` inside the working copy retrieves the actual files. This does not apply to the Docker
image, which already contains the geometries.

```bash  
git lfs install
git clone https://github.com/torres-sanchez-group/cECM-fractures.git
cd cECM-fractures
mkdir -p build
cd build
cmake -DHL_BASE_PATH=/path/to/hiperlife/install -DCMAKE_INSTALL_PREFIX=/path/where/installing ..
make install
```

This will produce five executables: 'hlMechanicalFractureModel', 'hlStrainAnalysis' and, for the ring
instability models, 'hlHyperelasticRingInstabilitiesCompression', 'hlHyperelasticRingInstabilitiesNecking'
and 'hlHyperelasticRingInstabilitiesFracture'.
The mechanical fracture model can be run by executing the following command:
```bash
mpirun -n X hlMechanicalFractureModel --timeFile=/path/to/embryo/geometry/file
```
where `X` are the number of processors you want to use to run the simulation.
`/path/to/embryo/geometry/file` needs to be replaced with the actual path to the embryo geometry file you want to simulate.
All of these files are included in the `embryo-geometries` folder of this repository. 
You can choose the stage/mutant and the specific geometry.
For example, to run the simulation for the 48hpf stage, you can run:
```bash
mpirun -n X hlMechanicalFractureModel --timeFile=embryo-geometries/48hpf/E0/embryo_r40_time.txt
```

Alternatively, you can further customize the simulation by passing the parameters directly to the command line, for example:
```bash
mpirun -n X hlMechanicalFractureModel --key=value --timeFile=embryo-geometries/48hpf/E0/embryo_r40_time.txt
```
You can find all the parameters running:
```bash
hlMechanicalFractureModel --help
```

The analysis strain model can be run by executing the following command:
```bash
hlStrainAnalysis --simprefix=simprefix --prefix=prefix
```
where `prefix` is the prefix of the output files and `simprefix` is the prefix of the files to analyze, for example `"embryo-geometries/30hpf/E0/embryo_r40"`.

The ring instability models need no geometry file, since they generate their own annulus mesh:
```bash
mpirun -n X hlHyperelasticRingInstabilitiesNecking --materialModel=Ogden --thickness=0.35
```
As above, `--help` lists all the available parameters and their defaults.

## Visualizing the Results

Results are generated in the form of VTM files, which can be directly visualized using [Paraview](https://www.paraview.org/download/).
In addition, in the folder `Scripts`, we include more powerful analysis and visualization tools that use [Vedo](https://vedo.embl.es/) library.
To use these tools you will need Python 3 (tested with 3.13) and the packages in `requirements.txt`:
```bash
python3 -m venv venv && source venv/bin/activate
pip install -r requirements.txt
```
Installing them takes under a minute.

Run the script from the folder that contains the output folders, i.e. the folder you mounted as
`/home/hl-user/output` when running Docker, and call it by its path in this repository. It looks for
`fractures_<case>/` or `strain_<case>/` in the current folder and writes screenshots and videos inside it:
```
cd /folder/where/you/ran/docker
python3 /path/to/cECM-fractures/Scripts/cECMPlotter.py <plot|screenshot|video> <fractures|strain> <case>
```
For example, `python3 /path/to/cECM-fractures/Scripts/cECMPlotter.py screenshot strain 48hpf_E0` writes
`strain_48hpf_E0/cecm_strain_max.png`. For the strain case the script prints
`find_last_step: Error loading file`, which can be ignored.

use plot to visualize a 3D interactive plot, screenshot to save a screenshot of the plot, and video to save a full video of the plot.
`case` is the stage/mutant together with the embryo tag, i.e. the part of the output folder name that
follows `fractures_` or `strain_`, so for the folder `fractures_30hpf_E0` the case is `30hpf_E0`.
These scripts cover the mechanical fracture model and the strain analysis; the output of the ring
instability models is meant to be opened directly with Paraview.

## Figures of the paper

The scripts that make the modelling panels of the paper are in `PaperFigures/`.
They read the data deposited in the Zenodo data record (DOI to be added).

### Setup

1. Download the Zenodo data record and unpack it, for example into `data/` at the root of this repository.
   If you unpack it somewhere else, point to it with `export CECM_DATA_DIR=/path/to/data`.
2. Install the Python packages:
   ```bash
   python3 -m venv venv
   source venv/bin/activate
   pip install -r requirements.txt
   ```
3. Run each script from the folder where you want its output. For example:
   ```bash
   mkdir -p out && cd out
   python3 ../PaperFigures/maps/AverageFractures48hpf_v.py
   ```

The simulation outputs used here (`maps/`) are produced by the Mechanical Fracture Model and the Strain Analysis described above.

### Panel, script and data

| Panel | Script | Data in the Zenodo record |
| --- | --- | --- |
| Fig 3e, 3g, 3m, 3n; Fig 4a, 4b, 4e, 4f, 4g; S9b, S9c, S9g; S10f, S10g, S10l; S11a-e, S11g, S11h | Single-heart maps: the meshes are shown as stored | `maps/strain_map/<stage>/`, `maps/fracture_maps/<stage>/` |
| Averaged fracture maps (S10g, S10l, S11e, S11h) | `PaperFigures/maps/AverageFractures<stage>.py` | `maps/fracture_maps/<stage>/*_last_systole.vtm` |
| Averaged strain maps (S9c, S10f, S11d, S11g) | `PaperFigures/maps/AverageStrain<stage>.py` | `maps/strain_map/<stage>/*_strain.vtm` |
| Fig 3k | Simulations + `PaperFigures/predictions/fracture_proportion.py` (see below) | `Fig3k/heartrate_1T.csv` (plotted values) |
| Fig 3l | Simulations + `PaperFigures/predictions/fracture_proportion.py` (see below) | `Fig3l/amplidude_embryo{A,B,E}.csv` (plotted values) |
| Fig 3o | Simulations + `PaperFigures/predictions/fracture_proportion.py` (see below) | `Fig3o/wildtype_amhc_all.csv`, `wildtype_amhc_average.csv` (plotted values) |
| S9h | `PaperFigures/S9h/area_stretch.py` | `S9h/files48hpf/` |
| S11f, S11i (in silico) | Measured by hand with `PaperFigures/fracture_angles/hover_app.py` (see below) | `S11f_S11i/fracture_angles_all_{30hpf,tbx5a}.txt` |
| SM Fig 7 | `HyperelasticRingInstabilities/stress-strain/plot_material_stress_strain.py` | None (analytical) |
| SM Fig 8 | `PaperFigures/SM_Fig8/creasing_threshold.py` | `SM_Fig8/creasing_thresholds.csv` |

`<stage>` is one of `30hpf`, `36hpf`, `42hpf`, `48hpf_v`, `48hpf_l`, `Amhc` or `Tbx5a` for the scripts, and `30hpf`, `36hpf`, `42hpf`, `48hpf`, `amhc` or `tbx5a` for the data folders.

### Panels that need simulations or manual steps

For these panels the data record holds the plotted values:

- **Fig 3k, 3l and 3o.** The raw outputs of these simulations were not kept; the data record holds the plotted values. They can be regenerated with the Mechanical Fracture Model of this repository and then `PaperFigures/predictions/fracture_proportion.py`, which prints 1 - `integD` (the fracture proportion) after a given number of heartbeats. The embryos used in the paper are E0, E1 and E2 at 48 hpf, and E0, E1 and E2 of amhc. For example, with the Docker image:
  ```bash
  # Fig 3k: heart rate. Repeat for n = 2, 3, 4, 5 (normalised heart rate) and embryos E0, E1, E2;
  # <f0> is the default frequency of the model (see `run fractures 48hpf --help`)
  docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run fractures 48hpf E0 --frequency=<n*f0> --prefix=freq_n
  python3 PaperFigures/predictions/fracture_proportion.py fractures_48hpf_E0/freq_n_evolution.txt --frequency <n*f0> --beats 1

  # Fig 3l: deformation. Repeat for beatingAmplitude = 0.5, 0.6, 0.7, 0.8, 0.9, 1.0 and embryos E0, E1, E2
  docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run fractures 48hpf E0 --beatingAmplitude=0.7 --prefix=bA_0.7
  python3 PaperFigures/predictions/fracture_proportion.py fractures_48hpf_E0/bA_0.7_evolution.txt --frequency <f0> --beats 10

  # Fig 3o: wild type (48hpf E0, E1, E2) vs amhc (E0, E1, E2), beats 1 to 11
  docker run -v $(pwd):/home/hl-user/output ghcr.io/torres-sanchez-group/cecm-fractures run fractures amhc E0
  python3 PaperFigures/predictions/fracture_proportion.py fractures_amhc_E0/<prefix>_evolution.txt --frequency <f0> --beats 1 2 3 4 5 6 7 8 9 10 11
  ```
  Each run takes about 5 days on 8 cores. The panels in the paper were computed with an earlier version of this code and slightly different parameters; this does not change the results.
- **S11f and S11i (in silico).** Fracture orientations were measured by hand: `hover_app.py` opens a mesh, and each right click on a fracture records its angle. The measured angles are in the data record.
- **SM Fig 8.** The ring simulations were not kept. The creasing thresholds found in them are in `SM_Fig8/creasing_thresholds.csv`, and `creasing_threshold.py` draws the figure from that table with the code and options used for the paper.

## Use of AI tools

The simulation code, written in C++ (`MechanicalFractureModel`, `StrainAnalysis`, `HyperelasticRingInstabilities`
and `Common`), was written without AI tools. AI coding assistants (Claude Code, Anthropic) were used for the Python
analysis and visualization scripts (`Scripts`, `PaperFigures`, `HyperelasticRingInstabilities/stress-strain`),
to prepare the nuclei trajectories in `NucleusData`, and to review the repository as a whole (README, Docker files).
From December 2026 on, every commit with AI-assisted changes has an `Assisted-by:` trailer that names the tool and
the models. The authors reviewed and tested these changes, made the design decisions and answer for them.

Last reviewed: December 2026.

## License
This code is released under the GNU General Public License, version 3 or (at your option) any later version
(GPL-3.0-or-later), a license approved by the
[Open Source Initiative](https://opensource.org/licenses). See the [LICENCE](./LICENCE) file for details.
