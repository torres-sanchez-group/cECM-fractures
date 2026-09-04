# cECM Fractures

## Summary

This is a companion code for the article **_"Mechanical fracture of the extracellular matrix patterns the myocardial wall"_**

The main components presented here are:
 - **Mechanical Fracture Model**: It implements a finite element program to simulate the mechanical fracture of the cECM.
 - **Strain Analysis**: It contains the code used to analyze the strain in the myocardium during a heartbeat using the reconstructed shapes.
 - **Hyperelastic Ring Instabilities**: It implements the idealized annulus models used to characterize the compression, necking and fracture instabilities of a hyperelastic ring.
 - **embryo-geometries**: It contains the geometries of the embryonic hearts used in the simulations/analysis.

Most of the code included here is based on the hiperlife framework that can be found:
 - https://gitlab.com/hiperlife/hiperlife
 - https://zenodo.org/records/14927572


## Execution via Docker

The easiest way to run the code is by using the Docker image. Notice that for now, this option runs much slower than the native version but it can be executed in any OS supported by Docker, including GNU/Linux, Windows and MacOS.
This version can be run on any usual laptop or desktop.

To run the docker image you will need a working installation of Docker, one of the most commonly used is [Docker Desktop](https://www.docker.com/products/docker-desktop/).
Tested with Docker 29.4.0 but any currently supported version is expected to work.
Once you have that, you can download the docker image by running the following command: 
```
docker login registry.git.embl.org -u ext-cecmfractures2025-reviewers -p glpat-NjUezy4f0cwR7oDBrNlHWW86MQp1OjJ0agk.01.0z18j9vb9
docker pull registry.git.embl.org/grp-torres-sanchez/cecm-fractures
```
Notice that the -p option is not the user account password, but an access token.
The image is 4.4GB. Nothing else needs to be installed or compiled.

This pulls the `latest` image. The version used in the paper is `submission-v3`, which can be
pulled explicitly by appending the tag to the image name
(`registry.git.embl.org/grp-torres-sanchez/cecm-fractures:submission-v3`).

### Running the Mechanical Fracture Model
The mechanical fracture model can be run by running any of the following command:
```
docker run -v $(pwd):/home/hl-user/output registry.git.embl.org/grp-torres-sanchez/cecm-fractures run fractures 30hpf
docker run -v $(pwd):/home/hl-user/output registry.git.embl.org/grp-torres-sanchez/cecm-fractures run fractures 36hpf
docker run -v $(pwd):/home/hl-user/output registry.git.embl.org/grp-torres-sanchez/cecm-fractures run fractures 42hpf
docker run -v $(pwd):/home/hl-user/output registry.git.embl.org/grp-torres-sanchez/cecm-fractures run fractures 48hpf
docker run -v $(pwd):/home/hl-user/output registry.git.embl.org/grp-torres-sanchez/cecm-fractures run fractures amhc
docker run -v $(pwd):/home/hl-user/output registry.git.embl.org/grp-torres-sanchez/cecm-fractures run fractures tbx5a
```
each of them runs the mechanical fracture model for a different stage/mutants for the embryo shown in the main text of the paper.
The other repetitions of the stages/mutants used in the supplementary material can be also run by adding the embryo tag.
The possible values are E0,E1,E2,E3,E4. For example:
```
docker run -v $(pwd):/home/hl-user/output registry.git.embl.org/grp-torres-sanchez/cecm-fractures run fractures 48hpf E3
```

The simulation may take several hours to finish, depending on the stage/mutant and the computer specifications.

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
docker run -v $(pwd):/home/hl-user/output registry.git.embl.org/grp-torres-sanchez/cecm-fractures run fractures 48hpf --deltaT=1e-4
docker run registry.git.embl.org/grp-torres-sanchez/cecm-fractures run fractures 48hpf --help
```

If the execution complains about the number of slots available in the system, you can add the
option `-e CECM_NP=N` to run with a specific number of cores:
```
docker run --rm -e CECM_NP=4 -v "${PWD}:/home/hl-user/output" registry.git.embl.org/grp-torres-sanchez/cecm-fractures run fractures 48hpf
```

### Running the Strain Analysis

The strain analysis can be run by any of the following command:
```
docker run -v $(pwd):/home/hl-user/output registry.git.embl.org/grp-torres-sanchez/cecm-fractures run strain 30hpf
docker run -v $(pwd):/home/hl-user/output registry.git.embl.org/grp-torres-sanchez/cecm-fractures run strain 36hpf
docker run -v $(pwd):/home/hl-user/output registry.git.embl.org/grp-torres-sanchez/cecm-fractures run strain 42hpf
docker run -v $(pwd):/home/hl-user/output registry.git.embl.org/grp-torres-sanchez/cecm-fractures run strain 48hpf
docker run -v $(pwd):/home/hl-user/output registry.git.embl.org/grp-torres-sanchez/cecm-fractures run strain amhc
docker run -v $(pwd):/home/hl-user/output registry.git.embl.org/grp-torres-sanchez/cecm-fractures run strain tbx5a
```
each of them runs the strain analysis for a different stage/mutants.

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
docker run registry.git.embl.org/grp-torres-sanchez/cecm-fractures run strain 48hpf --help
```

### Running the Ring Instability Models

These are idealized annulus simulations that build their own mesh, so they are independent of the
embryo geometries and take no stage/mutant argument. The case selects which instability to simulate:
```
docker run -v $(pwd):/home/hl-user/output registry.git.embl.org/grp-torres-sanchez/cecm-fractures run ring compression
docker run -v $(pwd):/home/hl-user/output registry.git.embl.org/grp-torres-sanchez/cecm-fractures run ring necking
docker run -v $(pwd):/home/hl-user/output registry.git.embl.org/grp-torres-sanchez/cecm-fractures run ring fracture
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
docker run -v $(pwd):/home/hl-user/output registry.git.embl.org/grp-torres-sanchez/cecm-fractures run ring necking --materialModel=Ogden --thickness=0.35
```
To list every parameter with its default value, append `--help` to any case:
```
docker run registry.git.embl.org/grp-torres-sanchez/cecm-fractures run ring necking --help
```
The model itself is described in [HyperelasticRingInstabilities/docs/modelling.md](HyperelasticRingInstabilities/docs/modelling.md).

## Minimal demo

The commands above reproduce the simulations of the paper and take several hours each. To verify that
the installation works without waiting for a full run, the demo below solves the ring fracture model
on a coarser mesh and for a shorter simulated time. It is meant as a smoke test, not as a scientific
result: the mesh is too coarse for the values to be quantitatively meaningful.

### Demo data

No data needs to be downloaded, and no geometry file is required: the ring model generates its own
annulus mesh.

### Running the demo

```
docker run -v $(pwd):/home/hl-user/output registry.git.embl.org/grp-torres-sanchez/cecm-fractures run ring fracture --meshH=0.025 --maxTime=0.15 --outEvery=5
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
First you will need to download and compile the [hiperlife](https://gitlab.com/hiperlife/hiperlife) library, branch `release-5.0.0-beta-2`.
Also you will need to have a working version of MPI installed, for example [OpenMPI](https://www.open-mpi.org/), and [CMake](https://cmake.org/).
Be aware that this is only available for GNU/Linux and MacOS systems. The application itself takes only few minutes to compile but hiperlife may take half hour or more to compile.
This application imposes no requirement of its own on the compiler, MPI or CMake versions: it works
with whichever versions hiperlife `release-5.0.0-beta-2` works with, and its documentation is the
reference for them. It has been compiled and run on both GNU/Linux and MacOS.

The files under `embryo-geometries` are stored with [Git LFS](https://git-lfs.com/), so `git-lfs`
must be installed *before* cloning, otherwise the geometries are checked out as small text pointers
and the simulations will fail to read them. If the repository was already cloned without it, running
`git lfs pull` inside the working copy retrieves the actual files. This does not apply to the Docker
image, which already contains the geometries.

```bash  
git lfs install
git clone https://git.embl.org/grp-torres-sanchez/cECM-fractures.git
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
To use these tools you will need `python` and the packages: `numpy, matplotlib, vedo, opencv`. 

Then, you can execute the following command:
```
python cECMPlotter.py <plot|screenshot|video> <fractures|strain> case
```

use plot to visualize a 3D interactive plot, screenshot to save a screenshot of the plot, and video to save a full video of the plot.
`case` is the stage/mutant together with the embryo tag, i.e. the part of the output folder name that
follows `fractures_` or `strain_`, so for the folder `fractures_30hpf_E0` the case is `30hpf_E0`.
These scripts cover the mechanical fracture model and the strain analysis; the output of the ring
instability models is meant to be opened directly with Paraview.

## License
This code is released under the GNU General Public License v3.0 (GPLv3), a license approved by the
[Open Source Initiative](https://opensource.org/licenses). See the [LICENCE](./LICENCE) file for details.
