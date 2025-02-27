# cECM Fractures

## Summary

This is a companion code for the article "**_Mechanical fracturing of the extracellular matrix patterns the vertebrate heart"_**

The main components presented here are:
 - **Mechanical Fracture Model**: It implements a finite element program to simulate the mechanical fracture of the cECM.
 - **Strain Analysis**: It contains the code used to analyze the strain in the myocardium during a heartbeat using the reconstructed shapes.
 - **embryo-geometries**: It contains the geometries of the embryonic hearts used in the simulations/analysis.

Most of the code included here is based on the hiperlife framework that can be found:
 - https://gitlab.com/hiperlife/hiperlife
 - https://zenodo.org/records/14927572


## Execution via Docker

The easiest way to run the code is by using the Docker image. Notice that for now, this option runs much slower than the native version but it can be executed in any OS.

To run the docker image you will need a working installation of Docker, one of the most commonly used is [Docker Desktop](https://www.docker.com/products/docker-desktop/).
Once you have that, you can download the docker image by running the following command: 
```
docker login registry.git.embl.de -u user -p password
docker pull registry.git.embl.de/grp-torres-sanchez/cecm-fractures:submission
```
where user and password are the credentials to access the this repository.

### Running the Mechanical Fracture Model
You can run the mechanical fracture model by running any of the following command:
```
docker run -v $(pwd):/home/hl-user/output registry.git.embl.de/grp-torres-sanchez/cecm-fractures:submission run fracture 30hpf
docker run -v $(pwd):/home/hl-user/output registry.git.embl.de/grp-torres-sanchez/cecm-fractures:submission run fracture 36hpf
docker run -v $(pwd):/home/hl-user/output registry.git.embl.de/grp-torres-sanchez/cecm-fractures:submission run fracture 42hpf
docker run -v $(pwd):/home/hl-user/output registry.git.embl.de/grp-torres-sanchez/cecm-fractures:submission run fracture 48hpf
docker run -v $(pwd):/home/hl-user/output registry.git.embl.de/grp-torres-sanchez/cecm-fractures:submission run fracture amhc
docker run -v $(pwd):/home/hl-user/output registry.git.embl.de/grp-torres-sanchez/cecm-fractures:submission run fracture tbx5a
```
each of them runs the mechanical fracture model for a different stage/mutants. 
The output will be saved in the current directory, on a folder indicated the specific stage/mutant.

### Running the Strain Analysis

The strain analysis can be run by any of the following command:
```
docker run -v $(pwd):/home/hl-user/output registry.git.embl.de/grp-torres-sanchez/cecm-fractures:submission run strain 30hpf
docker run -v $(pwd):/home/hl-user/output registry.git.embl.de/grp-torres-sanchez/cecm-fractures:submission run strain 36hpf
docker run -v $(pwd):/home/hl-user/output registry.git.embl.de/grp-torres-sanchez/cecm-fractures:submission run strain 42hpf
docker run -v $(pwd):/home/hl-user/output registry.git.embl.de/grp-torres-sanchez/cecm-fractures:submission run strain 48hpf
docker run -v $(pwd):/home/hl-user/output registry.git.embl.de/grp-torres-sanchez/cecm-fractures:submission run strain amhc
docker run -v $(pwd):/home/hl-user/output registry.git.embl.de/grp-torres-sanchez/cecm-fractures:submission run strain tbx5a
```
each of them runs the strain analysis for a different stage/mutants.
The output will be saved in the current directory, on a folder indicated the specific stage/mutant.

## Manual compilation

If you want to run the code natively, you can compile it by following the instructions below.
First you will need to download and compile the [hiperlife](https://gitlab.com/hiperlife/hiperlife) library, branch `release-5.0.0-alpha`.

```bash  
git clone https://git.embl.de/grp-torres-sanchez/cECM-fractures.git
cd cECM-fractures
mkdir -p build
cd build
cmake -DHL_BASE_PATH=/path/to/hiperlife/install -DCMAKE_INSTALL_PREFIX=/path/where/installing ..
make install
```

This will produce two executables: 'hlMechanicalFractureModel' and 'hlStrainAnalysis'.
The mechanical fracture model can be run by executing the following command:
```bash
hlMechanicalFractureModel cf0.cfg
```
where `cf0.cfg` is the path to the configuration file.
You can find an example of a configuration file in the folder `config`.
A
lternatively, you can further customize the simulation by passing the parameters directly to the command line, for example:
```bash
hlMechanicalFractureModel cf0.cfg --key=value
```
you can find all the parameters running:
```bash
hlMechanicalFractureModel --help
```


The analysis strain model can be run by executing the following command:
```bash
hlStrainAnalysis --simprefix=simprefix --prefix=prefix
```
where `prefix` is the prefix of the output files and `simprefix` is the prefix of the files to analyze, for example `"embryo-geometries/30hpf/A/embryo_r4"`.

## Visualizing the Results

Results are generated in the form of VTM files, which can be directly visualized using [Paraview](https://www.paraview.org/download/).
In addition, in the folder `Scripts`, we include more powerful analysis and visualization tools that use [Vedo](https://vedo.embl.es/) library.
To use this tools you will need `python` and the packages: `numpy, matplotlib, vedo, opencv`. 

Then, you can execute the following command:
```
python cECMPlotter.py <plot|screenshot|video> <fractures|strain> case
```

use plot to visualize a 3D interactive plot, screenshot to save a screenshot of the plot, and video to save a full video of the plot.
