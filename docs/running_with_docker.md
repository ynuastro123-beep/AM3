(sec_run_with_docker)=
# Running with Docker

Alternatively, the code may be run through a Graphical User Interface (GUI) which makes use of docker to provide a platform-independent access.

## Prerequisites

- Docker
- Python 3.x
- matplotlib, numpy, astropy, seaborn (we suggest to install via pip)
- PyGObject: https://pygobject.readthedocs.io/en/latest/getting_started.html
- Latex with basic packages

## Docker on Linux

1. Move the following files to the AM3 base directory: `AM3.py`, `Dockerfile`, `GUI_AM3.py`, `docker_jupytercert.pem`, `docker_jupyterkey.key`, `logo.png`

2. Build and run the docker 

We recommend first giving sudo rights to docker, replace `<username>` with your user name on your local machine:
```bash
$ sudo usermod -aG docker <username>
```
Depending on your operating system, you may have to start docker. On Ubuntu and Debian it should start automatically, for others like Fedora run
```bash
$ systemctl start docker
```
Pull Ubuntu 22.04
```bash
$ docker pull ubuntu:22.04
```
Build the docker image with
```bash
$ docker build -t am3_gui .
```
and run it: 
```bash
$ docker run -d --rm --name am3_gui am3_gui tail -f /dev/null
```

3. Run the GUI! 
Now, finally you can run the GUI through
```bash
$ python3 GUI_AM3.py
```


## Docker on Mac

1. Move the following files to the AM3 base directory: `AM3.py`, `Dockerfile`, `GUI_AM3.py`, `docker_jupytercert.pem`, `docker_jupyterkey.key`, `logo.png`

2. Build and run the docker 

Turn on the Docker app and pull Ubuntu 22.04
```bash
$ docker pull arm64v8/ubuntu:22.04
```
Build the docker image with 
```bash
$ docker build -t am3_gui .
```
and run it: 
```bash
$ docker run -d --rm --name am3_gui am3_gui tail -f /dev/null
```

3. Run the GUI! 
Now, finally you can run the GUI through
```bash
$ python3 GUI_AM3.py
```

## The GUI

The GUI is based on the detailed AGN example with an external photon field. It is running with all speed optinizing options turned on and evolves the system for XX dynamical timescales (after which the system can be assumed to have reached a steady state). 

### Parameters and running

To run the code click on `Launch Shell Script`. The following parameters can be adjusted by using the sliders of the GUI: 
*Source parameters*
- $R_\mathrm{blob}$: The radius of the emitting spherical blob (with volume $4/3 \pi R_\mathrm{blob}^3$ and escape timescale $t_\mathrm{esc} = R_\mathrm{blob} /c$). The slider represents $log_{10}(R_\mathrm{blob}/cm)$.
- $B$: The comoving magnetic field. The slider represents $log_{10}(B/G)$.


*Electron parameters*

*Proton parameters*

*External fields parameters*


### Plotting

Running the code will generate a folder `output` in your base directory. Here, text files collecting the observed spectral energy distribution, the comoving particle distributions and the cooling timescales are collected. Those can be plotted in the GUI:

- *SED*
- *Energy Densities*
- *Timescales* 