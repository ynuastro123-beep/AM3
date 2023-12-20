# Running with Docker

Alternatively, the code may be run through a Graphical User Interface (GUI) which makes use of docker to provide a platform-independent access.

## Prerequisites

Before beginning, ensure you have the following installed:
- **Docker**: [Get Docker](https://www.docker.com/get-started)
- **Python 3.x**: Check if Python 3.x is installed.
- **Python Libraries**: Install `matplotlib`, `numpy`, `astropy`, `seaborn` via pip.
- **PyGObject**: [PyGObject Guide](https://pygobject.readthedocs.io/en/latest/getting_started.html)
- **LaTeX**: Ensure basic LaTeX packages are installed.

## Setup and Execution

### Docker on Linux

1. **Prepare the AM$^3$ Directory**:
   Move `AM3_ex_blazars.py`, `Docker_GUI`, `GUI_AM3.py`, `logo.png` to the AM$^3$ base directory.

2. **Docker Configuration**:
   - **Grant Docker Sudo Rights**:
     ```bash
     sudo usermod -aG docker <username>
     ```
   - **Start Docker** (if necessary):
     ```bash
     systemctl start docker
     ```
   - **Pull Ubuntu Image**:
     ```bash
     docker pull ubuntu:22.04
     ```

3. **Build and Run Docker Image**:
   - Build:
     ```bash
     docker build -f Docker_GUI -t am3_gui .
     ```
   - Run:
     ```bash
     docker run -d --rm --name am3_gui am3_gui tail -f /dev/null
     ```

4. **Launch the GUI**:
   ```bash
   python3 GUI_AM3.py
    ```

## Docker on Mac

1. **Prepare the AM$^3$ Directory**:
   Move `AM3_ex_blazars.py`, `Docker_GUI`, `GUI_AM3.py`, `logo.png` to the AM$^3$ base directory.
   
2. **Docker Configuration**:
   - **Grant Docker Sudo Rights**:
     ```bash
     sudo usermod -aG docker <username>
     ```
   - **Start the Docker App** 
        
   - **Pull Ubuntu Image**:
     For Mac Intel chip:
     ```bash
     docker pull ubuntu:22.04
     ```
     For Mac M1/2/3 systems:
     ```bash
     docker pull arm64v8/ubuntu:22.04
     ```
3. **Build and Run Docker Image**:
   - Build:
     ```bash
     docker build -f Docker_GUI -t am3_gui .
     ```
   - Run:
     ```bash
     docker run -d --rm --name am3_gui am3_gui tail -f /dev/null
     ```

4. **Launch the GUI**:
   ```bash
   python3 GUI_AM3.py
    ```

## The GUI

The GUI leverages a detailed AGN example with an external photon field. It operates with all speed-optimizing options enabled, evolving the system over XX dynamical timescales to reach a steady state.

### Parameters and Running

To execute the code, click on `Launch Shell Script`. The GUI allows adjustment of the following parameters using sliders:

#### Source Parameters
- $R_{\rm blob}^{'}$: Radius of the emitting spherical blob. Slider for $\log_{\rm 10}(R_{\rm blob}^{'}/\rm{cm})$.
- $B\'$: Comoving magnetic field strength. Slider for $\log_{\rm 10}(B^{'}/\rm{G})$.
- $\Gamma$: Bulk Lorentz factor of the blob.
- $R_{\rm diss}$: Dissipation radius. Slider for $\log_{\rm 10}(R_{\rm diss}/\rm{cm})$.
- $z$: Redshift of the source.

#### Electron Parameters
- $\gamma_{\rm e, min}^{'}$: Minimal Lorentz factor of the electrons. Slider for $\log_{\rm 10}(\gamma_{\rm e, min}^{'})$.
- $\gamma_{\rm e, max}^{'}$: Maximal Lorentz factor of the electrons. Slider for $\log_{\rm 10}(\gamma_{\rm e, max}^{'})$.
- $p_{\rm e}$: Powerlaw distribution index. 
- $L_{\rm e}^{'}$: Comoving luminosity in electrons. Slider for $\log_{\rm 10}(L_{\rm e}^{'}/\rm{erg}\cdot \rm{cm}^{-1})$.

#### Proton Parameters
- $\gamma_{\rm p, min}^{'}$: Minimal Lorentz factor of the protons. Slider for $\log_{\rm 10}(\gamma_{\rm p, min}^{'})$.
- $\gamma_{\rm p, max}^{'}$: Maximal Lorentz factor of the protons. Slider for $\log_{\rm 10}(\gamma_{\rm p, max}^{'})$.
- $p_{\rm p}$: Powerlaw distribution index. 
- $L_{\rm p}^{'}$: Comoving luminosity in protons. Slider for $\log_{\rm 10}(L_{\rm p}^{'}/\rm{erg}\cdot\rm{cm}^{-1})$.

#### External Fields Parameters
- $M_{\rm BH}$: Black hole mass. Slider for $\log_{\rm 10}(M_{\rm BH}/M_\odot)$. 
- $L_{\rm disk}$: Accretion disk luminosity. Slider for $\log_{\rm 10}(L_{\rm disk}/\rm{erg}\cdot\rm{cm}^{-1})$.
- $T_{\rm torus}$: Dust torus temperature. Slider for $\log_{\rm 10}(T_{\rm torus}/\rm{K})$.
- $R_{\rm BLR}$: Broad line region radius. Slider for $\log_{\rm 10}(R_{\rm BLR}/\rm{cm})$.
- $R_{\rm torus}$: Torus radius. Slider for $\log_{\rm 10}(R_{\rm torus}/\rm{cm})$.

Options to disable components:
- [ ] Turn off protons
- [ ] Turn off external fields

### Plotting

Running the code generates an `output` folder in the base directory containing:
- Observed spectral energy distribution files
- Comoving particle distributions
- Cooling timescales

These can be visualized in the GUI under:
- *SED*
- *Energy Densities*
- *Timescales*

The terminal panel (read-only mode) displays the evolution of various processes.

