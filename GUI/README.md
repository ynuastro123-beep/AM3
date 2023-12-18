## Table of Contents

- [Prerequisites](#prerequisites)
- [Installation](#installation)
- [Running the Code](#running-the-code)
- [Running the GUI](#running-the-gui)
- [GUI Panels](#gui-panels)

## Prerequisites

- Docker
- Python 3.x
- Pip

## Installation

You can install the code via Docker using different files based on your OS:

### Linux

```bash
$ sudo ./linux/install_linux.sh
```

### Mac (Intel)

```bash
$ sudo ./max_intel/install_mac.sh
```

### Mac (AMR - M1 / M2)

```bash
$ sudo ./mac_M1/install_mac_M1.sh
```

Make sure to use sudo and give rights to use these executables.

## Running the code

To run the code, pass the necessary arguments to the installation commands. For example on Linux:

```bash
$ ./linux/install_linux.sh {"rblob":1.1353978323297422e+17,"mag_field":0.06415447834482643,"egammamin":10123.240138480265,"egammabrk":114289.55833452176,"egammamax":96386851.30804296,"eindex":2.7136802204833144,"eindex_brk":3.8432916741992345,"elum":1.2310641714296872e+45,"T_disk":14118.202220469786,"L_disk":4.7696706916015916e+45,"T_torus":1318.7499214330671,"lorentz":22.26930822922059,"rdiss":3.634155889146787e+17,"z":1.23}
```

Replace the values in the JSON object with the desired parameters.

### Running the GUI

To run the GUI code, install the required libraries via pip :

```bash
$ pip install requirements_GUI.txt
```

Then, with sudo and giving full rights :

```bash
python3 GUI_AM3.py
```

The GUI has only been tested on Linux. 

### GUI Panels

The GUI has several panels:

- Parameters Input: Contains sliders for adjusting parameters, and a "Load from File" button to load a file with the same format as the passing argument seen before. Click "Launch Shell Script" to run AM3 with the selected parameters.

- Parameters: Displays the electron/proton distribution, external fields (if any), and geometry of the problem. Click "Generate Params" to update the display.

- Terminal: An embedded terminal that shows the progress of AM3 during its execution for a given set of parameters.

- Plot SED: Plots the last SED obtained. Hover over the curves to display the legend.
