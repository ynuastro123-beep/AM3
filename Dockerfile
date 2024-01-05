#########################################
# AM3 DOCKERFILE
#########################################
#
# This file contains Docker instructions to create an image with all the dependencies 
# necessary to run AM3 using Python3. It installs the necessary software, compiles the AM3
# shared library, and sets up the Python environment. Once you run a Docker container based 
# on that image (see instructions below), AM3 can be imported into Python with `import am3`.
#
#########################################
####### USAGE
#########################################
#
# 1) Install and initialize Docker. It should run in the background throughout the process.
#
# 2 Open a terminal window, navigate to the AM3 home directory where this Dockerfile is 
# located and type
#
# $ docker build -t am3img:1.0 . --build-arg TARGET_ARCH=<your_local_architecture>
#
# where you replace <your_local_archtecture> with ubuntu (for Linux and Apple Intel chips) or
# arm64v8/ubuntu (for Apple M1 and M2 chips).
#
# 3) You can now use this image to run an bash shell session in a new Docker container: 
#
# $ docker run --name am3 -it am3img:1.0 /bin/bash
#
# This container can now be used to run AM3 Pyhton scripts.
#
# Alternatively, you can also run a Jupyter session in a new Docker container:
#  
# $ docker build -t am3img:1.0 . &&  docker run -it -p 8888:8888 --name am3 am3img:1.0 jupyter lab --ip 0.0.0.0 --port 8888 --no-browser --allow-root --certfile=docker_jupytercert.pem --keyfile=docker_jupyterkey.key
#
# To access the Jupyter session, copy the address displayed in the terminal, including the respective token, 
# and then # paste it into your web browser. 
#
# Inside a Docker container, you can directly import AM3 as a python module with`import am3`. 
# See exaples/examples_in_python.
#
# Don't forget to copy your results from the container back into your local machine:
#
# $ docker cp am3:/analysis/myresults.ipynb /path/in/local/machine/
#
# For both the Docker image and a Docker container, please account for ~2 GB of disk space. 
#########################################

# Use the build argument to choose the appropriate base image
ARG TARGET_ARCH=ubuntu
FROM ${TARGET_ARCH}:22.04

RUN ln -sf /usr/share/zoneinfo/Europe/Berlin /etc/localtime
RUN echo “Europe/Berlin” > /etc/timezone

# Install the dependencies
RUN apt-get update && \
    apt-get install -y software-properties-common && \
    add-apt-repository ppa:deadsnakes/ppa && \
    apt-get update && \
    apt-get install -y python3.10 python3.10-dev python3.10-distutils && \
    apt-get install -y git make g++ gcc libgsl27 libgsl-dev curl python3-tk procps && \
    rm -rf /var/lib/apt/lists/* && \
    curl https://bootstrap.pypa.io/get-pip.py -o get-pip.py && \
    python3.10 get-pip.py && \
    rm get-pip.py && \
    python3.10 -m pip install --upgrade pip && \
    pip install --upgrade pip==21.0 && \
    pip install markupsafe==2.0.1 && \
    pip install astropy && \
    pip install pybind11 && \
    pip install numpy && \
    pip install matplotlib && \
    pip install scipy && \
    pip install jupyter && \
    pip install jupyterlab && \
    pip install seaborn && \
    pip install dill && \
    git clone https://github.com/me-manu/ebltable.git && \
    echo 'alias python="python3.10"' >> ~/.bashrc


# Copy AM3 repository into Docker container
RUN mkdir AM3/
COPY . /AM3

# Copy Certificates for jupyter notebook
COPY ./docker_jupytercert.pem /
COPY ./docker_jupyterkey.key  /

RUN mv ebltable/ebltable AM3/ && \
    rm -r ebltable
    
### Change path for pybond11 (temporal)
RUN sed -i "s@^PYTHONROOT.*@PYTHONROOT = /usr/include/python3.10@g" AM3/Makefile && \
    sed -i "s@^PATH_TO_PYTHONLIB.*@PATH_TO_PYTHONLIB = /usr/lib@g" AM3/Makefile && \
    sed -i 's/shell python/shell python3.10/g' AM3/Makefile && \
    sed -i 's/shell python-config/shell python3.10-config/g' AM3/Makefile && \
    sed -i "s@^PYBINDROOT.*@PYBINDROOT = /usr/local/lib/python3.10/dist-packages/pybind11/@g" AM3/Makefile

### Compile AM3 shared library
WORKDIR /AM3
RUN make clean; make lib
# Add the location of the AM3 library so it can be imported using `import am3`
ENV PYTHONPATH /AM3/libpython


### Settings for AM3 GUI usage
RUN export MPLCONFIGDIR=$(mktemp -d)
RUN mkdir ./output/

### Create work directory /analysis at root level like /AM3
WORKDIR /
RUN mkdir /analysis/ 

### Run bash by default
CMD ["/bin/bash"]
