# How I added AM³ to conda-forge

Conda-forge has a repository called `staged-recipies` [here](https://github.com/conda-forge/staged-recipes). I made my own fork and added a [new branch](https://github.com/maklinger/staged-recipes/tree/am3) in there called `am3`. 

In that branch I went to the recipes folder, added a folder in there for the new project called `am3`. In this folder I added a `meta.yaml` file - no extra `build.sh` (for linux) was needed because of scikit build is being used to compile (and no windows script so far because I skipped windows builds completely).

The `meta.yaml` is the core of the conda-forge package (the most [recent version](https://github.com/conda-forge/am3-feedstock/blob/main/recipe/meta.yaml) is in the feedstock repo, here I added comments):


```yaml
# those are "jinja variables" filled in below in the yaml file
{% set name = "am3" %}
{% set version = "1.1.0" %}

# default package section with name and version
package:
  name: {{ name|lower }}
  version: {{ version }}

# here we define where to pull am3 (from gitlab) 
# conda-forge requires a tarball with a checksum for safety reasons
# see below for command to get this sum 
source:
  url: https://gitlab.desy.de/am3/{{ name }}/-/archive/v{{ version }}/{{ name }}-v{{ version }}.tar.gz
  sha256: 92afb78f9c9aeeadfa373ce9f507e3a16939d3c70fa38ddcd901467df589cbe5
# for debugging I also used this:
#   git_url: https://gitlab.desy.de/am3/am3.git
#   git_rev: master  # or a tag like v1.1.0

build:
  # skips windows builds (only activated by the [win] 'comment')
  skip: true  # [win]
  # the build number needs to be 0 when the version did not change, if you retrigger the conda smithy rerendering without changing the version you need to increase the build nr
  number: 0
  # runs pip to use scikit biuld to run cmake to run make to compile the code
  script: "{{ PYTHON }} -m pip install . --no-deps -vv"

requirements:
  build: # here go the tools needed to compile the code
    # auto-selects the compiler/stdlibs depending on the platform
    - {{ compiler('cxx') }}
    - {{ stdlib('c') }}
    - cmake
    - make
    # I added theses lines to support osx-arm64 as well (not just osx)
    - python                                 # [build_platform != target_platform]
    - cross-python_{{ target_platform }}     # [build_platform != target_platform]
    - numpy                                  # [build_platform != target_platform]
    - pybind11                               # [build_platform != target_platform]
  host: # here go the dependencies needed for includes etc
    - python
    - pip
    - pybind11
    - eigen
    - gsl
    # osx needs a different omp library than linux
    - libopenblas   # [linux]
    - libgomp       # [linux]
    - llvm-openmp   # [osx]
    - numpy
    - scikit-build-core
  run: # here goes what the user needs to run it
    - python

test:
  imports: # this just runs a simple "import am3" test
    - am3
  # another recommended test, running some pip checks
  requires:
    - pip
  commands:
    - pip check

# this is for the meta information
about:
  home: https://gitlab.desy.de/am3/am3
  summary: 'Astrophysical Multi-Messenger Modeling (AM³) Software'
  description: |
    AM³ is a software package for simulating lepto-hadronic interactions in astrophysical environments. 
    It solves the time-dependent partial differential equations for the energy spectra of electrons, 
    positrons, protons, neutrons, photons, neutrinos as well as charged secondaries (pions and muons), 
    immersed in an isotropic magnetic field. Crucially, it accounts for the fact that photons and 
    charged secondaries emitted in electromagnetic and hadronic interactions feed back into the 
    interaction rates in a time-dependent manner, therefore grasping non-linear effects including 
    electromagnetic cascades.
  license: BSD-3-Clause
  license_family: BSD
  license_file: LICENSE
  doc_url: https://am3.readthedocs.io/en/latest/
  dev_url: https://gitlab.desy.de/am3/am3

# I added Xavier here, he had to comment in the PR for this to be accepted
extra:
  recipe-maintainers:
    - maklinger
    - xrod

```

To get the checksum, I used (e.g. for version 1.1.0):
```shell
curl -sL https://gitlab.desy.de/am3/am3/-/archive/v1.1.0/am3-v1.1.0.tar.gz  | openssl sha256 
```

Then I made [a pull request](https://github.com/conda-forge/staged-recipes/pull/30008), which comes with a template of things to do and and automatic CI pipeline doing linting checks and testing the build on a azure pipeline. I tried here many different things in the `meta.yaml`, until it compiled in all target systems (any commit to the am3 branch on my fork triggered rerunning the pipeline).

After this was running fine, I triggered a human to merge the PR, which took about 3 days. They then created a new [feedstock repository](https://github.com/conda-forge/am3-feedstock/tree/main) for AM³ and added us to the [am3 conda-forge team](https://github.com/orgs/conda-forge/teams/am3) as maintainers.


The logic of the feedstock repo is the following: There is the `recipe/meta.yaml` file and the `conda-forge.yml` file, and those two are the only one we can change. Then we trigger the conda smithy bot to rerender the files that the CI pipeline uses, and then the CI pipeline is rebuilding and publishing with every commit.

I made one change to this to generate in addition to `osx-64` also `osx-arm64` support for the M1/2/3 chips. For this I forked the `am3-feedstock` repo and changed 2 things, following [this rather old blogpost's](https://conda-forge.org/blog/2020/10/29/macos-arm64/#how-to-add-a-osx-arm64-build-to-a-feedstock) manual instructions. First, I added explicitly which platforms should be build:
```yaml
build_platform:
    linux_64: linux_64
    osx_64: osx_64
    osx_arm64: osx_64
test: native_and_emulated
```
For more info on the keywords, [this](https://conda-forge.org/docs/maintainer/conda_forge_yml/) was helpful. 

Secondly, I changed the meta yaml file to include the fields with the marker `[build_platform != target_platform]`, triggered by the above `osx_arm64: osx_64`.

Then I had to trigger conda smithy to rerender it. This is possible either online, see [here](https://conda-forge.org/docs/maintainer/updating_pkgs/#rerendering-feedstocks) or locally. I did it locally by making a conda environment installing the `conda-smithy` package, pulling the `am3-feedstock` repo, and running in the root directory `conda smithy rerender`. When adding ` -c auto`, it automatically commits the changes. Then I pushed and that triggered the rebuild and it took a few minutes (I took a lunch break) for it to be online available.

You might get an error that conda-smithy needs to be updated (e.g. `micromamba update conda-smithy`).

