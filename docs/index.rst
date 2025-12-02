.. AM3 test documentation documentation master file, created by
   sphinx-quickstart on Sat Sep 23 17:52:17 2023.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

==========================================================================================
Welcome to the AM³ (Astrophysical Multi-Messenger Modeling) Software!
==========================================================================================

------------------------------------------------------------------------------------------
Overview
------------------------------------------------------------------------------------------

AM³ is a software package for simulating lepto-hadronic interactions in astrophysical environments.
It solves the time-dependent partial differential equations for the energy spectra of electrons, positrons, protons, neutrons, photons, neutrinos as well as charged secondaries (pions and muons), immersed in an isotropic magnetic field. Crucially, it accounts for the fact that photons and charged secondaries emitted in electromagnetic and hadronic interactions feed back into the interaction rates in a time-dependent manner, therefore grasping non-linear effects including electromagnetic cascades. 

AM³ is the most computationally efficient among the state-of-the-art multi-messenger simulation tools (see `Cerruti et al 2021 <https://doi.org/10.22323/1.395.0979>`_). This makes it possible to use AM³ to scan vast source parameter scans and fit the observational data. At the time of its first public release, AM³ has been `extensively used <#list-of-papers-based-on-am3>`_ in studies of blazars, gamma-ray bursts and tidal disruption events.

With this open-source release, we are making AM³ available with all its current features. The solver consists of a C++ library that can be compiled and deployed directly. Alternatively, we provide Python users with an interface that allows to compile a shared library exposing all the AM³ high-level functions to Python3. This means you can run simulations with AM³ in pure Python without any loss of efficiency.

------------------------------------------------------------------------------------------
Documentation
------------------------------------------------------------------------------------------

For a detailed user guide, visit the `AM³ Read the Docs webpage <https://am3.readthedocs.io/en/latest/>`_. 

------------------------------------------------------------------------------------------
Citing AM³
------------------------------------------------------------------------------------------

If you use AM³ in you project, please cite `Klinger et al., ApJS 275 4 (2024) <https://iopscience.iop.org/article/10.3847/1538-4365/ad725c>`_.


------------------------------------------------------------------------------------------
Collaborating
------------------------------------------------------------------------------------------

Do you want to contribute to AM³? Great! You just need to create a DESY GitLab account. Go to `gitlab.desy.de <https://gitlab.desy.de/>`_ and select 'sign in with Helmholtz AAI'. Most international science institutes should be on the list. Alternatively, you can register with your Google account (by selecting 'google' from the list).
Once your account is requested, send an email to `gitlab.service@desy.de <mailto:gitlab.service@desy.de>`_ and ask to enable your account, specifying that you wish to contribute to AM³. If you have issues with this or have any other question, contact us at `contact-am3@desy.de <mailto:contact-am3@desy.de>`_.


------------------------------------------------------------------------------------------
Installation
------------------------------------------------------------------------------------------

A detailed description of the installation procedure can be found under `Installation <https://am3.readthedocs.io/en/latest/install_am3.html>`_.

------------------------------------------------------------------------------------------
Usage
------------------------------------------------------------------------------------------

This documentation contains examples with complete simulation workflows, from setting up the simulation to plotting the results. The source Jupyter notebooks can be found in the AM³ repository, under `docs/examples <https://gitlab.desy.de/am3/am3/-/tree/master/docs/examples>`_.

------------------------------------------------------------------------------------------
Articles based on AM³ by the time of its first release:
------------------------------------------------------------------------------------------

^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
Blazars
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
 - `Gao et al., ApJ 843 (2017) <https://doi.org/10.3847/1538-4357/aa7754>`_
 - `Gao et al., Nature Astron. 3 (2019) <https://doi.org/10.1038/s41550-018-0610-1>`_
 - `Rodrigues et al., ApJ Lett. 874 (2019) <https://doi.org/10.3847/2041-8213/ab1267>`_
 - `Rodrigues et al., ApJ 912 (2021) <https://doi.org/10.3847/1538-4357/abe87b>`_
 - `Rodrigues et al., A&A 681 (2024) A119 <https://arxiv.org/abs/2307.13024>`_

^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
Gamma-ray bursts
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
 - `Rudolph et al., ApJL 944 (2023) <https://doi.org/10.3847/2041-8213/acb6d7>`_
 - `Rudolph et al., ApJ 950 (2023) <https://doi.org/10.3847/1538-4357/acc861>`_
 - `Rudolph et al., ApJ.Lett. 961 (2024) <https://arxiv.org/abs/2309.08667>`_
 - `Klinger et al., ApJ 977 (2024) <https://doi.org/10.3847/1538-4357/ad9392>`_

^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
Tidal disruption events
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
 - `Yuan et al., ApJ 956 (2023) <https://doi.org/10.3847/1538-4357/acf615>`_
 - `Yuan et al., ApJ 969 (2024) <https://doi.org/10.3847/1538-4357/ad50a9>`_
 - `Yuan et al., ApJ 972 (2024) <https://doi.org/10.3847/1538-4357/ad6c50>`_
 - `Yuan et al., arXiv: 2411.07925 (2024) <https://arxiv.org/abs/2411.07925>`_
 - `Li et al., arXiv: 2411.06440 (2024) <https://arxiv.org/abs/2411.06440>`_


.. image:: ./media/logo.png
   :align: center
   :scale: 30%

.. toctree::
   :maxdepth: 2
   :hidden:

   install_am3.md
   code_overview.md
   processes_details.md
   examples/blazar_simple_example.ipynb
   examples/blazar_detailed_example.ipynb
   examples/tde_example.ipynb
   running_with_docker.md
   running_from_cpp.md
   examples/external_terms.ipynb

