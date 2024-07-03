.. AM3 test documentation documentation master file, created by
   sphinx-quickstart on Sat Sep 23 17:52:17 2023.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

*************************************************************************************
Welcome to the :math:`{\rm AM^3}`  (Astrophysical Multi-Messenger Modeling) Software!
*************************************************************************************

.. image:: ./media/logo.png
   :align: center
   :scale: 30%

|
|

:math:`{\rm AM^3}` is a software package for simulating lepto-hadronic interactions in astrophysical environments.
It solves the time-dependent partial differential equations for the energy spectra of electrons, positrons, protons, neutrons, photons, neutrinos as well as charged secondaries (pions and muons), immersed in an isotropic magnetic field. Crucially, it accounts for the fact that photons and charged secondaries emitted in electromagnetic and hadronic interactions feed back into the interaction rates in a time-dependent manner, therefore grasping non-linear effects including electromagnetic cascades. 

Among the state-of-the-art multi-messenger simulation tools  `[see Cerruti et al (2021)] <https://doi.org/10.22323/1.395.0979>`_
:math:`{\rm AM^3}`  is the most computationally efficient, making it possible to scan vast source parameter scans and fit the observational data. It has been deployed to explain multi-wavelength observations from blazars, gamma-ray bursts and tidal disruption events, for a full list of references using :math:`{\rm AM^3}` see :ref:`below <papers>`.



In this open-source release, we are making :math:`{\rm AM^3}`  available with all its current features. The solver consists of a C++ library that can be compiled and deployed directly. Alternatively, we provide Python users with an interface that allows you to compile a shared library exposing all of :math:`{\rm AM^3}` 's high-level functions to Python 3. This means you can run simulations with :math:`{\rm AM^3}`  in pure Python without any significant loss of efficiency.

If you use :math:`{\rm AM^3}`  for your project, please cite 
Klinger at el (2023) `[arXiv e-print 2312.13371] <https://arxiv.org/abs/2312.13371>`_


You want to contribute to :math:`{\rm AM^3}`  ? Great! You will need to register for a DESY gitlab account. For this, go to `gitlab.desy.de <https://gitlab.desy.de/>`_ and select 'sign in with Helmholtz AAI'. Most (international) universities/science centers should be in the list, alternatively you can also register with your google account (by selecting 'google' from the list).
Once your account is requested, send an email to `gitlab.service@desy.de <mailto:gitlab.service@desy.de>`_ , asking to enable your account (potentially specifying that you wish to contribute to :math:`{\rm AM^3}`  ). If you have issues with this or any other question, contact us through `contact-am3@desy.de <mailto:contact-am3@desy.de>`_.


.. _papers:

Articles based on :math:`{\rm AM^3}` by the time of the first release:
********************************************************

.. include:: list_of_papers.md
   :parser: myst_parser.sphinx_

.. toctree::
   :maxdepth: 2
   :hidden:

   installAM3.md
   examples/blazar_simple_example.ipynb
   code_overview.md
   processes_details.md
   simulation_walkthrough.md
   examples/blazar_detailed_example.ipynb
   examples/tde_example.md
   running_with_docker.md
   running_from_cpp.md

