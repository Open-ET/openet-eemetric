=================
OpenET - EEMETRIC
=================

**NOTICE: This code should not be distributed outside the OpenET developers' group.**

EEMETRIC is an implementations of the METRIC model developed at the University of Idaho (Richard Allen, Ricardo Trezza, Clarence Robison, Masahiro Tasumi, Jeppe Kjaersgaard, Wenguang Zhao, Ayse Kilic).

Installation
============

The OpenET EEMETRIC python module can be installed via pip:

.. code-block:: console

    pip install openet-eemetric

Dependencies
============

Modules needed to run the model:

 * `earthengine-api <https://github.com/google/earthengine-api>`__
 * `openet <https://github.com/Open-ET/openet-core>`__

OpenET Namespace Package
========================

Each OpenET model should be stored in the "openet" folder (namespace).  The benefit of the namespace package is that each ET model can be tracked in separate repositories but called as a "dot" submodule of the main openet module.

.. code-block:: console

    import openet.eemetric as eemetric

References
==========



EEMETRIC Team
=============

- Original Co-Developers: Baburao Kamble, Charles Morton and Doruk Ozturk
- Coding management and Evolution: University of Nebraska-Lincoln (Ayse Kilic, Peter ReVelle, Samuel Ortega-Salazar, Ian Ratcliffe, Phil Blankenau)
- Coding management: University of Idaho (Richard Allen, Peter ReVelle)
- Implementation Assistance: Desert Research Institute (Justin Huntington, Charles Morton)
- Google Earth Engine Developer Advocate: Tyler Erickson
