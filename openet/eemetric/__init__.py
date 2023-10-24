# -*- coding: utf-8 -*-
"""
Created on Wed Jul 29 15:37:17 2015

:authors: Doruk Ozturk, Philip Blankenau
"""

# try:
#     from importlib import metadata
# except ImportError:  # for Python<3.8
#     import importlib_metadata as metadata

# from .image import Image
from .eeflux import EEFlux as Image
from .collection import Collection
from . import interpolate

MODEL_NAME = 'EEMETRIC'

# __version__ = metadata.version(__package__ or __name__)