# -*- coding: utf-8 -*-
"""
Created on Wed Jul 29 15:37:17 2015

:authors: Doruk Ozturk, Philip Blankenau
"""

# from importlib import metadata

# from .image import Image
from .eeflux import EEFlux as Image
from .collection import Collection
from . import interpolate

MODEL_NAME = 'EEMETRIC'

# __version__ = metadata.version(__package__ or __name__)