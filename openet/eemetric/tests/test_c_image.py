import datetime
import logging
import pprint

import ee
import pytest

import eeflux.eeflux as eeflux
import eeflux.openet_utils as utils
# TODO: import utils from openet.core
# import openet.core.utils as utils


# @pytest.mark.parametrize(
#     'image_id',
#     [
#         # 'LANDSAT/LC08/C01/T1_RT_SR/LC08_044033_20170716',
#         'LANDSAT/LC08/C01/T1_SR/LC08_044033_20170716',
#         # 'LANDSAT/LE07/C01/T1_RT_SR/LE07_044033_20170708',
#         'LANDSAT/LE07/C01/T1_SR/LE07_044033_20170708',
#         'LANDSAT/LT05/C01/T1_SR/LT05_044033_20110716',
#         # 'LANDSAT/LT04/C01/T1_SR/LT04_044033_19830812',
#     ]
# )
# def test_Image_from_landsat_c1_sr_landsat_image(image_id):
#     """Test instantiating the class from a real Landsat images"""
#     output = utils.getinfo(eeflux.EEFlux.from_landsat_c1_sr(ee.Image(image_id)).ndvi)
#     assert output
#     # assert output['properties']['system:index'] == image_id.split('/')[-1]


@pytest.mark.parametrize(
    'image_id',
    [
        'LANDSAT/LC08/C02/T1_L2/LC08_044033_20170716',
        'LANDSAT/LE07/C02/T1_L2/LE07_044033_20170708',
        # 'LANDSAT/LT05/C02/T1_L2/LT05_044033_20110716',
        # 'LANDSAT/LT04/C02/T1_L2/LT04_044033_19830812',
    ]
)
def test_Image_from_landsat_c2_sr_landsat_image(image_id):
    """Test instantiating the class from a real Landsat images"""
    output = utils.getinfo(eeflux.EEFlux.from_landsat_c2_sr(ee.Image(image_id)).ndvi)
    assert output
    # assert output['properties']['system:index'] == image_id.split('/')[-1]


@pytest.mark.parametrize(
    'image_id',
    [
        # 'LANDSAT/LC08/C01/T1_SR/LC08_044033_20170716',
        'LANDSAT/LC08/C02/T1_L2/LC08_044033_20170716',
    ]
)
def test_Image_from_image_id(image_id):
    """Test instantiating the class using the from_image_id method"""
    output = utils.getinfo(eeflux.EEFlux.from_image_id(image_id).ndvi)
    assert output
    # CGM - Why do the images not have any properties?
    # assert output['properties']['system:index'] == image_id.split('/')[-1]
    # assert output['properties']['image_id'] == image_id


# def test_Image_from_method_kwargs():
#     """Test that the init parameters can be passed through the helper methods"""
#     assert eeflux.Image.from_landsat_c1_sr(
#         'LANDSAT/LC08/C01/T1_SR/LC08_042035_20150713',
#         ea_source='FOO').ea_source == 'FOO'

