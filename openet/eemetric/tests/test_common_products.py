import pprint

import ee
import pytest

import openet.eemetric.common_products as common_products
import openet.eemetric.openet_utils as utils


@pytest.mark.parametrize(
    'cdl_value, nlcd_value, filtered_value',
    [
        # Note, setting NLCD to 99 when it is not needed for the remap
        # Check that common CDL crops are mapped to 82
        [2, 82, 82],   # Cotton
        [36, 82, 82],  # Alfalfa
        [43, 82, 82],  # Potatoes
        [66, 82, 82],  # Cherries
        [77, 82, 82],  # Pears
        [110, 82, 82],  # Checking limits of filtered ag conditionals
        [196, 82, 82],  # Checking limits of filtered ag conditionals
        [204, 82, 82],  # Pistachios
        [254, 82, 82],  # Dbl Crop Barley/Soybeans
        [255, 99, 82],  #

        # It doesn't seem like 63, 64, 65 are actually in CDL
        #   but it might be good to add conditionals for them
        # [63, 41, 43],  # Forest
        # [64, 52, 99],  # Shrubland
        # [65, 31, 31],  # Barren
        [82, 99, 22],  # Developed
        [83, 99, 11],  # Water
        [87, 99, 95],  # Wetlands

        # Overwrite CDL if NLCD is "developed"
        [2, 21, 21],
        [2, 22, 22],
        [2, 23, 23],
        [2, 24, 24],

        # Grassland/Pasture (CDL 176) mapping depends on NLCD
        # If NLCD is 71, then 176 should be mapped to 71, otherwise map to NLCD value
        [176, 71, 71],
        [176, 81, 81],
        [176, 82, 82],
        [176, 90, 90],
        [176, 95, 95],
        [37, 99, 82],  # Other Hay/Non Alfalfa
        [61, 99, 82],  # Fallow/Idle
        [62, 99, 82],  # Pasture/Grass

        # Herbaceous Wetlands (CDL 195) mapping when NLCD is 81 or 82
        # If NLCD is 81 or 82, then 195 should be mapped to NLCD, otherwise keep CDL value
        [195, 81, 81],
        [195, 82, 82],

        # Set crop data layer classes that should not be or can't be remapped to NLCD values to be replaced by NLCD
        [81, 99, 99],  # Clouds/No Data
        [88, 99, 99],  # Nonag/Undefinited
        [92, 99, 99],  # Aquaculture

        # As safety check, fill in missing values with NLCD that are outside range of NLCD class values
        # CGM - I'm not sure how to trigger/test this condition
        # [256 28, 28],

        # Assign grapes, corn, pop corn, sugar cane and hops as 86 for using adjusted LAI multiplier for zom calculation
        [1, 99, 86],
        [13, 99, 86],
        [45, 99, 86],
        [56, 99, 86],
        [69, 99, 86],

    ]
)
def test_merge_nlcd_crop_type_layers_filtered_value(cdl_value, nlcd_value, filtered_value):
    landsat_img = ee.Image('LANDSAT/LC08/C02/T1_L2/LC08_044033_20170716')
    properties = {'system:time_start': landsat_img.get('system:time_start')}
    mask_img = landsat_img.select([0]).multiply(0).set(properties)
    nlcd_img = mask_img.add(nlcd_value).rename('nlcd').set(properties)
    crop_type_coll = ee.ImageCollection([mask_img.add(cdl_value).rename('cropland').set(properties)])

    filtered, tall_crops_flag, grapes_mask = common_products.merge_nlcd_crop_type_layers(
        landsat_img, nlcd_img, crop_type_coll)

    output = utils.point_image_value(filtered, [-121.7, 38.9], scale=1)['cropland']
    # print(f'CDL: {cdl_value}  NLCD: {nlcd_value}  Output: {output}  Expected: {filtered_value}')
    assert output == filtered_value


@pytest.mark.parametrize(
    'cdl_value, nlcd_value, tall_crops_value',
    [
        [66, 0, 1],
        [67, 0, 1],
        [68, 0, 1],
        [69, 0, 1],
        [70, 0, 1],
        [71, 0, 1],
        [72, 0, 1],
        [74, 0, 1],
        [75, 0, 1],
        [76, 0, 1],
        [77, 0, 1],
        [78, 0, 1],
        [204, 0, 1],
        [210, 0, 1],
        [211, 0, 1],
        [212, 0, 1],
        [217, 0, 1],
        [218, 0, 1],
        [220, 0, 1],
        [223, 0, 1],
        # Not tall crops
        [65, 0, 0],
    ]
)
def test_merge_nlcd_crop_type_layers_tall_crops_flag(cdl_value, nlcd_value, tall_crops_value):
    landsat_img = ee.Image('LANDSAT/LC08/C02/T1_L2/LC08_044033_20170716')
    properties = {'system:time_start': landsat_img.get('system:time_start')}
    mask_img = landsat_img.select([0]).multiply(0).set(properties)
    nlcd_img = mask_img.add(nlcd_value).rename('nlcd').set(properties)
    crop_type_coll = ee.ImageCollection([mask_img.add(cdl_value).rename('cropland').set(properties)])

    filtered, tall_crops_flag, grapes_mask = common_products.merge_nlcd_crop_type_layers(
        landsat_img, nlcd_img, crop_type_coll)

    # The tall_crops_flag is being built as a constant image for some reason
    # output = utils.constant_image_value(tall_crops_flag)['constant']
    output = utils.point_image_value(tall_crops_flag, [-121.7, 38.9], scale=1)['tall_crops_flag']

    # print(f'CDL: {cdl_value}  NLCD: {nlcd_value}  Output: {output}  Expected: {tall_crops_value}')
    assert output == tall_crops_value


@pytest.mark.parametrize(
    'cdl_value, nlcd_value, grapes_value',
    [
        # Grapes mask is independent of NLCD
        [69, 0, 1],
        [69, 82, 1],
        [78, 0, 1],
        # All other CDL codes should be not grapes
        [2, 0, 0],
    ]
)
def test_merge_nlcd_crop_type_layers_grapes_mask(cdl_value, nlcd_value, grapes_value):
    landsat_img = ee.Image('LANDSAT/LC08/C02/T1_L2/LC08_044033_20170716')
    properties = {'system:time_start': landsat_img.get('system:time_start')}
    mask_img = landsat_img.select([0]).multiply(0)
    nlcd_img = mask_img.add(nlcd_value).rename('nlcd').set(properties)
    crop_type_coll = ee.ImageCollection([mask_img.add(cdl_value).rename('cropland').set(properties)])
    #pprint.pprint(crop_type_coll.getInfo())

    filtered, tall_crops_flag, grapes_mask = common_products.merge_nlcd_crop_type_layers(
        landsat_img, nlcd_img, crop_type_coll)

    # The grapes mask is being built as a constant image for some reason
    # output = utils.constant_image_value(grapes_mask)['constant']
    output = utils.point_image_value(grapes_mask, [-121.7, 38.9], scale=1)['grapes_mask']

    # print(f'CDL: {cdl_value}  NLCD: {nlcd_value}  Output: {output}  Expected: {grapes_value}')
    assert output == grapes_value

@pytest.mark.parametrize(
    'nlcd_value',
    [
        # Test a couple NLCD values
        0,
        82,
    ]
)
def test_crop_type_images_flag(nlcd_value):
    landsat_img = ee.Image('LANDSAT/LC08/C02/T1_L2/LC08_044033_20170716')
    properties = {'system:time_start': landsat_img.get('system:time_start')}
    mask_img = landsat_img.select([0]).multiply(0)
    nlcd_img = mask_img.add(nlcd_value).rename('nlcd').set(properties)
    # crop_type_coll = ee.ImageCollection([mask_img.add(cdl_value).rename('cropland').set(properties)])
    # Initialize crop_type_coll with a single crop type image
    crop_type_coll = ee.ImageCollection([ee.Image()])

    # Call the function
    filtered, tall_crops_flag, grapes_mask = common_products.merge_nlcd_crop_type_layers(
        landsat_img, nlcd_img, crop_type_coll)
    crop_type_images = filtered.get("crop_type_images").getInfo()

    output = utils.point_image_value(filtered, [-121.7, 38.9], scale=1)["nlcd"]

    # Check if the flag value is 1 (no crop type images are available) and that the nlcd value is used (not changed)
    assert crop_type_images == 1 and output == nlcd_value