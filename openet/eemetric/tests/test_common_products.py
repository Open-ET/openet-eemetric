import ee
import pytest

import eeflux.eeflux as eeflux
import eeflux.common_products as common_products
import eeflux.openet_utils as utils
# TODO: import utils from openet.core
# import openet.core.utils as utils


@pytest.mark.parametrize(
    'nlcd_value, cdl_value, filtered_value, tall_crops_flag, grapes_mask',
    [
        [82,   1, 86, 0, 0],  # CDL Corn
        [82,  13, 86, 0, 0],  # CDL Pop or Orn Corn
        [82,  36, 82, 0, 0],  # CDL Alfalfa
        [82,  37, 82, 0, 0],  # CDL Other Hay/Non Alfalfa
        [82,  45, 86, 0, 0],  # CDL Sugracase
        [82,  56, 86, 0, 0],  # CDL Hops
        [82,  60, 82, 0, 0],  # CDL Switchgrass
        [82,  61, 82, 0, 0],  # CDL Fallow/Idle Cropland
        # [82,  63,  0, 0, 0],  # CDL Forest
        # [82,  64,  0, 0, 0],  # CDL Shrubland
        # [82,  65,  0, 0, 0],  # CDL Barren
        [82,  66, 82, 1, 0],  # CDL Cherries
        [82,  67, 82, 1, 0],  # CDL Peaches
        [82,  68, 82, 1, 0],  # CDL Apples
        [82,  69, 86, 1, 1],  # CDL Grapes
        [82,  70, 82, 1, 0],  # CDL Christmas Trees
        [82,  71, 82, 1, 0],  # CDL Other Tree Crops
        [82,  72, 82, 1, 0],  # CDL Citrus
        [82,  74, 82, 1, 0],  # CDL Pecans
        [82,  75, 82, 1, 0],  # CDL Almonds
        [82,  76, 82, 1, 0],  # CDL Walnuts
        [82,  77, 82, 1, 0],  # CDL Pears
        # [ 0,  81,  0, 0, 0],  # CDL Clouds/No Data
        # [82,  82,  0, 0, 0],  # CDL Developed
        [11,  83, 11, 0, 0],  # CDL Water
        [82,  87, 95, 0, 0],  # CDL Wetlands
        # [82,  88,  0, 0, 0],  # CDL Nonag/Undefined
        # [82,  92,  0, 0, 0],  # CDL Aquaculture
        [11, 111, 11, 0, 0],  # CDL Open Water
        [12, 112, 12, 0, 0],  # CDL Perennial Ice/Snow
        [21, 121, 21, 0, 0],  # CDL Developed
        [22, 122, 22, 0, 0],  # CDL Developed
        [23, 123, 23, 0, 0],  # CDL Developed
        [24, 124, 24, 0, 0],  # CDL Developed
        [31, 131, 31, 0, 0],  # CDL Barren
        [41, 141, 41, 0, 0],  # CDL Deciduous Forest
        [42, 142, 42, 0, 0],  # CDL Evergreen Forest
        [43, 143, 43, 0, 0],  # CDL Mixed Forest
        [52, 152, 52, 0, 0],  # CDL Shrubland
        [71, 176, 71, 0, 0],  # CDL Grassland/Pasture
        [90, 190, 90, 0, 0],  # CDL Woody Wetlands
        [95, 195, 95, 0, 0],  # CDL Herbacesous Wetlands
        [82, 204, 82, 1, 0],  # CDL Pistachios
        [82, 210, 82, 1, 0],  # CDL Prunes
        [82, 211, 82, 1, 0],  # CDL Olives
        [82, 212, 82, 1, 0],  # CDL Oranges
        [82, 217, 82, 1, 0],  # CDL Pomegranates
        [82, 218, 82, 1, 0],  # CDL Nectarines
        [82, 220, 82, 1, 0],  # CDL Plums
        [82, 223, 82, 1, 0],  # CDL Apricots
        # Other crop classes here
        [82, 254, 82, 0, 0],  # Dbl Crop Barley/Soybeans
    ]
)
def test_merge_nlcd_crop_type_layers_using_cdl(
        nlcd_value, cdl_value, filtered_value, tall_crops_flag, grapes_mask
):
    print(cdl_value, nlcd_value)
    landsat_image = ee.Image('LANDSAT/LC08/C02/T1_L2/LC08_037030_20220611')
    point = landsat_image.geometry().centroid()

    nlcd = ee.ImageCollection("USGS/NLCD_RELEASES/2019_REL/NLCD")

    time_stamp_filter = ee.Filter.maxDifference(727315200000, 'system:time_start', None, 'system:time_start')
    join = ee.Join.saveBest('closest_land_use', 'time_difference')
    img_with_nlcd = join.apply(ee.ImageCollection(landsat_image), nlcd, time_stamp_filter)
    us_land_use = ee.Image(ee.Image(img_with_nlcd.first()).get('closest_land_use')).select('landcover')

    crop_type_date = ee.Date(landsat_image.get('system:time_start'))
    crop_type_coll = ee.ImageCollection('projects/openet/crop_type/v2021a')\
        .filterBounds(landsat_image.geometry())\
        .filterDate(crop_type_date.advance(-1, 'year'), crop_type_date)
    # print(crop_type_coll.aggregate_array('system:index').getInfo())

    # Override the NLCD value with the test value
    us_land_use = ee.Image(
        us_land_use.multiply(0).add(nlcd_value)
        .copyProperties(us_land_use, ['system:index', 'system:time_start'])
    )

    # Override the CDL value with the test value
    def set_cdl_value(img):
        return (img.multiply(0).add(cdl_value)
                .copyProperties(img, ['system:index', 'system:time_start']))

    crop_type_coll = ee.ImageCollection(crop_type_coll.map(set_cdl_value))
    # print(crop_type_coll.aggregate_array('system:index').getInfo())

    # # DEADBEEF
    # print('\nCrop Type (CDL codes)')
    # # High ET polygon with CDL code 176 (Grassland/Pasture) to 71 (Grassland/herbaceous)
    # crop_type_date = ee.Date(landsat_image.get('system:time_start'))
    # print(crop_type_coll.filterDate(crop_type_date.advance(-1, 'year'), crop_type_date).mosaic()
    #       .rename('crop_type')
    #       .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01412, 42.84992), 30)
    #       .get('crop_type').getInfo())
    # # Low ET area with CDL code 37 (Other Hay/Non Alfalfa) to 82 (Cultivated crops)
    # # It probably should remap to 81 (Pasture/hay)
    # print(crop_type_coll.filterDate(crop_type_date.advance(-1, 'year'), crop_type_date).mosaic()
    #       .rename('crop_type')
    #       .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01086, 42.84766), 30)
    #       .get('crop_type').getInfo())

    filtered_img, tall_img, grapes_img = common_products.merge_nlcd_crop_type_layers(
        landsat_image, us_land_use, crop_type_coll
    )
    filtered_output = filtered_img.rename('nlcd').reduceRegion(ee.Reducer.first(), point, 30).get('nlcd').getInfo()
    assert filtered_output == filtered_value
    tall_crops_output = tall_img.rename('tall').reduceRegion(ee.Reducer.first(), point, 30).get('tall').getInfo()
    assert tall_crops_output == tall_crops_flag
    grapes_output = grapes_img.rename('grapes').reduceRegion(ee.Reducer.first(), point, 30).get('grapes').getInfo()
    assert grapes_output == grapes_mask

    # # DEADBEEF
    # print('\nLand Use (NLCD codes)')
    # # High ET polygon with CDL code 176 (Grassland/Pasture) to 71 (Grassland/herbaceous)
    # print(filtered.rename('nlcd')
    #       .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01412, 42.84992), 30)
    #       .get('nlcd').getInfo())
    # # Low ET area with CDL code 37 (Other Hay/Non Alfalfa) to 82 (Cultivated crops)
    # # It probably should remap to 81 (Pasture/hay)
    # print(filtered.rename('nlcd')
    #       .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01086, 42.84766), 30)
    #       .get('nlcd').getInfo())


# def test_calculate_land_use_usa():
#     output = calculate_land_use_usa(landsat_image, crop_type_coll)
