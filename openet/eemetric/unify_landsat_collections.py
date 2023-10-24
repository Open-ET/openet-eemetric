# -*- coding: utf-8 -*-
"""Module for unifying different Landsat versions.

:authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
"""

import ee

#  Landsat band names for the remapped landsat images
LANDSAT_BANDS = ['blue', 'green', 'red', 'nir', 'swir1', 'thermal', 'swir2']


def landsat_5_parameters(img):
    """ Adds necessary parameters for reflectance and
    albedo calculations and renames the bands for landsat 5

    :param img: Raw Landsat image to be processed
    :return: Unified landsat image
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    #  Parameters for Landsat 5
    esun = [1983, 1796, 1536, 1031, 220, 1, 83.44]
    c1 = [0.987, 2.319, 0.951, 0.375, 0.234, 1, 0.365]
    c2 = [-0.00071, -0.00016, -0.00033, -0.00048, -0.00101, 0, -0.00097]
    c3 = [0.000036, 0.000105, 0.00028, 0.005018, 0.004336, 0, 0.004296]
    c4 = [0.0880, 0.0437, 0.0875, 0.1355, 0.0560, 0, 0.0155]
    c5 = [0.0789, -1.2697, 0.1014, 0.6621, 0.7757, 1, 0.639]
    cb = [0.640, 0.310, 0.286, 0.189, 0.274, 0, -0.186]
    wb = [0.2545, 0.1486, 0.148, 0.31, 0.1025, 0, 0.0364]

    ADD = img.get('RADIANCE_ADD_BAND_6')
    MUL = img.get('RADIANCE_MULT_BAND_6')
    img = ee.Algorithms.Landsat.TOA(img).addBands(img.select('B6'))
    return img.select(['B1', 'B2', 'B3', 'B4', 'B5', 'B6_1', 'B7'], LANDSAT_BANDS)\
        .set({
            'ESUN': esun, 'c1': c1, 'c2': c2, 'c3': c3, 'c4': c4, 'c5': c5,
            'cb': cb, 'wb': wb, 'K1': 607.76, 'K2': 1260.56,
            'QCALMAX': 255, 'ADD': ADD, 'MUL': MUL
            })


def landsat_7_parameters(img):
    """ Adds necessary parameters for reflectance and
    albedo calculations and renames the bands for landsat 7

    :param img: Raw Landsat image to be processed
    :return: Unified landsat image
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    #  Parameters for Landsat 7
    esun = [1997, 1812, 1533, 1039, 230.8, 1, 84.90]
    c1 = [0.987, 2.319, 0.951, 0.375, 0.234, 1, 0.365]
    c2 = [-0.00071, -0.00016, -0.00033, -0.00048, -0.00101, 0, -0.00097]
    c3 = [0.000036, 0.000105, 0.00028, 0.005018, 0.004336, 0, 0.004296]
    c4 = [0.0880, 0.0437, 0.0875, 0.1355, 0.0560, 0, 0.0155]
    c5 = [0.0789, -1.2697, 0.1014, 0.6621, 0.7757, 1, 0.639]
    cb = [0.640, 0.310, 0.286, 0.189, 0.274, 0, -0.186]
    wb = [0.2545, 0.1486, 0.148, 0.31, 0.1025, 0, 0.0364]
    ADD = img.get('RADIANCE_ADD_BAND_6_VCID_1')
    MUL = img.get('RADIANCE_MULT_BAND_6_VCID_1')
    img = ee.Algorithms.Landsat.TOA(img).addBands(img.select('B6_VCID_1'))
    return img.select(['B1', 'B2', 'B3', 'B4', 'B5', 'B6_VCID_1_1', 'B7'], LANDSAT_BANDS)\
        .set({
            'ESUN': esun, 'c1': c1, 'c2': c2, 'c3': c3, 'c4': c4, 'c5': c5,
            'cb': cb, 'wb': wb, 'K1': 607.76, 'K2': 1260.56,
            'QCALMAX': 255, 'ADD': ADD, 'MUL': MUL
            })


def landsat_8_parameters(img):
    """ Adds necessary parameters for reflectance and
    albedo calculations and renames the bands for landsat 8

    :param img: Raw Landsat image to be processed
    :return: Unified landsat image
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    #  Parameters for Landsat 8
    esun = [1973.28, 1842.68, 1565.17, 963.6900000000001, 245, 1, 82.106]
    c1 = [0.987, 2.148, 0.942, 0.248, 0.260, 1, 0.315]
    c2 = [-0.000727, -0.000199, -0.000261, -0.000410, -0.001084, 0, -0.000975]
    c3 = [0.000037, 0.000058, 0.000406, 0.000563, 0.000675, 0, 0.004012]
    c4 = [
        0.08690000000000001, 0.0464, 0.09279999999999999,
        0.2256, 0.06320000000000001, 0, 0.0116
        ]
    c5 = [0.0788, -1.0962, 0.1125, 0.7991, 0.7549, 1, 0.6906]
    cb = [0.640, 0.310, 0.286, 0.189, 0.274, 0, -0.186]
    wb = [0.2545, 0.1486, 0.148, 0.31, 0.1025, 0, 0.0364]
    ADD = img.get('RADIANCE_ADD_BAND_10')
    MUL = img.get('RADIANCE_MULT_BAND_10')
    img = ee.Algorithms.Landsat.TOA(img).addBands(img.select('B10'))
    return img.select(['B2', 'B3', 'B4', 'B5', 'B6', 'B10_1', 'B7'], LANDSAT_BANDS)\
        .set({
            'ESUN': esun, 'c1': c1, 'c2': c2, 'c3': c3, 'c4': c4, 'c5': c5,
            'cb': cb, 'wb': wb, 'K1': img.get('K1_CONSTANT_BAND_10'),
            'K2': img.get('K2_CONSTANT_BAND_10'),
            'ADD': ADD, 'MUL': MUL, 'QCALMAX': 65535
            })


def get_user_image(first_date, second_date, point, image_id):
    """
    Creates a merged collection of Landsat images (Landsat 5,7 and 8).
    Filters them with image_id which yields a landsat image
    which has all the necessary parameters for reflectance and
    albedo computations.

    :param first_date: Start Date Interval
    :param second_date: End Date Interval
    :param point: Point to filter the collection
    :param image_id: Id of the image that the user selected
    :return: Landsat image to be processed
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    # Get the landsat 5 collection
    landsat_5 = ee.ImageCollection(ee.ImageCollection('LANDSAT/LT05/C01/T1'))

    landsat_7 = ee.ImageCollection(
        ee.ImageCollection('LANDSAT/LE07/C01/T1_RT')
        .merge(ee.ImageCollection('LANDSAT/LE07/C01/T2')))

    landsat_8 = ee.ImageCollection(
        ee.ImageCollection('LANDSAT/LC08/C01/T1_RT')
        .merge(ee.ImageCollection('LANDSAT/LC08/C01/T2')))

    #  Merge the collections
    big_collection = ee.ImageCollection(
        landsat_7.merge(landsat_8).merge(landsat_5))

    # Get the selected image from the collection
    user_image = big_collection\
        .filter(ee.Filter.eq('LANDSAT_SCENE_ID', image_id))\
        .first()

    user_image = ee.Image(user_image)
    #  Return the merged collection
    return user_image
