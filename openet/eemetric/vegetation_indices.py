# -*- coding: utf-8 -*-
"""Module for computing vegetation indices.

:authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
"""
import ee


def calculate_ndvi(self):
    """Calculates Normalized Difference Vegetation Index (NDVI).

    .. topic:: References

        - `"Satellite-Based Energy Balance for Mapping
          Evapotranspiration with Internalized Calibration (METRIC)—Model"
          <https://doi.org/10.1061/(ASCE)0733-9437(2007)133:4(380)>`_
          Allen R.G., Tasumi M., Trezza R., (2007)

    :param surface_reflectance: Surface Reflectace
    :return: Normalized Difference Vegetation Index
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    # equation 22
    # Calculate normalized difference explicitly since normalizedifference function will mask values outside of -1 -- 1
    # and instead clamp result
    ndvi = self.surface_reflectance.expression(
        '(nir-red)/(nir+red)',
        {
            'nir': self.surface_reflectance.select("nir"),
            'red': self.surface_reflectance.select("red")
        }
    ).rename(['ndvi']).clamp(-1, 1)

    return ndvi


def calculate_ndwi(self):
    """Calculates Normalized Difference Water Index (NDWI).

    :param surface_reflectance: Surface Reflectace
    :return: Normalized Difference Water Index
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    ndwi = self.surface_reflectance.normalizedDifference(["swir1", "green"])\
        .select([0], ['ndwi'])

    return ndwi


def calculate_lai(self):
    """Calculates Leaf Area Index (LAI).

    :param ndvi: Normalized Difference Vegetation Index
    :return: Leaf Area Index
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    lai = self.ndvi\
        .max(0.0)\
        .expression('10.0 * pow(b(), 3.5)')\
        .min(6.0)\
        .select([0], ['lai'])

    return lai


def calculate_percent_residue(self):
    """Calculates percent residue using shortwave IR bands.

    .. topic:: References

        - `"Evaluation of Crop Residue Measurements Using Landsat
          Thematic Mapper Data"
          <http://www.dtic.mil/dtic/tr/fulltext/u2/a245068.pdf>`_
          Aggarwala R.K., Colwell J.E., Reinhold R.M., (1991)

    :authors: Philip Blankenau
    """

    percent_residue = self.surface_reflectance.select('swir1').multiply(788.4)\
        .subtract(self.surface_reflectance.select('swir2').multiply(711.5))\
        .subtract(ee.Image.constant(39.16))\
        .clamp(0.00001, 100.0)\
        .where(self.land_use.eq(31), 0.001)\
        .where(self._snow_water_flag.eq(1), -0.00002)\
        .where(self.ndvi.gt(1.0), -0.00001)

    return percent_residue


def calculate_tall_veg_id(self, tall_veg_id_toggle=1, tall_crops_toggle=1):
    tall_veg_id_toggle = ee.Image.constant(tall_veg_id_toggle)

    tall_crops_toggle = ee.Image(tall_crops_toggle)
    tall_crops_flag = self.tall_crops_flag

    tall_veg_identifier = ee.Image(0)\
        .where(self.land_use.eq(41).Or(self.land_use.eq(42)).Or(self.land_use.eq(43)), 1)\
        .where(tall_crops_flag.eq(1).And(tall_crops_toggle.eq(1)), 1)
    tall_veg_identifier = tall_veg_identifier\
        .where(tall_veg_id_toggle.eq(0), 0)

    return tall_veg_identifier
