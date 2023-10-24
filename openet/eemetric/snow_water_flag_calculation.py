# -*- coding: utf-8 -*-
"""
Created on Fri Mar 31 10:33:37 2017

:authors: Philip Blankenau, Ian Ratcliffe
"""

import ee


def calculate_snow_water_flag(self):
    """
    Computes snow/water flag

    Snow/water flag = 0, no snow or water
    Snow/water flag = 1, snow
    Snow/water flag = 2, water

    :param self.image: Landsat top of atmosphere reflectance
    :param ndvi_toa: Normalized Difference Vegetation Index - top of atmosphere
    :param ndwi_toa: Normalized Difference Water Index - top of atmosphere
    :param self.surface_temperature: Surface temperature (K)
    :param self._ts_dem_hot_pixels(): Hot Pixel’s ts_dem value
    :param self._ts_dem_cold_pixels():  Cold Pixel’s ts_dem value
    :return: Snow/water flag
    :rtype: ee.Image
    :authors: Philip Blankenau, Ian Ratcliffe
    """

    ndvi = self.ndvi
    ndsi = self.surface_reflectance.normalizedDifference(['green', 'swir1'])

    TsDEM_HC = self._ts_dem_hot_pixels.addBands(self._ts_dem_cold_pixels)\
        .select([0, 1], ['Hot', 'Cold'])

    # Snow/water flag
    snow_water_flag = ee.Image(0)\
        .where(ndvi.lt(0.05)  # Water flag
               .And((TsDEM_HC.select(['Cold']).expression('b()+(TsDEM_Hot-b())/2',
                    {
                      'TsDEM_Hot': TsDEM_HC.select(['Hot'])
                    })).gt(self.surface_temperature))\
                .And(self._slope.lt(100)), 2)\
        .where(ndsi.gte(0.4)  # Snow flag
               .And(self.surface_reflectance.select(['green']).gt(0.2))
               .And(self.surface_reflectance.select(['nir']).gt(0.2))
               .And(self.surface_temperature.lt(280)), 1)\
        .where(self.leaf_area_index.lt(0.5).And(self.land_use.eq(31)).And(self.albedo.lt(0.1)), 0.0)

    return snow_water_flag
