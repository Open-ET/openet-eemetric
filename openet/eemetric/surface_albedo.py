# -*- coding: utf-8 -*-
"""Module for surface albedo computations.

:authors: Baburao Kamble, Doruk Ozturk
"""

import ee


def calculate_albedo_tall_veg_adj(
        self, albedo_min=0.18, albedo_adj_toggle=2):

    # TODO: consider generalizing the function to use these args: albedo_min, cos_theta_flat, albedo, ndvi, land_use,

    # The last two lines above were added May 10, 2010 by Rick and Aureo to limit 
    # albedo of winter wheat (mostly) to >= 0.18 to keep ETrF from going too high (above 1.05 or so).  
    # Wheat has lower reflectance in band 4 than alfalfa, etc., some of which may be due to the 
    # nadir Landsat view into the shadows in the canopy of wheat.  Both ag.classes are searched.  
    # The limit is only applied to highly vegetated fields having NDVI > 0.7.
    # Toggle (n241) added by Allen May 27, 2010.
    # Coefficients in the albedo function for tall vegetation were changed in Jan 2011 by RGA and RT
    # Minimum albedo value was added by RT on Dec. 2012 following recommendations from RGA and C.Kelly

    # Albedo adjustment toggle (0 = none, 1 = tall vegetation, 2 = tall vegetation+agriculture)
    albedo_adj_toggle = ee.Image.constant(albedo_adj_toggle)
    albedo_min = ee.Image.constant(albedo_min)

    # mem_1 = ((self.ndvi.expression('(b()-0.45)/(0.6-0.45)').min(1.0)).max(0))

    # albedo_tall_veg_adj = ee.Image(self.albedo)\
    #     .where(self._tall_veg_flag.eq(1).And(albedo_adj_toggle.gt(0)),
    #         (self.albedo.expression('(1+(2-2*cos_theta_flat))*b()', {
    #             'cos_theta_flat': self._cos_theta
    #     })).max(0.12))\
    #     .where(self.land_use.eq(81).Or(self.land_use.eq(82)).And(albedo_adj_toggle.gt(1)).And(self.albedo.lt(albedo_min)),
    #         self.albedo.expression('(b()+(albedo_min-b())*mem_1)', {
    #             'albedo_min': albedo_min,
    #             'mem_1': mem_1
    #     }))

    albedo_tall_veg_adj = ee.Image(self.albedo).where(
        self._tall_veg_flag.eq(1).And(albedo_adj_toggle.gt(0)),
        self.albedo.expression(
            'min(max(0.12, (1 + (2 - 2*cos_theta_flat)*ndvi/0.8) * b()), max(0.23, b()))',
            {
                'cos_theta_flat': self._cos_theta,
                'ndvi': self.ndvi
            }
        )
    )

    albedo_tall_veg_adj = albedo_tall_veg_adj.where(
        self.land_use.eq(81)
            .Or(self.land_use.eq(82))
            .And(albedo_adj_toggle.gt(1))
            .And(self.albedo.lt(albedo_min)),
        self.albedo.expression(
            'b() + (albedo_min-b()) * max(0.0, min(((ndvi-0.45) / (0.7-0.45)), 1.0))',
            {
                'albedo_min': albedo_min,
                'ndvi': self.ndvi
            }
        )
    )

    return albedo_tall_veg_adj


def calculate_albedo_adj(self):
    albedo_tall_veg_adj = calculate_albedo_tall_veg_adj(self)
    albedo_adj = albedo_tall_veg_adj.subtract(self.albedo)

    return albedo_adj


def calculate_surface_albedo(self):
    """
    Computes surface albedo

    .. topic:: References

        - `"Satellite-Based Energy Balance for Mapping
          Evapotranspiration with Internalized Calibration (METRIC)—Model"
          <https://doi.org/10.1061/(ASCE)0733-9437(2007)133:4(380)>`_
          Allen R.G., Tasumi M., Trezza R., (2007)

    :param self.image: Landsat image to be processed
    :param surface_reflectance: Surface Reflectance
    :return: Surface Albedo
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk
    """
    wb = ee.Image.constant(self.image.get('wb'))

    # Broadband surface albedo is calculated using
    # a weighting similar to Starks et al. (1991)
    # equation 15
    # CGM - Using the reducer was causing the image to lose its footprint
    #   Note, the SR image has the thermal band in it so skip band 5 (0 based)
    albedo = self.surface_reflectance.multiply(wb)
    albedo = albedo.select([0]).add(albedo.select([1])) \
        .add(albedo.select([2])).add(albedo.select([3])) \
        .add(albedo.select([4])).add(albedo.select([6])) \
        .rename(['albedo'])
    #     .reduce(ee.Reducer.sum()).select([0], ['albedo'])\
    #     .copyProperties(self.image, ['system:footprint'])
    return ee.Image(albedo)
