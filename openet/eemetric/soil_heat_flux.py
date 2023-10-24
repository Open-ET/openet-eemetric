# -*- coding: utf-8 -*-
"""Module that has the soil heat flux computation.

:authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
"""

import ee
import math
from . import vegetation_indices

# Soil Heat Flux (G)


def calculate_soil_heat_flux(self):
    """
    Computes soil heat flux

    .. topic:: References

        - "METRIC Applications Manual - Version 3.0"
          Allen R.G., Trezza R., Tasumi M., Kjaersgaard J., (2014)

    :param self.ndvi: Normalized Difference Vegetation Index
    :param lai: Leaf Area Index
    :param datum: Mean self.dem (m)
    :param lst: Surface Temperature (K)
    :param self.ts_dem_latlon: self.dem corrected surface temperature (K)
    :param self.albedo: self.albedo
    :param self._ts_dem_hot_pixels(): Hot Pixel’s self.ts_dem_latlon value
    :param self._ts_hot_pixels(): Hot Pixels's ts value
    :param self._kc_hot_pixels(): Hot Pixel’s kc value
    :param self._ts_dem_cold_pixels():  Cold Pixel’s self.ts_dem_latlon value
    :param self._ts_cold_pixels(): Cold Pixel's ts value
    :param self._kc_cold_pixels(): Cold Pixel's kc value
    :param self.land_use: Land Cover
    :param self.dem: Digital self.dem Model (m)
    :param doy: Day of year (integer)
    :param self.net_radiation: Net Radiation (W/m^2)
    :param self.sensible_heat_flux: Sensible Heat Flux (W/m^2)
    :param self._evapor_water(): Aerodynamic Water Evaporation
    :param self._snow_water_flag: Flag for snow/water
    :return: Soil Heat Flux, G Water
    :rtype: ee.Image, ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    # Constant and tuning parameters
    # Default self.albedo adjustment value 0.18
    min_albedo = 0

    # 0 = no G adj, 1 = G adjustment
    GAdjustmentFlag = 1

    albedo_tall_crop = self.albedo.add(ee.Image(min_albedo).subtract(self.albedo))\
        .multiply((self.ndvi.expression('(b()-0.45)/(0.6-0.45)').min(1)).max(0))

    # Wetland  flag
    # TODO: move this to snow_water_flag.py
    wetland_flag = ee.Image(0).where(self.land_use.eq(90).Or(self.land_use.eq(95)), 1)

    # Organic matter multiplier
    TsDEM_dry = self._ts_dem_hot_pixels.expression(
        'b()+KC_H*((b()-TsDEM_C)/(KC_C-KC_H))',
        {
            'KC_H': self._kc_hot_pixels,
            'KC_C': self._kc_cold_pixels,
            'TsDEM_C': self._ts_dem_cold_pixels
        })

    TsDEM_threshold = TsDEM_dry.add(ee.Image.constant(2.0))

    strength = 0.5
    organic_matter = vegetation_indices.calculate_percent_residue(self).divide(100.0)

    om_g_multiplier = ee.Image(strength).expression(
        '((1.0 - b()) * 1.0) + b() * max(max(min(0.3/ndvi-0.35, 1.0), 0.0) * (min(10.0/(percent_om+0.0001), 1.0) - 1.0) + 1.0, 0.1)',
        {
            'ndvi': self.ndvi,
            'percent_om': organic_matter
            }
        )
    om_g_multiplier_final = om_g_multiplier.expression(
        '1.0 + (b() - 1.0) * (min(max((1.0 + (surface_temperature_dem - surface_temperature_dem_thresh)/5.0), 0.0), 1.0))',
        {
            'surface_temperature_dem': self._surface_temperature_dem_tall_veg,
            'surface_temperature_dem_thresh': TsDEM_threshold
        }
    )

    # Land G
    G_Land = self.net_radiation.expression(
        '((0.1+0.17*exp(-0.55*LAI))*b())',
        {
            'LAI': self.leaf_area_index
            }
        )\
        .multiply(
            om_g_multiplier_final.expression('1.0+b()-int(b()+0.95)')
            )

    # Soil heat flux for all landuse using wetland, snowwater, basalt and landuse flags
    # METRIC Applications Manual - Version 3.0 - equation 11.5b
    G_water = G_Land\
        .where(
            self._snow_water_flag.eq(2),
            self.net_radiation.expression(
                '((-1.25 + 0.0217*doy-0.0000587*doy*doy)*b())',
                {
                    'doy': self._doy
                })
            )

    # METRIC Applications Manual - Version 3.0 - equation 11.7
    G_snow = G_water\
        .where(
            self._snow_water_flag.eq(1),
            self.net_radiation.multiply(0.5)
            )


    G_wetlands = G_snow\
        .where(
            wetland_flag.eq(1),
            self.net_radiation.expression(
                '(0.05+0.60*exp(-0.8*LAI))*b()',
                {
                    'LAI': self.leaf_area_index
                })
            .min(self.net_radiation.expression('-51+0.41*b()')) # METRIC Applications Manual - Version 3.0 - Table 11.1
            .max(self.net_radiation.multiply(0.05))
            .multiply(
                om_g_multiplier_final.expression('1.0+b()-int(b()+0.95)')
                )
            )

    G_basalt = G_wetlands\
        .where(
            self.leaf_area_index.lt(0.5).And(self.land_use.eq(31)).And(self.albedo.lt(0.1)),
            self.sensible_heat_flux.multiply(0.4)
                .max(self.net_radiation.multiply(0.15))
                .multiply(2.0)
                .min(self.net_radiation.multiply(0.7))
                .multiply(
                    om_g_multiplier_final.expression('1.0+b()-int(b()+0.95)')
                    )
            )

    G_org = G_basalt

    # G from frozen soil
    ts_frozen = 279.0
    G_multiplier = 1.5

    G_org = G_org.where(
        self.surface_temperature.lt(279).And(self._snow_water_flag.eq(0)).And(wetland_flag.eq(0)),
        G_org.expression(
            'b()*G_multiplier*cos(slope*pi/180)',
            {
                'G_multiplier': G_multiplier,
                'slope': self._slope,
                'pi': math.pi
            })
        )

    # TODO: This differs from ERDAS somehow.  ERDAS shows lowered G surrounding areas
    # where surface_temperature_dem_tall_veg > TsDEM_threshold but where
    # surface_temperature_dem_tall_veg > TsDEM_threshold there is no lowering of G
    # and EEFlux G matches ERDAS G very well.
    Gadj = G_org\
        .where(self._surface_temperature_dem_tall_veg.gt(TsDEM_threshold), G_org.expression(
                'b()-(5.0*(TsDEM - TsDEM_dry_Pixel))',
                {
                    'TsDEM': self._surface_temperature_dem_tall_veg,
                    'TsDEM_dry_Pixel': TsDEM_threshold
                }))

    # G for water when the water evaporation is estimated using the aerodynamic evaporation function*/
    # G_Aero=ee.Image.constant(0).where(ee.Image.constant(SnowWaterGflag).neq(0),  self.net_radiation.expression('b()--EvapAeroWater*((2.501-0.002361*(LST-273))*pow(10,6))/3600',
    #        {'':,'EvapAeroWater':EvapAeroWater,'LST':LST }))
    G_Aero = self.net_radiation.expression(
            'b()-H-EvapAeroWater*((2.501-0.002361*(LST-273))*pow(10,6))/3600',
            {
                'H': self.sensible_heat_flux,
                'EvapAeroWater': self._evapor_water,
                'LST': self.surface_temperature
            })

    # Gadj=G_org.where(SnowWater.neq(0), G_Aero).where(G_org.lt(0), 0).where(
    #  TsDEM.gt(TsDEM_dry_Pixel), G_org.expression('b()-5*(TsDEM - TsDEM_dry_Pixel)', {'TsDEM':TsDEM, 'TsDEM_dry_Pixel':TsDEM_dry_Pixel}))

    Gadj = Gadj.where(self._snow_water_flag.neq(0), G_Aero)
    # Gadj=G_org.where(G_org.lt(0), 0).where(
    #   TsDEM.gt(TsDEM_dry_Pixel), G_org.expression('b()-5*(TsDEM - TsDEM_dry_Pixel)', {'TsDEM':TsDEM, 'TsDEM_dry_Pixel':TsDEM_dry_Pixel}))

    G = Gadj.where(ee.Image.constant(GAdjustmentFlag).eq(0), G_org)

    # DEADBEEF
    print('\nG')
    # High ET polygon with CDL code 176 (Grassland/Pasture) to 71 (Grassland/herbaceous)
    print(G.rename('G')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01412, 42.84992), 30)
          .get('G').getInfo())
    # Low ET area with CDL code 37 (Other Hay/Non Alfalfa) to 82 (Cultivated crops)
    print(G.rename('G')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01086, 42.84766), 30)
          .get('G').getInfo())

    return(G.select([0], ['soil_heat_flux']))


def calculate_soil_heat_flux_flat(self):
    """
    Computes soil heat flux

    .. topic:: References

        - "METRIC Applications Manual - Version 3.0"
          Allen R.G., Trezza R., Tasumi M., Kjaersgaard J., (2014)

    :param self.ndvi: Normalized Difference Vegetation Index
    :param lai: Leaf Area Index
    :param datum: Mean self.dem (m)
    :param lst: Surface Temperature (K)
    :param self.surface_temperature_dem: self.dem corrected surface temperature (K)
    :param self.albedo: self.albedo
    :param self._ts_dem_hot_pixels(): Hot Pixel’s self.surface_temperature_dem value
    :param self._ts_hot_pixels(): Hot Pixels's ts value
    :param self._kc_hot_pixels(): Hot Pixel’s kc value
    :param self._ts_dem_cold_pixels():  Cold Pixel’s self.surface_temperature_dem value
    :param self._ts_cold_pixels(): Cold Pixel's ts value
    :param self._kc_cold_pixels(): Cold Pixel's kc value
    :param self.land_use: Land Cover
    :param self.dem: Digital self.dem Model (m)
    :param doy: Day of year (integer)
    :param self.net_radiation: Net Radiation (W/m^2)
    :param self.sensible_heat_flux: Sensible Heat Flux (W/m^2)
    :param self._evapor_water(): Aerodynamic Water Evaporation
    :param self._snow_water_flag: Flag for snow/water
    :return: Soil Heat Flux, G Water
    :rtype: ee.Image, ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    # Constant and tuning parameters
    # Default self.albedo adjustment value 0.18
    min_albedo = 0

    # 0 = no G adj, 1 = G adjustment
    GAdjustmentFlag = 1

    # Wetland  flag
    # TODO: move this to snow_water_flag.py
    wetland_flag = ee.Image(0).where(self.land_use.eq(90).Or(self.land_use.eq(95)), 1)

    # Organic matter multiplier
    TsDEM_dry = self._ts_dem_hot_pixels.expression(
        'b()+KC_H*((b()-TsDEM_C)/(KC_C-KC_H))',
        {
            'KC_H': self._kc_hot_pixels,
            'KC_C': self._kc_cold_pixels,
            'TsDEM_C': self._ts_dem_cold_pixels
        })

    TsDEM_threshold = TsDEM_dry.add(ee.Image.constant(2.0))

    strength = 0.5
    organic_matter = vegetation_indices.calculate_percent_residue(self).divide(100.0)

    om_g_multiplier = ee.Image(strength).expression(
        '((1.0 - b()) * 1.0) + b() * max(max(min(0.3/ndvi-0.35, 1.0), 0.0) * (min(10.0/(percent_om+0.0001), 1.0) - 1.0) + 1.0, 0.1)',
        {
            'ndvi': self.ndvi,
            'percent_om': organic_matter
            }
        )

    om_g_multiplier_final = om_g_multiplier.expression(
        '1.0 + (b() - 1.0) * (min(max((1.0 + (surface_temperature_dem - surface_temperature_dem_thresh)/5.0), 0.0), 1.0))',
        {
            'surface_temperature_dem': self.surface_temperature_dem,
            'surface_temperature_dem_thresh': TsDEM_threshold
        }
    )

    # Land G
    G_Land = self.net_radiation.expression(
        '((0.1+0.17*exp(-0.55*LAI))*b())',
        {
            'LAI': self.leaf_area_index
            }
        )\
        .multiply(
            om_g_multiplier_final.expression('1.0+b()-int(b()+0.95)')
            )

    # Soil heat flux for all landuse using wetland, snowwater, basalt and landuse flags
    # METRIC Applications Manual - Version 3.0 - equation 11.5b
    G_water = G_Land\
        .where(
            self._snow_water_flag.eq(2),
            self.net_radiation.expression(
                '((-1.25 + 0.0217*doy-0.0000587*doy*doy)*b())',
                {
                    'doy': self._doy
                })
            )

    # METRIC Applications Manual - Version 3.0 - equation 11.7
    G_snow = G_water\
        .where(
            self._snow_water_flag.eq(1),
            self.net_radiation.multiply(0.5)
            )


    G_wetlands = G_snow\
        .where(
            wetland_flag.eq(1),
            self.net_radiation.expression(
                '(0.05+0.60*exp(-0.8*LAI))*b()',
                {
                    'LAI': self.leaf_area_index
                })
            .min(self.net_radiation.expression('-51+0.41*b()')) # METRIC Applications Manual - Version 3.0 - Table 11.1
            .max(self.net_radiation.multiply(0.05))
            .multiply(
                om_g_multiplier_final.expression('1.0+b()-int(b()+0.95)')
                )
            )

    G_basalt = G_wetlands\
        .where(
            self.leaf_area_index.lt(0.5).And(self.land_use.eq(31)).And(self.albedo.lt(0.1)),
            self.sensible_heat_flux.multiply(0.4)
                .max(self.net_radiation.multiply(0.15))
                .multiply(2.0)
                .min(self.net_radiation.multiply(0.7))
                .multiply(
                    om_g_multiplier_final.expression('1.0+b()-int(b()+0.95)')
                    )
            )

    G_org = G_basalt

    # G from frozen soil
    ts_frozen = 279.0
    G_multiplier = 1.5

    G_org = G_org.where(
        self.surface_temperature.lt(ts_frozen).And(self._snow_water_flag.eq(0)).And(wetland_flag.eq(0)),
        G_org.expression(
            'b()*G_multiplier',
            {
                'G_multiplier': G_multiplier
            })
        )

    # TODO: This differs from ERDAS somehow.  ERDAS shows lowered G surrounding areas
    # where surface_temperature_dem_tall_veg > TsDEM_threshold but where
    # surface_temperature_dem_tall_veg > TsDEM_threshold there is no lowering of G
    # and EEFlux G matches ERDAS G very well.
    
    Gadj = G_org\
        .where(self.ts_dem_latlon.gt(TsDEM_threshold), G_org.expression(
                'b()-5.0*(TsDEM - TsDEM_dry_Pixel)',
                {
                    'TsDEM': self.ts_dem_latlon,
                    'TsDEM_dry_Pixel': TsDEM_threshold
                }))

    # G for water when the water evaporation is estimated using the aerodynamic evaporation function*/
    # G_Aero=ee.Image.constant(0).where(ee.Image.constant(SnowWaterGflag).neq(0),  self.net_radiation.expression('b()--EvapAeroWater*((2.501-0.002361*(LST-273))*pow(10,6))/3600',
    #        {'':,'EvapAeroWater':EvapAeroWater,'LST':LST }))
    G_Aero = self.net_radiation.expression(
            'b()-H-EvapAeroWater*((2.501-0.002361*(LST-273))*pow(10,6))/3600',
            {
                'H': self.sensible_heat_flux,
                'EvapAeroWater': self._evapor_water,
                'LST': self.surface_temperature
            })

    # Gadj=G_org.where(SnowWater.neq(0), G_Aero).where(G_org.lt(0), 0).where(
    #  TsDEM.gt(TsDEM_dry_Pixel), G_org.expression('b()-5*(TsDEM - TsDEM_dry_Pixel)', {'TsDEM':TsDEM, 'TsDEM_dry_Pixel':TsDEM_dry_Pixel}))

    Gadj = Gadj.where(self._snow_water_flag.neq(0), G_Aero)
    # Gadj=G_org.where(G_org.lt(0), 0).where(
    #   TsDEM.gt(TsDEM_dry_Pixel), G_org.expression('b()-5*(TsDEM - TsDEM_dry_Pixel)', {'TsDEM':TsDEM, 'TsDEM_dry_Pixel':TsDEM_dry_Pixel}))

    G = Gadj.where(ee.Image.constant(GAdjustmentFlag).eq(0), G_org)

    return(G.select([0], ['soil_heat_flux']))