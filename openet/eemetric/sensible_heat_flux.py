# -*- coding: utf-8 -*-
"""Module that has the sensible heat flux computation.

:authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
"""

import ee
import math
from . import common_products
from . import surface_temperature

# Sensible heat flux (H)


def calculate_sensible_heat_flux(self, ts_model='default', cpsi=1.0):
    """Computes sensible heat flux.

    .. topic:: References

        - `"Satellite-Based Energy Balance for Mapping
          Evapotranspiration with Internalized Calibration (METRIC)—Model"
          <https://doi.org/10.1061/(ASCE)0733-9437(2007)133:4(380)>`_
          Allen R.G., Tasumi M., Trezza R., (2007)
        - "METRIC Applications Manual - Version 3.0"
          Allen R.G., Trezza R., Tasumi M., Kjaersgaard J., (2014)

    :param ts_model: temperature model / toggles used for H calculation ('tall_vegetation, 'min_albedo', or 'default')
    :param cpsi: Scaling coefficient applied to the buoyancy increase on windward slopes
    :param self._p_air: Air pressure (kPa)
    :param ab: A and B coefficients
    :param lst: Surface Temperature (K)
    :param self.ts_dem_latlon: Elevation corrected and spatial corrected surface temperature (K)
    :param self._ts_dem_hot_pixels(): Hot Pixel's self.ts_dem_latlon value
    :param self._ts_dem_cold_pixels(): Cold Pixel's self.ts_dem_latlon value
    :param self._kc_hot_pixels(): Hot Pixel's kc value
    :param self._cold_candidates(): Feature Collection that holds the cold candidates
    :param self._zom_adj(): momentum roughness length
    :param self.aerodynamic_roughness: momentum roughness length
    :param rextra: Extra resistance (s/m)
    :param self._wind_speed_200_adj(): Windspeed at 200m (m/s)
    :param self._relative_humidity(): Relative Humidity (%)
    :param self._rh_cold_pixels(): Cold Pixel's relative humidity
    :return: Sensible Heat Flux, Aerodynamic Water Evaporation
    :rtype: ee.Image, ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    a = self._ab.select(0)
    b = self._ab.select(1)
    # Scaling coefficient for buoyancy increase on windward slopes
    cpsi = ee.Image.constant(cpsi)

    if ts_model == 'tall_vegetation':
        ts_delapsed = self._surface_temperature_dem_tall_veg
    elif ts_model == 'min_albedo':
        ts_delapsed = self.ts_dem_latlon_alb_adj
    elif ts_model == 'default':
        ts_delapsed = self.ts_dem_latlon

    # Allen et al. (2007) - equation 29
    dT = a.multiply(ts_delapsed).add(b)

    # Allen et al. (2014) - equation 15.6
    TsDEM_dry = self._ts_dem_hot_pixels.expression(
        'b()+KC_H*((b()-TsDEM_C)/(KC_C-KC_H))',
        {
            'KC_H': self._kc_hot_pixels,
            'KC_C': self._kc_cold_pixels,
            'TsDEM_C': self._ts_dem_cold_pixels
        }
    )

    # Allen et al. (2014) - equation 15.5
    TsDEM_threshold = TsDEM_dry.add(ee.Image.constant(2.0))

    # Allen et al. (2014) - equation 15.4
    dT = dT.where(
        ts_delapsed.gt(TsDEM_threshold),
        TsDEM_threshold.expression(
            '(a*b()+b)+(a/8)*(TsDEM-b())',
            {
                'a': a,
                'b': b,
                'TsDEM': ts_delapsed
                }
            )
        ).where(
            ts_delapsed.lt(self._ts_dem_cold_pixels.subtract(2)),
            self._ts_dem_cold_pixels.expression(
                '(b+a*(b()-2)+(a/8)*(lst_dem_tall_veg-(b()-2)))',
                {
                    'b': b,
                    'a': a,
                    'lst_dem_tall_veg': ts_delapsed
                    }
                )
            )

    z1 = ee.Image.constant(0.1)
    z2 = ee.Image.constant(2.0)
    z3 = ee.Image.constant(200)
    psi_z1 = ee.Image.constant(0).select([0], ['psi_z1'])
    psi_z2 = ee.Image.constant(0).select([0], ['psi_z2'])
    psi_z3 = ee.Image.constant(0).select([0], ['psi_z3'])

    # Define a list
    # List is defined here to control the number of iterations
    number_of_iter = ee.List([0, 1, 2, 3, 4, 5, 6, 7, 8])

    # Initial value
    first = ee.List([ee.Image(psi_z1.addBands([psi_z2, psi_z3]))])

    def iterator(currentElement, lst):

        # Explicit casting here
        firstElement = ee.Image(ee.List(lst).get(-1))

        # Allen et al. (2007) - equation 38
        ustar = self._zom_adj.expression(
            '0.41 * windspeed_200m / (log(z3 / b()) - psi_z3)',
            {
                'z3': z3,
                'windspeed_200m': self._wind_speed_200_adj,
                'psi_z3': firstElement.select('psi_z3')
            }
        ).max(0.0001)

        # Allen et al. (2007) - equation 39
        rah = ustar.expression(
                '(log(z2/z1)-psi_z2+psi_z1)/(b()*0.41)+rextra',
                {
                    'z2': z2,
                    'z1': z1,
                    'psi_z2': firstElement.select('psi_z2'),
                    'psi_z1': firstElement.select('psi_z1'),
                    'rextra': self._rextra
                })

        # Allen et al. (2007) - equation 40
        L = ustar.expression(
                'pow(b(),3)*LST*rah/(-0.41*9.81*dT)',
                {
                    'LST': self._surface_temperature_tall_veg,
                    'rah': rah,
                    'dT': dT
                }).rename(['L'])

        L = L.where(L.gt(0), L.max(2.0))

        # Allen et al. (2007) - equations 41, 43a, 44
        psi_z3 = L.expression(
                '-5*z2/b()',
                {
                    'z2': z2
                })\
            .where(L.lt(0), L.expression(
                    '2*log((1+pow((1-16*z3/b()),0.25))/2)\
                    +log((1+pow((1-16*z3/b()),0.5))/2)\
                    -2*atan(pow((1-16*z3/b()),0.25))+0.5*PI',
                    {
                        'z3': z3,
                        'PI': math.pi
                    }))\
            .select([0], ['psi_z3'])

        psi_z3 = firstElement.select('psi_z3').add(psi_z3).divide(2.0)

        # Allen et al. (2007) - equation 42a, 43b, 45a
        psi_z2 = L.expression('-5*z2/b()', {'z2': z2})\
            .where(L.lt(0), L.expression('2*log((1+pow((1-16*z2/b()),0.5))/2)', {'z2': z2}))\
            .select([0], ['psi_z2'])

        psi_z2 = firstElement.select('psi_z2').add(psi_z2).divide(2.0)

        # Allen et al. (2007) - equations 42b, 43c, 45b
        psi_z1 = L.expression('-5*z1/b()', {'z1': z1})\
            .where(L.lt(0), L.expression('2*log((1+pow((1-16*z1/b()),0.5))/2)', {'z1': z1}))\
            .select([0], ['psi_z1'])

        psi_z1 = firstElement.select('psi_z1').add(psi_z1).divide(2.0)

        iterated_product = psi_z1.addBands([psi_z2, psi_z3, L])

        return ee.List(lst).add(iterated_product)

    psi_products = ee.Image(ee.List(number_of_iter.iterate(iterator, first)).get(-1))

    # Allen et al. (2007) - equation 38
    ustar = self._zom_adj.expression(
        '0.41 * windspeed_200m / (log(z3 / b()) - psi_z3)',
        {
            'z3': z3,
            'windspeed_200m': self._wind_speed_200_adj,
            'psi_z3': psi_products.select('psi_z3')
        }
    ).max(0.0001)

    # Allen et al. (2007) - equation 39
    rah = ustar.expression(
            '(log(z2/z1)-psi_z2+psi_z1)/(b()*0.41)',
            {
                'z2': z2,
                'z1': z1,
                'psi_z2': psi_products.select('psi_z2'),
                'psi_z1': psi_products.select('psi_z1')
            }
        )

    L = ustar.expression(
            'pow(b(),3)*LST*rah/(-0.41*9.81*dT)',
            {
                'LST': self._surface_temperature_tall_veg,
                'rah': rah,
                'dT': dT
            })

    L_avg = L.add(psi_products.select('L')).divide(2.0)

    L_avg = L_avg.where(L_avg.gt(0), L_avg.max(2.0))

    wind_aspect = common_products.calculate_wind_aspect(self)

    SDE = self._std_elev
    RE3 = self._rel_elev
    slope_areas = (SDE.gt(30)).And(RE3.gt(0.1)).And(RE3.lt(0.95))

    wind_reduction = ee.Image.constant(0)\
        .where(self._slope.gt(5).And(slope_areas),
            self._slope.expression(
                '(1.0*pow(sin(b()*pi/180), 1.5))\
                *abs(cos((aspect-aspectWind)*pi/180))\
                *cos((aspect-aspectWind)*pi/180)', {
                    'pi': math.pi,
                    'aspect': self._aspect,
                    'aspectWind': wind_aspect
        }))\
        .max(0)\
        .where(self._aspect.eq(361), ee.Image.constant(0))

    # psi_z3 = L.expression(
    #         '-5*z2/b()',
    #         {
    #             'z2': z2
    #         })\
    #     .where(L.lt(0), L.expression(
    #             '2*log((1+pow((1-16*z3/b()),0.25))/2)\
    #             +log((1+pow((1-16*z3/b()),0.5))/2)\
    #             -2*atan(pow((1-16*z3/b()),0.25))+0.5*PI',
    #             {
    #                 'z3': z3,
    #                 'PI': math.pi
    #             }))\
    #     .select([0], ['psi_z3'])

    psi_200 = ee.Image.constant(0)\
        .where(L_avg.lt(0).And(self._slope.lte(5)), L_avg.expression(
            '2*log((1+pow((1-16*(200.0/b())),0.25))/2)\
            +log((1+pow((1-16*(200.0/b())),0.5))/2)\
            -2*atan(pow((1-16*(200.0/b())),0.25))+0.5*PI', {
                'PI': math.pi
        }))\
        .where(L_avg.lt(0).And(self._slope.gt(5).And(slope_areas)), L_avg.expression(
            '(2*log((1+pow((1-16*(200.0/b())),0.25))/2)\
            +log((1+pow((1-16*(200.0/b())),0.5))/2)\
            -2*atan(pow((1-16*(200.0/b())),0.25))+0.5*pi)*(1.0+(cpsi*wind_reduction))', {
                'pi': math.pi,
                'wind_reduction': wind_reduction,
                'cpsi': cpsi
        }))\
        .where(L_avg.gt(0).And(self._slope.lte(5)), L_avg.expression('(-5.0*2/b())'))\
        .where(L_avg.gt(0).And(self._slope.gt(5).And(slope_areas)), L_avg.expression('(-5.0*2/b())*(1.0-(cpsi*wind_reduction))', {
              'wind_reduction': wind_reduction,
              'cpsi': cpsi

    }).min(L_avg.expression('(-5.0*2/b())*0.1')))

    psi_200 = psi_200.add(psi_products.select('psi_z3')).divide(2.0)

    psi_z1 = ee.Image.constant(0)\
        .where(L_avg.lt(0).And(self._slope.lte(5)), L_avg.expression('2*log((1+pow((1-16*0.1/b()),0.5))/2.0)'))\
        .where(L_avg.lt(0).And(self._slope.gt(5).And(slope_areas)), L_avg.expression('2*log((1+pow((1-16*0.1/b()),0.5))/2.0)*(1.0+(cpsi*wind_reduction))', {
              'wind_reduction': wind_reduction,
              'cpsi': cpsi
    }))\
        .where(L_avg.gt(0).And(self._slope.lte(5)), L_avg.expression('(-5*0.1/b())'))\
        .where(L_avg.gt(0).And(self._slope.gt(5).And(slope_areas)), L_avg.expression('(-5*0.1/b())*(1.0-(cpsi*wind_reduction))', {
              'wind_reduction': wind_reduction,
              'cpsi': cpsi,
    }).min(L_avg.expression('(-5*0.1/b())*0.1')))

    psi_z1 = psi_z1.add(psi_products.select('psi_z1')).divide(2.0)

    psi_z2 = ee.Image.constant(0)\
        .where(L_avg.lt(0).And(self._slope.lte(5)), L_avg.expression('2*log((1+pow((1-16*2/b()),0.5))/2)'))\
        .where(L_avg.lt(0).And(self._slope.gt(5).And(slope_areas)), L_avg.expression('2*log((1+pow((1-16*2/b()),0.5))/2)*(1.0+(cpsi*wind_reduction))', {
              'wind_reduction': wind_reduction,
              'cpsi': cpsi,
    }))\
        .where(L_avg.gt(0).And(self._slope.lte(5)), L_avg.expression('(-5.0*2/b())'))\
        .where(L_avg.gt(0).And(self._slope.gt(5).And(slope_areas)), L_avg.expression('(-5.0*2/b())*(1.0-(cpsi*wind_reduction))', {
              'wind_reduction': wind_reduction,
              'cpsi': cpsi

        }).min(L_avg.expression('(-5.0*2/b())*0.1')))

    psi_z2 = psi_z2.add(psi_products.select('psi_z2')).divide(2.0)

    ustar = self._zom_adj.expression(
        '0.41 * windspeed_200m / (log(z3 / b()) - psi_z3)',
        {
            'z3': z3,
            'windspeed_200m': self._wind_speed_200_adj,
            'psi_z3': psi_200
        }).max(0.0001)

    # rah = ustar.expression(
    #         '(log(z2/z1)-psi_z2+psi_z1)/(b()*0.41)+rextra',
    #         {
    #             'z2': z2,
    #             'z1': z1,
    #             'psi_z2': psi_z2,
    #             'psi_z1': psi_z1,
    #             'rextra': self._rextra
    #         })

    # rah_mem1 = self._zom_adj.expression('((wind_speed_200m_adj*0.41)/(log(200/b())-psi_200_6))', {
    #     'wind_speed_200m_adj': self._wind_speed_200_adj,
    #     'psi_200_6': psi_200
    # }).max(0.0001)

    rah = ustar.expression('(log(2.0/0.1)-psi_z2_6+psi_z1_6)/(0.41*b())+excess_resistance', {
        'psi_z2_6': psi_z2,
        'psi_z1_6': psi_z1,
        'excess_resistance': self._rextra
    })

    # airDensity = self.surface_temperature.expression(
    #         'pair * 1000.0 / (1.01 * 287 * (b() - dT))',
    #         {
    #             'pair': self._p_air,
    #             'dT': dT
    #         })

    airDensity = self.surface_temperature.expression('3.486*p_air/(1.01*(b()-dT))', {
        'p_air': self._p_air,
        'dT': dT
    })

    # H = airDensity.multiply(1004.0).multiply(dT).divide(rah)\
    #     .rename(['sensible_heat_flux'])

    # Allen et al. (2007) - equation 28
    H = airDensity.expression('(1004*b()*dT/rah)/cos(slope*pi/180)', {
        'dT': dT,
        'rah': rah,
        'slope': self._slope,
        'pi': math.pi
        })

    # H = H.where(H.lte(-800).Or(H.gt(1500)), 0.0) # TODO: Why was this necessary in Ian's code?

    # DEADBEEF
    print('\nH')
    # High ET polygon with CDL code 176 (Grassland/Pasture) to 71 (Grassland/herbaceous)
    print(H.rename('H')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01412, 42.84992), 30)
          .get('H').getInfo())
    # Low ET area with CDL code 37 (Other Hay/Non Alfalfa) to 82 (Cultivated crops)
    print(H.rename('H')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01086, 42.84766), 30)
          .get('H').getInfo())

    # Evaporation from Water
    # Calculation of instantaneous evaporation from open water, mm/hr,
    # using a direct aerodynamic process and assuming constant RH over the image. addedMarch 2015 by BK
    # TODO: Factor this out.  Functions should do one thing, and one thing only.
    # Allen et al. (2014) - page 10-8
    ZoM_W = ee.Image(0).expression('2.4E-7*pow(u200, 2.55)', {'u200': self._wind_speed_200_adj_aero}).max(ee.Image(0.00005))

    # Allen et al. (2014) - equation 10.12
    AerodynamicRaWater = ZoM_W.expression(
            '(log(200/b())-psi_z3)*(log(2/b())-psi_z2)/(0.41*0.41*windspeed_200m)',
            {
                'psi_z3': psi_products.select('psi_z3').multiply(0.3),
                'psi_z2': psi_products.select('psi_z2').multiply(0.3),
                'windspeed_200m': self._wind_speed_200_adj_aero
            })

    # Allen et al. (2014) - equation 10.4a
    SatVapPressure = self.surface_temperature.expression(
        '0.6108*exp(17.27*(b()-273.15)/(b()-35.85))'
        )\
        .where(
            self.surface_temperature.lt(275),
            self.surface_temperature.expression(
                '0.6108*exp(22.46*(b()-273.15)/(b()-0.53))'
                )
            )

    # Allen et al. (2014) - equation 10.11
    EvapAerodynamicWater = SatVapPressure.expression(
            '(3600*airDensity'
            '*((0.622*b()/(AtmPressure-0.378*b())) - (0.622*vapor_pressure/(AtmPressure-0.378*vapor_pressure)))'
            '/AerodynamicRaWater)',
            {
                'airDensity': airDensity,
                'AtmPressure': self._p_air,
                'vapor_pressure': self._ea,
                'AerodynamicRaWater': AerodynamicRaWater
            })

    return H.addBands(EvapAerodynamicWater)


# TODO: Refactor since it shares most code with mountain version.
def calculate_sensible_heat_flux_flat(self, ts_model='default'):
    """Computes sensible heat flux.

    .. topic:: References

        - `"Satellite-Based Energy Balance for Mapping
          Evapotranspiration with Internalized Calibration (METRIC)—Model"
          <https://doi.org/10.1061/(ASCE)0733-9437(2007)133:4(380)>`_
          Allen R.G., Tasumi M., Trezza R., (2007)
        - "METRIC Applications Manual - Version 3.0"
          Allen R.G., Trezza R., Tasumi M., Kjaersgaard J., (2014)

    :param self._p_air: Air pressure (kPa)
    :param ts_model: Option to apply tall vegetation for nonAg vegetation or min albedo adjustment only for high ndvi
    :param ab: A and B coefficients
    :param lst: Surface Temperature (K)
    :param self.surface_temperature_dem: Elevation corrected surface temperature (K)
    :param self._ts_dem_hot_pixels(): Hot Pixel's self.surface_temperature_dem value
    :param self._ts_dem_cold_pixels(): Cold Pixel's self.surface_temperature_dem value
    :param self._kc_hot_pixels(): Hot Pixel's kc value
    :param self._cold_candidates(): Feature Collection that holds the cold candidates
    :param self._zom_adj(): momentum roughness length
    :param self.aerodynamic_roughness: momentum roughness length
    :param rextra: Extra resistance (s/m)
    :param self._wind_speed_200_adj(): Windspeed at 200m (m/s)
    :param self._relative_humidity(): Relative Humidity (%)
    :param self._rh_cold_pixels(): Cold Pixel's relative humidity
    :return: Sensible Heat Flux, Aerodynamic Water Evaporation
    :rtype: ee.Image, ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    a = self._ab.select(0)
    b = self._ab.select(1)

    if ts_model == 'tall_vegetation':
        ts_delapsed = self._surface_temperature_dem_tall_veg
    elif ts_model == 'min_albedo':
        ts_delapsed = self.ts_dem_latlon_alb_adj
    elif ts_model == 'default':
        ts_delapsed = self.ts_dem_latlon

    # Allen et al. (2007) - equation 29
    dT = a.multiply(ts_delapsed).add(b)

    # Allen et al. (2014) - equation 15.6
    TsDEM_dry = self._ts_dem_hot_pixels.expression(
        'b()+KC_H*((b()-TsDEM_C)/(KC_C-KC_H))',
        {
            'KC_H': self._kc_hot_pixels,
            'KC_C': self._kc_cold_pixels,
            'TsDEM_C': self._ts_dem_cold_pixels
        }
    )

    # Allen et al. (2014) - equation 15.5
    TsDEM_threshold = TsDEM_dry.add(ee.Image.constant(2.0))

    # Allen et al. (2014) - equation 15.4
    dT = dT.where(
        ts_delapsed.gt(TsDEM_threshold),
        TsDEM_threshold.expression(
            '(a*b()+b)+(a/8)*(TsDEM-b())',
            {
                'a': a,
                'b': b,
                'TsDEM': ts_delapsed
                }
            )
        ).where(
            ts_delapsed.lt(self._ts_dem_cold_pixels.subtract(2)),
            self._ts_dem_cold_pixels.expression(
                '(b+a*(b()-2)+(a/8)*(lst_dem_tall_veg-(b()-2)))',
                {
                    'b': b,
                    'a': a,
                    'lst_dem_tall_veg': ts_delapsed
                    }
                )
            )

    z1 = ee.Image.constant(0.1)
    z2 = ee.Image.constant(2.0)
    z3 = ee.Image.constant(200)
    psi_z1 = ee.Image.constant(0).select([0], ['psi_z1'])
    psi_z2 = ee.Image.constant(0).select([0], ['psi_z2'])
    psi_z3 = ee.Image.constant(0).select([0], ['psi_z3'])

    # Define a list
    # List is defined here to control the number of iterations
    number_of_iter = ee.List([0, 1, 2, 3, 4, 5, 6, 7, 8])

    # Initial value
    first = ee.Image.cat([psi_z1, psi_z2, psi_z3])

    def iterator(currentElement, first):

        # Explicit casting here
        firstElement = ee.Image(first)

        # Allen et al. (2007) - equation 38
        ustar = self.aerodynamic_roughness.expression(
            '0.41 * windspeed_200m / (log(z3 / b()) - psi_z3)',
            {
                'z3': z3,
                'windspeed_200m': self._wind_speed_200,
                'psi_z3': firstElement.select('psi_z3')
            }
        ).max(0.0001)

        # Allen et al. (2007) - equation 39
        rah = ustar.expression(
                '(log(z2/z1)-psi_z2+psi_z1)/(b()*0.41)+rextra',
                {
                    'z2': z2,
                    'z1': z1,
                    'psi_z2': firstElement.select('psi_z2'),
                    'psi_z1': firstElement.select('psi_z1'),
                    'rextra': self._rextra
                })

        # Allen et al. (2007) - equation 40
        L = ustar.expression(
                'pow(b(),3)*LST*rah/(-0.41*9.81*dT)',
                {
                    'LST': self.surface_temperature,
                    'rah': rah,
                    'dT': dT
                }).rename(['L'])

        L = L.where(L.gt(0), L.max(2.0))

        # Allen et al. (2007) - equations 41, 43a, 44
        psi_z3 = L.expression(
                '-5*z2/b()',
                {
                    'z2': z2
                })\
            .where(L.lt(0), L.expression(
                    '2*log((1+pow((1-16*z3/b()),0.25))/2)\
                    +log((1+pow((1-16*z3/b()),0.5))/2)\
                    -2*atan(pow((1-16*z3/b()),0.25))+0.5*PI',
                    {
                        'z3': z3,
                        'PI': math.pi
                    }))\
            .select([0], ['psi_z3'])

        psi_z3 = firstElement.select('psi_z3').add(psi_z3).divide(2.0)

        # Allen et al. (2007) - equation 42a, 43b, 45a
        psi_z2 = L.expression('-5*z2/b()', {'z2': z2})\
            .where(L.lt(0), L.expression('2*log((1+pow((1-16*z2/b()),0.5))/2)', {'z2': z2}))\
            .select([0], ['psi_z2'])

        psi_z2 = firstElement.select('psi_z2').add(psi_z2).divide(2.0)

        # Allen et al. (2007) - equations 42b, 43c, 45b
        psi_z1 = L.expression('-5*z1/b()', {'z1': z1})\
            .where(L.lt(0), L.expression('2*log((1+pow((1-16*z1/b()),0.5))/2)', {'z1': z1}))\
            .select([0], ['psi_z1'])

        psi_z1 = firstElement.select('psi_z1').add(psi_z1).divide(2.0)

        iterated_product = psi_z1.addBands([psi_z2, psi_z3])

        return iterated_product

    psi_products = ee.Image(number_of_iter.iterate(iterator, first))

    # Allen et al. (2007) - equation 38
    ustar = self.aerodynamic_roughness.expression(
        '0.41 * windspeed_200m / (log(z3 / b()) - psi_z3)',
        {
            'z3': z3,
            'windspeed_200m': self._wind_speed_200,
            'psi_z3': psi_products.select('psi_z3')
        }
    ).max(0.0001)

    # Allen et al. (2007) - equation 39
    rah = ustar.expression(
            '(log(z2/z1)-psi_z2+psi_z1)/(b()*0.41)',
            {
                'z2': z2,
                'z1': z1,
                'psi_z2': psi_products.select('psi_z2'),
                'psi_z1': psi_products.select('psi_z1')
            }
        )

    airDensity = self.surface_temperature.expression('3.486*p_air/(1.01*(b()-dT))',
        {
            'p_air': self._p_air,
            'dT': dT
        }
    )

    # Allen et al. (2007) - equation 28
    H = airDensity.expression('(1004*b()*dT/rah)',
        {
            'dT': dT,
            'rah': rah,
            'pi': math.pi
        }
    )

    # H = H.where(H.lte(-800).Or(H.gt(1500)), 0.0) # TODO: Why was this necessary in Ian's code?

    # Evaporation from Water
    # Calculation of instantaneous evaporation from open water, mm/hr,
    # using a direct aerodynamic process and assuming constant RH over the image. addedMarch 2015 by BK
    # TODO: Factor this out.  Functions should do one thing, and one thing only.
    # Allen et al. (2014) - page 10-8
    ZoM_W = ee.Image(0).expression('2.4E-7*pow(u200, 2.55)', {'u200': self._wind_speed_200_aero}).max(ee.Image(0.00005))

    # Allen et al. (2014) - equation 10.12
    AerodynamicRaWater = ZoM_W.expression(
            '(log(200/b())-psi_z3)*(log(2/b())-psi_z2)/(0.41*0.41*windspeed_200m)',
            {
                'psi_z3': psi_products.select('psi_z3'),#.multiply(0.3),
                'psi_z2': psi_products.select('psi_z2'),#.multiply(0.3),
                'windspeed_200m': self._wind_speed_200_aero
            })

    # Allen et al. (2014) - equation 10.4a
    SatVapPressure = self.surface_temperature.expression(
        '0.6108*exp(17.27*(b()-273.15)/(b()-35.85))'
        )\
        .where(
            self.surface_temperature.lt(275),
            self.surface_temperature.expression(
                '0.6108*exp(22.46*(b()-273.15)/(b()-0.53))'
                )
            )

    # Allen et al. (2014) - equation 10.11
    EvapAerodynamicWater = SatVapPressure.expression(
            '(3600*airDensity'
            '*((0.622*b()/(AtmPressure-0.378*b())) - (0.622*vapor_pressure/(AtmPressure-0.378*vapor_pressure)))'
            '/AerodynamicRaWater)',
            {
                'airDensity': airDensity,
                'AtmPressure': self._p_air,
                'vapor_pressure': self._ea,
                'AerodynamicRaWater': AerodynamicRaWater
            })

    return H.addBands(EvapAerodynamicWater)
