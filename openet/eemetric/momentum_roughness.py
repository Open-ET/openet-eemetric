# -*- coding: utf-8 -*-
"""Module to compute the momentum roughness length.

:authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
"""
import ee
import math
from . import common_products


def calculate_zom_adj_general(std_elev,
        snow_water_flag, zom, land_use, wind_speed_200m, albedo, albedo_adj,
        dem, tall_veg_id, czom_adj=1.0, tall_veg_zom_multiplier=1.0):

    czom_adj = ee.Image.constant(czom_adj)
    tall_veg_zom_multiplier = ee.Image.constant(tall_veg_zom_multiplier)

    zom_adj_1 = wind_speed_200m.expression('(2.4*pow(10, -7)*pow(b(), 2.55))').max(0.00005)
    zom_adj_2 = ee.Image(zom)\
        .where(snow_water_flag.eq(1), zom.expression('(b()+zom_adj_1)/2', {
            'zom_adj_1': zom_adj_1
        }))\
        .where(albedo_adj.neq(0).And(tall_veg_id.neq(1)), zom.expression('(b()*tall_veg_zom_multiplier*pow((albedo+albedo_adj)/albedo, 2))', {
            'tall_veg_zom_multiplier': tall_veg_zom_multiplier,
            'albedo': albedo,
            'albedo_adj': albedo_adj
        }))
    zom_adj_3_1 = ee.Image(std_elev).min(200)
    zom_adj_3 = zom_adj_2.expression('b()+Czom_adj*(3*pow(sin(pi/2*zom_adj_3_1/200), 3))*((b()/7)+0.3)', {
        'Czom_adj': czom_adj,
        'pi': math.pi,
        'zom_adj_3_1': zom_adj_3_1
    })\
        .where(snow_water_flag.eq(2).Or(land_use.eq(81)).Or(land_use.eq(82)), zom_adj_2)

    # DEADBEEF
    print('\nzom_adj_3')
    # High ET polygon with CDL code 176 (Grassland/Pasture) to 71 (Grassland/herbaceous)
    print(zom_adj_3.rename('zom_adj_3')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01412, 42.84992), 30)
          .get('zom_adj_3').getInfo())
    # Low ET area with CDL code 37 (Other Hay/Non Alfalfa) to 82 (Cultivated crops)
    print(zom_adj_3.rename('zom_adj_3')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01086, 42.84766), 30)
          .get('zom_adj_3').getInfo())

    return(zom_adj_3)


def calculate_zom_adj(self):
    return calculate_zom_adj_general(
        self._std_elev,
        self._snow_water_flag,
        self.aerodynamic_roughness,
        self.land_use,
        self._wind_speed_200,
        self.albedo,
        self._albedo_adj,
        self.dem,
        self._tall_veg_flag,
        czom_adj=self.czom_adj_coeff
        )


def calculate_zom(self):
    """Calculates momentum roughness length (zom).

    .. topic:: References

        - "METRIC Applications Manual - Version 3.0",
          Allen R.G., Trezza R., Tasumi M., Kjaersgaard J., (2014)
        - "Land surface processes: vegetation", chapter in: "Land processes
          in atmospheric general circulation models", Perrier (1982)

    :param self: EEFlux object
    :return: momentum roughness length, extra resistance
    :rtype: ee.Image, ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Peter ReVelle, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    tall_crops_flag = self.tall_crops_flag
    grapes_mask = self.grapes_mask
    tall_crops_zom_toggle = ee.Image(self.tall_crops_zom_toggle)

    lai_min = self.leaf_area_index.max(0.2778)
    perrier_f = ee.Image.constant(0.6)

    landUseClass = [11, 12, 21, 22, 23, 24, 31, 41, 42, 43,
                    51, 52, 71, 72, 81, 82, 83, 84, 85, 86,
                    90, 94, 95]

    landUseZom = [50, 50, 500, 800, 1000, 2000, 200, 5000, 5000, 5000,
                  1000, 1000, 500, 300, 1200, 1200, 1200, 200, 500, 3600,
                  1000, 2000, 1000]

    ZoM = self.land_use.remap(landUseClass, landUseZom).divide(10000)

    # Zom for trees

    lai_distribution_factor_canopy = perrier_f\
        .multiply(2.0)\
        .where(
            perrier_f.lt(0.5),
            perrier_f.expression('pow(2*(1-b()), -1)')
        )

    # Reduce multiplier to better match height to LAI relationship for orchards and vineyard
    # Recommended by R. Allen 2/1/2022
    perrier_multiplier = ee.Image(2.5)
    perrier_multiplier = perrier_multiplier.where(tall_crops_flag.eq(1), 1.0)

    # Allen et al. (2014) - equation 2.1, originally from Perrier (1982)
    Perrier_ZoM = self.leaf_area_index.expression(
        '((1-exp(-lai_distribution_factor*b()/2))*exp(-lai_distribution_factor*b()/ 2))*(perrier_multiplier*b())',
        {'lai_distribution_factor': lai_distribution_factor_canopy,
         'perrier_multiplier': perrier_multiplier}
    ).max(0.005)

    # Changes made by IR - 8/18/2015
    # ZoM.eq(11).Or(ZoM.eq(12)).Or(SnowWater.gt(0)),#previous code

    # Ag land cover uses Allen et al. (2014) - equation 43
    ZoM = ZoM\
        .where(
            self.land_use.eq(81)
                .Or(self.land_use.eq(82))
                .Or(self.land_use.eq(83)), lai_min.expression('b()*0.018')
        )\
        .where(self.land_use.eq(86), lai_min.expression('b() * 0.50 * 0.12'))\
        .where(self.land_use.eq(41).Or(self.land_use.eq(42)).Or(self.land_use.eq(43))
               .Or(tall_crops_flag.eq(1).And(tall_crops_zom_toggle.eq(1)).And(grapes_mask.neq(1))), Perrier_ZoM) \
        .convolve(ee.Kernel.square(2.5, 'pixels')) \
        .where(
            self.land_use.eq(95),
            self.ndvi
                .expression('0.25 * max(0.01, b())')
        )\
        .where(
            self.land_use.eq(21)
                .And(self.ndvi.gt(0.7)),  # 2/1/22 R. Allen may recommend lowering NDVI threshold to 0.5
            0.01
        )

    ZoM = ZoM.toFloat()

    # DEADBEEF
    print('\nZoM')
    # High ET polygon with CDL code 176 (Grassland/Pasture) to 71 (Grassland/herbaceous)
    print(ZoM.rename('ZoM')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01412, 42.84992), 30)
          .get('ZoM').getInfo())
    # Low ET area with CDL code 37 (Other Hay/Non Alfalfa) to 82 (Cultivated crops)
    print(ZoM.rename('ZoM')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01086, 42.84766), 30)
          .get('ZoM').getInfo())

    return ZoM


def calculate_zom_with_water(self):
    """Calculates full momentum roughness length (zom) by adding improved zom estimate over water based on u200.

    :param self: EEFlux object
    :return: momentum roughness length
    :rtype: ee.Image, ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    zom = self.aerodynamic_roughness_nonwater

    # Zom for water
    # Allen et al. (2014) - page 10-8
    Water_ZoM = self._wind_speed_200_aero.expression(
        '2.4*pow(10,-7)*pow(b(), 2.55)').max(0.00005)

    zom = zom.where(self._snow_water_flag.eq(2), Water_ZoM).select([0], ['ZoM'])\

    return zom


def calculate_extra_aerodynamic_resistance(self):
    """Calculates extra aerodynamic resistance.

    .. topic:: References

        - "METRIC Applications Manual - Version 3.0"
          Allen R.G., Trezza R., Tasumi M., Kjaersgaard J., (2014)

    :param self: EEFlux object
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    # equation 15.3
    rextra = self._wind_speed_200.expression(
        '(0.013*pow(b(),3)-0.4351*pow(b(),2)+4.2748*b()-8.2835)')\
        .where(self._wind_speed_200.lt(2.6), 0)\
        .where(self._wind_speed_200.gt(15), 2.0)

    rextra = rextra.where(self.land_use.neq(52).Or(self.land_use.neq(71)), 0)\
        .select([0], ['rextra'])

    # DEADBEEF
    print('\nrextra')
    # High ET polygon with CDL code 176 (Grassland/Pasture) to 71 (Grassland/herbaceous)
    print(rextra.rename('rextra')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01412, 42.84992), 30)
          .get('rextra').getInfo())
    # Low ET area with CDL code 37 (Other Hay/Non Alfalfa) to 82 (Cultivated crops)
    print(rextra.rename('rextra')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01086, 42.84766), 30)
          .get('rextra').getInfo())

    return rextra
