# -*- coding: utf-8 -*-
"""Module that holds the functions to calculate the soil water balance.

:authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
"""

import math
from . import common_products
from . import asce_et_reference_products
import ee


def daily_precip_etr(self):
    """

    :authors: Philip Blankenau
    """
    spinning_days = self._SOIL_WATER_BALANCE_SPINNING_DAYS
    overpass_date = ee.Date(self.image.get('system:time_start'))
    daily_etr_series = self.daily_reference_etr_series
    daily_precip_series = self.daily_weather_series\
        .select('daily_precipitation')

    daily_precip_etr_series = daily_precip_series.combine(daily_etr_series)

    # This ensures that the system:start_time is in epoch time
    daily_precip_etr_series = daily_precip_etr_series.map(
        lambda image: image.set({
            'system:time_start': ee.Date(
                ee.Image(image).get('system:time_start')
                )\
            .millis()
            })
        )

    daily_precip_next_series = self.daily_weather_series\
        .select('daily_precipitation')\
        .filterDate(
            overpass_date.advance(-spinning_days + 1, 'day'),
            overpass_date.advance(1, 'day')
            )

    daily_precip_next_series = daily_precip_next_series.map(
        lambda image: image.set({
            'system:time_start': ee.Date(
                ee.Image(image).get('system:time_start')
                )\
                .advance(-1, 'day')\
                .millis()
            }).rename(['precip_next'])
        )

    join = ee.Join.inner()
    time_stamp_filter = ee.Filter.equals(
        leftField='system:time_start',
        rightField='system:time_start'
        )

    joined = join\
        .apply(daily_precip_etr_series, daily_precip_next_series, time_stamp_filter)\
        .map(lambda feat: ee.Image.cat([feat.get('primary'), feat.get('secondary')]))

    return joined


def calculate_soil_water_balance(self):
    """
    Computes soil water balance

    .. topic:: References

        - `"Skin layer evaporation to account for small precipitation events
          —An enhancement to the FAO-56 evaporation model"
          <https://doi.org/10.1016/j.agwat.2011.08.008>`_
          Allen R.G., (2011)
        - `"FAO Irrigation and Drainage Paper No. 56"
          <https://www.kimberly.uidaho.edu/water/fao56/fao56.pdf>`_
          Allen R.G., Pereira L.S., Raes D., Smith M., (1998)

    :param img: Landsat image to be processed
    :return: Ke
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    daily_precip_etr_product = daily_precip_etr(self)
    data_list = daily_precip_etr_product.toList(100)

    fc = self.soil_field_capacity
    wp = self.soil_wilting_point
    awc = fc.subtract(wp)

    # Effective depth of the surface soil subject to drying to 0.5 qWP by way of evaporation [m]
    # Units of Ze are m.  Ze generally has a value of 0.10 to 0.15 m (FAO-56).  We have elected to use 0.10 m here.
    ze = 0.10  # TODO: Use ze reducer: sqrt(ETo/5)?  Useful for winter months

    # Allen et al. (1998) equation 73
    TEW = fc.expression('1000*(b()-0.5*WP)*Ze', {'WP': wp, 'Ze': ze})

    # REW (readily evaporable water) (mm)
    REW = awc.expression('0.8 + 54.4 * b()')  # TODO: Where did this come from?
    REW = REW.where(REW.gt(TEW), TEW)
    # TODO: alternative REW = min((2 + (TEW/3), (0.8 * TEW))

    # Initial water content 1= dry, 2 = wet
    IWC = ee.Image(1)

    # Coefficients for Skin Layer Retention Efficiency  Allen (2011).
    C0 = ee.Image(0.8)  # TODO: where are we getting this value?
    C1 = C0.expression('2*(1-b())')

    # Ke max are 1.2 for use with ETo and 1.0 for use with ETr
    Ke_max = ee.Image(1.0)

    # Fraction Precip to Evap Today
    FractPtoEvap = ee.Image(0.5)

    # Initilization of water content based
    # on dry or wet soil water balance
    De_prev = TEW.where(IWC.eq(2), ee.Image(0)).select([0], ['De'])
    D_REW_prev = REW.min(De_prev).select([0], ['D_REW'])

    # Coefficient describing the effectiveness of the skin layer in capturing
    # and retaining P and I additions.

    # Allen (2011) - equation 15
    c_eff_prev = De_prev.expression(
        "C0+C1*(1-b()/TEW)",
        {'C0': C0, 'C1': C1, 'TEW': TEW}
        )\
        .min(1)\
        .select([0], ['c_eff_prev'])

    # Initial element of the iteration
    first = ee.List([ee.Image(De_prev.addBands([D_REW_prev, c_eff_prev]))])

    def iterator(currentElement, list_of_products):

        # Explicit casting here
        firstElement = ee.Image(ee.List(list_of_products).get(-1))
        currentElement = ee.Image(currentElement)

        # Fraction of day in stage 1 evaporation
        # Allen (2011) - equation 12
        ft = REW.expression(
            "(b()-D_REW_prev)/(ke_max * etr)",
            {
                'D_REW_prev': firstElement.select('D_REW'),
                'REW': REW,
                'ke_max': Ke_max,
                'etr': currentElement.select('daily_reference_etr')
                }
            ).clamp(0.0, 1.0)

        # Evaporation reduction coefficient (proportional to water remaining in layer)
        # Allen et al. (1998) - equation 74
        kr = TEW.expression(
            "(b() - De_prev)/(b() - REW)",
            {
                'De_prev': firstElement.select('De'),
                'REW': REW
                }
            ).clamp(0.0, 1.0)

        # Soil evaporation coefficient
        # Allen (2011) - equation 13b
        Ke = ft.expression(
            "(b() + (1 - b()) * kr) * ke_max",
            {
                'kr': kr,
                'ke_max': Ke_max
                }
            ).select([0], ['ke'])

        # Soil evaporation
        Es = Ke.multiply(currentElement.select('daily_reference_etr'))

        # The cumulative depth of evaporation (mm)
        # Allen et al. (1998) - equation 77
        De = firstElement.select('De')\
            .subtract(
                FractPtoEvap
                .multiply(ee.Image(currentElement.select('precip_next')))
                .add(
                    ee.Image(1)
                    .subtract(FractPtoEvap)
                    .multiply(currentElement.select('daily_precipitation'))
                    )
                )\
            .add(Es)\
            .select([0], ['De'])

        De = De.min(TEW).max(0)

        # Depletion of the skin layer at the end of the time step , mm
        # Allen (2011) - equation 14
        D_REW = firstElement.select('D_REW')\
            .subtract(
                FractPtoEvap
                .multiply(currentElement.select('precip_next'))
                .add(
                    ee.Image(1)
                    .subtract(FractPtoEvap)
                    .multiply(currentElement.select('daily_precipitation'))
                    )
                .multiply(firstElement.select('c_eff_prev'))
                )\
            .add(Es)\
            .select([0], ['D_REW'])

        D_REW = D_REW.min(REW).max(0)

        # Efficiency of P and I additions to the skin layer
        # Allen (2011) - equation 15
        c_eff = De.expression(
            "C0+C1*(1-b()/TEW)",
            {'C0': C0, 'C1': C1, 'TEW': TEW}
            )\
            .min(1)\
            .select([0], ['c_eff_prev'])

        products = ee.Image(currentElement.addBands([De, D_REW, c_eff, Ke]))

        return ee.List(list_of_products).add(products)

    iterated_ke = ee.List(data_list.iterate(iterator, first))

    ke = ee.Image(iterated_ke.get(-1)).select('ke')

    return ke
