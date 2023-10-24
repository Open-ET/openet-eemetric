# -*- coding: utf-8 -*-
""" a and b calculation

:authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
"""

import ee
from .automated_pixel_selection import SCALE


def psi_momentum_traditional(z_stable, z_unstable, L):
    """Integrated stability correction for momentum transfer."""
    # equations 41, 43a, 44
    psi = L.expression(
        '-5*z2/L',
        {
            'z2': z_stable,
            'L': L
        }).where(L.lt(0), L.expression(
            '2*log((1+pow((1-16*z3/b()),0.25))/2)\
            +log((1+pow((1-16*z3/b()),0.5))/2)-2\
            *atan(pow((1-16*z3/b()),0.25))+0.5*3.14159265359',
            {
                'z3': z_unstable
            }))

    return psi


def psi_momentum_new(z_stable, z_unstable, L):
    """Integrated stability correction for momentum transfer.
    
    This function runs slightly faster than the traditional correction.
    """
    psi = L.expression(
        '-(z/b() + 0.66667 * (z/b() - 14.286) * exp(-3.5*z/b()) + 9.5239)',
        {'z': z_stable}
    ).where(
        L.lt(0),
        L.expression(
            '0.7 * (0.96 * log(1 - 4.5 * (z/b())))',
            {'z': z_unstable}
        )
    )

    return psi


def psi_momentum_piecewise(z_stable, z_unstable, L):
    """Integrated stability correction for sensible heat transfer."""

    zL = z_stable.divide(L)
    first_piece = zL.multiply(-5.2)

    psi_stable = first_piece.where(
        zL.gte(1.0).And(zL.lt(4.0)),
        zL.expression('-2.99 - 2.2123*b()')
    ).where(
        zL.gte(4.0).And(zL.lt(10.0)),
        zL.expression('-6.708 - 1.282*b()')
    ).where(
        zL.gte(10.0),
        zL.expression('-9.53 - 1.0*b()')
    )

    psi = psi_stable.where(
        L.lt(0),
        L.expression(
            '0.7 * (0.96 * log(1 - 4.5 * (z/b())))',
            {'z': z_unstable}
        )
    )

    return psi


def psi_heat_traditional(z, L):
    """Integrated stability correction for sensible heat transfer."""
    psi = L.expression(
        '-5*z2/b()',
        {
            'z2': z
        }).where(L.lt(0), L.expression(
            '2*log((1+pow((1-16*z2/b()),0.5))/2)',
            {
                'z2': z
            }))

    return psi


def psi_heat_new(z, L):
    """Integrated stability correction for sensible heat transfer.
    
    This function runs slightly faster than the traditional correction.
    """
    psi = L.expression(
        '-(pow((1 + 0.66667 * z/b()), (3/2.0)) + 0.667 * (z/b() - 14.286) * exp(-0.35 * z/b()) + 8.5239)',
        {'z': z}
    ).where(
        L.lt(0),
        L.expression(
            '1.03 * (0.96 * log(1 - 4.5 * (z/b())))',
            {'z': z}
        )
    )

    return psi


def calculate_gridded_dt(self):
    """
    Calculates a grid based dt function. A and B coefficient values are
    computed on a block by block basis. A and B coefficient values are then
    interpolated to create a raster surface of A and B coefficient values.

    .. topic:: References

        - `"Satellite-Based Energy Balance for Mapping
          Evapotranspiration with Internalized Calibration (METRIC)—Model"
          <https://doi.org/10.1061/(ASCE)0733-9437(2007)133:4(380)>`_
          Allen R.G., Tasumi M., Trezza R., (2007)

    :param img: Landsat image to be processed
    :param instant_ref_et: Instantaneous reference et (mm/h)
    :param self._wind_speed_200(): Windspeed at 200m (m/s)
    :param hot_candidates: Feature Collection that holds the hot candidates
    :param cold_candidates: Feature Collection that hold the cold candidates
    :param rn: Net Radiation (W/m^2)
    :param rextra: Extra resistance (s/m)
    :return: Gridded a and b values
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    def calculateDt(block):

        block = ee.List(block)
        hot_pixel = ee.Feature(block.get(1))
        cold_pixel = ee.Feature(block.get(0))

        # Trying to match what Babu did. This can change later.
        # convert the dictionary into an image and tag them as hot cold
        lai_hot = ee.Image.constant(hot_pixel.get('lai'))
        lai_cold = ee.Image.constant(cold_pixel.get('lai'))
        LAI_HC = lai_hot.addBands(lai_cold)\
            .select([0, 1], ['lai_hot', 'lai_cold'])

        ts_hot = ee.Image.constant(hot_pixel.get('surface_temperature'))
        ts_cold = ee.Image.constant(cold_pixel.get('surface_temperature'))
        Ts_HC = ts_hot.addBands(ts_cold)\
            .select([0, 1], ['ts_hot', 'ts_cold'])

        ts_dem_hot = ee.Image.constant(hot_pixel.get('surface_temperature_dem'))
        ts_dem_cold = ee.Image.constant(cold_pixel.get('surface_temperature_dem'))
        TsDEM_HC = ts_dem_hot.addBands(ts_dem_cold)\
            .select([0, 1], ['tsdem_hot', 'tsdem_cold'])

        dem_hot = ee.Image.constant(hot_pixel.get('elevation'))
        dem_cold = ee.Image.constant(cold_pixel.get('elevation'))
        DEM_HC = dem_hot.addBands(dem_cold)\
            .select([0, 1], ['elevation_hot', 'elevation_cold'])

        kc_hot = ee.Image.constant(hot_pixel.get('kc'))
        kc_cold = ee.Image.constant(cold_pixel.get('kc'))
        Kc_HC = kc_hot.addBands(kc_cold)\
            .select([0, 1], ['kc_hot', 'kc_cold'])

        rn_hot = ee.Image.constant(hot_pixel.get('net_radiation'))
        rn_cold = ee.Image.constant(cold_pixel.get('net_radiation'))
        Rn_HC = rn_hot.addBands(rn_cold)\
            .select([0, 1], ['rn_hot', 'rn_cold'])

        rextra_hot = ee.Image.constant(hot_pixel.get('rextra'))
        rextra_cold = ee.Image.constant(cold_pixel.get('rextra'))
        rextra_HC = rextra_hot.addBands(rextra_cold)\
            .select([0, 1], ['rextra_hot', 'rextra_cold'])

        instant_reference_et_hot = ee.Image.constant(
            hot_pixel.get('instant_etr')
            )
        instant_reference_et_cold = ee.Image.constant(
            cold_pixel.get('instant_etr')
            )
        instant_reference_et = instant_reference_et_hot\
            .addBands(instant_reference_et_cold)\
            .select([0, 1], ['etr_hot', 'etr_cold'])

        # Define a list
        # List is defined here to control the number of iterations
        # 7 iterations plus the initialization makes it 8 iterations
        number_of_iterations = ee.List(
            [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10])

        # TODO: Update Zom so does not use function assuming an agricultural pixel
        ZoM_HC = LAI_HC.expression('0.018*b()')\
            .where(LAI_HC.lt(0.2778), 0.005)\
            .select([0, 1], ['zom_hot', 'zom_cold'])

        LE_HC = Kc_HC.expression(
            'InstETr*b()*(2.501-0.002361*(Ts_HC-273))*(pow(10,6))/3600',
            {
                'InstETr': instant_reference_et,
                'Ts_HC': Ts_HC
            }).select([0, 1], ['le_hot', 'le_cold'])

        G_HC = LAI_HC.expression(
                '(0.1+0.17*exp(-0.55*b()))*Rn',
                {
                    'Rn': Rn_HC
                }).select([0, 1], ['g_hot', 'g_cold'])

        H_HC = Rn_HC.subtract(G_HC).subtract(LE_HC)\
            .select([0, 1], ['h_hot', 'h_cold'])

        z1 = ee.Image.constant(0.1)
        z2 = ee.Image.constant(2.0)
        z3 = ee.Image.constant(200.0)
        psi_z1 = ee.Image.constant(0)\
            .addBands(ee.Image.constant(0))\
            .select([0, 1], ['psi_z1_hot', 'psi_z1_cold'])
        psi_z2 = ee.Image.constant(0)\
            .addBands(ee.Image.constant(0))\
            .select([0, 1], ['psi_z2_hot', 'psi_z2_cold'])
        psi_z3 = ee.Image.constant(0)\
            .addBands(ee.Image.constant(0))\
            .select([0, 1], ['psi_z3_hot', 'psi_z3_cold'])

        dT_HC = ee.Image.constant(0).addBands(ee.Image.constant(0))\
            .select([0, 1], ['dt_hot', 'dt_cold'])

        a = ee.Image.constant(0).select([0], ['a'])
        b = ee.Image.constant(0).select([0], ['b'])

        L = ee.Image.constant(0).addBands(ee.Image.constant(0))\
            .select([0, 1], ['L_hot', 'L_cold'])

        rah_old = ee.Image.constant(0)

        # equation 33
        # TODO: Does this need to be recalculated again here?
        ZoM_HC = LAI_HC.expression('0.018*b()')\
            .where(LAI_HC.lt(0.2778), 0.005)

        # equation 38
        ustar = ZoM_HC.expression(
            '0.41*windspeed_200m*1/(log(200/b())-psi_z3)',
            {
                'windspeed_200m': self._wind_speed_200,
                'psi_z3': psi_z3
            })\
            .select([0, 1], ['ustar_hot', 'ustar_cold'])

        # equation 39
        rah = ustar.expression(
            '(log(z2/z1)-psi_z2+psi_z1)/(b()*0.41)',
            {
                'z2': z2,
                'z1': z1,
                'psi_z2': psi_z2,
                'psi_z1': psi_z1
            })\
            .select([0, 1], ['rah_hot', 'rah_cold'])

        # equations 5, 37
        density_HC = DEM_HC.expression(
            '1000*101.3*pow(((293-0.0065*b())/293),5.26)/1.01/293/287'
            )\
            .select([0, 1], ['density_hot', 'density_cold'])

        first = ee.List([
           ee.Image(H_HC.addBands([
               dT_HC, a, b, L, psi_z3, psi_z2, psi_z1, ustar, rah, rah_old, density_HC
               ]))
        ])

        def iterator(currentElement, iteration_list):

            # Explicit casting here
            firstElement = ee.Image(ee.List(iteration_list).get(-1))

            # equation 46
            dT_HC = H_HC.select(['h_hot', 'h_cold']).expression(
                'b()*rah/(density_HC*1004)',
                {
                    'rah': firstElement.select(['rah_hot', 'rah_cold']),
                    'density_HC': firstElement.select(['density_hot', 'density_cold'])
                }).select([0, 1], ['dt_hot', 'dt_cold'])

            # equation 50
            a = dT_HC.select(['dt_hot']).expression(
                '(b()-dT_C)/(TsDEM_H-TsDEM_C)',
                {
                    'dT_C': dT_HC.select(['dt_cold']),
                    'TsDEM_H': TsDEM_HC.select(['tsdem_hot']),
                    'TsDEM_C': TsDEM_HC.select(['tsdem_cold'])
                }).select([0], ['a'])

            # equation 51
            b = a.expression(
                '-1*b()*TsDEM_C+dT_C',
                {
                    'TsDEM_C': TsDEM_HC.select(['tsdem_cold']),
                    'dT_C': dT_HC.select(['dt_cold'])
                }).select([0], ['b'])

            # equation 40
            L = firstElement.select(['density_hot', 'density_cold']).expression(
                '-1004*b()*pow(ustar,3)*Ts_HC/(0.41*9.81*H)',
                {
                    'ustar': firstElement.select(['ustar_hot', 'ustar_cold']),
                    'Ts_HC': Ts_HC.select(['ts_hot', 'ts_cold']),
                    'H': H_HC
                }).where(H_HC.eq(0), -1000).select([0, 1], ['L_hot', 'L_cold'])

            L = L.where(L.gt(0), L.max(2.0))

            # equations 41, 43a, 44
            psi_z3 = L.expression(
                '-5*z2/L',
                {
                    'z2': z2,
                    'L': L
                }).where(L.lt(0), L.expression(
                    '2*log((1+pow((1-16*z3/b()),0.25))/2)\
                    +log((1+pow((1-16*z3/b()),0.5))/2)-2\
                    *atan(pow((1-16*z3/b()),0.25))+0.5*3.14159265359',
                    {
                        'z3': z3
                    })).rename(['psi_z3_hot', 'psi_z3_cold'])

            psi_z3 = firstElement.select(['psi_z3_hot', 'psi_z3_cold']).add(psi_z3).divide(2.0)

            # equation 42a, 43b, 45a
            psi_z2 = L.expression(
                '-5*z2/b()',
                {
                    'z2': z2
                }).where(L.lt(0), L.expression(
                    '2*log((1+pow((1-16*z2/b()),0.5))/2)',
                    {
                        'z2': z2
                    })).rename(['psi_z2_hot', 'psi_z2_cold'])

            psi_z2 = firstElement.select(['psi_z2_hot', 'psi_z2_cold']).add(psi_z2).divide(2.0)

            # equations 42b, 43c, 45b
            psi_z1 = L.expression(
                '-5*z1/b()',
                {
                    'z1': z1
                }).where(L.lt(0), L.expression(
                    '2*log((1+pow((1-16*z1/b()),0.5))/2)',
                    {
                        'z1': z1
                    })).rename(['psi_z1_hot', 'psi_z1_cold'])

            psi_z1 = firstElement.select(['psi_z1_hot', 'psi_z1_cold']).add(psi_z1).divide(2.0)

            # equation 38
            ustar = ZoM_HC.expression(
                '0.41*windspeed_200m*1/(log(200/b())-psi_z3)',
                {
                    'windspeed_200m': self._wind_speed_200,
                    'psi_z3': psi_z3
                }).select([0, 1], ['ustar_hot', 'ustar_cold'])

            # equation 39
            rah = ustar.expression(
                '(log(z2/z1)-psi_z2+psi_z1)/(b()*0.41)+rextra',
                {
                    'z2': z2,
                    'z1': z1,
                    'psi_z2': psi_z2,
                    'psi_z1': psi_z1,
                    'rextra': rextra_HC
                }).select([0, 1], ['rah_hot', 'rah_cold'])

            # equations 5, 37
            density_HC = DEM_HC.expression(
                '1000*101.3*pow(((293-0.0065*b())/293),5.26)\
                /1.01/(Ts_HC-dT_HC)/287',
                {
                    'Ts_HC': Ts_HC,
                    'dT_HC': dT_HC
                }).select([0, 1], ['density_hot', 'density_cold'])

            iterated_dt = H_HC.addBands([
                dT_HC, a, b, L, psi_z3, psi_z2, psi_z1, ustar, rah, density_HC
                ])

            return ee.List(iteration_list).add(iterated_dt)

        iterated_list = ee.List(number_of_iterations.iterate(iterator, first))

        block = hot_pixel.centroid(30)
        abWithLatLong = ee.Image(iterated_list.get(-1))\
            .select(['a', 'b', 'h_hot', 'h_cold'])\
            .addBands(ee.Image.pixelLonLat())

        return block.set(abWithLatLong.reduceRegion(
            ee.Reducer.first(), block.geometry(), SCALE))

    band_one = ee.List(self._image_raw.bandNames().get(0))
    projection = self._image_raw.select([band_one]).projection()

    def get_extra_data(candidate):

        sampled_bands = necessary_bands.sampleRegions(
            candidate.geometry(),
            None,
            scale=self.scale,
            projection=projection
        ).first()

        return candidate.copyProperties(sampled_bands)

    necessary_bands = self.net_radiation.addBands([self._rextra, self.instant_reference_etr])\
        .select([0, 1, 2], ['net_radiation', 'rextra', 'instant_etr'])

    cold_candidates = self._cold_candidates.map(get_extra_data)
    hot_candidates = self._hot_candidates.map(get_extra_data)

    blocks = ee.List(cold_candidates.toList(1000)).zip(hot_candidates.toList(1000))

    a_b_values = ee.FeatureCollection(blocks.map(calculateDt))

    coefficientsA = a_b_values.reduceColumns(
        ee.Reducer.robustLinearRegression(2, 1), ['longitude', 'latitude', 'a'])
    coefficientsB = a_b_values.reduceColumns(
        ee.Reducer.robustLinearRegression(2, 1), ['longitude', 'latitude', 'b'])

    a = ee.Image.pixelLonLat()\
        .select(['longitude'])\
        .multiply(ee.Image.constant((ee.Array(coefficientsA.get(
                'coefficients'))
            .get([0, 0]))))\
        .add(
            ee.Image.pixelLonLat()
            .select(['latitude'])
            .multiply(ee.Image.constant(ee.Array(coefficientsA.get(
                    'coefficients'))
                .get([1, 0]))))\
        .select([0], ['a'])
    b = ee.Image.pixelLonLat()\
        .select(['longitude'])\
        .multiply(ee.Image.constant((ee.Array(coefficientsB.get(
                'coefficients'))
            .get([0, 0]))))\
        .add(
            ee.Image.pixelLonLat()
            .select(['latitude'])
            .multiply(ee.Image.constant((ee.Array(coefficientsB.get(
                    'coefficients'))
                .get([1, 0])))))\
        .select([0], ['b'])

    a_single_block = ee.Image.constant(a_b_values.first().get('a')).select([0], ['a'])
    b_single_block = ee.Image.constant(a_b_values.first().get('b')).select([0], ['b'])

    h_hot = ee.Image.constant(a_b_values.first().get('h_hot')).select([0], ['h_hot'])
    h_cold = ee.Image.constant(a_b_values.first().get('h_cold')).select([0], ['h_cold'])

    single_block = ee.Image(a_single_block).addBands([ee.Image(b_single_block), ee.Image(h_hot), ee.Image(h_cold)])

    a_b_bool = a_b_values.size().lt(2)

    a = ee.Algorithms.If(
        a_b_bool,
        a_single_block,
        a
        )

    b = ee.Algorithms.If(
        a_b_bool,
        b_single_block,
        b
        )

    return single_block
