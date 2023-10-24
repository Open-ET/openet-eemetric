# -*- coding: utf-8 -*-
"""
Calculate Surface Energy Balance

"""
import math
import ee
from . import net_radiation
from . import asce_et_reference_products
from . import common_products



def calculate_et_instant(self):
    """Calculate ET instant in mm/day.

    .. topic:: References

        - `"Satellite-Based Energy Balance for Mapping
          Evapotranspiration with Internalized Calibration (METRIC)—Model"
          <https://doi.org/10.1061/(ASCE)0733-9437(2007)133:4(380)>`_
          Allen R.G., Tasumi M., Trezza R., (2007)

    """
    # Allen et al. (2007) - equations 52, 53

    # DEADBEEF
    print('\nsoil_heat_flux')
    # High ET polygon with CDL code 176 (Grassland/Pasture) to 71 (Grassland/herbaceous)
    print(self.soil_heat_flux.rename('soil_heat_flux')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01412, 42.84992), 30)
          .get('soil_heat_flux').getInfo())
    # Low ET area with CDL code 37 (Other Hay/Non Alfalfa) to 82 (Cultivated crops)
    print(self.soil_heat_flux.rename('soil_heat_flux')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01086, 42.84766), 30)
          .get('soil_heat_flux').getInfo())

    # DEADBEEF
    print('\nsensible_heat_flux')
    # High ET polygon with CDL code 176 (Grassland/Pasture) to 71 (Grassland/herbaceous)
    print(self.sensible_heat_flux.rename('sensible_heat_flux')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01412, 42.84992), 30)
          .get('sensible_heat_flux').getInfo())
    # Low ET area with CDL code 37 (Other Hay/Non Alfalfa) to 82 (Cultivated crops)
    print(self.sensible_heat_flux.rename('sensible_heat_flux')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01086, 42.84766), 30)
          .get('sensible_heat_flux').getInfo())

    # DEADBEEF
    print('\nsurface_temperature')
    # High ET polygon with CDL code 176 (Grassland/Pasture) to 71 (Grassland/herbaceous)
    print(self.surface_temperature.rename('surface_temperature')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01412, 42.84992), 30)
          .get('surface_temperature').getInfo())
    # Low ET area with CDL code 37 (Other Hay/Non Alfalfa) to 82 (Cultivated crops)
    print(self.surface_temperature.rename('surface_temperature')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01086, 42.84766), 30)
          .get('surface_temperature').getInfo())

    return self.net_radiation.expression(
        '(3600*(b()-G-H)/((2.501 - 0.00236 * (Ts - 273.15)) * (pow(10,6))))',
        {
            'G': self.soil_heat_flux,
            'H': self.sensible_heat_flux,
            'Ts': self.surface_temperature
        }
    ).rename(['instant_eta'])


def calculate_etrf(self):
    """Compute instant ETrF adjusted with the radiation adjustment coefficient.

    .. topic:: References

        - `"Satellite-Based Energy Balance for Mapping
          Evapotranspiration with Internalized Calibration (METRIC)—Model"
          <https://doi.org/10.1061/(ASCE)0733-9437(2007)133:4(380)>`_
          Allen R.G., Tasumi M., Trezza R., (2007)

    """

    et_inst = calculate_et_instant(self)

    # DEADBEEF
    print('\net_inst')
    # High ET polygon with CDL code 176 (Grassland/Pasture) to 71 (Grassland/herbaceous)
    print(et_inst.rename('et_inst')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01412, 42.84992), 30)
          .get('et_inst').getInfo())
    # Low ET area with CDL code 37 (Other Hay/Non Alfalfa) to 82 (Cultivated crops)
    print(et_inst.rename('et_inst')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01086, 42.84766), 30)
          .get('et_inst').getInfo())

    cold_candidate = ee.Feature(self._cold_candidates.first())

    # TODO: Is there a way to avoid this reducer?
    instant_reference_et = self.instant_reference_etr\
        .reduceRegion(ee.Reducer.mean(), cold_candidate.geometry(), self.scale)\
        .toImage()

    # Allen et al. (2007) - equation 54
    etrf = et_inst.expression(
        '(b()/ETr)',
        {'ETr': instant_reference_et}
    ).select([0], ['etrf'])

    return etrf


def calculate_evaporative_fraction(self):
    """Return the evaporative fraction."""
    return self.net_radiation.expression(
        '(b()-G-H)/(b()-G)',
        {
            'G': self.soil_heat_flux,
            'H': self.sensible_heat_flux
        }
    ).rename(['ef']).clamp(0.0, 1.0)


def daylight_hours(latitude, doy):
    """Compute the number of daylight hours.

    :param latitude: Latitude [radians]
    :param doy: day of year (julian date)
    :returns: daylight hours
    :rtype: ee.Image
    """
    latitude = ee.Image(latitude)
    return latitude.expression(
        '24.0/pi*acos(-tan(b())*tan(0.409*sin(2*pi*doy/365-1.39)))',
        {
            'pi': ee.Image.constant(math.pi),
            'doy': ee.Image.constant(doy)
        }
    )


def calculate_rn_slob(self, mountain=True):
    """Compute Slob Net Radiation.

    Computes Rn using Slob method (unpublished, c.f. de Bruin and Stricker, 1982).

    .. topic:: References

        - "METRIC Applications Manual - Version 3.0"
          Allen R.G., Trezza R., Tasumi M., Kjaersgaard J., (2014)

    """

    vapor_pressure_24 = self._p_air\
        .multiply(self.daily_specific_humidity)\
        .divide(self.daily_specific_humidity.multiply(0.378).add(0.622))\
        .select([0], ['ea'])

    cos_theta_daily = common_products.calculate_cos_theta_flat_daily(self)

    # TODO: make lat and lon class properties
    lat = ee.Image.pixelLonLat().select(['latitude']).multiply(math.pi/180)
    num_daylight_hrs = daylight_hours(lat, self._doy)

    # TODO: Should make daily and instant tranmissivity attributes for class
    TauB = net_radiation.calculate_direct_transmissivity(self._p_air, cos_theta_daily, vapor_pressure_24)
    TauD = net_radiation.calculate_diffuse_transmissivity(TauB)
    transmissivity = TauB.add(TauD).rename(['Tsw'])

    # TODO: the 0.5 is the daylength weight
    Rnl_hot = ee.Image(140.0).multiply(0.5).add(ee.Image((1 - 0.5) * 180)).multiply(transmissivity)
    Rnl_cold = ee.Image(115.0).multiply(0.5).add(ee.Image((1 - 0.5) * 145)).multiply(transmissivity)

    # This is 'r' in the METRIC mountain model
    bb_emiss = common_products.calculate_broad_band_emissivity(self.albedo, self.ndvi, self.leaf_area_index)

    lapse = self._total_lapse

    lapsed_ts_cold = self._ts_cold_pixels.subtract(lapse)

    # TODO: Why does EEFlux have _kc_cold_pixels and cold_pixel_etrf?  Could be buggy
    ts_dem_dry = self._ts_dem_hot_pixels.expression(
        'b() + kc_hot * ((b() - ts_dem_cold)/(kc_cold - kc_hot))',
        {
            'ts_dem_cold': self._ts_dem_cold_pixels,
            'kc_cold': self._kc_cold_pixels,
            'kc_hot': self._kc_hot_pixels
        }
    )
    # TODO: factor out?
    ts_dry = self._ts_hot_pixels.add(ts_dem_dry.subtract(self._ts_dem_hot_pixels))

    lapsed_ts_dry = ts_dry.subtract(lapse)

    radiation_longwave_in_flat = net_radiation.calculate_radiation_lw_incoming_flat(
        surface_temperature_dem_cold_pixels=lapsed_ts_cold,#self._ts_dem_cold_pixels,
        transmissivity=transmissivity
    )
    radiation_longwave_in_mountain = net_radiation.calculate_radiation_lw_incoming_mountain(
        surface_temperature_dem_cold_pixels=lapsed_ts_cold,#self._ts_dem_cold_pixels,
        transmissivity=transmissivity,
        slope=self._slope,
        broad_band_emissivity=bb_emiss,
        surface_temperature_terrain=self._surface_temperature_terrain
    )
    radiation_longwave_out = net_radiation.calculate_radiation_lw_outgoing(
        surface_temperature=self.surface_temperature,
        broad_band_emissivity=bb_emiss,
    )
    net_radiation_mountain_reduction = radiation_longwave_out.expression(
        '(b()-rl_in_mtn)/(b()-rl_in)',
        {
            'rl_in_mtn': radiation_longwave_in_mountain,
            'rl_in': radiation_longwave_in_flat
        }
    ).min(1.0).max(0.6)

    hot_candidate = ee.Feature(self._hot_candidates.first())
    cold_candidate = ee.Feature(self._cold_candidates.first())

    Rnl_hot = Rnl_hot.reduceRegion(
        reducer=ee.Reducer.max(),
        geometry=hot_candidate.geometry(),
        scale=self.scale
    ).toImage()
    Rnl_cold = Rnl_cold.reduceRegion(
        reducer=ee.Reducer.max(),
        geometry=cold_candidate.geometry(),
        scale=self.scale
    ).toImage()

    Rnl_pixel = self.surface_temperature\
        .subtract(lapsed_ts_cold)\
        .divide(
            lapsed_ts_dry.subtract(lapsed_ts_cold)
        ).multiply(
            Rnl_hot.subtract(Rnl_cold)
        ).add(
            Rnl_cold
        )

    Rnl_pixel = Rnl_pixel\
        .where(Rnl_pixel.lt(Rnl_cold), Rnl_cold)\
        .where(Rnl_pixel.gt(Rnl_hot), Rnl_hot)

    rso_daily = self._daily_sw_radiation_clear_sky

    # Where daylight hours > 3
    # TODO: program case where daylight hours < 3
    # Allen et al. (2007) - equation 2, modified later
    rn_daily = rso_daily.expression(
        '(1 - albedo_tall_vegetation) * b() * 24.0\
        / (effective_daylight_weight * 24.0 + (1 - effective_daylight_weight) * num_daylight_hrs)\
        - rnl * radiation_reduction',
        {
            'albedo_tall_vegetation': self.albedo_tall_vegetation,
            'effective_daylight_weight': ee.Image.constant(0.5),
            'num_daylight_hrs': num_daylight_hrs,
            'rnl': Rnl_pixel,
            'radiation_reduction': net_radiation_mountain_reduction
        }
    )
    # TODO: is there a better way to factor this function?  Yes but a lot of work.
    if mountain is False:
        rn_daily = rso_daily.expression(
            '(1 - albedo_tall_vegetation) * b() * 24.0\
            / (effective_daylight_weight * 24.0 + (1 - effective_daylight_weight) * num_daylight_hrs)\
            - rnl',
            {
                'albedo_tall_vegetation': self.albedo,
                'effective_daylight_weight': ee.Image.constant(0.5),
                'num_daylight_hrs': num_daylight_hrs,
                'rnl': Rnl_pixel
            }
        )

    return rn_daily


def calculate_et_ef(self):
    """Compute the ET using the evaporative fraction.

    .. topic:: References

        - "METRIC Applications Manual - Version 3.0"
          Allen R.G., Trezza R., Tasumi M., Kjaersgaard J., (2014)

    """

    # Units?
    rn_daily = calculate_rn_slob(self)

    # if land use > 79 use regular et24
    # if ET24_EF < et24 then use ET24_EF
    effective_daylight_weight = 0.5

    lat = ee.Image.pixelLonLat().select(['latitude']).multiply(math.pi / 180)
    num_daylight_hrs = daylight_hours(lat, self._doy)

    et_inst = calculate_et_instant(self)

    # Allen et al. (2014)
    et24_non_ag = et_inst.expression(
        'b() * (num_daylight_hrs * (1.0 - effective_daylight_weight) + 24.0 * effective_daylight_weight)\
         / (rn - g) * (rn_daily - g * (1.0 - effective_daylight_weight))',
        {
            'num_daylight_hrs': num_daylight_hrs,
            'effective_daylight_weight': effective_daylight_weight,
            'rn': self.net_radiation,
            'g': self.soil_heat_flux,
            'rn_daily': rn_daily
        }
    )

    # ET24 reduction based on ratio of ETrF to NDVI
    etrf = self.etrf_instant

    ET_stress_adjusted = etrf.expression(
        'where('
            'min((b()/max(ndvi, 0.2) * 0.90 + 0.05), 1.0),'
            'min((b()/max(ndvi, 0.2) * 0.90 + 0.05), 1.0) < 0.0,'
            '1.0'
        ') * et24_non_ag',
        {
            'ndvi': self.ndvi,
            'et24_non_ag': et24_non_ag,
        }
    )

    # Set limits for ET: ET <= 3*ETr & ET >= -3*ETr
    ET_stress_adjusted = ET_stress_adjusted\
        .max(self.daily_reference_etr.multiply(-3.0))\
        .min(self.daily_reference_etr.multiply(3.0))

    return ET_stress_adjusted


def evap_aerodynamic(self):
    """Computes ETrF aerodyanic for water bodies.

    .. topic:: References

        - "METRIC Applications Manual - Version 3.0"
          Allen R.G., Trezza R., Tasumi M., Kjaersgaard J., (2014)

    """
    vapor_pressure_24 = self._p_air\
        .multiply(self.daily_specific_humidity)\
        .divide(self.daily_specific_humidity.multiply(0.378).add(0.622))\
        .select([0], ['ea'])

    # Scale aerodynamic water/snow ET from instantaneous to daily
    # Allen et al. (2014) - page 10-8
    zom_w_inst = ee.Image(0).expression(
        '6.57E-7*pow(u10, 2.55)',
        {'u10': self.instant_wind_speed}
    ).max(ee.Image(0.00005))

    # Allen et al. (2014) - page 10-8
    zom_w_24 = ee.Image(0).expression(
        '6.57E-7*pow(u10, 2.55)',
        {'u10': self.daily_wind_speed}
    ).max(ee.Image(0.00005))

    # Allen et al. (2014) - equation 10.12
    rav_inst = zom_w_inst.expression(
        '((log(10.0/b()))*(log(10.0/b())))/(0.41*0.41*windspeed)',
        {'windspeed': self.instant_wind_speed}
    )

    # Allen et al. (2014) - equation 10.12
    rav_24 = zom_w_24.expression(
        '((log(10.0/b()))*(log(10.0/b())))/(0.41*0.41*windspeed)',
        {'windspeed': self.daily_wind_speed}
    )

    # Allen et al. (2014) - equation 10.4
    sat_vap_pressure = self.instant_air_temperature.add(273.15).expression(
        '0.6108*exp(17.27*(b()-273.15)/(b()-35.85))'
    ).where(
        self.instant_air_temperature.add(273.15).lt(275),
        self.instant_air_temperature.add(273.15).expression(
            '0.6108*exp(22.46*(b()-273.15)/(b()-0.53))'
        )
    )

    # Allen et al. (2014) - equation 10.4
    sat_vap_pressure_24_min = self.daily_air_temperature_min.expression(
        '0.6108*exp(17.27*(b()-273.15)/(b()-35.85))'
    ).where(
        self.daily_air_temperature_min.lt(275),
        self.daily_air_temperature_min.expression(
            '0.6108*exp(22.46*(b()-273.15)/(b()-0.53))'
        )
    )

    # Allen et al. (2014) - equation 10.4
    sat_vap_pressure_24_max = self.daily_air_temperature_max.expression(
        '0.6108*exp(17.27*(b()-273.15)/(b()-35.85))'
    ).where(
        self.daily_air_temperature_max.lt(275),
        self.daily_air_temperature_max.expression(
            '0.6108*exp(22.46*(b()-273.15)/(b()-0.53))'
        )
    )

    sat_vap_pressure_24 = sat_vap_pressure_24_min\
        .add(sat_vap_pressure_24_max)\
        .divide(2.0)

    # Allen et al. (2014) - equation 36
    air_density_inst = self._p_air.expression(
        'b() * 1000.0 / (1.01 * 287 * air_temperature)',
        {
            'air_temperature': self.instant_air_temperature.add(273.15),
        })

    # Allen et al. (2014) - equation 36
    air_density_24 = self._p_air.expression(
        'b() * 1000.0 / (1.01 * 287 * air_temperature)',
        {
            'air_temperature': self.daily_air_temperature_min
            .add(self.daily_air_temperature_max)
            .divide(2.0),
        }
    )

    # Allen et al. (2014) - equation 10.1
    evap_artificial_inst = sat_vap_pressure.expression(
        '(3600*air_density'
        '*((0.622*b()/(AtmPressure-0.378*b()))-(0.622*vapor_pressure/(AtmPressure-0.378*vapor_pressure)))'
        '/AerodynamicRaWater)',
        {
            'air_density': air_density_inst,
            'AtmPressure': self._p_air,
            'vapor_pressure': self._ea,
            'AerodynamicRaWater': rav_inst
        }
    )

    # Allen et al. (2014) - equation 10.13
    evap_artificial_24 = sat_vap_pressure_24.expression(
        '(86400*air_density'
        '*((0.622*b()/(AtmPressure-0.378*b()))-(0.622*vapor_pressure/(AtmPressure-0.378*vapor_pressure)))'
        '/AerodynamicRaWater)',
        {
            'air_density': air_density_24,
            'AtmPressure': self._p_air,
            'vapor_pressure': vapor_pressure_24,
            'AerodynamicRaWater': rav_24
        }
    )

    # Allen et al. (2014) - equation 14
    evap_aero_24 = self._evapor_water\
        .multiply(
            evap_artificial_24
            .divide(evap_artificial_inst)
            .clamp(1.0, 30.0)
        )

    return evap_aero_24


def calculate_etrf_et24(self):
    """Compute the surface energy balance by using all the components.

    :param self: EEFlux object
    :rtype: ee.Image
    """

    et24_non_ag = calculate_et_ef(self)

    etrf = self.etrf_instant

    # DEADBEEF
    print('\netrf')
    # High ET polygon with CDL code 176 (Grassland/Pasture) to 71 (Grassland/herbaceous)
    print(etrf.rename('etrf')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01412, 42.84992), 30)
          .get('etrf').getInfo())
    # Low ET area with CDL code 37 (Other Hay/Non Alfalfa) to 82 (Cultivated crops)
    print(etrf.rename('etrf')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01086, 42.84766), 30)
          .get('etrf').getInfo())

    evap_aero_24 = evap_aerodynamic(self)

    et24 = etrf.expression(
        'b()*ETr24',
        {'ETr24': self.daily_reference_etr}
    ).select([0], ['eta'])  # mm/day

    # DEADBEEF
    print('\net24')
    # High ET polygon with CDL code 176 (Grassland/Pasture) to 71 (Grassland/herbaceous)
    print(et24.rename('et24')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01412, 42.84992), 30)
          .get('et24').getInfo())
    # Low ET area with CDL code 37 (Other Hay/Non Alfalfa) to 82 (Cultivated crops)
    print(et24.rename('et24')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01086, 42.84766), 30)
          .get('et24').getInfo())

    # Limit ETrF_EF to not exceed ETrF_instant
    etrf24_non_ag = et24_non_ag.divide(
        self.daily_reference_etr
    ).where(
        et24_non_ag.divide(self.daily_reference_etr).gt(etrf).And(etrf.gt(0)),
        etrf
    ).where(
        et24_non_ag.divide(self.daily_reference_etr).lt(etrf).And(etrf.lt(0)),
        etrf
    ).min(
        1.99
    ).max(
        -1.99
    )

    # DEADBEEF
    print('\netrf24_non_ag')
    # High ET polygon with CDL code 176 (Grassland/Pasture) to 71 (Grassland/herbaceous)
    print(etrf24_non_ag.rename('etrf24_non_ag')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01412, 42.84992), 30)
          .get('etrf24_non_ag').getInfo())
    # Low ET area with CDL code 37 (Other Hay/Non Alfalfa) to 82 (Cultivated crops)
    print(etrf24_non_ag.rename('etrf24_non_ag')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01086, 42.84766), 30)
          .get('etrf24_non_ag').getInfo())


    # This adjustment modulates the application of EF in non-ag areas.
    # In essence, we combine ETrF24 and ETrF24_EF (non-ag) in proportion
    # to the ETrF24/ETrF_cold ratio.  ETrF24 is weighted higher when
    # ETrF24/ETrF_cold is high. When that ratio is low ETrF_EF is weighted higher

    # Then we scale the ETrF_non_ag by the ratio of the ETrF to ETrF_co
    etrf24_non_ag = etrf24_non_ag.expression(
        'max(0, etrf24) * max(0, min(etrf24/etrf_cold, 1))'
        '+ b() * (1 - max(0, min(etrf24, etrf_cold)) / etrf_cold)',
        {'etrf_cold': self._kc_cold_pixels, 'etrf24': etrf}
    )

    # DEADBEEF
    print('\netrf24_non_ag')
    # High ET polygon with CDL code 176 (Grassland/Pasture) to 71 (Grassland/herbaceous)
    print(etrf24_non_ag.rename('etrf24_non_ag')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01412, 42.84992), 30)
          .get('etrf24_non_ag').getInfo())
    # Low ET area with CDL code 37 (Other Hay/Non Alfalfa) to 82 (Cultivated crops)
    print(etrf24_non_ag.rename('etrf24_non_ag')
          .reduceRegion(ee.Reducer.first(), ee.Geometry.Point(-110.01086, 42.84766), 30)
          .get('etrf24_non_ag').getInfo())

    et24_non_ag = etrf24_non_ag.multiply(self.daily_reference_etr)

    # Place the different ETs according to land use
    et24 = et24.where(
        self.land_use.lt(80).And(self._snow_water_flag.eq(0)),
        et24_non_ag
    ).where(
        self._snow_water_flag.gt(0),
        evap_aero_24
    ).rename(['eta'])

    etrf_24 = et24.divide(self.daily_reference_etr).rename(['etrf'])

    etrf_24 = etrf_24.where(self._snow_water_flag.eq(1), etrf_24.min(0.5))

    return etrf_24.addBands(et24)
