# -*- coding: utf-8 -*-
"""Module that has the net radiation computation.



:authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
"""

import math
import ee
from . import surface_temperature
from . import common_products


def radiation_adjustment_coefficient(self):
    return radiation_adjustment_coefficient_general(
        calculate_instant_rso_flat(self),
        self._instant_incoming_sw_clear_sky,
        calculate_daily_rso_flat(self),
        calculate_daily_rso(self)
        )


def radiation_adjustment_coefficient_general(rso_instant_flat, rso_instant_mountain, rso_daily_flat, rso_daily_mountain):
    rad_adj_coeff = rso_instant_flat.expression(
        '(b()/Rso_inst*Rso_24/Rso_24_flat)',
        {
            'Rso_inst': rso_instant_mountain,
            'Rso_24': rso_daily_mountain,
            'Rso_24_flat': rso_daily_flat
            }
        )

    rad_adj_coeff = rad_adj_coeff\
        .where(rad_adj_coeff.gt(1.5), 1.5)\
        .rename(['rad_adj_coeff'])

    return rad_adj_coeff


def calculate_daily_extraterr_radiation(image, dem, slope, aspect, doy, ra_min):
    doy = ee.Image.constant(doy)

    lat = ee.Image.pixelLonLat().select(['latitude']).multiply(math.pi/180)

    # Convert slope to radians
    slope = slope.multiply(math.pi/180)

    def hour_angle(time):
        return 15 * (time-12.0) * (math.pi/180)

    time = [(0.5*i) + 0.25 for i in range(0, 48)]

    sun_hour_angles = ee.Image([hour_angle(t) for t in time])

    delta = doy.multiply(2 * math.pi / 365).subtract(1.39).sin().multiply(0.409)

    # TODO: the expressions below could be handled by separate functions e.g. cos_theta

    x = lat.expression('sin(delta)*sin(b())*cos(slope)-sin(delta)*cos(b())*sin(slope)*cos((aspect-180)*pi/180)', {
        'delta': delta,
        'slope': slope,
        'aspect': aspect,
        'pi': math.pi
    })

    y = lat.expression('cos(delta)*cos(b())*cos(slope)+cos(delta)*sin(b())*sin(slope)*cos((aspect-180)*pi/180)', {
        'delta': delta,
        'slope': slope,
        'aspect': aspect,
        'pi': math.pi
    })

    z = slope.expression('cos(delta)*sin(b())*sin((aspect-180)*pi/180)', {
        'delta': delta,
        'aspect': aspect,
        'pi': math.pi
    })

    Ra_24_1 = x.expression('(b()+y*cos(sun_hour_angles)+z*sin(sun_hour_angles))', {
        'y': y,
        'sun_hour_angles': sun_hour_angles,
        'z': z
    })\
        .where(lat.expression('(sin(delta)*sin(b())+cos(delta)*cos(b())*cos(sun_hour_angles))', {
            'delta': delta,
            'sun_hour_angles': sun_hour_angles
        }).lte(0), 0)\
        .where(x.expression('(b()+y*cos(sun_hour_angles)+z*sin(sun_hour_angles))', {
            'y': y,
            'sun_hour_angles': sun_hour_angles,
            'z': z
        }).lte(0), 0)

    Ra_24_2 = Ra_24_1.reduce(ee.Reducer.sum())
    Ra_24_temp = Ra_24_2.expression('b()*0.5*(1+0.033*cos(doy*2*pi/365))*1367/24', {
        'doy': doy,
        'pi': math.pi
    })

    Ra_24 = lat.expression(
        'ra_min*1367.0/pi*(1+0.033*cos(doy*2*pi/365.0))*(acos(-tan(b())\
        *tan(delta))*sin(b())*sin(delta)+cos(b())*cos(delta)*sin(acos(-tan(b())\
        *tan(delta))))/cos(slope)', {
            'ra_min': ra_min,
            'pi': math.pi,
            'doy': doy,
            'delta': delta,
            'slope': slope
        })\
        .where(Ra_24_temp.gt(lat.expression(
            'ra_min*1367.0/pi*(1+0.033*cos(doy*2*pi/365.0))*(acos(-tan(b())\
            *tan(delta))*sin(b())*sin(delta)+cos(b())*cos(delta)*sin(acos(-tan(b())\
            *tan(delta))))', {
                'ra_min': ra_min,
                'pi': math.pi,
                'doy': doy,
                'delta': delta
        })), Ra_24_temp.expression('(b()/cos(slope))', {
            'slope': slope
            }))

    return Ra_24


def calculate_instant_rso(self):

    rso_inst_flat = calculate_instant_rso_flat(self)

    lat = ee.Image.pixelLonLat().select(['latitude']).multiply(math.pi / 180)
    lon = ee.Image.pixelLonLat().select(['longitude']).multiply(math.pi / 180)

    TauB = calculate_direct_transmissivity(
        self._p_air,
        self._cos_theta,
        self._ea,
        clearness_coeff=1.0)

    TauD = calculate_diffuse_transmissivity(TauB)

    scene_date = ee.Algorithms.Date(self.image.get("system:time_start"))
    hour = ee.Number(scene_date.getFraction('day')).multiply(24.0)

    solar_time = common_products.calculate_solar_time(hour, self._doy, lon)

    delta = self._doy.multiply(2 * math.pi / 365)\
        .subtract(1.39).sin().multiply(0.409)

    Rso_inst = TauB.expression(
        'b()*1367*(1+0.033*cos(doy*2*pi/365))*cos_theta_mm\
        +TauD*1367*(1+0.033*cos(doy*2*pi/365))*cos(pi/2-asin(sin(lat)\
        *sin(delta)+cos(lat)*cos(delta)*cos(pi/12*(img_time-12))))\
        *(0.75+0.25*cos(slope)-0.5*(slope)/pi)\
        +Rso_flat*terrain_albedo*(1-(0.75+0.25*cos(slope)-0.5*(slope)/pi))', {
            'doy': self._doy,
            'pi': math.pi,
            'cos_theta_mm': self._cos_theta_mountain,
            'TauD': TauD,
            'lat': lat,
            'delta': delta,
            'img_time': solar_time,
            'slope': self._slope.multiply(math.pi/180),
            'Rso_flat': rso_inst_flat,
            'terrain_albedo': ee.Image.constant(0.2)  # TODO: This tuning parameter shouldn't be set here.
        }).rename(['rso_inst'])

    return Rso_inst


def calculate_instant_rso_flat(self):

    TauB = calculate_direct_transmissivity(
        self._p_air,
        self._cos_theta,
        self._ea,
        clearness_coeff=1.0)

    TauD = calculate_diffuse_transmissivity(TauB)

    Rso = self._cos_theta.expression(
        '1367.0*b()*(1.0+0.033*cos(doy*2*pi/365.0))*Tsw',
        {
            'doy': self._doy,
            'pi': math.pi,
            'Tsw': TauB.add(TauD)
            }
        )

    return Rso


def calculate_daily_rso(self):

    lat = ee.Image.pixelLonLat().select(['latitude']).multiply(math.pi/180)

    daily_vapor_pressure = self._p_air\
        .multiply(self.daily_specific_humidity)\
        .divide(self.daily_specific_humidity.multiply(0.378).add(0.622))\
        .rename(['daily_vapor_pressure'])

    delta = self._doy.multiply(2 * math.pi / 365)\
        .subtract(1.39).sin().multiply(0.409)

    ra_24 = calculate_daily_extraterr_radiation(
        self.image,
        self.dem,
        self._slope,
        self._aspect,
        self._doy,
        ra_min=0.1
    )

    cos_theta_daily = common_products.calculate_cos_theta_flat_daily(self)

    KB_24 = calculate_direct_transmissivity(
        self._p_air,
        cos_theta_daily,
        daily_vapor_pressure
    )
    # TOOD: should KD_24 use cos_theta_mountain?
    KD_24 = calculate_diffuse_transmissivity(KB_24)

    Rso_24_flat = calculate_daily_rso_flat(self)

    Rso_24 = KB_24.expression(
        'b()*ra_24\
        +KD_24*1367.0/pi*(1+0.033*cos(2*pi/365*doy))\
        *(acos(-tan(lat)*tan(delta))*sin(delta)*sin(lat)\
        +cos(delta)*cos(lat)*sin(acos(-tan(lat)*tan(delta))))\
        *(0.75+0.25*cos(slope)-0.5*(slope)/pi)\
        +Rso_24_flat*terrain_albedo*(1-(0.75+0.25*cos(slope)-0.5*(slope)/pi))',
        {
            'ra_24': ra_24,
            'KD_24': KD_24,
            'pi': math.pi,
            'doy': self._doy,
            'lat': lat,
            'delta': delta,
            'slope': self._slope.multiply(math.pi/180),
            'Rso_24_flat': Rso_24_flat,
            'terrain_albedo': ee.Image.constant(0.2)
            }
        ).rename(['Rso_24'])
    return Rso_24


def calculate_daily_rso_flat(self):

    lat = ee.Image.pixelLonLat().select(['latitude']).multiply(math.pi/180)

    daily_vapor_pressure = self._p_air\
        .multiply(self.daily_specific_humidity)\
        .divide(self.daily_specific_humidity.multiply(0.378).add(0.622))\
        .rename(['daily_vapor_pressure'])

    delta = self._doy.multiply(2 * math.pi / 365)\
        .subtract(1.39).sin().multiply(0.409)

    cos_theta_daily = common_products.calculate_cos_theta_flat_daily(self)

    TauB = calculate_direct_transmissivity(
        self._p_air,
        cos_theta_daily,
        daily_vapor_pressure
    )

    TauD = calculate_diffuse_transmissivity(TauB)

    Rso_24_flat = TauB.expression(
        '(b()+KD_24)*1367/pi*(1+0.033*cos(2*pi/365*doy))\
        *(acos(-tan(lat)*tan(delta))*sin(delta)*sin(lat)\
        +cos(delta)*cos(lat)*sin(acos(-tan(lat)*tan(delta))))',
        {
            'KD_24': TauD,
            'pi': math.pi,
            'doy': self._doy,
            'lat': lat,
            'delta': delta
        }
    )

    return Rso_24_flat


def calculate_direct_transmissivity(air_pressure, cos_theta, vapor_pressure, clearness_coeff=1.0):
    '''TauB in the manual.'''
    # Allen et al. (2014) - equation 18
    direct_transmissivity = cos_theta.expression(
        '0.98 * exp(-0.00146*p_air / (b()*Kt) - 0.075*pow(((0.14*ea*p_air+2.1)/b()), 0.4))',
        {
            'Kt': clearness_coeff,
            'ea': vapor_pressure,
            'p_air': air_pressure
            }
        )
    return direct_transmissivity


def calculate_diffuse_transmissivity(direct_transmissivity):
    # Allen et al. (2014) - equation 19
    diffuse_transmissivity = direct_transmissivity\
        .multiply(-0.36)\
        .add(0.35)\
        .where(
            direct_transmissivity.lt(0.15),
            direct_transmissivity.multiply(0.82).add(0.18)
            )

    return diffuse_transmissivity


def calculate_rso_products(dem, doy, solar_time, cos_theta_mm, ea, p_air, TauB, TauD, Ra_24, Kt, terrain_albedo):

    lat = ee.Image.pixelLonLat().select(['latitude']).multiply(math.pi/180)
    slope = ee.Algorithms.Terrain(dem).select(['slope']).multiply(math.pi/180)
    delta = doy.multiply(2*math.pi/365).subtract(1.39).sin().multiply(0.409)

    Rso_inst_flat = TauB.expression(
        '(b()+TauD)*1367.0*(1+0.033*cos(doy*2*pi/365))\
        *cos(pi/2-asin(sin(lat)*sin(delta)+cos(lat)\
        *cos(delta)*cos(pi/12*(img_time-12))))', {
            'TauD': TauD,
            'doy': doy,
            'pi': math.pi,
            'lat': lat,
            'delta': delta,
            'img_time': solar_time
        }).select([0], ['Rso_inst_flat'])

    Rso_inst = TauB.expression(
        'b()*1367*(1+0.033*cos(doy*2*pi/365))*cos_theta_mm\
        +TauD*1367*(1+0.033*cos(doy*2*pi/365))*cos(pi/2-asin(sin(lat)\
        *sin(delta)+cos(lat)*cos(delta)*cos(pi/12*(img_time-12))))\
        *(0.75+0.25*cos(slope)-0.5*(slope)/pi)\
        +Rso_flat*terrain_albedo*(1-(0.75+0.25*cos(slope)-0.5*(slope)/pi))', {
            'doy': doy,
            'pi': math.pi,
            'cos_theta_mm': cos_theta_mm,
            'TauD': TauD,
            'lat': lat,
            'delta': delta,
            'img_time': solar_time,
            'slope': slope,
            'Rso_flat': Rso_inst_flat,
            'terrain_albedo': terrain_albedo
        }).select([0], ['Rso_inst'])

    KB_24 = p_air.expression(
        '0.98*exp(-0.00146*b()/Kt/(sin(0.85+0.3*lat\
        *sin(2*pi/365*doy-1.39)-0.42*pow((lat), 2)))\
        -0.075*pow((0.14*ea*b()+2.1)/(sin(0.85+0.3*lat\
        *sin(2*pi/365*doy-1.39)-0.42*pow((lat), 2))), 0.4))', {
            'Kt': Kt,
            'lat': lat,
            'pi': math.pi,
            'doy': doy,
            'ea': ea
        })

    KD_24 = KB_24.expression('0.18+0.82*b()')\
        .where(KB_24.gte(0.15), KB_24.expression('0.35-0.36*b()'))

    Rso_24_flat = KB_24.expression(
        '(b()+KD_24)*1367/pi*(1+0.033*cos(2*pi/365*doy))\
        *(acos(-tan(lat)*tan(delta))*sin(delta)*sin(lat)\
        +cos(delta)*cos(lat)*sin(acos(-tan(lat)*tan(delta))))', {
            'KD_24': KD_24,
            'pi': math.pi,
            'doy': doy,
            'lat': lat,
            'delta': delta
        })

    Rso_24 = KB_24.expression(
        'b()*ra_24\
        +KD_24*1367.0/pi*(1+0.033*cos(2*pi/365*doy))\
        *(acos(-tan(lat)*tan(delta))*sin(delta)*sin(lat)\
        +cos(delta)*cos(lat)*sin(acos(-tan(lat)*tan(delta))))\
        *(0.75+0.25*cos(slope)-0.5*(slope)/pi)\
        +Rso_24_flat*terrain_albedo*(1-(0.75+0.25*cos(slope)-0.5*(slope)/pi))', {
            'ra_24': Ra_24,
            'KD_24': KD_24,
            'pi': math.pi,
            'doy': doy,
            'lat': lat,
            'delta': delta,
            'slope': slope,
            'Rso_24_flat': Rso_24_flat,
            'terrain_albedo': terrain_albedo
        }).select([0], ['Rso_24'])

    rad_adj_coeff = Rso_inst_flat.expression('(b()/Rso_inst*Rso_24/Rso_24_flat)', {
        'Rso_inst': Rso_inst,
        'Rso_24': Rso_24,
        'Rso_24_flat': Rso_24_flat
    })
    rad_adj_coeff = rad_adj_coeff.where(rad_adj_coeff.gt(1.5), 1.5)\
        .select([0], ['rad_adj_coeff'])

    return Rso_inst_flat.addBands(Rso_inst).addBands(Rso_24).addBands(rad_adj_coeff)


def calculate_net_radiation_mountain(self):

    # TODO: figure out if spatial lapsing should be incorporated into ts_cold_lapsed for Rlin?
    cold_pixel_elev = ee.Feature(self._cold_candidates.first()).get('elevation')
    mountain_toggle = self._mt_toggle
    elev_for_lapse_rate_change = self._mt_lapse_elev

    lapse = surface_temperature.calculate_lapse_general(
        self.dem,
        ee.Image.constant(cold_pixel_elev),
        elev_for_lapse_rate_change,
        mountain_toggle=mountain_toggle,
        lapse_flat=self.lapse_flat,
        lapse_mtn=self.lapse_mtn
    )

    ts_cold_lapsed = lapse.expression(
        '-b() + ts_cold_pixel',
        {'ts_cold_pixel': self._ts_cold_pixels}
    )

    Rso_inst_flat = calculate_instant_rso_flat(self)
    Rso_inst = calculate_instant_rso(self)

    bb_emiss = common_products.calculate_broad_band_emissivity(self.albedo, self.ndvi, self.leaf_area_index)

    TauB = calculate_direct_transmissivity(self._p_air, self._cos_theta, self._ea)
    TauD = calculate_diffuse_transmissivity(TauB)
    Tsw = TauB.add(TauD).rename(['Tsw'])

    RLin = ts_cold_lapsed.expression(
        '0.85*pow((-log(bb_trans)), 0.09)*5.67*pow(10,-8)*pow(b(),4)\
        *(0.75+0.25*cos(slope)-0.5*(slope)/pi)\
        +(bb_emiss*(5.67*pow(10,-8))*pow(lst_terrain, 4))*(1-(0.75+0.25*cos(slope)-0.5*(slope)/pi))', {
            'bb_trans': Tsw,
            'slope': self._slope.multiply(math.pi/180),
            'pi': math.pi,
            'bb_emiss': bb_emiss,
            'lst_terrain': self._surface_temperature_terrain
        }).select([0], ['RLin'])

    Rso_adj = ee.Image.constant(0.0)

    rn = Rso_inst.expression(
        '((1-albedo)*b()+RLin-(bb_emiss*(5.67*pow(10,-8))*pow(lst,4))-((1-bb_emiss)*RLin))', {
            'albedo': self.albedo_tall_vegetation,
            'RLin': RLin,
            'bb_emiss': bb_emiss,
            'lst': self.surface_temperature
        })\
        .where((Rso_inst.divide(Rso_inst_flat)).lt(1.0).And(Rso_adj.eq(1)),
            Rso_inst.expression(
                '((1-albedo)*pow(b(),(1.0/2.0))*pow(Rso_inst_flat,(1.0/2.0))+RLin\
                -(bb_emiss*(5.67*pow(10,-8))*pow(lst,4))-((1-bb_emiss)*RLin))', {
                    'albedo': self.albedo_tall_vegetation,
                    'Rso_inst_flat': Rso_inst_flat,
                    'RLin': RLin,
                    'bb_emiss': bb_emiss,
                    'lst': self.surface_temperature
                }))\
        .where((Rso_inst.divide(Rso_inst_flat)).gte(1.0),
            Rso_inst.expression(
                '((1-albedo)*b()+RLin-(bb_emiss*(5.67*pow(10,-8))*pow(lst,4))-((1-bb_emiss)*RLin))', {
                    'albedo': self.albedo_tall_vegetation,
                    'RLin': RLin,
                    'bb_emiss': bb_emiss,
                    'lst': self.surface_temperature
                })).select([0], ['rn'])

    return rn


def calculate_net_radiation(self):
    """Computes surface radiation balance for net surface radiation flux (Rn).

    .. topic:: References

        - `"Satellite-Based Energy Balance for Mapping
          Evapotranspiration with Internalized Calibration (METRIC)—Model"
          <https://doi.org/10.1061/(ASCE)0733-9437(2007)133:4(380)>`_
          Allen R.G., Tasumi M., Trezza R., (2007)
        - "METRIC Applications Manual - Version 3.0"
          Allen R.G., Trezza R., Tasumi M., Kjaersgaard J., (2014)

    :param doy: Day of year
    :param elevation: Digital Elevation Model (m)
    :param datum: Mean Elevation (m)
    :param cos_theta: cos_theta
    :param ea: Near surface vapor pressure (kPa)
    :param lai: Leaf Area Index
    :param ndvi: Normalized Difference Vegetation Index
    :param albedo: Albedo
    :param lst: Surface Temperature (K)
    :param ts_cold: Cold pixel's ts lst value
    :return: Net Radiation
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """
    # Use same combined (elevation + spatial) lapse for net radiation as use for H calculation for consistency
    lapse = self._total_lapse

    ts_cold_lapsed = lapse.expression(
        '-b() + ts_cold_pixel', {'ts_cold_pixel': self._ts_cold_pixels}
    )

    TauB = calculate_direct_transmissivity(self._p_air, self._cos_theta, self._ea)
    TauD = calculate_diffuse_transmissivity(TauB)
    # Allen et al. (2014) - equation 17 & Allen et al. (2007) - equation 4
    Tsw = TauB.add(TauD).rename(['Tsw'])

    # Allen et al. (2007) - equations 24, 25
    RLin_flat = ts_cold_lapsed.expression(
        '0.85*pow((-1*log(Tsw)), 0.09)*5.67*pow(10,-8)*pow(b(),4)',
        {
            'Tsw': Tsw
        }).select([0], ['RLin'])

    # Broadband Emissivities
    BBEmiss = common_products.calculate_broad_band_emissivity(self.albedo, self.ndvi, self.leaf_area_index)

    # Outgoing longwave radiation (RL↑) Allen et al (2007) - equation 16
    RLout = self.surface_temperature.expression(
        'BBEmiss*5.67E-8*pow(b(),4)',
        {
            'BBEmiss': BBEmiss
        }).select([0], ['RLout'])

    # Allen et al. (2007) - equation 2
    Rn = self.albedo.expression(
        '((1-b())*1367.0*cos_theta*(1.0+0.033*cos(doy*2*pi/365.0))*Tsw)\
        +RLin-(BBEmiss*(5.67*pow(10,-8))*pow(LST,4))-((1-BBEmiss)*RLin)',
        {
            'cos_theta': self._cos_theta,
            'doy': self._doy,
            'pi': math.pi,
            'Tsw': Tsw,
            'RLin': RLin_flat,
            'BBEmiss': BBEmiss,
            'LST': self.surface_temperature
        })

    return RLin_flat, RLout, Rn


def calculate_radiation_lw_incoming_flat(
        surface_temperature_dem_cold_pixels, transmissivity):
    RLin = surface_temperature_dem_cold_pixels.expression(
        '0.85*pow((-1*log(Tsw)), 0.09)*5.67*pow(10,-8)*pow(b(),4)',
        {
            'Tsw': transmissivity
            }
        ).rename(['RLin'])

    return RLin


def calculate_radiation_lw_incoming_mountain(
        surface_temperature_dem_cold_pixels,
        transmissivity,
        slope,
        broad_band_emissivity,
        surface_temperature_terrain):
    '''
    Computes the incoming longwave radiation incoming adjusting for terrain.
    Slope in degrees.
    '''
    RLin = surface_temperature_dem_cold_pixels.expression(
        '0.85*pow((-log(bb_trans)), 0.09)*5.67*pow(10,-8)*pow(b(),4)\
        *(0.75+0.25*cos(slope)-0.5*(slope)/pi)\
        +(bb_emiss*(5.67*pow(10,-8))*pow(lst_terrain, 4))*(1-(0.75+0.25*cos(slope)-0.5*(slope)/pi))',
        {
            'bb_trans': transmissivity,
            'slope': slope.multiply(math.pi/180),
            'pi': math.pi,
            'bb_emiss': broad_band_emissivity,
            'lst_terrain': surface_temperature_terrain
            }
        ).rename(['RLin'])

    return RLin


def calculate_radiation_lw_outgoing(surface_temperature, broad_band_emissivity):
    # Outgoing longwave radiation (RL↑)  Equation (28)
    RLout = surface_temperature.expression(
        'BBEmiss*5.67E-8*pow(b(),4)',
        {
            'BBEmiss': broad_band_emissivity
            }
        ).rename(['RLout'])

    return RLout
