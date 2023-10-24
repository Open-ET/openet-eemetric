# -*- coding: utf-8 -*-

""" ASCE Reference ET related products.

:authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
"""

# pylint: disable=no-member

import math
import ee


def net_radiation_daily(vapor_pressure, albedo, rs, rso, tmin, tmax):
    """Returns net radiation.

    .. topic:: References

        - `"The ASCE Standardized Reference Evapotranspiration Equation"
          <https://www.kimberly.uidaho.edu/water/asceewri/ascestzdetmain2005.pdf>`_
          Walter et al., (2005)

    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    # equation 18
    fcd = (
        ee.Image(1.35)
        .multiply(rs.divide(rso))
        .subtract(0.35)
    ).clamp(0.05, 1.0)

    # equation 16
    rns = rs.multiply(ee.Image(1.0).subtract(albedo))

    # equation 17
    rnl = fcd.expression(
        '4.901E-9'
        '* b()'
        '* (0.34 - 0.14 * pow(vapor_pressure, 0.5))'
        '* ((pow(tmin, 4.0) + pow(tmax, 4.0)) / 2.0)',
        {
            'tmin': tmin,
            'tmax': tmax,
            'vapor_pressure': vapor_pressure,
        }
    )

    # equation 15
    return rns.subtract(rnl)


def rso_daily(ra, elevation):
    """Returns daily clear sky radiation.

    .. topic:: References

        - `"The ASCE Standardized Reference Evapotranspiration Equation"
          <https://www.kimberly.uidaho.edu/water/asceewri/ascestzdetmain2005.pdf>`_
          Walter et al., (2005)

    :param elevation: elevation (m)
    :param ra: extraterrestrial shortwave solar radiation (MJ m^-2 d^-1)
    :return: clear sky radiation (MJ m^-2 d^-1)
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    # equation 19
    return ra.multiply(ee.Image(0.75).add(elevation.multiply(0.00002)))


def ra_daily(doy):
    """Returns daily extraterrestrial shortwave radiation.

    .. topic:: References

        - `"The ASCE Standardized Reference Evapotranspiration Equation"
          <https://www.kimberly.uidaho.edu/water/asceewri/ascestzdetmain2005.pdf>`_
          Walter et al., (2005)

    :param doy: Day of year (julian date)
    :return: Daily extraterrestrial shortwave radiation (MJ m^-2 d^-1)
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    # equation 23
    dr = ee.Image(doy).expression(
        '1 + 0.033 * cos(2 * pi / 365.0 * b())',
        {'pi': math.pi}
    )

    # equation 24
    solar_declination = ee.Image(doy).expression(
        '0.409 * sin(2 * pi / 365.0 * b() - 1.39)',
        {'pi': math.pi}
    )

    # equation 22
    lat = ee.Image.pixelLonLat() \
        .select(['latitude']) \
        .multiply(math.pi / 180)

    # equation 27
    sunset_hour_angle = solar_declination.expression(
        'acos(-tan(lat) * tan(b()))',
        {'lat': lat}
    )

    # equation 21
    ra = sunset_hour_angle.expression(
        '(24.0/pi)'
        '* 4.92'
        '* dr'
        '* (b() * sin(lat) * sin(delta) + cos(lat) * cos(delta) * sin(b()))',
        {
            'pi': math.pi,
            'lat': lat,
            'delta': solar_declination,
            'dr': dr
        }
    )

    return ra


def asce_hourly_et(t_air, sph, rs, wind_speed, elevation, zw, doy, hour, reference_crop):
    """ Calculates ASCE hourly reference et for tall crops or for short reference.

    .. topic:: References

        - `"The ASCE Standardized Reference Evapotranspiration Equation"
          <https://www.kimberly.uidaho.edu/water/asceewri/ascestzdetmain2005.pdf>`_
          Walter et al., (2005)

    :param t_air: Air temperature (C)
    :param sph: Specific humidity (kg/kg)
    :param rs: Solar Radiation (W/m^2)
    :param wind_speed: Windspeed (m/s)
    :param elevation: Digital Elevation Model (m)
    :param zw: Sensor Height (m)
    :param doy: Day of year (integer)
    :param hour: Hour of the day for the image
    :param reference_crop: 'alfalfa' or 'grass'
    :return: Hourly ASCE reference ET for tall crop or short reference
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    lat = ee.Image.pixelLonLat().select(['latitude']).multiply(math.pi / 180)
    lon = ee.Image.pixelLonLat().select(['longitude']).multiply(math.pi / 180)

    t = t_air
    q = sph
    rs = rs.multiply(0.0036)
    uz = wind_speed

    # To match standardized form, psy is calculated from elevation based pair
    # TODO: Use function instead of writing out the expression.
    p_air = elevation.expression(
        '101.3 * pow((293.15 - 0.0065 * b()) / 293.15, 5.26)'
    )

    # equation 35
    psy = p_air.multiply(0.000665)
    # equation 37
    es = t.expression('0.6108*exp(17.27*b()/(b()+237.3))')
    # equation 36
    es_slope = es.expression(
        '4098*es/pow((t+237.3), 2)',
        {
            'es': es,
            't': t
        }
    )

    # actual vapor pressure from specific humidity
    # Reference: Ross, Rebecca J., and William P. Elliott.
    # "Tropospheric water vapor climatology and trends over North America:
    # 1973-93." Journal of Climate 9.12 (1996): 3561-3574.
    # To match standardized form, ea is calculated from elevation based air pressure
    ea = p_air.expression(
        'q*pair/(0.622+0.378*q)',
        {
            'pair': p_air,
            'q': q
        }
    )

    # Solar time at midpoint of period (Eqns 58, 57, 55)
    delta = ee.Image.constant(doy
                              .multiply(2*math.pi/365)
                              .subtract(1.39435)
                              .sin()
                              .multiply(0.40928))

    sc_b = doy.subtract(81).multiply(2*math.pi/364)

    sc = ee.Image.constant(sc_b
                           .multiply(2)
                           .sin()
                           .multiply(0.1645)
                           .subtract(sc_b.cos()
                                     .multiply(0.1255))
                           .subtract(sc_b.sin()
                                     .multiply(0.025)))

    omega = lon.expression(
        '(pi/12)*((t+(lon*12/pi)+sc)-12)',
        {
            'pi': math.pi,
            't': ee.Image.constant(hour),
            'lon': lon,
            'sc': sc
        })

    # Sunset hour angle (Eqn 59)
    omegas = lat.expression(
        'acos(-tan(lat)*tan(delta))',
        {
            'lat': lat,
            'delta': delta
        })

    # Solar time at start and end of period (Eqns 53 & 54)
    omega1 = omega.subtract(math.pi/24)
    omega2 = omega.add(math.pi/24)

    # Modify omega1 and omega2 at sunrise and sunset (Eqn 56)
    omega1 = omega1.max(omegas.multiply(-1)).min(omegas)
    omega2 = omega2.max(omegas.multiply(-1)).min(omegas)
    omega1 = omega1.min(omega2)

    # Extraterrestrial radiation (Eqn 48)
    theta = (lat
             .sin()
             .multiply(delta.sin())
             .multiply(omega2.subtract(omega1))
             .add(lat.cos()
                  .multiply(delta.cos())
                  .multiply(omega2.sin()
                            .subtract(omega1.sin()))))

    dr = ee.Image.constant(doy
                           .multiply(2*math.pi/365)
                           .cos()
                           .multiply(0.033)
                           .add(1))

    ra = theta.expression(
        '(12/pi)*gsc*dr*theta',
        {
            'pi': math.pi,
            'gsc': 4.92,
            'dr': dr,
            'theta': theta
        })

    # This is the full clear sky solar formulation
    # sin of the angle of the sun above the horizon (D.6 and Eqn 62)
    sin_beta = lat.expression(
        'sin(lat)*sin(delta)+cos(lat)*cos(delta)*cos(omega)',
        {
            'lat': lat,
            'delta': delta,
            'omega': omega
        }
    )

    # Precipitable water (Eqn D.3)
    w = p_air.expression(
        '0.14*ea*pair+2.1',
        {
            'pair': p_air,
            'ea': ea
        }
    )

    # Clearness index for direct beam radiation (Eqn D.2)
    # Limit sin_beta >= 0.01 so that KB does not go undefined
    kb = p_air.expression(
        '0.98*exp((-0.00146*pair)/(kt*sin_beta)-0.075*pow((w/sin_beta), 0.4))',
        {
            'pair': p_air,
            'kt': 1.0,
            'sin_beta': sin_beta.max(0.01),
            'w': w
        }
    )

    # Transmissivity index for diffuse radiation (Eqn D.4)
    kd = (
        kb
        .multiply(-0.36)
        .add(0.35)
        .min(
            kb.multiply(0.82)
              .add(0.18)
        )
    )

    # (Eqn D.1)
    rso = ra.multiply(kb.add(kd))

    # Cloudiness fraction (Eqn 45)
    beta = sin_beta.asin().max(0)

    # Assume that rs/rso is 1.0 at satellite overpass
    # Rso computed above is integrated for an hour
    # We need Rso instant instead
    fcd = ee.Image(1.0).clamp(0.3, 1).multiply(1.35).subtract(0.35)

    # Need to implement functionality to
    # get daytime value of fcd when beta > 0.3
    fcd = fcd.where(beta.lt(0.3), 1)
    #  Net long-wave radiation (Eqn 44)

    rnl = t.expression(
        '2.042E-10*fcd*(0.34-0.14*sqrt(ea))*pow((t+273.16), 4)',
        {
            'fcd': fcd,
            'ea': ea,
            't': t
        }
    )

    # Net radiation (Eqns 42 and 43)
    rn = rs.multiply(0.77).subtract(rnl)

    # Adjust coefficients for daytime/nighttime
    # ETr (tall reference)  ASCE Penman-Monteith parameters
    # ETo (short reference) ASCE Penman-Monteith parameters
    reference_crop_parameters = {
        'alfalfa': (66.0, 0.25, 0.04, 66.0, 1.70, 0.2),
        'grass': (37.0, 0.24, 0.1, 37.0, 0.96, 0.5)
    }

    cn_day, cd_day, g_rn_day, cn_night, cd_night, g_rn_night = reference_crop_parameters.get(reference_crop)

    # Nighttime is defined as when Rn < 0 (pg 44)
    cn = ee.Image.constant(cn_day)
    cd = ee.Image.constant(cd_day).where(rn.lt(0), cd_night)
    g_rn = ee.Image.constant(g_rn_day).where(rn.lt(0), g_rn_night)

    # Soil heat flux (Eqns 65 and 66)
    g = rn.multiply(g_rn)

    # Wind speed at 2 meters (Eqn 67)
    u2 = uz.expression(
        'uz*4.87/log(67.8*zw-5.42)',
        {
            'uz': uz,
            'zw': zw
        })

    # Hourly ETo (Eqn 1)
    et_hr = t.expression(
        '(0.408*slope*(rn-g)+(psy*cn*u2*(es-ea)/(t+273)))/(slope+psy*(cd*u2+1))',
        {
            'slope': es_slope,
            'rn': rn,
            'g': g,
            'psy': psy,
            'cn': cn,
            't': t,
            'u2': u2,
            'es': es,
            'ea': ea,
            'cd': cd
        }
    )

    reference = 'hourly_etr' if reference_crop == 'alfalfa' else 'hourly_eto'

    return et_hr.rename([reference])


def asce_daily_et(t_min, t_max, sph, rs, wind_speed, elevation, zw, doy, reference_crop):
    """ Calculates ASCE daily reference for tall crops or for short reference

    .. topic:: References

        - `"The ASCE Standardized Reference Evapotranspiration Equation"
          <https://www.kimberly.uidaho.edu/water/asceewri/ascestzdetmain2005.pdf>`_
          Walter et al., (2005)

    :param t_min: Minimum air temperature for the given doy(C)
    :param t_max: Maximum air temperature for the given doy(C)
    :param sph: Specific humidity (kg/kg)
    :param rs: Solar Radiation (W/m^2)
    :param wind_speed: Windspeed (m/s)
    :param elevation: Digital Elevation Model (m)
    :param zw: Sensor Height (m)
    :param doy: Day of year (integer)
    :param reference_crop: 'alfalfa' or 'grass'
    :return: Daily ASCE reference ET for tall crops or for short reference
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """
    p_air = elevation.expression('101.3*pow((293.15-0.0065*b())/293.15, 5.26)')

    # equation 35
    psy = p_air.multiply(0.000665)

    weather_image = t_min.addBands(
        t_max.addBands(sph.addBands(wind_speed.addBands(rs))))
    weather_image = weather_image.select(
        [0, 1, 2, 3, 4],
        ['tmmn', 'tmmx', 'sph', 'vs', 'srad'])

    # 5. Obtains a time series of weather data from GRIDMET
    # tmin tmax temperature  K to °C
    t = weather_image.expression(
        'addBands(b("tmmn", "tmmx"), (b("tmmn")+b("tmmx"))/2)-273.15')

    # Wind speed (Eqn 67)
    u2 = weather_image.expression(
        'b("vs")*4.87/log(67.8*zw-5.42)',
        {
            'zw': zw
        })

    # saturation vapor pressure at tmin and tmax
    # equation 37
    es_t = t.expression('0.6108*exp(17.27*b()/(b()+237.3))')

    # slope of the saturation vapor pressure-temperature curve (kPa °C-1)
    # equation 36
    slope = es_t.expression(
        '4098*b(2)/pow((t[2]+237.3), 2)',
        {
            't': t
        })

    # Atmospheric pressure
    atm_press = elevation.expression(
        '101.3*pow(((293.15-0.0065*b())/293.15), 5.26)')

    # mean actual vapor pressure from specific humidity
    # Reference: Ross, Rebecca J., and William P. Elliott.
    # "Tropospheric water vapor climatology and trends over North America:
    # 1973-93." Journal of Climate 9.12 (1996): 3561-3574.
    ea = weather_image.expression(
        'Atm_Press/(0.622/b("sph")+0.378)',
        {
            'Atm_Press': atm_press
        })

    ra = ra_daily(doy)

    rso = rso_daily(ra, elevation)

    rn = net_radiation_daily(
        ea,
        ee.Image(0.23),
        weather_image.select('srad').multiply(0.0864),
        rso,
        weather_image.select('tmmn'),
        weather_image.select('tmmx')
    )

    #  The Standardized Reference Evapotranspiration Equation ...
    #  Values for Cn and Cd Daily (Walter et al., 2005)
    #  ET0: Cn=900 amd Cd=0.34
    #  ETr: Cn=1600 amd Cd=0.38
    #  Adjust coefficients for daytime/nighttime
    #  ETo (short reference) ASCE Penman-Monteith parameters

    reference_crop_parameters = {
        'alfalfa': (1600, 0.38),
        'grass': (900, 0.34)
    }

    Cn, Cd = reference_crop_parameters.get(reference_crop)

    # equation 1
    ETreference = weather_image.expression(
        '(0.408*slope*Rn+(psy*Cn*u2*((es_t[0]+es_t[1])/2-ea)\
        /(t[2]+273)))/(slope+psy*(Cd*u2+1))',
        {
            't': t,
            'es_t': es_t,
            'Rn': rn,
            'slope': slope,
            'ea': ea,
            'psy': psy,
            'Cn': Cn,
            'Cd': Cd,
            'u2': u2
        })

    reference = 'daily_etr' if reference_crop == 'alfalfa' else 'daily_eto'

    return ETreference.rename([reference])

    # Coefficients 0.66528 convert Rs in W/m2 to MJ/m2/d
    # and apply the (1-albedo) multiplier where albedo is 0.23.
    # Coefficient 0.28424 converts wind speed at 10 m to 2 m over grass
    # and includes the ‘0.38’ Cd coef. of ASCE for Daily ETr for the
    # alfalfa reference.
    # Coefficient 1196.8 is the product of the conversion of
    # wind speed at 10 m to 2 m (0.74795) and the ‘1600’ Cn coef. of ASCE
    # for Daily ETr for the alfalfa reference.
    # Upper and lower limits of Rs/Rso (cloudiness estimate) are
    # limited to 0.3 to 1.0 as per ASCE.
    # Upper and lower limits of fcd are limited to 0.05 and 1.0 as per ASCE.


def instant_refet(self, reference_crop='alfalfa'):
    """
    Calls the asce_hourly_etr or asce_hourly_eto method with the Landsat image's date

    :param img: Landsat image to be processed
    :param elevation: Digital Elevation Model (m)
    :param t_air: Air temperature (C)
    :param sph: Specific humidity (kg/kg)
    :param rs: Solar Radiation (W/m^2)
    :param wind_speed:  Windspeed (m/s)
    :param flag: boolean True if ETr otherwise ETo
    :return: Instantaneous ETr or instantaneous ETo (mm/h)
    :rtype: ee.Image()
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    doyW = ee.Number(ee.Algorithms.Date(
        self.image.get("system:time_start"))
        .getRelative('day', 'year')).add(1).double()

    hourW = ee.Number(ee.Algorithms.Date(
        self.image.get("system:time_start"))
        .getFraction('day')).multiply(24)

    zw = 10
    InstETr = asce_hourly_et(
        self.instant_air_temperature,
        self.instant_specific_humidity,
        self.instant_incoming_sw_clear_sky,
        self.instant_wind_speed,
        self.dem,
        zw,
        doyW,
        hourW,
        reference_crop
        )\
        .max(0.001)

    return InstETr

