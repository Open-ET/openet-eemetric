# -*- coding: utf-8 -*-

""" Weather data used by EEFlux.

:authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
"""
# TODO: Consider transforming this into a 'data.py' or 'inputs.py' module and letting common_products
# contain really general functions.  This module would contain functions or classes that directly build
# METRIC inputs (land use, weather, dem...).
import ee
import math
from . import common_products
from . import asce_et_reference_products

def weather_interpolation(img, weather_collection):
    """ Helper function that is called by satellite_overpass_global function.
    Finds the closest timestamps for the weather data
    relative to landsat image's timestamp.
    Interpolates the weather data for satellite overpass time

    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    # weather_coll = weather_collection
    landsat_collection = ee.ImageCollection(ee.Image(img))
    weather_collection = ee.ImageCollection(weather_collection)
    # For each landsat scene, get nearest weather hourly
    # image before and after scene time
    weather_filter = ee.Filter.maxDifference(
        12 * 1000 * 60 * 60,
        "system:time_start",
        None,
        "system:time_start",
        None)

    weather_prev_filter = ee.Filter.And(
        weather_filter,
        ee.Filter.greaterThanOrEquals('system:time_start',
                                      None,
                                      'system:time_start'))

    weather_next_filter = ee.Filter.And(
        weather_filter,
        ee.Filter.lessThanOrEquals('system:time_start',
                                    None,
                                    'system:time_start'))

    landsat_collection = ee.ImageCollection(ee.Join.saveBest(
            'weather_prev_match', 'weather_prev_metric')
            .apply(landsat_collection,
                   weather_collection,
                   weather_prev_filter))

    landsat_collection = ee.ImageCollection(landsat_collection)

    landsat_collection = ee.ImageCollection(ee.Join.saveBest(
        'weather_next_match', 'weather_next_metric')
        .apply(landsat_collection, weather_collection, weather_next_filter))

    img = landsat_collection.first()

    # Landsat Image Time Parameters
    scene_time = ee.Number(img.get("system:time_start"))

    # Interpolate weather image at Landsat scene time
    weather_prev_image = ee.Image(img.get("weather_prev_match"))
    weather_next_image = ee.Image(img.get("weather_next_match"))
    weather_prev_time = ee.Number(weather_prev_image.get("system:time_start"))
    weather_next_time = ee.Number(weather_next_image.get("system:time_start"))

    # Calculate time ratio of Landsat image between weather images
    time_ratio_image = ee.Image.constant(
        scene_time.subtract(weather_prev_time)
        .divide(weather_next_time.subtract(weather_prev_time)))

    # Interpolate weather values at Landsat image time
    weather_image = weather_next_image.subtract(weather_prev_image)\
        .multiply(time_ratio_image).add(weather_prev_image)\
        .set({"system:time_start": scene_time, "system:time_end": scene_time})

    return weather_image


def calculate_overpass_cfsv2_weather(landsat_image):
    """Returns the instantaneous weather data at the moment of satellite overpass.

    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """
    weather_data_cfs = weather_interpolation(
        landsat_image, ee.ImageCollection('NOAA/CFSV2/FOR6H')).resample('bilinear')

    # CFSV2
    t_air = weather_data_cfs.expression(
        'b("Temperature_height_above_ground") - 273.15'
        )

    sph = weather_data_cfs.select('Specific_humidity_height_above_ground')

    rs = weather_data_cfs.select(
        'Downward_Short-Wave_Radiation_Flux_surface_6_Hour_Average'
        )

    wind_u = weather_data_cfs\
        .select('u-component_of_wind_height_above_ground')

    wind_v = weather_data_cfs\
        .select('v-component_of_wind_height_above_ground')

    wind_speed = ((wind_u.pow(2)).add(wind_v.pow(2))).sqrt()

    return ee.Image\
        .cat(t_air, sph, rs, wind_speed, wind_u, wind_v)\
        .rename([
            'instant_air_temperature',
            'instant_specific_humidity',
            'instant_sw_radiation',
            'instant_wind_speed',
            'instant_wind_speed_u',
            'instant_wind_speed_v'
            ])


def calculate_overpass_nldas_weather(landsat_image):
    """Returns the instantaneous weather data at the moment of satellite overpass.

    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """
    weather_data_nldas = weather_interpolation(
        landsat_image, ee.ImageCollection('NASA/NLDAS/FORA0125_H002')).resample('bilinear')

    # NLDAS
    t_air = weather_data_nldas.select('temperature')
    sph = weather_data_nldas.select('specific_humidity')
    rs = weather_data_nldas.select(["shortwave_radiation"])
    wind_u = weather_data_nldas.select(["wind_u"])
    wind_v = weather_data_nldas.select(["wind_v"])
    wind_speed = ((wind_u.pow(2)).add(wind_v.pow(2))).sqrt()

    return ee.Image\
        .cat(t_air, sph, rs, wind_speed, wind_u, wind_v)\
        .rename([
            'instant_air_temperature',
            'instant_specific_humidity',
            'instant_sw_radiation',
            'instant_wind_speed',
            'instant_wind_speed_u',
            'instant_wind_speed_v'
            ])


def calculate_overpass_global_weather(self):
    """Combines CFSv2 and NLDAS overpass weather data.

    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """
    if self.conus_only:
        nldas = calculate_overpass_nldas_weather(self._image_raw)
        # Mask out any partially masked pixels in NLDAS
        nldas = nldas.updateMask(nldas.mask().eq(1))

        t_air = nldas.select('instant_air_temperature')
        sph = nldas.select('instant_specific_humidity').max(0.0)
        wind_speed_u = nldas.select('instant_wind_speed_u').rename(['wind_speed_u']) \
            .max(0.0)
        wind_speed_v = nldas.select('instant_wind_speed_v').rename(['wind_speed_v']) \
            .max(0.0)
        solar_radiation = nldas.select('instant_sw_radiation').max(0.0)
        wind_speed = nldas.select('instant_wind_speed').max(0.0)
    else:
        cfsv2 = calculate_overpass_cfsv2_weather(self._image_raw)
        nldas = calculate_overpass_nldas_weather(self._image_raw)
        # Mask out any partially masked pixels in NLDAS
        nldas = nldas.updateMask(nldas.mask().eq(1))

        t_air = cfsv2\
            .select('instant_air_temperature')\
            .where(
                nldas.select('instant_sw_radiation').gte(-1),
                nldas.select('instant_air_temperature')
            )

        sph = cfsv2\
            .select('instant_specific_humidity')\
            .where(
                nldas.select('instant_sw_radiation').gte(-1),
                nldas.select('instant_specific_humidity')
            )\
            .max(0.0)

        wind_speed_u = cfsv2.select('instant_wind_speed_u')\
            .where(
                nldas.select('instant_sw_radiation').gte(-1),
                nldas.select('instant_wind_speed_u')
            )\
            .rename(['wind_speed_u'])\
            .max(0.0)

        wind_speed_v = cfsv2.select('instant_wind_speed_v')\
            .where(
                nldas.select('instant_sw_radiation').gte(-1),
                nldas.select('instant_wind_speed_v')
            )\
            .rename(['wind_speed_v'])\
            .max(0.0)

        solar_radiation = cfsv2\
            .select('instant_sw_radiation')\
            .where(
                nldas.select('instant_sw_radiation').gte(-1),
                nldas.select('instant_sw_radiation')
            )\
            .max(0.0)

        wind_speed = cfsv2\
            .select('instant_wind_speed')\
            .where(
                nldas.select('instant_sw_radiation').gte(-1),
                nldas.select('instant_wind_speed')
            )\
            .max(0.0)

    return ee.Image.cat(t_air, sph, solar_radiation, wind_speed, wind_speed_u, wind_speed_v)


def calculate_daily_weather_series_composite(self, conus_only=True):
    """Returns an image collection of daily weather for spinning days before the image date.

    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """
    spinning_days = 10
    date = ee.Algorithms.Date(self.image.get("system:time_start"))

    date_collection = ee.ImageCollection(
        [
            ee.Image(0.0).set({'system:time_start': date.advance(-spinning_days, 'day').advance(i, 'day')})
            for i
            in range(spinning_days + 1)
            ]
        )

    # Find the longitude of the image center in radians
    longitude = ee.Number(
        self.image
        .geometry()
        .centroid(30)
        .coordinates()
        .get(0)
        )\
        .multiply(math.pi / 180.0)

    def get_daily_weather_collection(date_image):
        date_image = ee.Image(date_image)
        date = ee.Date(date_image.get('system:time_start'))
        weather = calculate_daily_weather_composite(date, longitude, self._p_air, self.dem, conus_only=conus_only)
        weather = ee.Image(weather)

        return weather.set({'system:time_start': date})

    weather = ee.ImageCollection(date_collection.map(get_daily_weather_collection))
    weather = weather.filterDate(date.advance(-(spinning_days), 'day'), date.advance(1, 'day'))

    return weather

def calculate_daily_weather_cimis(date, air_pressure):
    """

    :authors: Philip Blankenau
    """
    cimis = ee.ImageCollection('projects/climate-engine/cimis/daily')

    cimis_daily_filtered = cimis\
        .filterDate(date.advance(-1, 'day'), date)

    cimis_daily = ee.Image(cimis_daily_filtered.first())

    # CIMIS only goes back to 1999 so earlier dates must use gridmet
    cimis_null = ee.Image.constant(-500).rename(['Tn'])
    cimis_null = cimis_null.addBands([
        cimis_null.rename(['Tx']),
        cimis_null.rename(['Rs']),
        cimis_null.rename(['U2']),
        cimis_null.rename(['Tdew']),
        ])

    cimis_daily = ee.Algorithms.If(
        cimis_daily_filtered.size().eq(1),
        cimis_daily.addBands(ee.Image.constant(1).rename(['cimis_toggle'])),
        cimis_null.addBands(ee.Image.constant(0).rename(['cimis_toggle']))
        )

    cimis_daily = ee.Image(cimis_daily)

    # Convert wind speed to 10 meter height to match gridded data sets.
    cimis_wind_speed = cimis_daily.select('U2').expression(
        'b()*log(67.8*zw-5.42)/4.87',
        {
            'zw': ee.Image.constant(10.0)
        })

    cimis_tmin = cimis_daily.select('Tn')\
        .add(273.15)\
        .resample('bilinear')\
        .where(cimis_daily.select('cimis_toggle').eq(0), -300)
    cimis_tmax = cimis_daily.select('Tx')\
        .add(273.15)\
        .resample('bilinear')\
        .where(cimis_daily.select('cimis_toggle').eq(0), -300)
    cimis_rs = cimis_daily.select('Rs')\
        .multiply(11.5740740741)\
        .resample('bilinear')\
        .max(0.0)\
        .where(cimis_daily.select('cimis_toggle').eq(0), -300)
    # Mask cimis rs to match the other layers
    cimis_rs = cimis_rs.updateMask(cimis_tmin.mask())
    cimis_wind_speed = cimis_wind_speed\
        .resample('bilinear')\
        .max(0.0)\
        .where(cimis_daily.select('cimis_toggle').eq(0), -300)
    cimis_sph = cimis_daily.select('Tdew')\
        .expression('0.6108*exp(17.27*b()/(b()+237.3))')\
        .expression('0.622*b()/(pair-0.378*b())', {'pair': air_pressure})\
        .resample('bilinear')\
        .max(0.0)\
        .where(cimis_daily.select('cimis_toggle').eq(0), -300)

    return ee.Image.cat([
        cimis_tmin, cimis_tmax, cimis_sph,
        cimis_rs, cimis_wind_speed,
        ])\
        .rename([
            'daily_air_temperature_min',
            'daily_air_temperature_max',
            'daily_specific_humidity',
            'daily_sw_radiation',
            'daily_wind_speed',
            ])

def calculate_daily_weather_gridmet(date):
    """

    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """
    gridmet = ee.ImageCollection('IDAHO_EPSCOR/GRIDMET')

    daily_weather = ee.Image(
        gridmet
        .filterDate(date.advance(-1, 'day'), date).first()
        )

    gridmet_tmin = daily_weather.select("tmmn").resample('bilinear')  # degrees K
    gridmet_tmax = daily_weather.select("tmmx").resample('bilinear')  # degrees K
    gridmet_sph = daily_weather.select("sph").resample('bilinear').max(0.0)
    gridmet_rs = daily_weather.select("srad").resample('bilinear').max(0.0)  # surface downward shortwave radiation (W/m^2)
    gridmet_wind_speed = daily_weather.select("vs").resample('bilinear').max(0.0)  # m/s
    gridmet_precip = daily_weather.select('pr').max(0.0)  # mm

    return ee.Image.cat([
        gridmet_tmin, gridmet_tmax, gridmet_sph,
        gridmet_rs, gridmet_wind_speed, gridmet_precip
        ])\
        .rename([
            'daily_air_temperature_min',
            'daily_air_temperature_max',
            'daily_specific_humidity',
            'daily_sw_radiation',
            'daily_wind_speed',
            'daily_precipitation'
            ])

def calculate_daily_weather_cfsv2(date, longitude, air_pressure):
    """

    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """
    cfsv2 = ee.ImageCollection('NOAA/CFSV2/FOR6H')

    def set_start_time_to_period_center(image):
        '''Resets the system:start_time value to the center of the valid period'''
        center_time = ee.Number(image.get('system:time_start'))\
            .add(ee.Number(image.get('system:time_end')))\
            .divide(2.0)

        return image.set('system:time_start', center_time)

    # This is necessary for filtering time averaged or accumulated values
    # Dates must be prefiltered so the start time reset doesn't timeout
    cfsv2_period = cfsv2\
        .filterDate(date.advance(-1, 'day'), date.advance(1, 'day'))\
        .map(set_start_time_to_period_center)

    solar_day_start, solar_day_end = common_products.get_solar_day_start_end(date, longitude)

    cfsv2_landsat_day = cfsv2.filterDate(solar_day_start, solar_day_end)
    cfsv2_landsat_day_period = cfsv2_period.filterDate(solar_day_start, solar_day_end)

    cfsv2_tmax = cfsv2_landsat_day_period\
        .select('Maximum_temperature_height_above_ground_6_Hour_Interval')\
        .max()\
        .resample('bilinear')
    cfsv2_tmin = cfsv2_landsat_day_period\
        .select('Minimum_temperature_height_above_ground_6_Hour_Interval')\
        .min()\
        .resample('bilinear')
    cfsv2_sph = cfsv2_landsat_day\
        .select('Specific_humidity_height_above_ground')\
        .mean()\
        .resample('bilinear')\
        .max(0.0)
    cfsv2_rs = cfsv2_landsat_day_period\
        .select('Downward_Short-Wave_Radiation_Flux_surface_6_Hour_Average')\
        .mean()\
        .resample('bilinear')\
        .max(0.0)
    cfsv2_wind_u = cfsv2_landsat_day\
        .select('u-component_of_wind_height_above_ground')\
        .mean()\
        .resample('bilinear')
    cfsv2_wind_v = cfsv2_landsat_day\
        .select('v-component_of_wind_height_above_ground')\
        .mean()\
        .resample('bilinear')
    cfsv2_wind_speed = cfsv2_wind_u.multiply(cfsv2_wind_u)\
        .add(cfsv2_wind_v.multiply(cfsv2_wind_v))\
        .sqrt()
    cfsv2_precip = cfsv2_landsat_day_period\
        .select('Precipitation_rate_surface_6_Hour_Average')\
        .sum()\
        .multiply(21600.0)\
        .max(0.0)

    return ee.Image.cat([
        cfsv2_tmin, cfsv2_tmax, cfsv2_sph,
        cfsv2_rs, cfsv2_wind_speed, cfsv2_precip
        ])\
        .rename([
            'daily_air_temperature_min',
            'daily_air_temperature_max',
            'daily_specific_humidity',
            'daily_sw_radiation',
            'daily_wind_speed',
            'daily_precipitation'
            ])


# TODO: This should be calculate_daily_weather() to match other functions in module.
def calculate_daily_weather_composite(date, longitude, air_pressure, dem, conus_only=True):
    """

    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    zwd = 10  # height of anemometer

    etr_reduction_multiplier = 0.85  # 15% reduction in daily ETr except CIMIS.

    doy = ee.Number(
        ee.Algorithms.Date(date)
            .getRelative('day', 'year')
    ).add(1).double()

    # Reprojection is necessary to prevent ambiguous projection.

    cfsv2 = calculate_daily_weather_cfsv2(date, longitude, air_pressure)
    gridmet = calculate_daily_weather_gridmet(date)
    gridmet = gridmet.updateMask(gridmet.mask().eq(1))
    cimis = calculate_daily_weather_cimis(date, air_pressure)
    cimis = cimis.updateMask(cimis.mask().eq(1))

    cfsv2_etr = asce_et_reference_products.asce_daily_et(
        t_min=cfsv2.select('daily_air_temperature_min'),
        t_max=cfsv2.select('daily_air_temperature_max'),
        sph=cfsv2.select('daily_specific_humidity'),
        rs=cfsv2.select('daily_sw_radiation'),
        wind_speed=cfsv2.select('daily_wind_speed'),
        elevation=dem,
        zw=zwd,
        doy=doy,
        reference_crop='alfalfa'
    ).multiply(etr_reduction_multiplier).max(0.001)

    cfsv2_eto = asce_et_reference_products.asce_daily_et(
        t_min=cfsv2.select('daily_air_temperature_min'),
        t_max=cfsv2.select('daily_air_temperature_max'),
        sph=cfsv2.select('daily_specific_humidity'),
        rs=cfsv2.select('daily_sw_radiation'),
        wind_speed=cfsv2.select('daily_wind_speed'),
        elevation=dem,
        zw=zwd,
        doy=doy,
        reference_crop='grass'
    ).max(0.001)

    gridmet_etr = asce_et_reference_products.asce_daily_et(
        t_min=gridmet.select('daily_air_temperature_min'),
        t_max=gridmet.select('daily_air_temperature_max'),
        sph=gridmet.select('daily_specific_humidity'),
        rs=gridmet.select('daily_sw_radiation'),
        wind_speed=gridmet.select('daily_wind_speed'),
        elevation=dem,
        zw=zwd,
        doy=doy,
        reference_crop='alfalfa'
    ).multiply(etr_reduction_multiplier).max(0.001)

    gridmet_eto = asce_et_reference_products.asce_daily_et(
        t_min=gridmet.select('daily_air_temperature_min'),
        t_max=gridmet.select('daily_air_temperature_max'),
        sph=gridmet.select('daily_specific_humidity'),
        rs=gridmet.select('daily_sw_radiation'),
        wind_speed=gridmet.select('daily_wind_speed'),
        elevation=dem,
        zw=zwd,
        doy=doy,
        reference_crop='grass'
    ).max(0.001)

    cimis_etr = asce_et_reference_products.asce_daily_et(
        t_min=cimis.select('daily_air_temperature_min'),
        t_max=cimis.select('daily_air_temperature_max'),
        sph=cimis.select('daily_specific_humidity'),
        rs=cimis.select('daily_sw_radiation'),
        wind_speed=cimis.select('daily_wind_speed'),
        elevation=dem,
        zw=zwd,
        doy=doy,
        reference_crop='alfalfa'
    ).max(0.001)

    cimis_eto = asce_et_reference_products.asce_daily_et(
        t_min=cimis.select('daily_air_temperature_min'),
        t_max=cimis.select('daily_air_temperature_max'),
        sph=cimis.select('daily_specific_humidity'),
        rs=cimis.select('daily_sw_radiation'),
        wind_speed=cimis.select('daily_wind_speed'),
        elevation=dem,
        zw=zwd,
        doy=doy,
        reference_crop='grass'
    ).max(0.001)

    if conus_only:
        etr24 = gridmet_etr\
            .where(  # TODO: check that this works when cimis isn't present, and when it is present.
            cimis.select('daily_air_temperature_min').gte(-274),
            cimis_etr
        )

        eto24 = gridmet_eto\
            .where(  # TODO: check that this works when cimis isn't present, and when it is present.
            cimis.select('daily_air_temperature_min').gte(-274),
            cimis_eto
        )
    else:
        # Compositing the data
        # Note: relying on daily_air_temperature_min flag means
        # we are assuming that either all bands are present in the CIMIS
        # image or none are present.  It's possible air temp
        # could be present while other bands aren't.  This would
        # cause a strange blend of different weather datasets.
        etr24 = cfsv2_etr.where(
            gridmet_etr.gte(0),
            gridmet_etr
        ).where( # TODO: check that this works when cimis isn't present, and when it is present.
            cimis.select('daily_air_temperature_min').gte(-274),
            cimis_etr
        )

        eto24 = cfsv2_eto.where(
            gridmet_eto.gte(0),
            gridmet_eto
        ).where( # TODO: check that this works when cimis isn't present, and when it is present.
            cimis.select('daily_air_temperature_min').gte(-274),
            cimis_eto
        )

    if conus_only:
        # Composite the the data.
        tmin = gridmet.select('daily_air_temperature_min')\
            .where(
            cimis.select('daily_air_temperature_min').gte(-274),
            cimis.select('daily_air_temperature_min')
        )
        tmax = gridmet.select('daily_air_temperature_max')\
            .where(
            cimis.select('daily_air_temperature_max').gte(-274),
            cimis.select('daily_air_temperature_max')
        )
        sph = gridmet.select('daily_specific_humidity')\
            .where(
            cimis.select('daily_specific_humidity').gte(-1),
            cimis.select('daily_specific_humidity')
        )
        rs = gridmet.select('daily_sw_radiation')\
            .where(
            cimis.select('daily_sw_radiation').gte(-1),
            cimis.select('daily_sw_radiation')
        )
        wind_speed = gridmet.select('daily_wind_speed')\
            .where(
            cimis.select('daily_wind_speed').gte(-1),
            cimis.select('daily_wind_speed')
        )
        precip = gridmet.select('daily_precipitation')
    else:
        tmin = cfsv2.select('daily_air_temperature_min')\
            .where(
                gridmet.select('daily_air_temperature_min').gte(-274),
                gridmet.select('daily_air_temperature_min')
                )\
            .where(
                cimis.select('daily_air_temperature_min').gte(-274),
                cimis.select('daily_air_temperature_min')
                )
        tmax = cfsv2.select('daily_air_temperature_max')\
            .where(
                gridmet.select('daily_air_temperature_max').gte(-274),
                gridmet.select('daily_air_temperature_max')
                )\
            .where(
                cimis.select('daily_air_temperature_max').gte(-274),
                cimis.select('daily_air_temperature_max')
                )
        sph = cfsv2.select('daily_specific_humidity')\
            .where(
                gridmet.select('daily_specific_humidity').gte(-1),
                gridmet.select('daily_specific_humidity')
                )\
            .where(
                cimis.select('daily_specific_humidity').gte(-1),
                cimis.select('daily_specific_humidity')
                )
        rs = cfsv2.select('daily_sw_radiation')\
            .where(
                gridmet.select('daily_sw_radiation').gte(-1),
                gridmet.select('daily_sw_radiation')
                )\
            .where(
                cimis.select('daily_sw_radiation').gte(-1),
                cimis.select('daily_sw_radiation')
                )
        wind_speed = cfsv2.select('daily_wind_speed')\
            .where(
                gridmet.select('daily_wind_speed').gte(-1),
                gridmet.select('daily_wind_speed')
                )\
            .where(
                cimis.select('daily_wind_speed').gte(-1),
                cimis.select('daily_wind_speed')
                )
        precip = cfsv2.select('daily_precipitation')\
            .where(
                gridmet.select('daily_precipitation').gte(-1),
                gridmet.select('daily_precipitation')
                )

    return ee.Image.cat([
        tmin, tmax, sph,
        rs, wind_speed, precip, etr24, eto24
    ]).rename([
        'daily_air_temperature_min',
        'daily_air_temperature_max',
        'daily_specific_humidity',
        'daily_sw_radiation',
        'daily_wind_speed',
        'daily_precipitation',
        'daily_reference_etr',
        'daily_reference_eto'
    ])