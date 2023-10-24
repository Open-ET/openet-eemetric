# -*- coding: utf-8 -*-
"""
Created on Sat Aug  1 12:55:49 2015

:authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
"""
import ee
import math


def calculate_lst_adj_multiplier(etrf_hot_pixel_dem, etrf_cold_pixel_dem, k=2.0):
    """Multiplier to adjust surface temperature for low albedo crops.

    Depends on the difference between the delapsed hot and
    cold pixel temperatures.

    """
    k_factor = ee.Image.constant(k)
    return k_factor.divide(etrf_cold_pixel_dem.subtract(etrf_hot_pixel_dem))


def calculate_lst_tall_veg_adj_low_albedo(self):
    lst_tall_veg = calculate_lst_tall_vegetation(self)

    lst_adjustment_multiplier = calculate_lst_adj_multiplier(self._kc_hot_pixels, self._kc_cold_pixels)

    lst_tall_veg_adj_low_albedo = calculate_lst_tall_veg_adj_low_albedo_general(
        lst_tall_veg, self._albedo_adj, self._ts_dem_hot_pixels, self._ts_dem_cold_pixels,
        lst_adjustment_multiplier
    )
    return lst_tall_veg_adj_low_albedo


def calculate_lst_dem_tall_veg_adj_low_albedo(self):
    lst_dem_tall_veg = calculate_lst_dem_tall_vegetation(self)

    lst_adjustment_multiplier = calculate_lst_adj_multiplier(self._kc_hot_pixels, self._kc_cold_pixels)

    lst_dem_tall_veg_adj_low_albedo = calculate_lst_tall_veg_adj_low_albedo_general(
        lst_dem_tall_veg, self._albedo_adj, self._ts_dem_hot_pixels, self._ts_dem_cold_pixels,
        lst_adjustment_multiplier
    )

    return lst_dem_tall_veg_adj_low_albedo


def calculate_lst_dem_adj_low_albedo(self):

    ts_dem_lat_lon = self.ts_dem_latlon

    lst_adjustment_multiplier = calculate_lst_adj_multiplier(self._kc_hot_pixels, self._kc_cold_pixels)

    lst_dem_lat_lon_adj_low_albedo = calculate_lst_tall_veg_adj_low_albedo_general(
        ts_dem_lat_lon, self._albedo_adj, self._ts_dem_hot_pixels, self._ts_dem_cold_pixels,
        lst_adjustment_multiplier
    )

    return lst_dem_lat_lon_adj_low_albedo


def calculate_lst_tall_veg_adj_low_albedo_general(
        lst_tall_veg, albedo_adj, hot_surface_temp_dem,
        cold_surface_temp_dem, lst_adj_multiplier):
    """Compute a surface temperature modified to account for low albedo."""

    lst_tall_veg_adj_low_albedo = lst_tall_veg.expression(
        'b()+albedo_adj*lst_adj_multiplier*(ts_dem_hot-ts_dem_cold)',
        {
            'albedo_adj': albedo_adj,
            'lst_adj_multiplier': lst_adj_multiplier,
            'ts_dem_hot': hot_surface_temp_dem,
            'ts_dem_cold': cold_surface_temp_dem
        }
    ).rename(['lst_tall_veg_adj_low_albedo'])

    return lst_tall_veg_adj_low_albedo


def calculate_lst_dem_tall_vegetation(self):

    tall_vegetation_lst = calculate_lst_tall_vegetation(self)

    lapse = self._total_lapse

    tall_vegetation_lst_dem_latlon = tall_vegetation_lst.add(lapse)

    return tall_vegetation_lst_dem_latlon


def calculate_t_shade_offset(cold_pixel_temperature, t_wet_bulb, k_shadow=2.0):
    """Compute the temperature offset for shaded portion of the ground."""
    return cold_pixel_temperature.expression(
        '(b() - (t_wet_bulb+273.17)) / k_shadow',
        {'k_shadow': k_shadow, 't_wet_bulb': t_wet_bulb}
    ).rename(['t_shade_offset'])


def calculate_t_sunlit_offset(hot_pixel_temperature, cold_pixel_temperature, k_sunlit=2.0):
    """Compute the temperature offset for sunlit portion of the ground."""
    return (hot_pixel_temperature.subtract(cold_pixel_temperature)
                                 .divide(k_sunlit)
                                 .rename(['t_sunlit_offset']))


def calculate_t_wet_bulb(vapor_pressure_wet_bulb):
    """Compute the wet bulb temperature from wet bulb vapor pressure.

    Returns temperature in C.

    """
    return vapor_pressure_wet_bulb.expression(
        '(116.91 + 237.3*log(b())) / (16.78 - log(b()))'
    ).rename(['t_wet_bulb'])


def calculate_vapor_pressure_wet_bulb(vapor_pressure, saturation_vapor_pressure):
    """Compute web bulb vapor pressure.  Units in KPa."""
    # Geometric mean.
    return (vapor_pressure.multiply(saturation_vapor_pressure)
                          .sqrt()
                          .rename(['e_wet']))


def calculate_lst_tall_vegetation(self):
    # TODO: You found this somewhere and it might be right!
    # solar_zenith_angle = self._cos_theta_mountain.acos()
    # TODO: This is what METRIC uses.  Ask Allen which to use.
    solar_zenith_angle = ee.Number(90)\
        .subtract(ee.Number(self._image_raw.get('SUN_ELEVATION')))

    saturation_vapor_pressure = self.instant_air_temperature.expression(
        '0.6108*exp(17.27*b()/(b()+237.3))'
    )

    vap_pres_wet_bulb = calculate_vapor_pressure_wet_bulb(self._ea, saturation_vapor_pressure)

    t_wet_bulb = calculate_t_wet_bulb(vap_pres_wet_bulb)

    lapse = self._total_lapse

    # Distribute the cold pixel temperature spatially by lapsing it
    ts_dem_cold_lapsed = self._ts_dem_cold_pixels.subtract(lapse)

    t_shade_offset = calculate_t_shade_offset(ts_dem_cold_lapsed, t_wet_bulb)

    t_sunlit_offset = calculate_t_sunlit_offset(self._ts_dem_hot_pixels, self._ts_dem_cold_pixels)

    tall_vegetation_lst = calculate_lst_tall_vegetation_general(
        solar_zenith_angle, self.leaf_area_index, self.surface_temperature,
        self._tall_veg_flag, self._ts_cold_pixels, t_shade_offset, t_sunlit_offset
    )

    return tall_vegetation_lst


def calculate_lst_tall_vegetation_general(
        solar_zenith_angle, lai, lst, tall_veg_id, cold_pixel_temperature,
        t_shade_offset, t_sunlit_offset, clump_factor=0.7,
        crown_height_width=3.0, leafless_fraction=0.25, shapefactor=2.0):

    clump_factor = ee.Image.constant(clump_factor)

    # solar_zenith_angle = ee.Number(90).subtract(ee.Number(img.get('SUN_ELEVATION')))

    clump_factor_theta = clump_factor.expression(
        'b()/(b()+((1-b())*(exp(-2.2*pow((solar_zenith_angle*pi/180), (3.8-0.46*D))))))', {
            'solar_zenith_angle': solar_zenith_angle,
            'pi': math.pi,
            'D': crown_height_width
        })

    shade_total_area = lai.expression(
        '(1-(exp(-0.5*clump_factor_theta*b())))/cos(solar_zenith_angle*pi/180)', {
            'clump_factor_theta': clump_factor_theta,
            'solar_zenith_angle': solar_zenith_angle,
            'pi': math.pi
        })

    fraction_shaded_under_tree = lai.expression(
        '1-((shapefactor*((2.5*b()*z)/tan((90-solar_zenith_angle)*pi/180)))/(2.5*b()/D))', {
            'shapefactor': shapefactor,
            'z': leafless_fraction,
            'solar_zenith_angle': solar_zenith_angle,
            'pi': math.pi,
            'D': crown_height_width
        })

    fraction_vegetated_nadir = lai.expression(
        '1-(exp(-0.5*clump_factor*b()))', {
            'clump_factor': clump_factor
        })

    fraction_shaded = shade_total_area.expression(
        'b()-fraction_vegetated_nadir*fraction_shaded_under_tree', {
            'fraction_vegetated_nadir': fraction_vegetated_nadir,
            'fraction_shaded_under_tree': fraction_shaded_under_tree
        })\
        .min(fraction_vegetated_nadir.expression('1-b()'))

    fraction_sunlit = fraction_vegetated_nadir.expression(
        '1-b()-fraction_shaded', {
            'fraction_shaded': fraction_shaded
        })\
        .max(0)

    mem_1 = lst.expression(
        '(b()-fraction_shaded*(cold_pixel_temperature-t_shade_offset)-fraction_sunlit*(cold_pixel_temperature+t_sunlit_offset))/fraction_vegetated_nadir',
        {
            'fraction_shaded': fraction_shaded,
            'cold_pixel_temperature': cold_pixel_temperature,
            't_shade_offset': t_shade_offset,
            'fraction_sunlit': fraction_sunlit,
            't_sunlit_offset': t_sunlit_offset,
            'fraction_vegetated_nadir': fraction_vegetated_nadir
        })

    mem_2 = ee.Image(mem_1)\
        .where(mem_1.gt(lst.add(2)), lst.add(2))\
        .where(mem_1.lt(lst.subtract(1)), lst.subtract(1))

    t_canopy = ee.Image(mem_2)\
        .where(lai.lte(1), lst)\
        .where(lai.gt(1).And(lai.lt(1.5)), lai.expression('((b()-1)*2*mem_2+(1-((b()-1)*2))*lst)', {
            'mem_2': mem_2,
            'lst': lst
        }))

    t_tallvegcanopy = ee.Image(lst)\
        .where(tall_veg_id.eq(1), t_canopy)

    return t_tallvegcanopy


def calculate_lst_terrain(self):
    return calculate_lst_terrain_general(
        img=self.image,
        dem=self.dem,
        lst_tall_veg=self._surface_temperature_tall_veg
        )


def calculate_lst_terrain_general(img, dem, lst_tall_veg, temp_diff=10.0):
    sun_azimuth = ee.Image.constant(ee.Number(img.get('SUN_AZIMUTH')))
    slope = ee.Algorithms.Terrain(dem).select(['slope']) # TODO: replace with args
    aspect = ee.Algorithms.Terrain(dem).select(['aspect']) # TODO: replace with args

    # Calculating the factor k, 0, 2PI = facing sun, PI=away from sun. JK April 29 2009
    mem_1 = aspect.expression('(b()-sun_azimuth)*pi/180', {
        'sun_azimuth': sun_azimuth,
        'pi': math.pi
    })\
        .where(aspect.lt(sun_azimuth), aspect.expression('(360-sun_azimuth+b())*pi/180', {
            'sun_azimuth': sun_azimuth,
            'pi': math.pi
        }))

    mem_2 = ee.Image(mem_1)\
        .where(mem_1.lt(0), mem_1.expression('b()*(-1)'))

    lst_terrain = lst_tall_veg.expression('b()-temp_diff*cos(mem_2)', {
          'temp_diff': temp_diff,
          'mem_2': mem_2
    })\
        .where(slope.lte(5), lst_tall_veg)

    return lst_terrain


def calc_mountain_toggle(self):

    elev_diff_threshold = ee.Number(1000.0)

    # Native scale ~30.9 m
    # Use pyramid levels to optimize
    multiple = 16  # ~480 m
    dem_scale = self.dem.projection().nominalScale().multiply(multiple)

    elev_min_max = self.dem.reduceRegion(
        ee.Reducer.minMax(),
        self.image.geometry(),
        scale=dem_scale
    )

    mountain_toggle = ee.Number(elev_min_max.get('elevation_max')) \
        .subtract(ee.Number(elev_min_max.get('elevation_min'))) \
        .gt(elev_diff_threshold)

    return mountain_toggle


def find_elev_for_lapse_rate_change(self):
    """Finds the elevation at which the mountain lapse rate can be applied.


    :authors: Peter ReVelle, Philip Blankenau
    """

    slope = self._slope
    dem = self.dem
    mesh = self._mesh

    # Native scale ~30.9 m
    # Use pyramid levels to optimize
    multiple = 16
    dem_scale = dem.projection().nominalScale().multiply(multiple)

    dem_masked = dem.updateMask(slope.gt(10)).rename(['elev_masked'])
    interval_mean = ee.Reducer.intervalMean(20, 40)
    block_elevs = dem_masked.reduceRegions(
        mesh,
        interval_mean,
        scale=dem_scale
    )

    lapse_elev_mean = ee.Number(block_elevs.aggregate_mean('mean'))

    # Creating a feature drops the null properties.
    # Combining dictionaries is used to set a default value.
    # The logic is that if all mesh blocks return null from
    # the DEM reducer then we are in a flat scene and the
    # lapse elevation can be set extremely high so that the
    # mountain lapse rate is not used at all.
    lapse_elev_mean = ee.Feature(None, {'lapse_elev': lapse_elev_mean}) \
        .toDictionary() \
        .combine({'lapse_elev': 100000.0}, overwrite=False)

    return ee.Image.constant(lapse_elev_mean.get('lapse_elev'))


def calculate_lapse_general(
        dem, datum, mountain_lapse_elev, lapse_flat=6.5,
        lapse_mtn=10.0, mountain_toggle=1.0):
    """

    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau
    """

    mountain_toggle = ee.Image(mountain_toggle)
    datum = ee.Image(datum)
    lapse_elev = ee.Image(mountain_lapse_elev)

    lapse = dem.expression(
        '(b()-datum)*lapse_flat/1000.0',
        {
            'datum': datum,
            'lapse_flat': lapse_flat
            }
        )

    lapse = lapse\
        .where(
            mountain_toggle.And(datum.lt(lapse_elev)).And(dem.gt(lapse_elev)),
            dem.expression(
                '(lapse_elev-datum)*lapse_flat/1000.0+(b()-lapse_elev)*lapse_mtn/1000.0',
                {
                    'lapse_elev': lapse_elev,
                    'datum': datum,
                    'lapse_flat': lapse_flat,
                    'lapse_mtn': lapse_mtn
                    }
                )
            )\
        .where(
            mountain_toggle.And(datum.gt(lapse_elev)).And(dem.gt(lapse_elev)),
            dem.expression(
                '(b()-datum)*lapse_mtn/1000.0',
                {
                    'datum': datum,
                    'lapse_mtn': lapse_mtn
                    }
                )
            )\
        .where(
            mountain_toggle.And(datum.gt(lapse_elev)).And(dem.lt(lapse_elev)),
            dem.expression(
                '(b()-lapse_elev)*lapse_flat/1000.0+(lapse_elev-datum)*lapse_mtn/1000.0',
                {
                    'lapse_flat': lapse_flat,
                    'lapse_elev': lapse_elev,
                    'datum': datum,
                    'lapse_mtn': lapse_mtn
                    }
                )
            )

    return lapse


def calculate_std_lapse(self, flat_rate, mtn_rate):

    elev_for_lapse_rate_change = self._mt_lapse_elev
    mt_toggle = self._mt_toggle

    std_lapse = calculate_lapse_general(
        self.dem,
        self._datum,
        elev_for_lapse_rate_change,
        flat_rate,
        mtn_rate,
        mountain_toggle=mt_toggle
    )

    return std_lapse


def calculate_surface_temperature(self):

    """ Computes Land Surface Temperature and DEM corrected temperature.
    Surface emissivity is computed in using the following empirical
    equations developed by Tasumi et al. (2003c)
    based on soil and vegetation thermal spectral emissivities from
    the MODIS UCSB Emissivity Library

    .. topic:: References

        - `"Satellite-Based Energy Balance for Mapping
          Evapotranspiration with Internalized Calibration (METRIC)—Model"
          <https://doi.org/10.1061/(ASCE)0733-9437(2007)133:4(380)>`_
          Allen R.G., Tasumi M., Trezza R., (2007)

    :param self.image: Landsat image to be processed
    :param self.leaf_area_index: Leaf Area Index
    :param ndvi: Normalized Difference Vegetation Index
    :param self.dem: Digital self.dem Model (m)
    :param datum: Mean self.dem (m)
    :return: Land Surface Temperature (K)
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk
    """
    image = ee.Image(self.image)

    #  added by BK
    # equation 22
    nb_emiss = self.leaf_area_index\
        .expression('0.97+((0.01/3)*b())')\
        .where(self.leaf_area_index.gt(3), 0.98)
    nb_emiss = nb_emiss.where(self.ndvi.lt(0).Or(self.albedo.gt(0.47)), 0.99)

    # Allen et al. (2007a) suggested Rp = 0.91,
    # τNB = 0.866 and Rsky = 1.32 W/m2/sr/μm for low aerosol conditions.
    transmittance_longwave = ee.Image(0.866)
    r_sky = ee.Image(1.32)
    path_thermal = ee.Image(0.91)

    thermal_rad = image.select('thermal')\
        .multiply(ee.Number(image.get('RADIANCE_MULT_BAND_thermal')))\
        .add(ee.Number(image.get('RADIANCE_ADD_BAND_thermal')))\
        .select([0], ['LST_Radiance'])

    # equation 21
    corrected_radiance = thermal_rad.expression(
        '((b()-Path_Thermal)/(transmittance_longwave)) - Rsky * (1-NBEmiss)',
        {
            'Path_Thermal': path_thermal,
            'transmittance_longwave': transmittance_longwave,
            'Rsky': r_sky,
            'NBEmiss': nb_emiss
        }).select([0], ['Corrected_Radiance'])

    # equation 20
    lst = corrected_radiance.expression(
        'K2/(log((K1*NBEmiss/b())+1))',
        {
            'K2': ee.Number(image.get('K2')),
            'K1': ee.Number(image.get('K1')),
            'NBEmiss': nb_emiss
        }).select([0], ['surface_temperature'])

    return lst


def calculate_surface_temperature_dem(self):
    """

    .. topic:: References

        - "METRIC Applications Manual - Version 3.0"
          Allen R.G., Trezza R., Tasumi M., Kjaersgaard J., (2014)

    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau
    """

    surface_temperature = self.surface_temperature

    # DEM adjusted delapsed surface temperature  (Equations 13-9 to 13-10)

    lapse = self._std_lapse
    ts_dem = surface_temperature.add(lapse).rename(['surface_temperature_dem'])
    # TODO: Why does this need to be clipped to prevent some images from failing?
    return ts_dem.clip(self.image.geometry())
