# -*- coding: utf-8 -*-

""" Intermediate products that are commonly
    used by other modules for METRIC.

:authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
"""

# pylint: disable=no-member
import datetime
import math
import ee
from datetime import date

def get_solar_day_start_end(date, longitude):
    """Returns weather collection within the landsat scene solar day.

    .. topic:: References

        - `"The ASCE Standardized Reference Evapotranspiration Equation"
          <https://www.kimberly.uidaho.edu/water/asceewri/ascestzdetmain2005.pdf>`_
          Walter et al., (2005)

    :param date: Date for which the solar start and end datetimes are desired.
    :param longitude: Longitude at which to compute the start and end datetimes.
    :returns: Start date and end date
    :rtype: Tuple(ee.Date, ee.Date)
    :authors: Philip Blankenau
    """

    doy = ee.Number(date.getRelative('day', 'year')).add(1).double()

    # equation 58
    b = doy.subtract(81.0).multiply(math.pi * 2).divide(364.0)

    # equation 57
    sc = (
        ee.Number(b)
        .multiply(2.0)
        .sin()
        .multiply(0.1645)
        .subtract(ee.Number(0.1255).multiply(b.cos()))
        .subtract(ee.Number(0.025).multiply(b.sin()))
    )

    delta = (ee.Number(longitude).multiply(12.0).divide(math.pi)).add(sc)
    # delta = calculate_solar_time_difference(doy, longitude)

    new_date = date.advance(delta, 'hour')

    new_date_start = new_date.update(hour=0, minute=0, second=0)\
        .advance(delta.multiply(-1), 'hour')

    new_date_end = new_date.update(hour=0, minute=0, second=0)\
        .advance(1.0, 'day')\
        .advance(delta.multiply(-1), 'hour')

    return new_date_start, new_date_end


def calculate_solar_time_difference(doy, longitude):
    sc_b = doy.subtract(81).multiply(2 * math.pi / 364)

    seasonal_correction = sc_b.multiply(2.0).sin().multiply(0.1645)\
        .subtract(sc_b.cos().multiply(0.1255))\
        .subtract(sc_b.sin().multiply(0.025))

    solar_time_difference = longitude.multiply(12.0).divide(math.pi).add(seasonal_correction)

    return solar_time_difference


def calculate_solar_time(decimal_time, doy, longitude):
    '''Computes the local solar time assuming decimal time is on GMT.'''

    solar_time_difference = calculate_solar_time_difference(doy, longitude)

    return ee.Image(decimal_time).add(solar_time_difference)


def calculate_scene_solar_day_start_end(self):
    """Calculate the start and end datetimes for the EEFlux object landsat scene.

    :authors: Philip Blankenau
    """
    overpass_datetime = ee.Date(self.image.get('system:time_start'))
    longitude = ee.Number(
        self._image_raw
        .geometry()
        .centroid(30)
        .coordinates()
        .get(0)
        )\
        .multiply(math.pi/180.0)

    return get_solar_day_start_end(overpass_datetime, longitude)


def calculate_cos_theta_flat(self):
    """ Calculates cosine of the solar incidence angle.
    The solar incidence angle is the angle between the
    solar beam and a vertical line perpendicular to the land surface.

    .. topic:: References

        - `"Satellite-Based Energy Balance for Mapping
          Evapotranspiration with Internalized Calibration (METRIC)—Model"
          <https://doi.org/10.1061/(ASCE)0733-9437(2007)133:4(380)>`_
          Allen R.G., Tasumi M., Trezza R., (2007)

    :param img: Landsat image to be processed
    :param self._doy: Julian date for the landsat image
    :return: Cos theta flat
    :rtype:  ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    scene_date = ee.Algorithms.Date(self.image.get("system:time_start"))
    hour = ee.Number(scene_date.getFraction('day')).multiply(24.0)

    lat = ee.Image.pixelLonLat().select(['latitude']).multiply(math.pi/180)
    lon = ee.Image.pixelLonLat().select(['longitude']).multiply(math.pi/180)

    delta = self._doy.multiply(2 * math.pi / 365)\
        .subtract(1.39).sin().multiply(0.409)

    solar_time = calculate_solar_time(hour, self._doy, lon)

    omega = solar_time.subtract(12.0).multiply(math.pi/12)

    # equation 8
    cos_theta = lat.expression(
        'sin(delta) * sin(lat) + cos(delta) * cos(lat) * cos(omega)',
        {'delta': ee.Image.constant(delta), 'lat': lat, 'omega': omega})

    return cos_theta.select([0], ['costheta']).clip(self.image.geometry())


def calculate_cos_theta_flat_daily(self):

    lat = ee.Image.pixelLonLat().select(['latitude']).multiply(math.pi/180)

    cos_theta = lat.expression(
        'sin(max((0.85 + 0.3 * lat * sin(2*pi/365*doy - 1.39) - 0.42*pow(lat, 2)), 0.0))',
        {'lat': lat, 'doy': self._doy, 'pi': math.pi}
        )

    return cos_theta


def calculate_cos_theta_mountain(self):
    """Compute cosine of the Solar Incidence Angle for mountain terrain."""
    ra_min = 0.1
    scene_date = ee.Algorithms.Date(self.image.get("system:time_start"))
    hour = ee.Number(scene_date.getFraction('day')).multiply(24.0)

    lat = ee.Image.pixelLonLat().select(['latitude']).multiply(math.pi / 180)
    lon = ee.Image.pixelLonLat().select(['longitude']).multiply(math.pi / 180)
    # Note that lat and lon use scene center in METRIC, in EEFlux we use the gridded lat/lon.

    solar_time = calculate_solar_time(hour, self._doy, lon)

    delta = self._doy\
        .multiply(2.0 * math.pi / 365.0)\
        .subtract(1.39).sin().multiply(0.409)

    cos_theta = ee.Image.constant(delta).expression(
        'sin(b())*sin(lat)*cos(slope)'
        '- sin(b())*cos(lat)*sin(slope)*cos(aspect)'
        '+ cos(b())*cos(lat)*cos(slope)*cos(omega)'
        '+ cos(b())*sin(lat)*sin(slope)*cos(aspect)*cos(omega)'
        '+ cos(b())*sin(aspect)*sin(slope)*sin(omega)',
        {
            'lat': lat,
            'slope': self._slope.multiply(math.pi / 180),
            'aspect': self._aspect.subtract(180.0).multiply(math.pi / 180),
            'omega': solar_time.subtract(12.0).multiply(math.pi / 12)
        }
    )

    cos_theta = cos_theta.where(cos_theta.lte(ra_min), ra_min)

    cos_theta = cos_theta.expression(
        'b()/cos(slope*pi/180.0)',
        {'slope': self._slope, 'pi': math.pi}
    )

    return cos_theta


def calculate_ea(self):
    """ Function that calculates near surface vapor pressure.

    .. topic:: References

        - `"Tropospheric water vapor climatology and trends over North America:
          1973-93."
          <https://doi.org/10.1175/1520-0442(1996)009<3561:TWVCAT>2.0.CO;2>`_
          Ross R.J., Elliott W.P., (1996)

    :param p_air: Air pressure (kPa)
    :param sph: Specific humidity (kg/kg)
    :return: Near surface vapor pressure
    :rtype:  ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    # equation A4
    vapor_pressure = self._p_air                     \
        .multiply(self.instant_specific_humidity)                         \
        .divide(self.instant_specific_humidity.multiply(0.378).add(0.622))\
        .select([0], ['ea'])

    return vapor_pressure


def calculate_datum(self):
    """ Calculates the mean elevation for the image.

    :param img: Landsat image to be processed
    :return: Mean elevation
    :rtype: ee.Number
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe,
    """

    dem = self.dem

    # Native scale ~30.9 m
    # Use pyramid levels to optimize
    multiple = 16
    dem_scale = dem.projection().nominalScale().multiply(multiple)

    # Datum calculation
    datum = ee.Number(
        self.dem
        .select(['elevation'])
        .reduceRegion(
            ee.Reducer.mean(),
            self.image.geometry(),
            dem_scale
            ).get('elevation')
        ).int()

    return datum


def calculate_dem(img):
    """ Gets a clipped dem for the img geometry

    :param img: Landsat image to be processed
    :return: Digital Elevation Model
    :rtype:  ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    srtm = ee.Image('USGS/SRTMGL1_003').select('elevation')
    gmted = ee.Image('USGS/GMTED2010_FULL').select(['be75'], ['elevation'])
    gtopo = ee.Image('USGS/GTOPO30').select('elevation')

    footprint = img.geometry()

    srtm_geometry = ee.Geometry.Polygon(
        coords=[[-180, 60], [180, 60], [180, -60], [-180, -60]],
        proj=ee.Projection('EPSG:4326'),
        geodesic=False
    )
    gmted_geometry = ee.Geometry.Polygon(
        coords=[[-180, 90], [180, 90], [180, -56], [-180, -56]],
        proj=ee.Projection('EPSG:4326'),
        geodesic=False
    )
    gtopo_geometry = ee.Geometry.Polygon(
        coords=[[-180, 90], [180, 90], [180, -90], [-180, -90]],
        proj=ee.Projection('EPSG:4326'),
        geodesic=False
    )

    dem_collection = ee.ImageCollection([
        srtm.set({'footprint': srtm_geometry}),
        gmted.set({'footprint': gmted_geometry}),
        gtopo.set({'footprint': gtopo_geometry})
    ])

    dem = dem_collection.filter(
        ee.Filter.contains(
            leftField='footprint',
            rightValue=footprint
        )
    ).first()

    # TODO: Clipping the DEM is necessary to prevent GMTED messing things up.
    # There aren't problems with the other two DEMs.  The bug is
    # that the GMTED causes the the ETrF and ETa to be 'unbounded'.
    # It does this via the daily_reference_etr.
    # Buffered footprint because clipping to footprint causes
    # partially masked cimis pixels that replaced with Gridmet pixels
    # along the edges of the image.
    return ee.Image(dem).clip(footprint.buffer(20000))


def calculate_slope(self):
    """ Computes the percent slope using the dem

    :return: Slope
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar
    """

    return ee.Terrain.slope(self.dem)


def calculate_aspect(self):
    """ Computes the aspect using the dem

    :return: Slope
    :rtype: ee.Image
    """

    return ee.Terrain.aspect(self.dem)


def calculate_doy(image):
    """ Calculates the julian date for the img

    :param img: Landsat image to be processed
    :return: Day of year
    :rtype: ee.Number
    :authors: Baburao Kamble, Doruk Ozturk
    """

    doy = ee.Number(ee.Algorithms.Date(image.get("system:time_start"))
                    .getRelative('day', 'year')).add(1).double()

    return doy


def merge_nlcd_crop_type_layers(landsat_image, nlcd_lyr, crop_type_coll):
    """Returns an NLCD land use image or a crop type image merged and filled in with NLCD and remapped to NLCD classes

    :authors: Peter ReVelle
    """

    current_year = datetime.date.today().year

    image_date = ee.Date(landsat_image.get('system:time_start'))
    image_date_year = image_date.get("year")
    band_one = ee.List(landsat_image.bandNames().get(0))
    zero_img = landsat_image.select([band_one]).multiply(0)

    # Current year check / switch
    one = ee.Number(1)
    current_year_check = image_date_year.eq(current_year)
    current_year_flag = one.multiply(current_year_check).add(one.subtract(current_year_check).multiply(0))

    # Adjust image date year using flag (1 if current year, 0 if not) to previous year if current year
    image_date_year = image_date_year.subtract(current_year_flag)
    next_year = image_date_year.add(1)
    # TODO: Limit minimum year for CDL to 2015
    # min_year = ee.Number(2015)
    # image_date_year = image_date_year.min(min_year)

    #TODO: Update so limit earliest Crop type / CDL year to 2015? Crop type layer source for < 2015?
    image_date_start = image_date.update(image_date_year, 1, 1, 0, 0, 0)
    image_date_end = image_date.update(next_year, 1, 1, 0, 0, 0)

    # Filter the crop type collection to the landsat image for the year so doesn't cause error outside US
    crop_type_coll = crop_type_coll \
        .filterBounds(landsat_image.geometry()) \
        .filterDate(image_date_start, image_date_end)

    crop_coll_size = ee.Number(crop_type_coll.size())
    # Need to mosaic since crop data images are based on MGRS tile zones and single landsat image can span > 1 zone
    crop_type_image = crop_type_coll.mosaic()
    crop_type_image = crop_type_image.set("crop_type_images", crop_coll_size)

    # Land use switch
    # Switch to NLCD if crop data layer is not available using a flag to filter the collection
    # Set value so flag will be equal to 0 when 1 or more crop type images are available,
    # and 1 when no crop type images available
    one = ee.Number(1)
    crop_coll_size_check = crop_coll_size.lt(1)
    land_use_flag = one.multiply(crop_coll_size_check).add(one.subtract(crop_coll_size_check).multiply(0))

    # Cast number to Image for where statements
    crop_coll_size = ee.Image(crop_coll_size)

    # Set flag value on NLCD image for filtering
    nlcd_lyr = nlcd_lyr.set("crop_type_images", land_use_flag)

    land_use_coll = ee.FeatureCollection([nlcd_lyr, crop_type_image])

    filtered = ee.Image(land_use_coll.filter(ee.Filter.gt("crop_type_images", 0)).first())
    filtered_raw = filtered

    # Set up a backup crop type image with a single band
    crop_type_image_backup = crop_type_image.addBands(nlcd_lyr)
    crop_type_image_backup = crop_type_image_backup.set("crop_type_images", land_use_flag)
    crop_type_coll = ee.FeatureCollection([crop_type_image_backup, crop_type_image])

    # When no crop type image found, filter to select image with band added for .eq() operations to not throw error
    filtered_crop_type = ee.Image(crop_type_coll.filter(ee.Filter.gt("crop_type_images", 0)).first())

    # Orchard and vineyard classes for tall vegetation crops
    tall_crops_list = ee.List([
        66, 67, 68, 69, 70, 71, 72, 74, 75, 76, 77, 78, 204, 210, 211, 212, 217, 218, 220, 223])

    # Use flag to only remap orchard and vineyard class values when cdl is available or will identify other NLCD classes
    tall_crops_flag = zero_img.rename('tall_crops_flag')\
        .where(crop_coll_size.gte(1), filtered.remap(tall_crops_list, ee.List.repeat(1, tall_crops_list.size()), 0))
    grapes_mask = zero_img.rename('grapes_mask')
    grapes_mask = grapes_mask.where(crop_coll_size.gte(1).And(filtered.eq(69).Or(filtered.eq(78))), 1)

    # Set up remap so map CDL classes to one equivalent NLCD class value
    nlcd = [11, 11, 12, 21, 22, 23, 24, 31, 41, 42, 43,
            52, 71, 82, 22, 90, 95, 95]
    cdl_nlcd = [83, 111, 112, 121, 122, 123, 124, 131, 141, 142, 143,
                152, 176, 81, 82, 190, 87, 195]  # Include 81 since set from where statement prior to remap

    # Set up cultivated / ag class (81) from CDL by filtering for crops and filtering out nonAg classes
    filtered_ag_cdl = filtered.where(filtered.lt(111).And(
        filtered.neq(63).And(filtered.neq(64)).And(filtered.neq(65)).And(filtered.neq(81)).And(filtered.neq(82))
            .And(filtered.neq(83)).And(filtered.neq(87)).And(filtered.neq(88)).And(filtered.neq(92)))
            .Or(filtered.gt(195)),
        ee.Number(81))

    # Road and developed areas mask
    road_dev_mask = nlcd_lyr.eq(21).Or(nlcd_lyr.eq(22)).Or(nlcd_lyr.eq(23)).Or(nlcd_lyr.eq(24))

    # Set CDL ag classes to NLCD ag class
    filtered = filtered.where(crop_coll_size.gte(1), filtered_ag_cdl)
    # Check where CDL grass/pasture (176) is not equal to NLCD of grasslands (71, non-ag) and fallback to NLCD value
    grassland_mask = filtered.eq(176).And(nlcd_lyr.neq(71))
    # Check where CDL wetland is equal to NLCD 81 or 82 (agriculture), use NLCD ag value
    wetland_mask = filtered.eq(195).And(nlcd_lyr.eq(81).Or(nlcd_lyr.eq(82)))
    cdl_mask_fix = grassland_mask.Or(wetland_mask)
    filtered = filtered.where(crop_coll_size.gte(1).And(cdl_mask_fix), nlcd_lyr)
    # If CDL data available remap cdl classes to NLCD excluding CDL 176 pixels already set to NLCD value
    filtered = filtered.where(crop_coll_size.gte(1).And(cdl_mask_fix.Not()), filtered.remap(cdl_nlcd, nlcd))
    # Set crop data layer classes that should not be or can't be remapped to NLCD values to be replaced by NLCD
    filtered = filtered.where(crop_coll_size.gte(1).And(
        filtered_raw.eq(81).Or(filtered_raw.eq(88)).Or(filtered_raw.eq(92))), nlcd_lyr)

    # Fill in roads and preserve differentiation between developed areas (22, 23, and 24)
    filtered = filtered.where(crop_coll_size.gte(1).gte(1).And(road_dev_mask), nlcd_lyr)

    # As safety check, fill in missing values with NLCD that are outside range of NLCD class values
    filtered = filtered.where(ee.Image(crop_coll_size.gte(1)).And(filtered.gt(95)), nlcd_lyr)

    # Assign grapes, corn, pop corn, sugar cane and hops as 86 for using adjusted LAI multiplier for zom calculation
    filtered = filtered.where(ee.Image(crop_coll_size.gte(1)).And(
        filtered_crop_type.eq(1).Or(filtered_crop_type.eq(13)).Or(filtered_crop_type.eq(45)).Or(filtered_crop_type.eq(56))
            .Or(filtered_crop_type.eq(69))), 86)

    return filtered, tall_crops_flag, grapes_mask


def calculate_land_use_usa(landsat_image, crop_type_coll):
    """Return the NLCD land use image closest to the landsat image date.

    :authors: Philip Blankenau
    """

    # Use the Awesome GEE annual NLCD image collection but rename to match GEE NLCD
    nlcd_coll = ee.ImageCollection("projects/sat-io/open-datasets/USGS/ANNUAL_NLCD/LANDCOVER")
    nlcd_year = ee.Number(ee.Date(landsat_image.get('system:time_start')).get('year')).max(1985).min(2023)
    us_land_use = (
        nlcd_coll
        .filterDate(ee.Date.fromYMD(nlcd_year, 1, 1), ee.Date.fromYMD(nlcd_year.add(1), 1, 1))
        .first()
        .select([0], ["landcover"])
    )

    # # CGM - This block can be removed since Annual NLCD images are available
    # #   for all years 1985-2023 and can be selected without joining
    # nlcd_coll = ee.ImageCollection("USGS/NLCD_RELEASES/2019_REL/NLCD")
    #
    # time_stamp_filter = ee.Filter.maxDifference(
    #     727315200000,
    #     'system:time_start',
    #     None,
    #     'system:time_start'
    #     )
    #
    # join = ee.Join.saveBest('closest_land_use', 'time_difference')
    #
    # img_with_nlcd = join.apply(
    #     ee.ImageCollection(landsat_image),
    #     nlcd_coll,
    #     time_stamp_filter
    #     )
    #
    # us_land_use = ee.Image(
    #     ee.Image(img_with_nlcd.first()).get('closest_land_use')
    #     ).select('landcover')

    # Merge crop type layer (if available) with NLCD
    us_land_use_filtered, tall_crops_flag, grapes_mask = merge_nlcd_crop_type_layers(
        landsat_image, us_land_use, crop_type_coll
    )

    return ee.List([us_land_use_filtered, tall_crops_flag, grapes_mask])


def calculate_land_use_usa_mode(landsat_image):
    """Return the NLCD land use image closest to the landsat image date.

    :authors: Philip Blankenau, Peter ReVelle
    """

    # Use the Awesome GEE annual NLCD image collection but rename to match GEE NLCD
    # Hardcoding the min and max years, projection, and transform (for now)
    nlcd_coll = ee.ImageCollection("projects/sat-io/open-datasets/USGS/ANNUAL_NLCD/LANDCOVER")
    nlcd_year = ee.Number(ee.Date(landsat_image.get('system:time_start')).get('year')).max(1985).min(2023)
    nlcd_img = (
        nlcd_coll
        .filterDate(ee.Date.fromYMD(nlcd_year, 1, 1), ee.Date.fromYMD(nlcd_year.add(1), 1, 1))
        .first()
        .select([0], ["landcover"])
    )

    # Compute the 120m mode image dynamically
    return (
        nlcd_img.where(nlcd_img.eq(82), 81)
        .reduceResolution(ee.Reducer.mode(), False, 64)
        .reproject(nlcd_img.projection().wkt(), [120, 0, -2493045, 0, -120, 3310005])
    )

    # # CGM - This block can be removed since Annual NLCD images are available
    # #   for all years 1985-2023 and can be selected without joining
    # nlcd_2001 = ee.Image('projects/eeflux/nlcd2001_120m_30m')
    # nlcd_2004 = ee.Image('projects/eeflux/nlcd2004_120m_30m')
    # nlcd_2006 = ee.Image('projects/eeflux/nlcd2006_120m_30m')
    # nlcd_2008 = ee.Image('projects/eeflux/nlcd2008_120m_30m')
    # nlcd_2011 = ee.Image('projects/eeflux/nlcd2011_120m_30m')
    # nlcd_2013 = ee.Image('projects/eeflux/nlcd2013_120m_30m')
    # nlcd_2016 = ee.Image('projects/eeflux/nlcd2016_120m_30m')
    # nlcd_2019 = ee.Image('projects/eeflux/nlcd2019_120m_30m')
    #
    # nlcd_coll = ee.ImageCollection([nlcd_2001, nlcd_2004, nlcd_2006, nlcd_2008, nlcd_2011, nlcd_2013, nlcd_2016, nlcd_2019])
    #
    # time_stamp_filter = ee.Filter.maxDifference(
    #     727315200000,
    #     'system:time_start',
    #     None,
    #     'system:time_start'
    #     )
    #
    # join = ee.Join.saveBest('closest_land_use', 'time_difference')
    #
    # img_with_nlcd = join.apply(
    #     ee.ImageCollection(landsat_image),
    #     nlcd_coll,
    #     time_stamp_filter
    #     )
    #
    # us_land_use = ee.Image(
    #     ee.Image(img_with_nlcd.first()).get('closest_land_use')
    #     )
    #
    # return us_land_use


def calculate_land_use_global():
    """Return GlobCover land use remapped to the NLCD legend.

    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar
    """
    global_land_use = ee.Image("ESA/GLOBCOVER_L4_200901_200912_V2_3")\
        .select(['landcover'])

    # Unify the land use images by remapping the values
    nlcd = [82, 81, 71, 71, 43, 41, 41, 42, 42, 43, 51, 51, 52, 71, 71,
            90, 90, 95, 23, 31, 11, 12, 0]

    esa = [11, 14, 20, 30, 40, 50, 60, 70, 90, 100, 110, 120, 130, 140, 150,
           160, 170, 180, 190, 200, 210, 220, 230]

    # remap the values
    global_land_use = global_land_use.remap(esa, nlcd)\
        .rename(['landcover'])

    return global_land_use


def calculate_land_use_combined(self):
    """
    Creates a global land use map by embedding NLCD for
    CONUS area and ESA global land cover for the rest of the globe.
    ESA land use product's values are remapped to match NLCD's

    :param self: EEFlux object
    :return: Land Use
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar
    """

    us_land_use = ee.Image(calculate_land_use_usa(self.image, self.crop_type_coll).get(0))
    us_land_use = us_land_use.updateMask(us_land_use.mask().eq(1))
    global_land_use = calculate_land_use_global()
    global_land_use = global_land_use.updateMask(global_land_use.mask().eq(1))

    # Getting land use for the arctic
    arctic_land_use = ee.Image('MODIS/051/MCD12Q1/2013_01_01')\
        .select('Land_Cover_Type_1')\
        .remap([0, 15], [11, 12], 11)

    arctic_land_use = arctic_land_use.updateMask(arctic_land_use.mask().eq(1))

    # Assing the nlcd for the us domain
    land_use = ee.Image(11)\
        .where(arctic_land_use, arctic_land_use)\
        .where(global_land_use, global_land_use)\
        .where(us_land_use, us_land_use)

    return land_use


def calculate_land_use_combined_mode(self):
    """
    Creates a global land use map by embedding NLCD for
    CONUS area and ESA global land cover for the rest of the globe.
    ESA land use product's values are remapped to match NLCD's

    :param self: EEFlux object
    :return: Land Use
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar
    """

    us_land_use = calculate_land_use_usa_mode(self.image)
    us_land_use = us_land_use.updateMask(us_land_use.mask().eq(1))
    global_land_use = calculate_land_use_global()
    global_land_use = global_land_use.updateMask(global_land_use.mask().eq(1))

    # Getting land use for the arctic
    arctic_land_use = ee.Image('MODIS/051/MCD12Q1/2013_01_01')\
        .select('Land_Cover_Type_1')\
        .remap([0, 15], [11, 12], 11)

    arctic_land_use = arctic_land_use.updateMask(arctic_land_use.mask().eq(1))

    # Assing the nlcd for the us domain
    land_use = ee.Image(11)\
        .where(arctic_land_use, arctic_land_use)\
        .where(global_land_use, global_land_use)\
        .where(us_land_use, us_land_use)

    return land_use


def get_qa_bits(image, start, end, new_name):
    """

    :authors: Philip Blankenau
    """
    image = ee.Image(image)
    pattern = 0
    for i in range(start, end + 1):
        pattern += 2**i
    return image.select([0], [new_name])\
        .bitwise_and(pattern).right_shift(start)


def landsat_fmask(qa_img):
    """
    Create mask of all cloud and shadow from the BQA band.

    :authors: Philip Blankenau
    """
    cloud_mask = get_qa_bits(qa_img, 5, 6, 'cloud_mask').gte(2)
    shadow_mask = get_qa_bits(qa_img, 7, 8, 'shadow_mask').gte(3)
    return cloud_mask.first_nonzero(shadow_mask)


def calculate_cloud_mask(self):
    """ Creates a cloud mask based on Google Earth Engine's simpleCloudScore
    algorithm

    :param self.image: Landsat image to be processed
    :return: Cloud mask band
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    def create_mask(
            self,
            simple_cloud_score,
            bqa_band,
            simple_cloud_score_threshold,
            simple_cloud_score_buffer,
            bqa_buffer):

        simple_cloud_score_mask = simple_cloud_score\
            .gte(simple_cloud_score_threshold)\
            .updateMask(bqa_band)

        simple_cloud_score_mask_permanent_unbuffered = simple_cloud_score\
            .gte(20.0)\
            .updateMask(bqa_band)

        bqa_mask = self.bqa_mask

        unbuffered_mask = simple_cloud_score_mask\
            .first_nonzero(bqa_mask)\
            .multiply(2)

        unbuffered_mask_permanent = unbuffered_mask\
            .Or(simple_cloud_score_mask_permanent_unbuffered)\
            .multiply(2)

        buffered_simple_cloud_score_mask = simple_cloud_score_mask\
            .fastDistanceTransform(simple_cloud_score_buffer)\
            .sqrt()\
            .lte(simple_cloud_score_buffer)\

        buffered_fmask_mask = bqa_mask\
            .fastDistanceTransform(bqa_buffer)\
            .sqrt()\
            .lte(bqa_buffer)

        buffered_mask = buffered_simple_cloud_score_mask\
            .first_nonzero(buffered_fmask_mask)

        return buffered_mask.where(unbuffered_mask_permanent, unbuffered_mask_permanent)

    cloud_mask = create_mask(self,
        self.simple_cloud_score,
        self.bqa_band,
        simple_cloud_score_threshold=35,
        simple_cloud_score_buffer=5,
        bqa_buffer=5
        )

    return cloud_mask.select([0], ['cloud_mask'])


def calculate_u200(self):
    """ Calculates wind speed 200m product

    .. topic:: References

        - `"Satellite-Based Energy Balance for Mapping
          Evapotranspiration with Internalized Calibration (METRIC)—Model"
          <https://doi.org/10.1061/(ASCE)0733-9437(2007)133:4(380)>`_
          Allen R.G., Tasumi M., Trezza R., (2007)

    :param img: Landsat image to be processed
    :param wind_speed: Windspeed (m/s)
    :return: Windspeed at 200m
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    # Sensor height
    sensor_height = 10

    # equation 41
    # Updated to use zom (momentum roughness length) calculated based on land use since wind speed is raster not point
    wind_speed_200m = self.instant_wind_speed.expression(
        '(b()*0.41/(log(zw/zom)))/0.41*(log(200/zom))',
        {
            'zw': sensor_height,
            'zom': self.aerodynamic_roughness_nonwater
        }
    )

    wind_scale = self.scale.multiply(8)

    wind_speed_200m = wind_speed_200m\
        .reduceRegion(ee.Reducer.mean(), self._image_raw.geometry(), scale=wind_scale)\
        .toImage().float()

    return wind_speed_200m


def calculate_u200_adj(self,  mount_wind_adj=1, leeward_wind_decrease_adj=1):
    leeward_wind_decrease_adj = ee.Image.constant(leeward_wind_decrease_adj)
    mount_wind_adj = ee.Image.constant(mount_wind_adj)

    # TODO: consider generalizing function and aliasing it; args: wind_speed_200m, dem, land_use, SDE, RE3, wind_aspect,
    SDE = self._std_elev
    RE3 = self._rel_elev
    wind_aspect = calculate_wind_aspect(self) # TODO: make this an attribute if it's recomputed many times

    # This is the amount of reduction in wind speed (fraction of reduction) on the 'leeward' side of a mountain.
    wind_reduction = ee.Image.constant(0)\
        .where(self._slope.gt(5).And(SDE.gt(30)).And(RE3.gt(0.1)).And(RE3.lt(0.95)),
            self._slope.expression('(1.0*pow((sin(b()*pi/180)), 1.5))*abs(cos((aspect-aspectWind)*pi/180))*cos((aspect-aspectWind)*pi/180)', {
            'pi': math.pi,
            'aspect': self._aspect,
            'aspectWind': wind_aspect
        }))\
        .where(self._aspect.eq(361), ee.Image.constant(0))

    U200_adj_1 = RE3.expression(
        '(1+mount_wind_adj*b()*(SDE-30)/(50-30))',
        {
            'mount_wind_adj': mount_wind_adj,
            'RE3': RE3,
            'SDE': SDE
            }
        ).max(1)

    U200_adj_2 = self._wind_speed_200_combined.expression(
        'b()*(1+mount_wind_adj*RE3)',
        {
            'mount_wind_adj': mount_wind_adj,
            'RE3': RE3
            }
        )\
        .where(SDE.lte(50), self._wind_speed_200_combined.expression(
            'b()*U200_adj_1', {'U200_adj_1': U200_adj_1}
            )
        )\
        .where(SDE.lte(30).Or(self.land_use.eq(81)).Or(self.land_use.eq(82)), self._wind_speed_200_combined)

    U200_adj_3 = ee.Image(wind_reduction).min(0)
    U200_mountain_adj = ee.Image(U200_adj_2)\
        .where(leeward_wind_decrease_adj.gt(0), U200_adj_2.expression('(b()/(1.0-leeward_wind_decrease_adj*4.0*U200_adj_3))', {
              'leeward_wind_decrease_adj': leeward_wind_decrease_adj,
              'U200_adj_3': U200_adj_3
        # .where(land_use.eq(81).or(land_use.eq(82)), wind_speed_200m)
    }))
    U200_mountain_adj = ee.Image(U200_mountain_adj)\
        .where(self.land_use.eq(81).Or(self.land_use.eq(82)), self._wind_speed_200_combined)
    return U200_mountain_adj


def calculate_relative_humidity(self):
    """ Calculates relative humidity.

    .. topic:: References

        - `"The ASCE Standardized Reference Evapotranspiration Equation"
          <https://www.kimberly.uidaho.edu/water/asceewri/ascestzdetmain2005.pdf>`_
          Walter et al., (2005)

    :param img: Landsat image to be processed
    :param t_air: Air temperature (C)
    :param ea: Near surface vapor Pressure (kPa)
    :return: Relative Humidity (%)
    :rtype:  ee.Image
    :authors: Baburao Kamble, Doruk Ozturk
    """

    # equation 8
    sat_vapor_pressure = self.surface_temperature\
        .expression("0.6108 * exp(17.27 * b() / (b() + 237.3))")\
        .select([0], ['es'])

    # Relative humidity
    # equation 14
    relative_humidity = self._ea\
        .divide(sat_vapor_pressure)\
        .multiply(100).select([0], ['RH'])

    return relative_humidity\
        .select([0], ['relative_humidity'])


def calculate_air_pressure(dem):
    """ Calculates air pressure.

    .. topic:: References

        - `"The ASCE Standardized Reference Evapotranspiration Equation"
          <https://www.kimberly.uidaho.edu/water/asceewri/ascestzdetmain2005.pdf>`_
          Walter et al., (2005)

    :param dem: Digital elevation model
    :return: Air pressure (kPa)
    :rtype:  ee.Image
    :authors: Baburao Kamble, Doruk Ozturk
    """

    # equation 34
    p_air = dem.expression(
        '101.3 * pow((293.15 - 0.0065 * b()) / 293.15, 5.26)'
    )

    return p_air


def filter_std_elev_product(self):
    '''Filter standard deviation of elevation product (m) and mosaic intersecting images'''
    std_elev = ee.ImageCollection('projects/openet/assets/eemetric/ancillary/elevation/stddev')
    return ee.Image(std_elev.filterBounds(self.image.geometry()).mosaic()).rename(['elevation_std'])


def filter_rel_elev_product(self):
    '''Filter relative elevation product (0-1) and mosaic intersecting images'''
    rel_elev = ee.ImageCollection('projects/openet/assets/eemetric/ancillary/elevation/relative')
    return ee.Image(rel_elev.filterBounds(self.image.geometry()).mosaic()).rename(['relative_elevation'])


def calculate_elevation_std(dem, radius=1500):
    '''Standard deviation of elevation within radius (m).'''
    return dem.reduceNeighborhood(
        ee.Reducer.stdDev(),
        ee.Kernel.circle(radius, 'meters')
        )\
        .rename(['elevation_std'])


def calculate_relative_elevation(dem, radius=1500):
    '''Relative elevation (0-1) of a pixel within the radius (m).'''
    focal_max = dem.focal_max(radius, 'circle', 'meters')
    focal_min = dem.focal_min(radius, 'circle', 'meters')
    RE3 = (dem.expression(
        '(b()-focal_min)/(focal_max-focal_min)',
        {
            'focal_min': focal_min,
            'focal_max': focal_max
            }
        )
        .max(0).min(1))\
        .rename(['relative_elevation'])
    return RE3


def calculate_wind_aspect(self):

    # Instantaneous weather data
    wind_u = self.instant_wind_speed_u
    wind_v = self.instant_wind_speed_v

    pi = ee.Image(math.pi)
    conversion = ee.Image(180.0).divide(pi)
    threesixty = ee.Image(360.0)

    # PMR: Updated 4/10/21 to simplify equations using atan2 instead of atan and fix when values went below 0
    # Reference: https://www.eol.ucar.edu/content/wind-direction-quick-reference
    wind_aspect = wind_v.multiply(-1).atan2(wind_u.multiply(-1)).multiply(conversion)
    wind_aspect = wind_aspect.where(wind_aspect.lt(0), wind_aspect.add(threesixty))

    return wind_aspect


def calculate_broad_band_emissivity(albedo, ndvi, lai):
    """
    Computes the broad band surface emissivity (dimensionless)

    :param albedo: Albedo
    :param ndvi: Normalized difference vegetation index
    :param lai: Leaf area index
    :return: Broad band emmissivity
    :rtype: ee.Image
    """

    # bb_emiss_filter is a filter for water and snow.  Note that albedo is used rather than 
    # tall veg albedo image so that the latter can be used with NDVI in adjusting 
    # for low albedo of winter wheat.   (Allen and Aureo, May 10, 2010)
    # Allen et al. (2007) - equation 17
    bb_emiss_filter = ee.Image.constant(0)\
        .where(ndvi.lt(0), 1)\
        .where(albedo.gt(0.47), 1)

    bb_emiss = lai.expression('0.95+0.01*b()')\
        .where(lai.gt(3), 0.98)\
        .where(bb_emiss_filter.eq(1), 0.985)

    return bb_emiss


def calculate_quality_mask(cloud_mask, etrf, land_use):
    """Calculate a final mask to pass along with the ETrF and ETa.

    :authors: Philip Blankenau
    """

    cloud_mask = cloud_mask
    ones_image = ee.Image(0)
    etrf_mask = ones_image.where(etrf.gt(1.3).And(land_use.neq(11)), 1)
    return cloud_mask.Or(etrf_mask).eq(0)


def calculate_soil_wilting_point(self):
    """Calculate the soil wilting point.

    :param self: an EEFlux object
    :return: Soil wilting point.
    :rtype: ee.Image
    :authors: Philip Blankenau
    """
    wp = ee.Image("projects/eeflux/soils/gsmsoil_mu_a_wp_10cm_albers_100")\
        .divide(100)
    # Remove partially masked pixels
    wp = wp.updateMask(wp.mask().eq(1))
    wp = ee.Image('projects/eeflux/soils/GSD_WP_depth_0-9cm-aggregated')\
        .where(wp.gte(0), wp)
    return wp


def calculate_soil_field_capacity(self):
    """Calculate the soil field capacity.

    :param self: an EEFlux object
    :return: Soil field capacity.
    :rtype: ee.Image
    :authors: Philip Blankenau
    """
    fc = ee.Image("projects/eeflux/soils/gsmsoil_mu_a_fc_10cm_albers_100")\
        .divide(100)
    # Remove partially masked pixels
    fc = fc.updateMask(fc.mask().eq(1))
    fc = ee.Image('projects/eeflux/soils/GSD_FC_depth_0-9cm-aggregated')\
        .where(fc.gte(0), fc)
    return fc
