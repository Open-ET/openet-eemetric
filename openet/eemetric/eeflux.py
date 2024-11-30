# -*- coding: utf-8 -*-
"""
Classes providing the main EEFlux API.

:authors: Philip Blankenau
"""

import ee
import openet.core.common
from . import weather
from . import common_products
from . import surface_reflectance
from . import surface_albedo
from . import vegetation_indices
from . import surface_temperature
from . import asce_et_reference_products
from . import soil_water_balance
from . import automated_pixel_selection
from . import net_radiation
from . import momentum_roughness
from . import snow_water_flag_calculation
from . import gridded_dT
from . import sensible_heat_flux
from . import soil_heat_flux
from . import etrf_et24
from . import lapsed_surface_regions
from numbers import Number
# CGM - Uncommenting this will cause a circular import!
# from .__init__ import __version__


def lazy_property(fn):
    """Make a property lazy-evaluated.

    Reference: https://stevenloria.com/lazy-properties/

    :authors: Philip Blankenau
    """
    attr_name = '_lazy_' + fn.__name__

    @property
    def _lazy_property(self):
        if getattr(self, attr_name, None) is None:
            setattr(self, attr_name, fn(self))
        return getattr(self, attr_name)

    return _lazy_property


class EEFlux(object):
    """EEFlux class for the computation of all products.

    :authors: Philip Blankenau
    """

    _LANDSAT_BANDS = ['blue', 'green', 'red', 'nir', 'swir1', 'thermal', 'swir2']
    _SOIL_WATER_BALANCE_SPINNING_DAYS = 10
    _CROP_TYPE_COLL_ID = 'projects/openet/assets/crop_type/v2023a'
    # _SOIL_EMIS_COLL_ID = 'projects/earthengine-legacy/assets/projects/openet/soil_emissivity/aster/landsat/v1'

    # Current standard default values used for toggles and coefficients
    # Pixel selection algorithm: static (fixed rating targets) or dynamic (targets adapted to scene)
    _PIXEL_SELECTION = 'dynamic'
    # Ts model: 'tall_vegetation' (tall vegetation and min_albedo), 'min_albedo' (adjust for min albedo only), 'default'
    _TS_MODEL = 'tall_vegetation'
    _LAPSE_FLAT = 3.0  # Flat lapse rate
    _LAPSE_MTN = 6.5  # Mountain lapse rate
    _CZOM_ADJ = 0.5   # Zom adjustment coefficient in mountains (0 - 1)
    _WIND_ADJ = 0.5   # Wind adjustment coefficient in mountains (0 - 1)
    _LEEWARD_ADJ = 1.0  # Leeward wind adjustment coefficient in mountains (0 - 1)
    _CPSI_COEFF = 1.0  # Scaling coefficient applied to buoyancy adjustment in mountains
    _TALL_CROPS_TOGGLE = 1  # Toggle to enable (1) identification of tall crops to apply tall vegetation adjustments
    _TALL_CROPS_ZOM_TOGGLE = 1  # Toggle to enable (1) zom equation for tall crops using Perrier function
    _SPATIAL_DELAPSING = True  # Enable (True) spatial lapsing pre-processing / conditioning of Ts prior to calibration
    _CONUS_ONLY = True  # Enable (True) composite weather data for CONUS only and use smoothed soil emissivity collection
    _C2_LST_CORRECT = True  # Enable (True) C2 LST correction to recalculate LST
    _COPY_ANCHOR_PIXELS = False  # Enable (True) to copy anchor pixels from matching scene in previous collection
    _PREVIOUS_COLLECTION_ID = 'projects/openet/eemetric/landsat/c02'  # Default collection id to copy anchor pixels from

    _COLLECTION_METHODS = {
        'LANDSAT/LC08/C01/T1_RT': 'from_landsat_c1',
        'LANDSAT/LE07/C01/T1_RT': 'from_landsat_c1',
        'LANDSAT/LT05/C01/T1': 'from_landsat_c1',
        'LANDSAT/LC08/C01/T1_SR': 'from_landsat_c1_sr',
        'LANDSAT/LE07/C01/T1_SR': 'from_landsat_c1_sr',
        'LANDSAT/LT05/C01/T1_SR': 'from_landsat_c1_sr',
        'LANDSAT/LT04/C01/T1_SR': 'from_landsat_c1_sr',
        'LANDSAT/LC09/C02/T1_L2': 'from_landsat_c2_sr',
        'LANDSAT/LC08/C02/T1_L2': 'from_landsat_c2_sr',
        'LANDSAT/LE07/C02/T1_L2': 'from_landsat_c2_sr',
        'LANDSAT/LT05/C02/T1_L2': 'from_landsat_c2_sr',
        'LANDSAT/LT04/C02/T1_L2': 'from_landsat_c2_sr',
    }

    # Allowed keyword arguments that can be passed during initialization
    _ALLOWED_ARGS = {'_image_raw', '_image', '_toa_image', '_date', '_dem', '_instant_air_temperature',
                     '_instant_reference_etr', '_instant_specific_humidity', '_instant_wind_speed_u',
                     '_instant_wind_speed_v', '_instant_incoming_sw_clear_sky', '_daily_weather_series_user',
                     '_land_use', '_land_use_mode', '_surface_reflectance', '_albedo', '_ndvi', '_net_radiation',
                     '_soil_heat_flux', '_surface_temperature', '_daily_evaporation_bare_soil', '_aerodynamic_roughness',
                     '_leaf_area_index', '_user_hot_cold_pixel', '_hot_pixel_etrf', '_cold_pixel_etrf',
                     '_soil_wilting_point', '_soil_field_capacity', '_scale', '_bqa_mask', '_bqa_band',
                     '_simple_cloud_score', '_cloud_mask', '_pixel_selection', '_ts_model', '_lapse_flat',
                     '_lapse_mtn', '_czom_adj_coeff', '_wind_adj_coeff', '_leeward_adj_coeff', '_cpsi_coeff',
                     '_tall_crops_toggle', '_tall_crops_zom_toggle', '_spatial_delapsing', '_conus_only',
                     '_crop_type_coll_id'}

    def __init__(
            self,
            image_raw,
            image=None,
            toa_image=None,
            dem=None,
            instant_air_temperature=None,
            instant_specific_humidity=None,
            instant_wind_speed_u=None,
            instant_wind_speed_v=None,
            instant_incoming_sw_clear_sky=None,
            daily_weather_series=None,
            land_use=None,
            land_use_mode=None,
            surface_reflectance=None,
            albedo=None,
            ndvi=None,
            net_radiation=None,
            soil_heat_flux=None,
            surface_temperature=None,
            daily_evaporation_bare_soil=None,
            aerodynamic_roughness=None,
            leaf_area_index=None,
            hot_and_cold_pixels=None,
            hot_pixel_etrf=None,
            cold_pixel_etrf=None,
            soil_wilting_point=None,
            soil_field_capacity=None,
            scale=None,
            bqa_mask=None,
            bqa_band=None,
            simple_cloud_score=None,
            cloud_mask=None,
            pixel_selection=None,
            ts_model=None,
            lapse_flat=None,
            lapse_mtn=None,
            czom_adj=None,
            wind_adj=None,
            leeward_adj=None,
            cpsi_coeff=None,
            tall_crops_toggle=None,
            tall_crops_zom_toggle=None,
            spatial_delapsing=None,
            conus_only=None,
            crop_type_coll_id=None,
            **kwargs,
        ):
        """Initialize the EEFlux object.
        :param image: A Landsat 5, 7 or 8 image. [ee.Image]
        :param dem: A digital elevation map (m).  [ee.Image]
        :param instant_air_temperature: Air temperature at the instant of satellite overpass (degrees C).  [ee.Image]
        :param instant_specific_humidity: Specific humidity at the instant of satellite overpass (unitless).  [ee.Image]
        :param instant_wind_speed: Wind speed at the instant of satellite overpass (m/s).  [ee.Image]
        :param instant_incoming_sw_clear_sky: Incoming shortwave radiation with a clear sky at the instant of satellite overpass (W/m^2).  [ee.Image]
        :param daily_weather_series: A timeseries for 10 days prior to the overpass date of images of
        daily precipitation (mm/day), minimum daily temperature (K), maximum daily temperature (K),
        daily specific humidity (unitless), daily incoming shorwave radiation (W/m^2), and daily wind speed (m/s).
        Band names must be 'daily_air_temperature_min', 'daily_air_temperature_max', 'daily_specific_humidity',
        'daily_sw_radiation', 'daily_wind_speed', 'daily_precipitation'.
        The 'system:time_start' metadata property should lie within the solar day at the scene location. [ee.ImageCollection]
        :param land_use: Land use or cover map with values mapped to NLCD 2006 legend values. [ee.Image]
        :param surface_reflectance: Surface reflectance (unitless). [ee.Image]
        :param albedo: Albedo (unitless). [ee.Image]
        :param ndvi: Normalized difference vegetation index (unitless). [ee.Image]
        :param net_radiation: Instantaneous net radiation (W/m^2). [ee.Image]
        :param soil_heat_flux: Instantaneous soil heat flux (W/m^2). [ee.Image]
        :param surface_temperature: Surface temperature (degrees K). [ee.Image]
        :param daily_evaporation_bare_soil: Evaporation from bare soil for the image date (mm/day). [ee.Image]
        :param aerodynamic_roughness: Momentum roughness length (m). [ee.Image]
        :param leaf_area_index: Leaf area index (unitless). [ee.Image]
        :param hot_cold_pixels: locations of hot and cold pixels. [ee.List([ee.Feature(hot_pixel), ee.Feature(cold_pixel)])]
        :param hot_pixel_etrf: The fraction of ASCE tall crop reference ET assigned to the hot pixel for calibration. [ee.Image]
        :param cold_pixel_etrf: The fraction of ASCE tall crop reference ET assigned to the cold pixel for calibration. [ee.Image]
        :param soil_wilting_point: The permanent wilting point of the soil. [ee.Image]
        :param soil_field_capacity: The field capacity of the soil. [ee.Image]
        :returns: EEFlux object.
        :authors: Philip Blankenau
        """
        # Args to __init__
        self._image_raw = image_raw
        self._image = image
        self._toa_image = toa_image
        self._date = ee.Date(self._image_raw.get('system:time_start'))
        self._dem = dem
        self._instant_air_temperature = instant_air_temperature
        self._instant_specific_humidity = instant_specific_humidity
        self._instant_wind_speed_u = instant_wind_speed_u
        self._instant_wind_speed_v = instant_wind_speed_v
        self._instant_incoming_sw_clear_sky = instant_incoming_sw_clear_sky
        self._daily_weather_series_user = daily_weather_series
        self._land_use = land_use
        self._land_use_mode = land_use_mode
        self._surface_reflectance = surface_reflectance
        self._albedo = albedo
        self._ndvi = ndvi
        self._net_radiation = net_radiation
        self._soil_heat_flux = soil_heat_flux
        self._surface_temperature = surface_temperature
        self._daily_evaporation_bare_soil = daily_evaporation_bare_soil
        self._aerodynamic_roughness = aerodynamic_roughness
        self._leaf_area_index = leaf_area_index
        self._user_hot_cold_pixel = hot_and_cold_pixels
        self._hot_pixel_etrf = hot_pixel_etrf
        self._cold_pixel_etrf = cold_pixel_etrf
        self._soil_wilting_point = soil_wilting_point
        self._soil_field_capacity = soil_field_capacity
        self._scale = scale
        self._bqa_mask = bqa_mask
        self._bqa_band = bqa_band
        self._simple_cloud_score = simple_cloud_score
        self._cloud_mask = cloud_mask
        self._pixel_selection = pixel_selection
        self._ts_model = ts_model
        self._lapse_flat = lapse_flat
        self._lapse_mtn = lapse_mtn
        self._czom_adj_coeff = czom_adj
        self._wind_adj_coeff = wind_adj
        self._leeward_adj_coeff = leeward_adj
        self._cpsi_coeff = cpsi_coeff
        self._tall_crops_toggle = tall_crops_toggle
        self._tall_crops_zom_toggle = tall_crops_zom_toggle
        self._spatial_delapsing = spatial_delapsing
        self._conus_only = conus_only
        self._crop_type_coll_id = crop_type_coll_id

        # Args to __init__
        if kwargs:
            allowed_args = self._ALLOWED_ARGS
            if set(kwargs.keys()).issubset(allowed_args):
                # Set attributes for allowed args from keyword arguments passed
                for key, value in kwargs.items():
                    if hasattr(self, key) and getattr(self, key) is None:
                        setattr(self, key, value)
            else:
                unallowed_args = set(kwargs.keys()).difference(allowed_args)
                raise Exception(
                    f'The following unsupported argument(s) is passed to EEFlux:\n{unallowed_args}')

        # Attributes used only to compute other attributes (not args to __init__).
        self._p_air = common_products.calculate_air_pressure(self.dem)
        self._sat_pass_weath = weather.calculate_overpass_global_weather(self)
        # This needs to be set to None to allow the user input to be processed.
        self._daily_weather_series = None
        self._hot_and_cold_pixels = None
        self._hot_and_cold_pixel_switch = self._user_hot_cold_pixel

        # Instantiate all _lazy attributes as null
        for att in dir(self):
            if not callable(att) and '__' not in att:
                setattr(self, '_lazy_' + att, None)

    @property
    def image(self):
        """Image from collection"""
        assert isinstance(self._image, ee.Image), \
            "image must be an ee.Image"
        return self._image

    #  Attributes I want the user to be able to set on instantiation

    @property
    def toa_image(self):
        """Top of atmosphere reflectance image."""
        assert isinstance(self._toa_image, ee.Image), \
            "image must be an ee.Image"
        return self._toa_image

    @property
    def bqa_band(self):
        """BQA band for image for collection."""
        assert isinstance(self._bqa_band, ee.Image), \
            "image must be an ee.Image"
        return self._bqa_band

    @property
    def bqa_mask(self):
        """BQA band for image for collection."""
        assert isinstance(self._bqa_mask, ee.Image), \
            "image must be an ee.Image"
        return self._bqa_mask

    @property
    def simple_cloud_score(self):
        """Simple cloud score estimate computed from a TOA image"""
        assert isinstance(self._simple_cloud_score, ee.Image), \
            "image must be an ee.Image"
        return self._simple_cloud_score

    @property
    def hot_pixel_etrf(self):
        """The fraction of ASCE tall crop reference ET assigned to the hot pixel for calibration."""
        if self._hot_pixel_etrf is None:
            if self.pixel_selection == 'dynamic':
                ndvi_targ = ee.List(self.hot_and_cold_pixels).get(4)
                self._hot_pixel_etrf = automated_pixel_selection.calculate_hot_pixel_etrf(self, ndvi_targ)
            elif self.pixel_selection == 'static':
                    self._hot_pixel_etrf = automated_pixel_selection.calculate_hot_pixel_etrf_static(self)
        else:
            assert isinstance(self._hot_pixel_etrf, ee.Image), \
                "hot_pixel_etrf must be an ee.Image"
        return self._hot_pixel_etrf.rename(['hot_pixel_etrf'])

    @property
    def cold_pixel_etrf(self):
        """The fraction of ASCE tall crop reference ET assigned to the cold pixel for calibration."""
        if self._cold_pixel_etrf is None:
            self._cold_pixel_etrf = automated_pixel_selection.calculate_cold_pixel_etrf(self)
        else:
            assert isinstance(self._cold_pixel_etrf, ee.Image), \
                "cold_pixel_etrf must be an ee.Image"
        return self._cold_pixel_etrf.rename(['cold_pixel_etrf'])

    @property
    def dem(self):
        """Digital elevation map (m)."""
        if self._dem is None:
            self._dem = common_products.calculate_dem(self._image_raw)
        else:
            assert isinstance(self._dem, ee.Image), \
                "DEM must be an ee.Image"
        return self._dem.rename(['elevation'])

    @property
    def instant_air_temperature(self):
        """Air temperature at the instant of satellite overpass (degrees C)."""
        if self._instant_air_temperature is None:
            self._instant_air_temperature = self._sat_pass_weath.select('instant_air_temperature')
        else:
            assert isinstance(self._instant_air_temperature, ee.Image), \
                "instant_air_temperature must be an ee.Image"

        return self._instant_air_temperature.rename(['instant_air_temperature'])

    @property
    def instant_specific_humidity(self):
        """Specific humidity at the instant of satellite overpass (unitless)."""
        if self._instant_specific_humidity is None:
            self._instant_specific_humidity = self._sat_pass_weath.select('instant_specific_humidity')
        else:
            assert isinstance(self._instant_specific_humidity, ee.Image), \
                "instant_specific_humidity must be an ee.Image"
        return self._instant_specific_humidity.rename(['instant_specific_humidity'])

    @property
    def instant_wind_speed_u(self):
        '''Specific humidity at the instant of satellite overpass (unitless).'''
        if self._instant_wind_speed_u is None:
            self._instant_wind_speed_u = self._sat_pass_weath.select('wind_speed_u')
        else:
            assert isinstance(self._instant_wind_speed_u, ee.Image), \
                "instant_wind_speed_u must be an ee.Image"
        return self._instant_wind_speed_u.rename(['instant_wind_speed_u'])

    @property
    def instant_wind_speed_v(self):
        '''Specific humidity at the instant of satellite overpass (unitless).'''
        if self._instant_wind_speed_v is None:
            self._instant_wind_speed_v = self._sat_pass_weath.select('wind_speed_v')
        else:
            assert isinstance(self._instant_wind_speed_v, ee.Image), \
                "instant_wind_speed_v must be an ee.Image"
        return self._instant_wind_speed_v.rename(['instant_wind_speed_v'])

    @lazy_property
    def instant_wind_speed(self):
        '''Wind speed at the instant of satellite overpass (m/s).'''
        wind_speed = ((self.instant_wind_speed_v.pow(2)).add(self.instant_wind_speed_u.pow(2))).sqrt()
        return wind_speed.rename(['instant_wind_speed'])

    @property
    def instant_incoming_sw_clear_sky(self):
        """Incoming shortwave radiation with a clear sky at the instant of satellite overpass (W/m^2)."""
        if self._instant_incoming_sw_clear_sky is None:
            self._instant_incoming_sw_clear_sky = net_radiation.calculate_instant_rso(self)\
                .rename(['instant_sw_radiation_clear_sky'])
        else:
            assert isinstance(self._instant_incoming_sw_clear_sky, ee.Image), \
                "instant_incoming_sw_clear_sky must be an ee.Image"
        return self._instant_incoming_sw_clear_sky.rename(['instant_sw_radiation_clear_sky'])

    @property
    def daily_weather_series(self):
        """Timeseries of precipitation, shortwave radiation, wind speed, min/max temperature
        and specific humidity.
        """
        overpass_date = ee.Date(self.image.get('system:time_start'))
        if self._daily_weather_series_user is None:
            self._daily_weather_series = weather.calculate_daily_weather_series_composite(self, conus_only=self.conus_only)
            self._daily_weather_series_user = self._daily_weather_series
        elif self._daily_weather_series is None:
            assert isinstance(self._daily_weather_series_user, ee.ImageCollection), \
                "daily_weather_series must be an ee.ImageCollection"
            self._daily_weather_series = self._daily_weather_series_user.filterDate(
                overpass_date.advance(-self._SOIL_WATER_BALANCE_SPINNING_DAYS, 'day'),
                overpass_date.advance(1, 'day')
            )

        return self._daily_weather_series

    @property
    def albedo(self):
        """Albedo (unitless)."""
        if self._albedo is None:
            self._albedo = surface_albedo.calculate_surface_albedo(self)
        else:
            assert isinstance(self._albedo, ee.Image), \
                "albedo must be an ee.Image"
        return self._albedo.rename(['albedo'])

    @property
    def ndvi(self):
        """Normalized difference vegetation index (unitless)."""
        if self._ndvi is None:
            self._ndvi = vegetation_indices.calculate_ndvi(self)
        else:
            assert isinstance(self._ndvi, ee.Image), \
                "ndvi must be an ee.Image"
        return self._ndvi.rename(['ndvi'])

    @property
    def surface_reflectance(self):
        """Surface reflectance (unitless)."""
        if self._surface_reflectance is None:
            self._surface_reflectance = surface_reflectance.calculate_surface_reflectance_mm(self)
        else:
            assert isinstance(self._surface_reflectance, ee.Image), \
                "surface_reflectance must be an ee.Image with bands named 'blue', 'green', 'red', 'nir', 'swir1', 'thermal', 'swir2'"
        return self._surface_reflectance

    @property
    def cloud_mask(self):
        """Cloud mask."""
        if self._cloud_mask is None:
            self._cloud_mask = common_products.calculate_cloud_mask(self)
        else:
            assert isinstance(self._cloud_mask, ee.Image), \
                "cloud_mask must be ee.Image"
        return self._cloud_mask

    @lazy_property
    def cloud_mask_openet(self):
        """Cloud mask used for producing final ETrF images."""
        fmask = self.bqa_mask

        # We need to run the despeckler on an unmasked image because along
        # the SLC gap EE ignores the masked values allowing clusters of
        # pixels smaller than 3 to remain.
        fmask_unmasked = fmask.unmask(0)
        # Remove small clusters of pixels (3 pixels or fewer in the kernel)
        fmask_despeckled = fmask_unmasked\
            .focal_mean(1.5, 'square', 'pixels')\
            .gt(1 / 3.0)\
            .updateMask(fmask.mask())
        # Dilate the clouds
        fmask_smoothed_edges = fmask_despeckled.focal_max(7.5, 'square', 'pixels')
        # Further dialate and merge together nearby clouds
        fmask_smoothed_edges = fmask_smoothed_edges.focal_mode(7.5, 'square', 'pixels')

        return fmask_smoothed_edges.rename(['cloud_mask_production']).clip(self._image_raw.geometry())

    @lazy_property
    def cloud_mask_ucrb(self):
        cloud_mask = self.cloud_mask_openet
        cloud_mask = (
            cloud_mask
                .where(cloud_mask.eq(1), 2)
                .where(cloud_mask.eq(0), 1)
        )
        return cloud_mask

    @property
    def leaf_area_index(self):
        """Leaf area index (unitless)."""
        if self._leaf_area_index is None:
            self._leaf_area_index = vegetation_indices.calculate_lai(self)
        else:
            assert isinstance(self._leaf_area_index, ee.Image), \
                "leaf_area_index must be an ee.Image"
        return self._leaf_area_index.rename(['lai'])

    @property
    def surface_temperature(self):
        """Surface temperature (degrees K)."""
        if self._surface_temperature is None:
            self._surface_temperature = surface_temperature.calculate_surface_temperature(self)
        else:
            assert isinstance(self._surface_temperature, ee.Image), \
                "surface_temperature must be an ee.Image"
        return self._surface_temperature.rename(['surface_temperature'])

    @property
    def daily_evaporation_bare_soil(self):
        """Evaporation from bare soil for the image date (mm/day)."""
        if self._daily_evaporation_bare_soil is None:
            self._daily_evaporation_bare_soil = soil_water_balance.calculate_soil_water_balance(self).select([0], ['ke'])
        else:
            assert isinstance(self._daily_evaporation_bare_soil, ee.Image), \
                "evaporation_daily_bare_soil must be an ee.Image"
        return self._daily_evaporation_bare_soil.rename(['daily_evaporation_bare_soil'])

    @property
    def net_radiation(self):
        """Instantaneous net radiation (W/m^2)."""
        if self._net_radiation is None:
            self._net_radiation = net_radiation.calculate_net_radiation_mountain(self)\
                .select([0], ['net_radiation'])
        else:
            assert isinstance(self._net_radiation, ee.Image), \
                "net_radiation must be an ee.Image"
        return self._net_radiation.rename(['net_radiation'])

    @lazy_property
    def daily_net_radiation_slob(self):
        """Daily net radiation with the Slob method (W/m^2)."""
        return etrf_et24.calculate_rn_slob(self).rename(['daily_net_radiation_slob'])

    @property
    def aerodynamic_roughness(self):
        """Momentum roughness length (m)."""
        if self._aerodynamic_roughness is None:
            self._aerodynamic_roughness = momentum_roughness.calculate_zom_with_water(self).rename(['aerodynamic_roughness'])
        else:
            assert isinstance(self._aerodynamic_roughness, ee.Image), \
                "aerodynamic_roughness must be an ee.Image"
        return self._aerodynamic_roughness.rename(['aerodynamic_roughness'])

    @property
    def aerodynamic_roughness_nonwater(self):
        """Momentum roughness length (m) used for u200 estimation."""
        if self._aerodynamic_roughness is None:
            self._aerodynamic_roughness = momentum_roughness.calculate_zom(self).rename(['aerodynamic_roughness'])
        else:
            assert isinstance(self._aerodynamic_roughness, ee.Image), \
                "aerodynamic_roughness must be an ee.Image"
        return self._aerodynamic_roughness.rename(['aerodynamic_roughness'])

    @property
    def soil_heat_flux(self):
        """Instantaneous soil heat flux (W/m^2)."""
        if self._soil_heat_flux is None:
            self._soil_heat_flux = soil_heat_flux.calculate_soil_heat_flux(self)
        else:
            assert isinstance(self._soil_heat_flux, ee.Image), \
                "soil_heat_flux must be an ee.Image"
        return self._soil_heat_flux.rename(['soil_heat_flux'])

    @property
    def land_use(self):
        """Land use using NLCD 2006 legend values."""
        if self._land_use is None:
            self._land_use = common_products.calculate_land_use_combined(self)
        else:
            assert isinstance(self._land_use, ee.Image), \
                "land_use must be an ee.Image mapped to NLCD 2006 legend values."
        return self._land_use

    @property
    def land_use_mode(self):
        """Land use resampled to 300 m using mode and mode pyramiding using NLCD 2006 legend values."""
        if self._land_use_mode is None:
            self._land_use_mode = common_products.calculate_land_use_combined_mode(self)
        else:
            assert isinstance(self._land_use_mode, ee.Image), \
                "land_use must be an ee.Image mapped to NLCD 2006 legend values."
        return self._land_use_mode

    @property
    def hot_and_cold_pixels(self):
        """Hot and cold pixel locations. ee.List([ee.Geometry.Point(hot_coordinates), ee.Geometry.Point(cold_coordinates)])"""

        if self._hot_and_cold_pixel_switch is None:
            self._hot_and_cold_pixels = automated_pixel_selection.PixelSelection(self).selection_method
            self._hot_and_cold_pixel_switch = self._hot_and_cold_pixels
        elif self._hot_and_cold_pixels is None:
            assert isinstance(self._user_hot_cold_pixel, ee.List), \
                "hot_cold_pixel must be ee.List([ee.Feature(hot_pixel), ee.Feature(cold_pixel)])"
            self._hot_and_cold_pixels = self._user_hot_cold_pixel
        return self._hot_and_cold_pixels

    @property
    def soil_wilting_point(self):
        """"Soil wilting point."""
        if self._soil_wilting_point is None:
            self._soil_wilting_point = common_products.calculate_soil_wilting_point(self)
        else:
            assert isinstance(self._soil_wilting_point, ee.Image), \
                "soil_wilting_point must be ee.Image"
        return self._soil_wilting_point

    @property
    def soil_field_capacity(self):
        """Soil field capacity."""
        if self._soil_field_capacity is None:
            self._soil_field_capacity = common_products.calculate_soil_field_capacity(self)
        else:
            assert isinstance(self._soil_field_capacity, ee.Image), \
                "soil_wilting_point must be ee.Image"
        return self._soil_field_capacity

    @property
    def scale(self):
        band_one = ee.List(self._image_raw.bandNames().get(0))
        scale = self._image_raw.select([band_one]).projection().nominalScale()
        self._scale = scale.multiply(4.0)

        assert isinstance(self._scale, ee.Number), \
            "scale must be an ee.Number"
        return self._scale

    @property
    def pixel_selection(self):
        if self._pixel_selection is None:
            self._pixel_selection = self._PIXEL_SELECTION
        options = ['static', 'dynamic']
        assert isinstance(self._pixel_selection, str), \
            "selection type must be a str"
        assert self._pixel_selection in options, \
            "selection type must be from available methods: {}".format(', '.join(options))
        return self._pixel_selection

    @property
    def spatial_delapsing(self):
        if self._spatial_delapsing is None:
            self._spatial_delapsing = self._SPATIAL_DELAPSING
        options = [True, False]
        assert isinstance(self._spatial_delapsing, bool), \
            "selection type must be a boolean"
        assert self._spatial_delapsing in options, \
            "selection type must be from available methods: {}".format(', '.join(options))
        return self._spatial_delapsing

    @property
    def conus_only(self):
        if self._conus_only is None:
            self._conus_only = self._CONUS_ONLY
        options = [True, False]
        assert isinstance(self._conus_only, bool), \
            "selection type must be a boolean"
        assert self._conus_only in options, \
            "selection type must be from available methods: {}".format(', '.join(options))
        return self._conus_only

    @property
    def crop_type_coll(self):
        if self._crop_type_coll_id is None:
            self._crop_type_coll_id = self._CROP_TYPE_COLL_ID
        assert isinstance(self._crop_type_coll_id, str), \
            "selection type must be a str"
        return ee.ImageCollection(self._crop_type_coll_id)

    @property
    def ts_model(self):
        if self._ts_model is None:
            self._ts_model = self._TS_MODEL
        options = ['tall_vegetation', 'min_albedo', 'default']
        assert isinstance(self._ts_model, str), \
            "selection type must be a str"
        assert self._ts_model in options, \
            "selection type must be from available methods: {}".format(', '.join(options))
        return self._ts_model

    @property
    def lapse_flat(self):
        if self._lapse_flat is None:
            self._lapse_flat = self._LAPSE_FLAT
        assert isinstance(self._lapse_flat, Number), \
            "selection type must be a number"
        assert (0 <= self._lapse_flat <= 10.0), \
            "selection must be between 0 and 10"
        return self._lapse_flat

    @property
    def lapse_mtn(self):
        if self._lapse_mtn is None:
            self._lapse_mtn = self._LAPSE_MTN
        assert isinstance(self._lapse_mtn, Number), \
            "selection type must be a float"
        assert (0 <= self._lapse_mtn <= 10.0), \
            "selection must be between 0 and 10"
        return self._lapse_mtn

    @property
    def czom_adj_coeff(self):
        if self._czom_adj_coeff is None:
            self._czom_adj_coeff = self._CZOM_ADJ
        assert isinstance(self._czom_adj_coeff, Number), \
            "selection type must be a float"
        assert (0 <= self._czom_adj_coeff <= 1.0), \
            "selection must be between 0 and 1"
        return self._czom_adj_coeff

    @property
    def wind_adj_coeff(self):
        if self._wind_adj_coeff is None:
            self._wind_adj_coeff = self._WIND_ADJ
        assert isinstance(self._wind_adj_coeff, Number), \
            "selection type must be a float"
        assert (0 <= self._wind_adj_coeff <= 1.0), \
            "selection must be between 0 and 1"
        return self._wind_adj_coeff

    @property
    def leeward_adj_coeff(self):
        if self._leeward_adj_coeff is None:
            self._leeward_adj_coeff = self._LEEWARD_ADJ
        assert isinstance(self._leeward_adj_coeff, Number), \
            "selection type must be a float"
        assert (0 <= self._leeward_adj_coeff <= 2.0), \
            "selection must be between 0 and 1"
        return self._leeward_adj_coeff

    @property
    def cpsi_coeff(self):
        if self._cpsi_coeff is None:
            self._cpsi_coeff = self._CPSI_COEFF
        assert isinstance(self._cpsi_coeff, Number), \
            "selection type must be a float"
        assert (0 <= self._cpsi_coeff <= 1.0), \
            "selection must be between 0 and 1"
        return self._cpsi_coeff

    @property
    def tall_crops_toggle(self):
        if self._tall_crops_toggle is None:
            self._tall_crops_toggle = self._TALL_CROPS_TOGGLE
        assert isinstance(self._tall_crops_toggle, int), \
            "selection type must be an int"
        assert (0 <= self._tall_crops_toggle <= 1), \
            "selection must be 0 or 1"
        return self._tall_crops_toggle

    @property
    def tall_crops_zom_toggle(self):
        if self._tall_crops_zom_toggle is None:
            self._tall_crops_zom_toggle = self._TALL_CROPS_ZOM_TOGGLE
        assert isinstance(self._tall_crops_zom_toggle, int), \
            "selection type must be an int"
        assert (0 <= self._tall_crops_zom_toggle <= 1), \
            "selection must be 0 or 1"
        return self._tall_crops_zom_toggle

    @lazy_property
    def spatial_lapse_props(self):
        return lapsed_surface_regions.calculate_lapsed_surface(self)

    @lazy_property
    def lapsed_surface(self):
        lapsed = lapsed_surface_regions.calculate_lapsed_surface(self).get('lapsed_surface')
        return ee.Image(lapsed)

    @lazy_property
    def spatial_delapsing_applied(self):
        if self.spatial_delapsing:
            regress_used = ee.Number(self.spatial_lapse_props.get('regress_success'))
        else:
            # If spatially delapsing is not enabled set so doesn't use regress success from lapsed_surface_regions
            regress_used = 0
        return regress_used

    #  Attributes users cannot set on initialization

    @lazy_property
    def spatial_regression_coeffs(self):
        return lapsed_surface_regions.set_spatial_regress_coeffs(self)

    @lazy_property
    def pixel_ratings(self):
        # Rate the pixels

        ratings = automated_pixel_selection.generateRatingsStatic(
            self, self.ndvi,
            self.albedo, self.land_use_mode, self.cloud_mask, self._slope,
            self.surface_reflectance
        )

        return ratings

    @lazy_property
    def _mt_toggle(self):
        return surface_temperature.calc_mountain_toggle(self)

    @lazy_property
    def _mt_lapse_elev(self):
        return surface_temperature.find_elev_for_lapse_rate_change(self)

    @lazy_property
    def _mt_lapse_elev_prop(self):
        mt_lapse_elev = ee.Image(self._mt_lapse_elev).rename(['mt_elev_threshold']).reduceRegion(
            reducer=ee.Reducer.first(), scale=1,
            geometry=ee.Geometry.Point(0.5, 0.5)
        )
        return mt_lapse_elev.get('mt_elev_threshold')

    @lazy_property
    def _std_elev(self):
        return common_products.filter_std_elev_product(self)

    @lazy_property
    def _rel_elev(self):
        return common_products.filter_rel_elev_product(self)

    @lazy_property
    def _calibration_parameters(self):
        return automated_pixel_selection.extract_calibration_params(self)

    @lazy_property
    def calibration_props_for_export(self):
        return automated_pixel_selection.calibration_parameters_for_export(self)

    @lazy_property
    def edge_stdev(self):
        return automated_pixel_selection.detectEdges(self.ndvi)

    @lazy_property
    def instant_reference_etr(self):
        """ASCE tall crop reference evapotranspiration at the instant of satellite overpass (mm/hour)."""
        return asce_et_reference_products.instant_refet(self)\
            .select('hourly_etr')\
            .multiply(0.85)\
            .rename(['instant_reference_etr'])

    @lazy_property
    def instant_reference_eto(self):
        """ASCE tall crop reference evapotranspiration at the instant of satellite overpass (mm/hour)."""
        return asce_et_reference_products.instant_refet(self, reference_crop='grass')\
            .select('hourly_eto')\
            .multiply(0.85)\
            .rename(['instant_reference_eto'])

    @lazy_property
    def daily_reference_etr_series(self):
        """Daily ASCE tall crop reference evapotranspiration timeseries (mm/day)."""
        return self.daily_weather_series.select('daily_reference_etr')

    @lazy_property
    def daily_reference_eto_series(self):
        """Daily ASCE short crop reference evapotranspiration timeseries (mm/day)."""
        return self.daily_weather_series.select('daily_reference_eto')

    @lazy_property
    def daily_reference_etr(self):
        """Daily ASCE tall crop reference evapotranspiration
        for the image date (mm/day).
        """
        solar_day_start, solar_day_end = common_products.calculate_scene_solar_day_start_end(self)
        return ee.Image(
            self.daily_reference_etr_series
                .filterDate(solar_day_start, solar_day_end)
                .first()
            ).rename(['daily_reference_etr'])

    @lazy_property
    def _aspect(self):
        return common_products.calculate_aspect(self)

    @lazy_property
    def toa_reflectance(self):
        return surface_reflectance.calculate_toa_reflectance_mm(self)

    @lazy_property
    def daily_reference_eto(self):
        """Daily ASCE short crop reference evapotranspiration
        for the image date (mm/day).
        """
        solar_day_start, solar_day_end = common_products.calculate_scene_solar_day_start_end(self)
        return ee.Image(
            self.daily_reference_eto_series
                .filterDate(solar_day_start, solar_day_end)
                .first()
            ).rename(['daily_reference_eto'])

    @lazy_property
    def _daily_weather_overpass_date(self):
        solar_day_start, solar_day_end = common_products.calculate_scene_solar_day_start_end(self)
        return ee.Image(
            self.daily_weather_series
                .filterDate(solar_day_start, solar_day_end)
                .first()
            )

    @lazy_property
    def daily_air_temperature_min(self):
        """Daily minimum air temperature for the image date (degrees K)."""
        return self._daily_weather_overpass_date.select('daily_air_temperature_min')

    @lazy_property
    def daily_air_temperature_max(self):
        """Daily maximum air temperature for the image date (degrees K)."""
        return self._daily_weather_overpass_date.select('daily_air_temperature_max')

    @lazy_property
    def daily_specific_humidity(self):
        """Daily average specific humidity for the image date (unitless)."""
        return self._daily_weather_overpass_date.select('daily_specific_humidity')

    @lazy_property
    def daily_wind_speed(self):
        """Daily average wind speed for the image date (m/s)."""
        return self._daily_weather_overpass_date.select('daily_wind_speed')

    @lazy_property
    def daily_sw_radiation(self):
        """Daily average incoming shortwave radiation for the image date (W/m^2)."""
        return self._daily_weather_overpass_date.select('daily_sw_radiation')

    @lazy_property
    def _daily_sw_radiation_clear_sky(self):
        """Daily average incoming shortwave radiation for the image date (W/m^2)."""
        return net_radiation.calculate_daily_rso(self)

    @lazy_property
    def _hot_candidates(self):
        return self._calibration_parameters[0]

    @lazy_property
    def albedo_tall_vegetation(self):
        return surface_albedo.calculate_albedo_tall_veg_adj(self)

    @lazy_property
    def _albedo_adj(self):
        return surface_albedo.calculate_albedo_adj(self)

    @lazy_property
    def _cold_candidates(self):
        return self._calibration_parameters[1]

    @lazy_property
    def _kc_cold_pixels(self):
        return ee.Image.constant(self._cold_candidates.aggregate_mean('kc'))

    @lazy_property
    def _kc_hot_pixels(self):
        return ee.Image.constant(self._hot_candidates.aggregate_mean('kc'))

    @lazy_property
    def _doy(self):
        return common_products.calculate_doy(self.image)

    @lazy_property
    def _datum(self):
        return common_products.calculate_datum(self)

    @lazy_property
    def _surface_temperature_tall_veg(self):
        return surface_temperature.calculate_lst_tall_veg_adj_low_albedo(self)

    @lazy_property
    def _surface_temperature_dem_tall_veg(self):
        return surface_temperature.calculate_lst_dem_tall_veg_adj_low_albedo(self)

    @lazy_property
    def _surface_temperature_terrain(self):
        return surface_temperature.calculate_lst_terrain(self)

    @lazy_property
    def _mesh(self):
        return automated_pixel_selection.create_mesh(self._image_raw)

    @lazy_property
    def _rextra(self):
        return momentum_roughness.calculate_extra_aerodynamic_resistance(self)

    @lazy_property
    def surface_temperature_dem(self):
        """Surface temperature at satellite overpass delapsed to a common elevation (degrees K)."""
        return surface_temperature.calculate_surface_temperature_dem(self)

    @lazy_property
    def ts_dem_latlon_alb_adj(self):
        return surface_temperature.calculate_lst_dem_adj_low_albedo(self)

    @lazy_property
    def ts_dem_latlon(self):
        """Surface temperature at satellite overpass delapsed to a common elevation and then to
           a common latitude / longitude (degrees K)
         """
        return self.surface_temperature.add(self._total_lapse).rename(['surface_temperature_dem'])

    @lazy_property
    def _std_lapse(self):
        """Standard flat and mountain lapse rates adjusted depending on month of year"""
        month = ee.Date(self._date).get('month')
        full_lapse = surface_temperature.calculate_std_lapse(self, 6.5, self.lapse_mtn)
        std_lapse = surface_temperature.calculate_std_lapse(self, self.lapse_flat, self.lapse_mtn)

        # Adjust flat lapse rate equal to environmental lapse rate when image month falls outside growing season
        std_lapse = std_lapse.where(month.gt(10).Or(month.lt(5)), full_lapse)
        return std_lapse

    @lazy_property
    def _spatial_lapse(self):
        """Spatial lapse """
        if self.spatial_delapsing:
            spatial_lapse = self.spatial_lapse_props.get('spatial_lapse')
            spatial_lapse = ee.Image(spatial_lapse)
        else:
            spatial_lapse = ee.Image.constant(0)
        return spatial_lapse

    @lazy_property
    def _total_lapse(self):
        """Combine spatial lapse and elevation lapse"""
        spatial_lapse = self._spatial_lapse
        spatial_lapse_success = ee.Image(self.spatial_delapsing_applied)

        # Calculate full flat and mountain lapse rate assuming 6.5 fot flat lapse rate to revert to
        # When spatial delapsing fails (or outside the growing season)

        full_lapse = surface_temperature.calculate_std_lapse(self, 6.5, self.lapse_mtn)
        std_lapse = self._std_lapse

        # Conditionally replace full flat and mt lapse when spatial delapsing not applied (when sucess.eq(0))
        lapse = std_lapse.where(spatial_lapse_success.eq(0), full_lapse)

        if self.spatial_delapsing:
            # Add spatial lapse to lapse
            lapse = lapse.add(spatial_lapse)
        return lapse

    @lazy_property
    def _slope(self):
        return common_products.calculate_slope(self)

    @lazy_property
    def _ea(self):
        return common_products.calculate_ea(self)

    @lazy_property
    def _relative_humidity(self):
        return common_products.calculate_relative_humidity(self)

    @lazy_property
    def _ts_cold_pixels(self):
        return ee.Image.constant(self._cold_candidates.aggregate_mean('surface_temperature'))

    @lazy_property
    def _ts_dem_cold_pixels(self):
        return ee.Image.constant(
            self._cold_candidates.aggregate_mean('surface_temperature_dem'))

    @lazy_property
    def _rh_cold_pixels(self):
        return ee.Image.constant(self._cold_candidates.aggregate_mean('rh'))

    @lazy_property
    def _wind_speed_200_aero(self):
        # Original mean u200 wind speed calculated for scene used for aerodynamic evaporation
        return common_products.calculate_u200(self)

    @lazy_property
    def _wind_speed_200(self):
        # Set 4 m/s as lower limit to 200m wind speed
        min_u200 = ee.Image.constant(5.0)
        return self._wind_speed_200_aero.max(min_u200)

    @lazy_property
    def _wind_speed_200_combined(self):
        aero_u200 = self._wind_speed_200_aero.rename(['aero_u200'])
        nonaero_u200 = self._wind_speed_200.rename(['u200'])
        return aero_u200.addBands(nonaero_u200)

    @lazy_property
    def _wind_speed_200_adj_combined(self):
        return common_products.calculate_u200_adj(
            self, mount_wind_adj=self.wind_adj_coeff, leeward_wind_decrease_adj=self.leeward_adj_coeff)

    @lazy_property
    def _wind_speed_200_adj(self):
        return self._wind_speed_200_adj_combined.select('u200')

    @lazy_property
    def _wind_speed_200_adj_aero(self):
        return self._wind_speed_200_adj_combined.select('aero_u200')

    @lazy_property
    def _ts_dem_hot_pixels(self):
        return ee.Image.constant(self._hot_candidates.aggregate_mean('surface_temperature_dem'))

    @lazy_property
    def _ts_hot_pixels(self):
        return ee.Image.constant(self._hot_candidates.aggregate_mean('surface_temperature'))

    @lazy_property
    def _snow_water_flag(self):
        return snow_water_flag_calculation.calculate_snow_water_flag(self)

    @lazy_property
    def tall_crops_flag(self):
        """Flag for tall vegetation for crops only using CDL based classes"""
        return ee.Image(common_products.calculate_land_use_usa(self.image, self.crop_type_coll).get(1))

    @lazy_property
    def grapes_mask(self):
        """Flag for grapes to flag to not use Zom Perrier"""
        return ee.Image(common_products.calculate_land_use_usa(self.image, self.crop_type_coll).get(2))

    @lazy_property
    def _tall_veg_flag(self):
        return vegetation_indices.calculate_tall_veg_id(self, tall_crops_toggle=self.tall_crops_toggle)

    @lazy_property
    def _zom_adj(self):
        return momentum_roughness.calculate_zom_adj(self)

    @lazy_property
    def _ab(self):
        return gridded_dT.calculate_gridded_dt(self).select(['a', 'b'])

    @lazy_property
    def _dt_props(self):
        return gridded_dT.calculate_gridded_dt(self)

    @lazy_property
    def _sensible_heat_flux_product(self):
        return sensible_heat_flux.calculate_sensible_heat_flux(self, ts_model=self.ts_model, cpsi=self.cpsi_coeff)

    @lazy_property
    def sensible_heat_flux(self):
        """Sensible heat flux at satellite overpass (W/m^2)."""
        return self._sensible_heat_flux_product.select(0)

    @lazy_property
    def _evapor_water(self):
        return self._sensible_heat_flux_product.select(1)

    @lazy_property
    def etrf(self):
        """Fraction of ASCE tall crop reference ET."""
        etrf = etrf_et24.calculate_etrf_et24(self)\
            .select('etrf')\
            .set({'system:time_start': self._image_raw.get('system:time_start')}).max(0.0)
        return etrf

    @lazy_property
    def etrf_export(self):
        """Fraction of ASCE tall crop reference ET."""
        etrf = self.etrf\
            .select('etrf').min(2.0).max(0.0)
        return etrf

    @lazy_property
    def etrf_for_stats(self):
        """Fraction of ASCE tall crop reference ET."""
        etrf = etrf_et24.calculate_etrf_et24(self) \
            .select('etrf') \
            .set({'system:time_start': self._image_raw.get('system:time_start')})
        return etrf

    @lazy_property
    def et_fraction(self):
        """Used as equivalent to etrf converted to etof for OpenET exports. Clamped to an ETrF of 2.0 for water
        and 1.3 for all other land uses"""
        et_fraction = self.etrf\
            .select('etrf').min(2.0)\
            .where(self.etrf.select('etrf').gt(1.3).And(self.land_use.neq(11)), 1.3) \
            .multiply(self.instant_reference_etr.divide(self.instant_reference_eto))\
            .rename('et_fraction').max(0.0)
        return et_fraction

    @lazy_property
    def et_reference(self):
        """Used as equivalent to daily_reference_etr for OpenET exports"""
        return self.daily_reference_etr.rename('et_reference')

    @lazy_property
    def etrf_instant(self):
        """Fraction of ASCE tall reference ET at satellite overpass."""
        return etrf_et24.calculate_etrf(self).multiply(net_radiation.radiation_adjustment_coefficient(self))

    @lazy_property
    def eta(self):
        """Actual evaporation for the image date (mm/day)."""
        eta = etrf_et24.calculate_etrf_et24(self)\
            .select('eta')\
            .set({'system:time_start': self._image_raw.get('system:time_start')})
        return eta

    @lazy_property
    def et(self):
        """Used as equivalent to eta for OpenET exports"""
        et = self.eta\
            .select('eta').rename('et').max(0.0)
        return et

    @lazy_property
    def etof(self):
        """Fraction of ASCE short crop reference ET."""
        eta = self.eta.select('eta')
        eto = self.daily_reference_eto
        return eta.divide(eto).rename(['etof'])

    @lazy_property
    def calibration_rating(self):
        """An estimate of the quality of the calibration from 0 to 1, 1 being best."""
        return automated_pixel_selection.PixelSelection(self).calibration_rating

    @lazy_property
    def _cos_theta(self):
        return common_products.calculate_cos_theta_flat(self)

    @lazy_property
    def _cos_theta_mountain(self):
        return common_products.calculate_cos_theta_mountain(self)

    def calculate(self, variables=['eta', 'etr', 'etrf']):
        """Return a multiband image of calculated variables.

        :param variables: A list of strings matching image attribute
        names.
        :returns: An image with the variables as bands with associated export metadata properties.
        """

        output_images = [getattr(self, v) for v in variables]
        export_props = ee.Image(self.export_props)

        # Prevent when calling to generate image id's from calculating metadata (slow since has to calculate etrf, etc)
        if 'et_fraction' not in variables:
            output_vars = ee.Image.cat(output_images).set({
                'system:index': self._image_raw.get('system:index'),
                'system:time_start': self._image_raw.get('system:time_start'),
                'image_id': self._image_raw.get('system:id')
            })

        else:
            # TODO: Why does the masking need to be done here and not working in the collection class?
            output_vars = ee.Image.cat(output_images).set({
                'system:index': self._image_raw.get('system:index'),
                'system:time_start': self._image_raw.get('system:time_start'),
                'image_id': self._image_raw.get('system:id')
            }).updateMask(self.mask).copyProperties(export_props)

        # Explicit casting since copyProperties returns an element obj
        return ee.Image(output_vars)

    @lazy_property
    def mask(self):
        """Mask of all active pixels (based on the cloud mask)"""
        # Added the full cloud mask based on despeckling and dilation steps for OpenET exports
        # Explicit casting. Cloud mask is 1 for clouds, .eq(0) reverses that to set 1 for valid pixels for mask
        mask = ee.Image(self.cloud_mask_openet).eq(0)

        return mask\
            .rename(['mask'])\
            .set({
                'system:index': self._image_raw.get('system:index'),
                'system:time_start': self._image_raw.get('system:time_start'),
                'image_id': self._image_raw.get('system:id')
            }).uint8()

    @lazy_property
    def time(self):
        """Return an image of the 0 UTC time (in milliseconds)"""
        date_0utc = ee.Date.fromYMD(
            self._date.get('year'),
            self._date.get('month'),
            self._date.get('day')
        ).millis().divide(1000).floor().multiply(1000)
        # TODO: self.image below used to be self.mask but mask relies on etrf which slows things down.
        return self.image.select('red')\
            .double().multiply(0).add(date_0utc)\
            .rename(['time'])\
            .set({
                'system:index': self._image_raw.get('system:index'),
                'system:time_start': self._image_raw.get('system:time_start'),
                'image_id': self._image_raw.get('system:id')
        })

    @lazy_property
    def etrf_stats_props(self):
        """Masking to include Ag pixels, determine high ETrF values and negative ETrF values for low NDVI"""
        return automated_pixel_selection.etrf_stats_calculation(self)

    @lazy_property
    def ag_used_for_cold_pixel(self):
        return automated_pixel_selection.PixelSelection(self).has_sufficient_cold_ag_pix

    @lazy_property
    def ag_used_for_hot_pixel(self):
        return automated_pixel_selection.PixelSelection(self).has_sufficient_hot_ag_pix

    @lazy_property
    def export_props(self):
        """Combines calibration and spatial regression properties to an image to use to copy / set properties
         on exported ETrF images

         :authors: Peter ReVelle
         """
        spatial_coeffs = self.spatial_regression_coeffs
        spatial_coeffs_names = ee.Dictionary(spatial_coeffs).keys()
        spatial_coeffs = ee.Feature(None, spatial_coeffs)

        spatial_cold_temps_dict = ee.Dictionary(self.spatial_lapse_props.get('cold_ts_dem_stats'))
        spatial_cold_temps_names = spatial_cold_temps_dict.keys()
        spatial_cold_temps = ee.Feature(None, spatial_cold_temps_dict)

        # Disabled because this causes the exports to time out
        # etrf_stats = self.etrf_stats_props
        # etrf_stats_names = ee.Dictionary(etrf_stats).keys()
        # etrf_stats = ee.Feature(None, etrf_stats)

        calib_props = ee.Image(
            EEFluxExportCalibrations(self)._compute_calibration_parameters).clip(
            self.image.geometry()
        )
        additional_calib_props = ee.Image(
            EEFluxExportCalibrations(self)._additional_calibration_parameters).clip(
            self.image.geometry()
        )

        pixels = ['HOT', 'COLD']

        calib_parameters_dict = EEFluxExportCalibrations(self).calibration_parameters_dict
        names = sorted(calib_parameters_dict.keys())
        calib_prop_names = [calib_parameters_dict[n] + '_' + p for n in names for p in pixels]
        calib_prop_names = calib_prop_names.append(['A', 'B'])

        additional_parameters_dict = EEFluxExportCalibrations(self).additional_parameters_dict
        names = sorted(additional_parameters_dict.keys())
        additional_prop_names = [additional_parameters_dict[n] + '_' + p for n in names for p in pixels]

        image_date = ee.Date(self._image.get('system:time_start')).format('YYYY-MM-dd')

        # Disabled for now because causing an error

        output_img = ee.Image()
        output_img = output_img \
            .copyProperties(spatial_coeffs, spatial_coeffs_names) \
            .copyProperties(calib_props, calib_prop_names) \
            .copyProperties(additional_calib_props, additional_prop_names) \
            .copyProperties(spatial_cold_temps, spatial_cold_temps_names) \
            .setMulti({'SPATIAL_DELAPSING_ENABLED': int(self._spatial_delapsing),
                       'QUALITY': self.calibration_rating,
                       'DATE': image_date,
                       'pixel_selection': self.pixel_selection,
                       'ts_model': self.ts_model,
                       'lapse_flat': self.lapse_flat,
                       'lapse_mtn': self.lapse_mtn,
                       'mt_elevation_threshold': self._mt_lapse_elev_prop,
                       'ag_used_for_cold_pixel': self.ag_used_for_cold_pixel,
                       'ag_used_for_hot_pixel': self.ag_used_for_hot_pixel,
                       'czom_adj_coeff': self.czom_adj_coeff,
                       'wind_adj_coeff': self.wind_adj_coeff,
                       'leeward_adj_coeff': self.leeward_adj_coeff,
                       'cpsi_adj_coeff': self.cpsi_coeff,
                       'tall_crops_toggle': self.tall_crops_toggle,
                       'tall_crops_zom_toggle': self.tall_crops_zom_toggle
                       })

        return output_img

    @classmethod
    def from_image_id(cls, image_id, **kwargs):
        """Constructs an eeMETRIC Image instance from an image ID
        Parameters
        ----------
        image_id : str
            An earth engine image ID.
            (i.e. 'LANDSAT/LC08/C02/T1_L2/LC08_044033_20170716')
        kwargs
            Keyword arguments to pass through to model init.
        Returns
        -------
        new instance of Image class
        """

        try:
            method_name = cls._COLLECTION_METHODS[image_id.rsplit('/', 1)[0]]
        except KeyError:
            raise ValueError('unsupported collection ID: {}'.format(image_id))
        except Exception as e:
            raise Exception('unhandled exception: {}'.format(e))

        method = getattr(cls, method_name)

        return method(ee.Image(image_id), **kwargs)

    @classmethod
    def get_matched_toa_image(cls, input_image):
        # Find TOA image matching the Collection image based on the LANDSAT_SCENE_ID property

        scene_id = input_image.get('LANDSAT_SCENE_ID')

        l8 = ee.ImageCollection('LANDSAT/LC08/C01/T1_RT_TOA')
        l7 = ee.ImageCollection('LANDSAT/LE07/C01/T1_RT_TOA')
        l5 = ee.ImageCollection('LANDSAT/LT05/C01/T1_TOA')
        coll2 = l5.merge(l7).merge(l8)

        matched_image = coll2.filter(ee.Filter.eq('LANDSAT_SCENE_ID', scene_id)).first()

        return ee.Image(matched_image)

    @classmethod
    def get_matched_toa_t1_sr_image(cls, input_image):
        # Find TOA image matching the Collection SR image based on the LANDSAT_SCENE_ID property

        scene_id = input_image.get('LANDSAT_ID')

        l8 = ee.ImageCollection("LANDSAT/LC08/C01/T1_RT_TOA")
        l7 = ee.ImageCollection('LANDSAT/LE07/C01/T1_RT_TOA')
        l5 = ee.ImageCollection('LANDSAT/LT05/C01/T1_TOA')
        coll2 = l5.merge(l7).merge(l8)

        matched_image = coll2.filter(ee.Filter.eq('LANDSAT_PRODUCT_ID', scene_id)).first()

        return ee.Image(matched_image)

    @classmethod
    def get_matched_c2_toa_image(cls, input_image):
        # Find TOA image matching the Collection image based on the LANDSAT_SCENE_ID property

        scene_id = input_image.get('LANDSAT_SCENE_ID')

        l9 = ee.ImageCollection('LANDSAT/LC09/C02/T1_TOA')
        l8 = ee.ImageCollection('LANDSAT/LC08/C02/T1_RT_TOA')
        l7 = ee.ImageCollection('LANDSAT/LE07/C02/T1_RT_TOA')
        l5 = ee.ImageCollection('LANDSAT/LT05/C02/T1_TOA')
        coll2 = l5.merge(l7).merge(l8).merge(l9)

        matched_image = coll2.filter(ee.Filter.eq('LANDSAT_SCENE_ID', scene_id)).first()

        return ee.Image(matched_image)

    @classmethod
    def set_default_cloudmask_args(cls, cloudmask_args):
        # Default the cloudmask flags to True if they were not
        # Eventually these will probably all default to True in openet.core
        if 'cirrus_flag' not in cloudmask_args.keys():
            cloudmask_args['cirrus_flag'] = True
        if 'dilate_flag' not in cloudmask_args.keys():
            cloudmask_args['dilate_flag'] = True
        if 'shadow_flag' not in cloudmask_args.keys():
            cloudmask_args['shadow_flag'] = True
        if 'snow_flag' not in cloudmask_args.keys():
            cloudmask_args['snow_flag'] = False

        return cloudmask_args

    @classmethod
    def from_landsat_c1(cls, image_raw, cloudmask_args={}, **kwargs):

        image_raw = ee.Image(image_raw)
        bqa_band = image_raw.select('BQA')
        toa_image = cls.get_matched_toa_image(image_raw)
        toa_image = ee.Image(toa_image)

        l5_spacecraft_id = 'LANDSAT_5'
        l7_spacecraft_id = 'LANDSAT_7'
        l8_spacecraft_id = 'LANDSAT_8'

        esun = {
            l5_spacecraft_id: [1983, 1796, 1536, 1031, 220, 1, 83.44],
            l7_spacecraft_id: [1997, 1812, 1533, 1039, 230.8, 1, 84.90],
            l8_spacecraft_id: [1973.28, 1842.68, 1565.17, 963.6900000000001, 245, 1, 82.106]}

        c1 = {
            l5_spacecraft_id: [0.987, 2.319, 0.951, 0.375, 0.234, 1, 0.365],
            l7_spacecraft_id: [0.987, 2.319, 0.951, 0.375, 0.234, 1, 0.365],
            l8_spacecraft_id: [0.987, 2.148, 0.942, 0.248, 0.260, 1, 0.315]}

        c2 = {
            l5_spacecraft_id: [-0.00071, -0.00016, -0.00033, -0.00048, -0.00101, 0, -0.00097],
            l7_spacecraft_id: [-0.00071, -0.00016, -0.00033, -0.00048, -0.00101, 0, -0.00097],
            l8_spacecraft_id: [-0.000727, -0.000199, -0.000261, -0.000410, -0.001084, 0, -0.000975]}

        c3 = {
            l5_spacecraft_id: [0.000036, 0.000105, 0.00028, 0.005018, 0.004336, 0, 0.004296],
            l7_spacecraft_id: [0.000036, 0.000105, 0.00028, 0.005018, 0.004336, 0, 0.004296],
            l8_spacecraft_id: [0.000037, 0.000058, 0.000406, 0.000563, 0.000675, 0, 0.004012]}

        c4 = {
            l5_spacecraft_id: [0.0880, 0.0437, 0.0875, 0.1355, 0.0560, 0, 0.0155],
            l7_spacecraft_id: [0.0880, 0.0437, 0.0875, 0.1355, 0.0560, 0, 0.0155],
            l8_spacecraft_id: [0.08690000000000001, 0.0464, 0.09279999999999999, 0.2256, 0.06320000000000001, 0, 0.0116]}

        c5 = {
            l5_spacecraft_id: [0.0789, -1.2697, 0.1014, 0.6621, 0.7757, 1, 0.639],
            l7_spacecraft_id: [0.0789, -1.2697, 0.1014, 0.6621, 0.7757, 1, 0.639],
            l8_spacecraft_id: [0.0788, -1.0962, 0.1125, 0.7991, 0.7549, 1, 0.6906]}

        cb = {
            l5_spacecraft_id: [0.640, 0.310, 0.286, 0.189, 0.274, 0, -0.186],
            l7_spacecraft_id: [0.640, 0.310, 0.286, 0.189, 0.274, 0, -0.186],
            l8_spacecraft_id: [0.640, 0.310, 0.286, 0.189, 0.274, 0, -0.186]}

        wb = {
            l5_spacecraft_id: [0.2545, 0.1486, 0.148, 0.31, 0.1025, 0, 0.0364],
            l7_spacecraft_id: [0.2545, 0.1486, 0.148, 0.31, 0.1025, 0, 0.0364],
            l8_spacecraft_id: [0.2545, 0.1486, 0.148, 0.31, 0.1025, 0, 0.0364]}

        K1 = {
            l5_spacecraft_id: 607.76,
            l7_spacecraft_id: image_raw.get('K1_CONSTANT_BAND_6_VCID_1'),
            l8_spacecraft_id: image_raw.get('K1_CONSTANT_BAND_10')}

        K2 = {
            l5_spacecraft_id: 1260.56,
            l7_spacecraft_id: image_raw.get('K2_CONSTANT_BAND_6_VCID_1'),
            l8_spacecraft_id: image_raw.get('K2_CONSTANT_BAND_10')}

        QCALMAX = {
            l5_spacecraft_id: 255,
            l7_spacecraft_id: 255,
            l8_spacecraft_id: 65535}

        ADD_BLUE = {
            l5_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_1'),
            l7_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_1'),
            l8_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_2')
            }
        ADD_GREEN = {
            l5_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_2'),
            l7_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_2'),
            l8_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_3')
            }
        ADD_RED = {
            l5_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_3'),
            l7_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_3'),
            l8_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_4')
            }
        ADD_NIR = {
            l5_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_4'),
            l7_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_4'),
            l8_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_5')
            }
        ADD_SWIR1 = {
            l5_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_5'),
            l7_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_5'),
            l8_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_6')
            }
        ADD_THERMAL = {
            l5_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_6'),
            l7_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_6_VCID_1'),
            l8_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_10')
            }
        ADD_SWIR2 = {
            l5_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_7'),
            l7_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_7'),
            l8_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_7')
            }

        MUL_BLUE = {
            l5_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_1'),
            l7_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_1'),
            l8_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_2')
            }
        MUL_GREEN = {
            l5_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_2'),
            l7_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_2'),
            l8_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_3')
            }
        MUL_RED = {
            l5_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_3'),
            l7_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_3'),
            l8_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_4')
            }
        MUL_NIR = {
            l5_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_4'),
            l7_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_4'),
            l8_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_5')
            }
        MUL_SWIR1 = {
            l5_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_5'),
            l7_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_5'),
            l8_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_6')
            }
        MUL_THERMAL = {
            l5_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_6'),
            l7_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_6_VCID_1'),
            l8_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_10')
            }
        MUL_SWIR2 = {
            l5_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_7'),
            l7_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_7'),
            l8_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_7')
            }

        def props(landsat):
            return {
                'ESUN': esun[landsat], 'c1': c1[landsat], 'c2': c2[landsat],
                'c3': c3[landsat], 'c4': c4[landsat], 'c5': c5[landsat],
                'cb': cb[landsat], 'wb': wb[landsat], 'K1': K1[landsat],
                'K2': K2[landsat], 'QCALMAX': QCALMAX[landsat],
                'RADIANCE_ADD_BAND_blue': ADD_BLUE[landsat],
                'RADIANCE_ADD_BAND_green': ADD_GREEN[landsat],
                'RADIANCE_ADD_BAND_red': ADD_RED[landsat],
                'RADIANCE_ADD_BAND_nir': ADD_NIR[landsat],
                'RADIANCE_ADD_BAND_swir1': ADD_SWIR1[landsat],
                'RADIANCE_ADD_BAND_thermal': ADD_THERMAL[landsat],
                'RADIANCE_ADD_BAND_swir2': ADD_SWIR2[landsat],
                'RADIANCE_MULT_BAND_blue': MUL_BLUE[landsat],
                'RADIANCE_MULT_BAND_green': MUL_GREEN[landsat],
                'RADIANCE_MULT_BAND_red': MUL_RED[landsat],
                'RADIANCE_MULT_BAND_nir': MUL_NIR[landsat],
                'RADIANCE_MULT_BAND_swir1': MUL_SWIR1[landsat],
                'RADIANCE_MULT_BAND_thermal': MUL_THERMAL[landsat],
                'RADIANCE_MULT_BAND_swir2': MUL_SWIR2[landsat]
                }

        add_band = ee.Dictionary({
            l5_spacecraft_id: ['B6'],
            l7_spacecraft_id: ['B6_VCID_1'],
            l8_spacecraft_id: ['B10']})
        rename_band = ee.Dictionary({
            l5_spacecraft_id: ['B1', 'B2', 'B3', 'B4', 'B5', 'B6', 'B7'],
            l7_spacecraft_id: ['B1', 'B2', 'B3', 'B4', 'B5', 'B6_VCID_1', 'B7'],
            l8_spacecraft_id: ['B2', 'B3', 'B4', 'B5', 'B6', 'B10', 'B7']})
        set_prop = ee.Dictionary({
            l5_spacecraft_id: props(l5_spacecraft_id),
            l7_spacecraft_id: props(l7_spacecraft_id),
            l8_spacecraft_id: props(l8_spacecraft_id)})
        satellite = image_raw.get('SPACECRAFT_ID')

        img = image_raw.select(rename_band.get(satellite), cls._LANDSAT_BANDS)\
            .set(set_prop.get(satellite))\

        shared_mask = img.select('blue')\
            .And(img.select('green'))\
            .And(img.select('red'))\
            .And(img.select('nir'))\
            .And(img.select('swir1'))\
            .And(img.select('thermal'))\
            .And(img.select('swir2'))

        input_image = img.updateMask(shared_mask)

        # Have to recast after setting props
        input_image = ee.Image(input_image)

        cloud_mask = openet.core.common.landsat_c1_toa_cloud_mask(
                    image_raw, **cloudmask_args)
        cloud_mask = cloud_mask.Not().rename(['cloud_mask'])

        simple_cloud_score = ee.Algorithms.Landsat.simpleCloudScore(toa_image) \
            .select("cloud")

        return cls(image=input_image,
                   image_raw=image_raw,
                   toa_image=toa_image,
                   simple_cloud_score=simple_cloud_score,
                   bqa_band=bqa_band,
                   bqa_mask=cloud_mask,
                   **kwargs)

    @classmethod
    def from_landsat_c1_toa(cls, toa_image, cloudmask_args={}, **kwargs):
        """Returns a eeMETRIC Image instance from a Landsat Collection 1 TOA image
        Parameters
        ----------
        toa_image : ee.Image, str
            A raw Landsat Collection 1 TOA image or image ID.
        cloudmask_args : dict
            keyword arguments to pass through to cloud mask function
        kwargs : dict
            Keyword arguments to pass through to Image init function
        Returns
        -------
        Image
        """
        toa_image = ee.Image(toa_image)
        image_raw = toa_image
        bqa_band = image_raw.select('BQA')

        # Use the SPACECRAFT_ID property identify each Landsat type
        spacecraft_id = ee.String(toa_image.get('SPACECRAFT_ID'))

        l5_spacecraft_id = 'LANDSAT_5'
        l7_spacecraft_id = 'LANDSAT_7'
        l8_spacecraft_id = 'LANDSAT_8'

        def props(landsat):
            return {'wb': wb[landsat]}

        wb = {
            l5_spacecraft_id: [0.2545, 0.1486, 0.148, 0.31, 0.1025, 0, 0.0364],
            l7_spacecraft_id: [0.2545, 0.1486, 0.148, 0.31, 0.1025, 0, 0.0364],
            l8_spacecraft_id: [0.2545, 0.1486, 0.148, 0.31, 0.1025, 0, 0.0364]}

        set_prop = ee.Dictionary({
            l5_spacecraft_id: props(l5_spacecraft_id),
            l7_spacecraft_id: props(l7_spacecraft_id),
            l8_spacecraft_id: props(l8_spacecraft_id)})

        # Rename bands to generic names
        # Rename thermal band "k" coefficients to generic names
        input_bands = ee.Dictionary({
            'LANDSAT_4': ['B1', 'B2', 'B3', 'B4', 'B5', 'B7', 'B6', 'BQA'],
            'LANDSAT_5': ['B1', 'B2', 'B3', 'B4', 'B5', 'B7', 'B6', 'BQA'],
            'LANDSAT_7': ['B1', 'B2', 'B3', 'B4', 'B5', 'B7', 'B6_VCID_1',
                          'BQA'],
            'LANDSAT_8': ['B2', 'B3', 'B4', 'B5', 'B6', 'B7', 'B10', 'BQA'],
        })
        output_bands = ['blue', 'green', 'red', 'nir', 'swir1', 'swir2', 'thermal',
                        'BQA']
        k1 = ee.Dictionary({
            'LANDSAT_4': 'K1_CONSTANT_BAND_6',
            'LANDSAT_5': 'K1_CONSTANT_BAND_6',
            'LANDSAT_7': 'K1_CONSTANT_BAND_6_VCID_1',
            'LANDSAT_8': 'K1_CONSTANT_BAND_10',
        })
        k2 = ee.Dictionary({
            'LANDSAT_4': 'K2_CONSTANT_BAND_6',
            'LANDSAT_5': 'K2_CONSTANT_BAND_6',
            'LANDSAT_7': 'K2_CONSTANT_BAND_6_VCID_1',
            'LANDSAT_8': 'K2_CONSTANT_BAND_10',
        })
        prep_image = toa_image \
            .select(input_bands.get(spacecraft_id), output_bands) \
            .set({
            'K1': ee.Number(toa_image.get(k1.get(spacecraft_id))),
            'K2': ee.Number(toa_image.get(k2.get(spacecraft_id))),
        })

        # Set default cloudmask_args
        if 'cirrus_flag' not in cloudmask_args.keys():
            cloudmask_args['cirrus_flag'] = True
        if 'snow_flag' not in cloudmask_args.keys():
            cloudmask_args['snow_flag'] = False

        cloud_mask = openet.core.common.landsat_c1_toa_cloud_mask(
                    image_raw, **cloudmask_args)
        cloud_mask = cloud_mask.Not().rename(['cloud_mask'])

        # Build the input image
        input_image = prep_image

        # Apply the cloud mask and add properties
        input_image = input_image \
            .set({
            'system:index': toa_image.get('system:index'),
            'system:time_start': toa_image.get('system:time_start'),
            'system:id': toa_image.get('system:id')})\
            .set(set_prop.get(spacecraft_id))\
            .copyProperties(toa_image)  # Copy properties from original image for necessary internal calculations

        # Have to recast after setting properties
        input_image = ee.Image(input_image)

        # Instantiate the class
        return cls(image=input_image,
                   image_raw=image_raw,
                   toa_image=toa_image,
                   bqa_band=bqa_band,
                   bqa_mask=cloud_mask,
                   **kwargs)

    @classmethod
    def from_landsat_c1_sr(cls, sr_image, cloudmask_args={}, **kwargs):
        """Returns a eeMETRIC Image instance from a Landsat Collection 1 SR image
        Parameters
        ----------
        sr_image : ee.Image, str
            A raw Landsat Collection 1 SR image or image ID.
        cloudmask_args : dict
            keyword arguments to pass through to cloud mask function
        kwargs : dict
            Keyword arguments to pass through to Image init function
        Returns
        -------
        Image
        """
        sr_image = ee.Image(sr_image)
        sr_image_raw = sr_image
        bqa_band = sr_image.select('pixel_qa')

        toa_image = cls.get_matched_toa_t1_sr_image(sr_image)
        toa_image = ee.Image(toa_image)

        # Use the SATELLITE property identify each Landsat type
        spacecraft_id = ee.String(sr_image.get('SATELLITE'))

        # Rename bands to generic names
        # Rename thermal band "k" coefficients to generic names
        input_bands = ee.Dictionary({
            'LANDSAT_4': ['B1', 'B2', 'B3', 'B4', 'B5', 'B7', 'B6', 'pixel_qa'],
            'LANDSAT_5': ['B1', 'B2', 'B3', 'B4', 'B5', 'B7', 'B6', 'pixel_qa'],
            'LANDSAT_7': ['B1', 'B2', 'B3', 'B4', 'B5', 'B7', 'B6', 'pixel_qa'],
            'LANDSAT_8': ['B2', 'B3', 'B4', 'B5', 'B6', 'B7', 'B10', 'pixel_qa'],
        })
        output_bands = ['blue', 'green', 'red', 'nir', 'swir1', 'swir2', 'thermal',
                        'pixel_qa']

        def props(landsat):
            return {'wb': wb[landsat]}

        l5_spacecraft_id = 'LANDSAT_5'
        l7_spacecraft_id = 'LANDSAT_7'
        l8_spacecraft_id = 'LANDSAT_8'

        wb = {
            l5_spacecraft_id: [0.2545, 0.1486, 0.148, 0.31, 0.1025, 0, 0.0364],
            l7_spacecraft_id: [0.2545, 0.1486, 0.148, 0.31, 0.1025, 0, 0.0364],
            l8_spacecraft_id: [0.2545, 0.1486, 0.148, 0.31, 0.1025, 0, 0.0364]}

        set_prop = ee.Dictionary({
            l5_spacecraft_id: props(l5_spacecraft_id),
            l7_spacecraft_id: props(l7_spacecraft_id),
            l8_spacecraft_id: props(l8_spacecraft_id)})

        # TODO: Follow up with Simon about adding K1/K2 to SR collection
        # Hardcode values for now
        k1 = ee.Dictionary({
            'LANDSAT_4': 607.76, 'LANDSAT_5': 607.76,
            'LANDSAT_7': 666.09, 'LANDSAT_8': 774.8853})
        k2 = ee.Dictionary({
            'LANDSAT_4': 1260.56, 'LANDSAT_5': 1260.56,
            'LANDSAT_7': 1282.71, 'LANDSAT_8': 1321.0789})
        prep_image = sr_image \
            .select(input_bands.get(spacecraft_id), output_bands) \
            .multiply([0.0001, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001, 0.1, 1]) \
            .set({'K1': ee.Number(k1.get(spacecraft_id)),
                  'K2': ee.Number(k2.get(spacecraft_id))})

        # Set default cloudmask_args
        if 'shadow_flag' not in cloudmask_args.keys():
            cloudmask_args['shadow_flag'] = True
        if 'snow_flag' not in cloudmask_args.keys():
            cloudmask_args['snow_flag'] = False

        cloud_mask = openet.core.common.landsat_c1_sr_cloud_mask(
            sr_image, **cloudmask_args)

        simple_cloud_score = ee.Algorithms.Landsat.simpleCloudScore(toa_image) \
            .select("cloud")

        # Build the input image
        input_image = ee.Image(prep_image)

        # Apply the cloud mask and add properties
        input_image = input_image \
            .set({'system:index': sr_image.get('system:index'),
                  'system:time_start': sr_image.get('system:time_start'),
                  'system:id': sr_image.get('system:id'),
                  }).set(set_prop.get(spacecraft_id))\
            .copyProperties(sr_image)  # Copy properties from original image for necessary internal calculations

        # Have to recast after setting properties
        input_image = ee.Image(input_image)

        # Adjust sr image order to match wb coefficient order used for T1 so albedo function works correctly
        sr_image = input_image.select(['blue', 'green', 'red', 'nir', 'swir1', 'thermal', 'swir2'])

        # Instantiate the class
        return cls(image=input_image,
                   image_raw=sr_image_raw,
                   toa_image=toa_image,
                   surface_reflectance=sr_image,
                   bqa_band=bqa_band,
                   bqa_mask=cloud_mask,
                   simple_cloud_score=simple_cloud_score,
                   **kwargs)

    @classmethod
    def set_fallback_toa_image(cls, coll_image, toa_image):
        """
        Checks to see if a matching toa image is found for the current collection image and returns a fallback
        placeholder image if a TOA image is not available

        :return:
        """

        l9 = ee.ImageCollection('LANDSAT/LC09/C02/T1_TOA')
        l8 = ee.ImageCollection('LANDSAT/LC08/C02/T1_RT_TOA')
        l7 = ee.ImageCollection('LANDSAT/LE07/C02/T1_RT_TOA')
        l5 = ee.ImageCollection('LANDSAT/LT05/C02/T1_TOA')
        coll2 = l5.merge(l7).merge(l8).merge(l9)

        path = coll_image.get('WRS_PATH')
        row = coll_image.get('WRS_ROW')

        filler_toa_image = coll2.filter(ee.Filter.And(
            ee.Filter.eq('WRS_PATH', path),
            ee.Filter.eq('WRS_ROW', row))).first()

        toa_coll_size = ee.FeatureCollection([coll_image, toa_image]).size()

        one = ee.Number(1)
        toa_coll_size_check = toa_coll_size.lt(2)
        toa_image_flag = one.multiply(toa_coll_size_check).add(one.subtract(toa_coll_size_check).multiply(0))

        # Set flag value on NLCD image for filtering
        filler_toa_image = filler_toa_image.set("UTM_ZONE", toa_image_flag)

        toa_collection = ee.FeatureCollection([toa_image, filler_toa_image])

        filtered = ee.Image(toa_collection.filter(ee.Filter.gt("UTM_ZONE", 0)).first())

        return filtered, toa_coll_size_check

    @classmethod
    def smoothing_coll2_lst(cls, sr_image, conus_only=True):
        """ Apply correction to Collection 2 LST by smoothing Aster emissivity and recalculating LST following the
        procedure in the white paper by R.Allen and A.Kilic (2022) that is based on
        Malakar, N.K., Hulley, G.C., Hook, S.J., Laraby, K., Cook, M. and Schott, J.R., 2018.
        An operational land surface temperature product for Landsat thermal data: Methodology and validation.
        IEEE Transactions on Geoscience and Remote Sensing, 56(10), pp.5717-5735.

        :param sr_image: Surface reflectance image [ee.Image]
        :param conus_only: Boolean [boolean] to use saved soil emissivity collection inside CONUS (True)
        :return: L8_LST_smooth: LST recalculated from smoothed emissivity [ee.Image]

        :authors: Peter ReVelle, Richard Allen, Ayse Kilic
        """
        spacecraft_id = ee.String(sr_image.get('SPACECRAFT_ID'))

        if conus_only:
            # Get soil emissivity image by path/row
            wrs_path = ee.Number(sr_image.get('WRS_PATH'))
            wrs_path = ee.Number(wrs_path.format('%03d'))
            wrs_row = ee.Number(sr_image.get('WRS_ROW'))
            wrs_row = ee.Number(wrs_row.format('%03d'))
            soil_emis_coll = ee.ImageCollection(cls._SOIL_EMIS_COLL_ID)

            soil_emis = ee.Image(
                soil_emis_coll.filter(ee.Filter.eq("wrs_path", wrs_path))
                .filter(ee.Filter.eq("wrs_row", wrs_row)).first())
        else:
            soil_emis = 0.97

        veg_emis = 0.99

        # Set K1, K2 values
        k1 = ee.Dictionary({
            'LANDSAT_4': 607.76, 'LANDSAT_5': 607.76,
            'LANDSAT_7': 666.09, 'LANDSAT_8': 774.8853,
            'LANDSAT_9': 799.0284})
        k2 = ee.Dictionary({
            'LANDSAT_4': 1260.56, 'LANDSAT_5': 1260.56,
            'LANDSAT_7': 1282.71, 'LANDSAT_8': 1321.0789,
            'LANDSAT_9': 1329.0284})

        # Set c13, c14, and c regression coefficients from Malakar et al. (2018)
        # Landsat 9 coefficients are copied from L8
        c13 = ee.Dictionary({
            'LANDSAT_4': 0.3222, 'LANDSAT_5': -0.0723,
            'LANDSAT_7': 0.2147, 'LANDSAT_8': 0.6820,
            'LANDSAT_9': 0.6820})
        c14 = ee.Dictionary({
            'LANDSAT_4': 0.6498, 'LANDSAT_5': 1.0521,
            'LANDSAT_7': 0.7789, 'LANDSAT_8': 0.2578,
            'LANDSAT_9': 0.2578})
        c = ee.Dictionary({
            'LANDSAT_4': 0.0272, 'LANDSAT_5': 0.0195,
            'LANDSAT_7': 0.0058, 'LANDSAT_8': 0.0584,
            'LANDSAT_9': 0.0584})
        sr_image = sr_image \
            .set({
                  'K1': ee.Number(k1.get(spacecraft_id)),
                  'K2': ee.Number(k2.get(spacecraft_id)),
                  'c13': ee.Number(c13.get(spacecraft_id)),
                  'c14': ee.Number(c14.get(spacecraft_id)),
                  'c': ee.Number(c.get(spacecraft_id))
                  })

        # Aster Global Emissivity Dataset
        ged = ee.Image("NASA/ASTER_GED/AG100_003")

        ndvi = sr_image.normalizedDifference(['nir', 'red']).rename('NDVI')

        def get_matched_c2_t1_rt_image(input_image):
            # Find Coll 2 T1 raw and RT image matching the Collection image based on the LANDSAT_SCENE_ID property

            scene_id = input_image.get('LANDSAT_SCENE_ID')

            l4 = ee.ImageCollection('LANDSAT/LT04/C02/T1')
            l5 = ee.ImageCollection('LANDSAT/LT05/C02/T1')
            l7 = ee.ImageCollection('LANDSAT/LE07/C02/T1_RT')
            l8 = ee.ImageCollection("LANDSAT/LC08/C02/T1_RT")
            l9 = ee.ImageCollection('LANDSAT/LC09/C02/T1')
            coll2 = l4.merge(l5).merge(l7).merge(l8).merge(l9)

            image_raw = coll2.filter(ee.Filter.eq('LANDSAT_SCENE_ID', scene_id)).first()

            l4_spacecraft_id = 'LANDSAT_4'
            l5_spacecraft_id = 'LANDSAT_5'
            l7_spacecraft_id = 'LANDSAT_7'
            l8_spacecraft_id = 'LANDSAT_8'
            l9_spacecraft_id = 'LANDSAT_9'

            ADD_THERMAL = {
                l4_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_6'),
                l5_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_6'),
                l7_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_6_VCID_1'),
                l8_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_10'),
                l9_spacecraft_id: image_raw.get('RADIANCE_ADD_BAND_10')

            }
            MUL_THERMAL = {
                l4_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_6'),
                l5_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_6'),
                l7_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_6_VCID_1'),
                l8_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_10'),
                l9_spacecraft_id: image_raw.get('RADIANCE_MULT_BAND_10'),
            }

            def props(landsat):
                return {
                    'RADIANCE_ADD_BAND_thermal': ADD_THERMAL[landsat],
                    'RADIANCE_MULT_BAND_thermal': MUL_THERMAL[landsat],
                }

            rename_band = ee.Dictionary({
                l4_spacecraft_id: ['B1', 'B2', 'B3', 'B4', 'B5', 'B6', 'B7'],
                l5_spacecraft_id: ['B1', 'B2', 'B3', 'B4', 'B5', 'B6', 'B7'],
                l7_spacecraft_id: ['B1', 'B2', 'B3', 'B4', 'B5', 'B6_VCID_1', 'B7'],
                l8_spacecraft_id: ['B2', 'B3', 'B4', 'B5', 'B6', 'B10', 'B7'],
                l9_spacecraft_id: ['B2', 'B3', 'B4', 'B5', 'B6', 'B10', 'B7']})
            set_prop = ee.Dictionary({
                l4_spacecraft_id: props(l4_spacecraft_id),
                l5_spacecraft_id: props(l5_spacecraft_id),
                l7_spacecraft_id: props(l7_spacecraft_id),
                l8_spacecraft_id: props(l8_spacecraft_id),
                l9_spacecraft_id: props(l9_spacecraft_id)
            })
            # TODO: Fix error when images that are in the T1_L2 collections but not in the T1, will fail with a .get() error
            #  because image_raw is 'None', could cause issues if trying to map over a collection
            satellite = image_raw.get('SPACECRAFT_ID')

            matched_image = image_raw.select(rename_band.get(satellite), cls._LANDSAT_BANDS) \
                .set(set_prop.get(satellite))

            return ee.Image(matched_image)

        def get_matched_c2_t1_image(input_image):
            # Find Coll 2 T1 RT image matching the Collection image based on the LANDSAT_SCENE_ID property

            scene_id = input_image.get('LANDSAT_SCENE_ID')

            l4 = ee.ImageCollection('LANDSAT/LT04/C02/T1_L2')
            l5 = ee.ImageCollection('LANDSAT/LT05/C02/T1_L2')
            l7 = ee.ImageCollection('LANDSAT/LE07/C02/T1_L2')
            l8 = ee.ImageCollection("LANDSAT/LC08/C02/T1_L2")
            l9 = ee.ImageCollection("LANDSAT/LC09/C02/T1_L2")
            coll2 = l4.merge(l5).merge(l7).merge(l8).merge(l9)

            matched_image = coll2.filter(ee.Filter.eq('LANDSAT_SCENE_ID', scene_id)).first()

            return ee.Image(matched_image)

        coll2RT = get_matched_c2_t1_rt_image(sr_image)
        coll2 = get_matched_c2_t1_image(sr_image)

        # Apply Allen-Kilic Eq. 5 to calc. ASTER emiss. for Landsat
        # This is Eq. 4 of Malakar et al., 2018
        def ged_emis(ged_col):
            eb13 = ged_col.select('emissivity_band13').multiply(0.001)
            eb14 = ged_col.select('emissivity_band14').multiply(0.001)
            emAsLs = eb13.multiply(
                ee.Image.constant(sr_image.get('c13'))).add(eb14.multiply(ee.Image.constant(sr_image.get('c14'))))\
                .add(ee.Image.constant(sr_image.get('c'))).rename('EmisAsL8')
            return emAsLs

        l8_As_Em = ged_emis(ged)

        # Apply Eq. 4 and 3 of Allen-Kilic to estimate the ASTER emissivity for bare soil
        # (this is Eq. 5 of Malakar et al., 2018)
        # with settings by Allen-Kilic. This uses NDVI of ASTER over the same period as ASTER emissivity.
        fc_ASTER = ged.select(['ndvi']).multiply(0.01).subtract(0.15).divide(0.65).clamp(0, 1.0)

        denom = ee.Image.constant(1).subtract(fc_ASTER)
        # The 0.9798 is average from ASTER spectral response for bands 13/14 for vegetation derived
        # from Glynn Hulley (2023)
        em_soil = l8_As_Em.subtract(fc_ASTER.multiply(0.9798)).divide(denom)

        # Added accounting for instability in (1-fc_ASTER) denominator when fc_ASTER is large by fixing bare
        # component to spectral library emissivity of soil
        em_soil = em_soil.where(fc_ASTER.gt(0.8), soil_emis)

        # Fill in soil emissivity gaps using the footprint of the landsat NDVI image
        # Need to set flag for footprint to False since the footprint of the ASTER emissivity data is undefined
        fill_img = ndvi.multiply(0).add(soil_emis)
        em_soil = em_soil.unmask(fill_img, False)

        # Define a boxcar or low-pass kernel.
        # boxcar = ee.Kernel.square(15, 'pixels')

        # Smooth the image by convolving with the boxcar kernel.
        # Disabled smoothed to save computing resources
        # smooth_em_soil = em_soil.convolve(boxcar)

        if conus_only:
            # Use the smoothed bare soil emissivity assets calculated from ASTER GED for CONUS
            smooth_em_soil = soil_emis
        else:
            # Use calculated bare soil emissivity without smoothing outside the country
            smooth_em_soil = em_soil

        # Apply Eq. 4 and 6 of Allen-Kilic ( and to estimate Landsat-based emissivity
        # Using the ASTER-based soil emissivity from above
        # The following estimate for emissivity to use with Landsat may need to be clamped
        # to some predefined safe limits (for example, 0.5 and 1.0).
        fc_Landsat = ndvi.multiply(1.0).subtract(0.15).divide(0.65).clamp(0, 1.0)

        def calc_smoothed_em_soil(image):
            em_soil_smooth_clipped = smooth_em_soil.clip(image.geometry())
            return image.multiply(veg_emis).add(ee.Image.constant(1).subtract(image).multiply(em_soil_smooth_clipped)) \
                .set('system:time_start', image.get('system:time_start'))

        LS_EM_smooth = calc_smoothed_em_soil(fc_Landsat)

        # Apply Eq. 8 to get thermal surface radiance, Rc, from C2 Real time band 10
        # (Eq. 7 of Malakar et al. but without the emissivity to produce actual radiance)
        def calc_Rc_smooth(image):
            return coll2RT.select(['thermal']).multiply(ee.Image.constant(coll2RT.get('RADIANCE_MULT_BAND_thermal'))) \
                .add(ee.Image.constant(coll2RT.get('RADIANCE_ADD_BAND_thermal'))).subtract(
                coll2.select(['ST_URAD']).multiply(0.001)) \
                .divide(coll2.select(['ST_ATRAN']).multiply(0.0001)) \
                .subtract(ee.Image.constant(1).subtract(image).multiply(coll2.select(['ST_DRAD']).multiply(0.001))) \
                .set('system:time_start', image.get('system:time_start'))

        Rc_smooth = calc_Rc_smooth(LS_EM_smooth)

        # Apply Eq. 7 to convert Rs to LST (similar to Malakar et al., but with emissivity)
        def calc_LST_smooth(image):
            return ee.Image.constant(sr_image.get('K2')) \
                .divide(image.multiply(ee.Image.constant(sr_image.get('K1')))
                        .divide(Rc_smooth).add(ee.Image.constant(1.0)).log()) \
                .set('system:time_start', image.get('system:time_start'))

        # Product is not using a smoothed soil emissivity. Update names?
        L8_LST_smooth = calc_LST_smooth(LS_EM_smooth)

        return L8_LST_smooth.rename('surface_temperature')

    @classmethod
    def get_anchor_pixels(cls, sr_image, collection_id):

        collection = ee.ImageCollection(collection_id)

        # Get matching metric image from collection
        scene_id = sr_image.get('system:index')
        ref_image = ee.Image(collection.filter(ee.Filter.eq('scene_id', scene_id)).first())

        # Get hot and cold pixel coordinates and ETrF values
        hot_lat = ref_image.get('LAT_HOT')
        hot_lon = ref_image.get('LON_HOT')
        cold_lat = ref_image.get('LAT_COLD')
        cold_lon = ref_image.get('LON_COLD')
        hot_etrf = ref_image.get('KC_HOT')
        cold_etrf = ref_image.get('KC_COLD')
        hot_rating = ref_image.get("RATE_HOT")
        cold_rating = ref_image.get("RATE_COLD")

        # TODO: Add check for hot/cold pixel coordinates and ETrF values

        # Add rating to match format returned from extracting hot/cold pixels in the model
        hot_pixel_props = ee.Dictionary({'rating': hot_rating, "longitude": hot_lon, 'latitude': hot_lat})
        cold_pixel_props = ee.Dictionary({'rating': cold_rating, "longitude": cold_lon, 'latitude': cold_lat})

        hot_pixel = ee.Feature(ee.Geometry.Point([hot_lon, hot_lat])).set(hot_pixel_props)
        cold_pixel = ee.Feature(ee.Geometry.Point([cold_lon, cold_lat])).set(cold_pixel_props)

        model_args = {
            '_user_hot_cold_pixel': ee.List([ee.Feature(hot_pixel), ee.Feature(cold_pixel)]),
            "_hot_pixel_etrf": ee.Image.constant(hot_etrf),
            "_cold_pixel_etrf": ee.Image.constant(cold_etrf)
        }

        return model_args

    @classmethod
    def from_landsat_c2_sr(cls, sr_image, cloudmask_args={}, **kwargs):
        """Returns an eeMETRIC Image instance from a Landsat Collection 2 SR image
        Parameters
        ----------
        image_id : str
            An earth engine image ID.
            (i.e. 'LANDSAT/LC08/C02/T1_L2/LC08_044033_20170716')
        sr_image : ee.Image, str
            A raw Landsat Collection 2 SR image or image ID.
        cloudmask_args : dict
            keyword arguments to pass through to cloud mask function
        kwargs : dict
            Keyword arguments to pass through to Image init function
        Returns
        -------
        Class instance of EEFlux
        """
        # Check if passing c2_lst_correct arguments
        if "c2_lst_correct" in kwargs.keys():
            assert isinstance(kwargs['c2_lst_correct'], bool), "selection type must be a boolean"
            # Remove from kwargs since it is not a valid argument for Image init
            c2_lst_correct = kwargs.pop('c2_lst_correct')
        else:
            c2_lst_correct = cls._C2_LST_CORRECT

        if "reuse_anchor_pixels" in kwargs.keys():
            assert isinstance(kwargs['reuse_anchor_pixels'], bool), "selection type must be a boolean"
            # Remove from kwargs since it is not a valid argument for Image init
            copy_anchor_pixels = kwargs.pop('reuse_anchor_pixels')
        else:
            copy_anchor_pixels = cls._COPY_ANCHOR_PIXELS

        if copy_anchor_pixels and "previous_collection_id" in kwargs.keys():
            assert isinstance(kwargs['previous_collection_id'], str), "selection type must be a string"
            # Remove from kwargs since it is not a valid argument for Image init
            previous_collection_id = kwargs.pop('previous_collection_id')
        else:
            previous_collection_id = cls._PREVIOUS_COLLECTION_ID

        if copy_anchor_pixels:
            # Get anchor pixels from previous collection
            anchor_pixels_args = cls.get_anchor_pixels(sr_image, previous_collection_id)
            # Update kwargs with anchor pixels args
            kwargs.update(anchor_pixels_args)

        sr_image = ee.Image(sr_image)
        sr_image_raw = sr_image
        bqa_band = sr_image.select('QA_PIXEL')

        toa_image = cls.get_matched_c2_toa_image(sr_image)
        toa_image = ee.Image(toa_image)

        toa_image, toa_coll_size_check = cls.set_fallback_toa_image(sr_image, toa_image)
        toa_coll_size_check = ee.Image(toa_coll_size_check)

        simple_cloud_score = ee.Algorithms.Landsat.simpleCloudScore(toa_image) \
            .select("cloud")

        # Set simple cloud score values to 0 % chance of cloud if no TOA image found
        simple_cloud_score = simple_cloud_score.where(toa_coll_size_check.eq(1), 0)

        # Use the SPACECRAFT_ID property identify each Landsat type
        spacecraft_id = ee.String(sr_image.get('SPACECRAFT_ID'))

        l4_spacecraft_id = 'LANDSAT_4'
        l5_spacecraft_id = 'LANDSAT_5'
        l7_spacecraft_id = 'LANDSAT_7'
        l8_spacecraft_id = 'LANDSAT_8'
        l9_spacecraft_id = 'LANDSAT_9'

        # Rename bands to generic names
        input_bands = ee.Dictionary({
            'LANDSAT_4': ['SR_B1', 'SR_B2', 'SR_B3', 'SR_B4', 'SR_B5', 'SR_B7',
                          'ST_B6', 'QA_PIXEL'],
            'LANDSAT_5': ['SR_B1', 'SR_B2', 'SR_B3', 'SR_B4', 'SR_B5', 'SR_B7',
                          'ST_B6', 'QA_PIXEL'],
            'LANDSAT_7': ['SR_B1', 'SR_B2', 'SR_B3', 'SR_B4', 'SR_B5', 'SR_B7',
                          'ST_B6', 'QA_PIXEL'],
            'LANDSAT_8': ['SR_B2', 'SR_B3', 'SR_B4', 'SR_B5', 'SR_B6', 'SR_B7',
                          'ST_B10', 'QA_PIXEL'],
            'LANDSAT_9': ['SR_B2', 'SR_B3', 'SR_B4', 'SR_B5', 'SR_B6', 'SR_B7',
                          'ST_B10', 'QA_PIXEL'],
        })

        output_bands = ['blue', 'green', 'red', 'nir', 'swir1', 'swir2',
                        'thermal', 'QA_PIXEL']

        def props(landsat):
            return {'wb': wb[landsat]}

        wb = {
            l4_spacecraft_id: [0.2545, 0.1486, 0.148, 0.31, 0.1025, 0, 0.0364],
            l5_spacecraft_id: [0.2545, 0.1486, 0.148, 0.31, 0.1025, 0, 0.0364],
            l7_spacecraft_id: [0.2545, 0.1486, 0.148, 0.31, 0.1025, 0, 0.0364],
            l8_spacecraft_id: [0.2545, 0.1486, 0.148, 0.31, 0.1025, 0, 0.0364],
            l9_spacecraft_id: [0.2545, 0.1486, 0.148, 0.31, 0.1025, 0, 0.0364]
        }

        set_prop = ee.Dictionary({
            l4_spacecraft_id: props(l4_spacecraft_id),
            l5_spacecraft_id: props(l5_spacecraft_id),
            l7_spacecraft_id: props(l7_spacecraft_id),
            l8_spacecraft_id: props(l8_spacecraft_id),
            l9_spacecraft_id: props(l8_spacecraft_id)})

        prep_image = sr_image \
            .select(input_bands.get(spacecraft_id), output_bands) \
            .multiply([0.0000275, 0.0000275, 0.0000275, 0.0000275,
                       0.0000275, 0.0000275, 0.00341802, 1]) \
            .add([-0.2, -0.2, -0.2, -0.2, -0.2, -0.2, 149.0, 1])

        cloudmask_args = cls.set_default_cloudmask_args(cloudmask_args)

        cloud_mask = openet.core.common.landsat_c2_sr_cloud_mask(
                    sr_image, **cloudmask_args)

        cloud_mask = cloud_mask.Not().rename(['cloud_mask'])

        # Build the input image
        input_image = ee.Image(prep_image)

        # Apply the cloud mask and add properties
        input_image = input_image \
            .set({'system:index': sr_image.get('system:index'),
                  'system:time_start': sr_image.get('system:time_start'),
                  'system:id': sr_image.get('system:id'),
                  }).set(set_prop.get(spacecraft_id))\
            .copyProperties(sr_image)  # Copy properties from original image for necessary internal calculations

        input_image = ee.Image(input_image)
        # Adjust sr image order to match wb coefficient order used for T1 so albedo function works correctly
        sr_image = input_image.select(['blue', 'green', 'red', 'nir', 'swir1', 'thermal', 'swir2'])

        ndvi = sr_image.expression(
            '(nir-red)/(nir+red)',
            {
                'nir': sr_image.select("nir"),
                'red': sr_image.select("red")
            }
        ).rename(['ndvi']).clamp(-1, 1)

        if c2_lst_correct:
            lst = openet.core.common.landsat_c2_sr_lst_correct(
                sr_image, ndvi)
        else:
            lst = sr_image.select('thermal').rename('surface_temperature')

        # Instantiate the class
        return cls(image=input_image,
                   image_raw=sr_image_raw,
                   toa_image=toa_image,
                   surface_reflectance=sr_image,
                   bqa_band=bqa_band,
                   bqa_mask=cloud_mask,
                   surface_temperature=lst,
                   simple_cloud_score=simple_cloud_score,
                   **kwargs)


class EEFluxFlat(EEFlux):
    @property
    def conus_only(self):
        # For now, force flat model to use global footprint instead of conus only
        self._conus_only = False
        return self._conus_only

    @property
    def surface_reflectance(self):
        """Surface reflectance (unitless)."""
        if self._surface_reflectance is None:
            sr_image = surface_reflectance.calculate_surface_reflectance(self)
            self._surface_reflectance = sr_image

            return self._surface_reflectance
        else:
            assert isinstance(self._surface_reflectance, ee.Image), \
                "surface_reflectance must be an ee.Image with bands named 'blue', 'green', 'red', 'nir', 'swir1', 'thermal', 'swir2'"
        return self._surface_reflectance

    @property
    def instant_incoming_sw_clear_sky(self):
        """Incoming shortwave radiation with a clear sky at the instant of satellite overpass (W/m^2)."""
        if self._instant_incoming_sw_clear_sky is None:
            self._instant_incoming_sw_clear_sky = net_radiation.calculate_instant_rso_flat(self)\
                .rename(['instant_sw_radiation_clear_sky'])
        else:
            assert isinstance(self._instant_incoming_sw_clear_sky, ee.Image), \
                "instant_incoming_sw_clear_sky must be an ee.Image"
        return self._instant_incoming_sw_clear_sky.rename(['instant_sw_radiation_clear_sky'])

    @property
    def soil_heat_flux(self):
        """Instantaneous soil heat flux (W/m^2)."""
        if self._soil_heat_flux is None:
            self._soil_heat_flux = soil_heat_flux.calculate_soil_heat_flux_flat(self)
        else:
            assert isinstance(self._soil_heat_flux, ee.Image), \
                "soil_heat_flux must be an ee.Image"
        return self._soil_heat_flux.rename(['soil_heat_flux'])

    @property
    def net_radiation(self):
        """Instantaneous net radiation (W/m^2)."""
        if self._net_radiation is None:
            self._net_radiation = net_radiation.calculate_net_radiation(self)[2]\
                .select([0], ['net_radiation'])
        else:
            assert isinstance(self._net_radiation, ee.Image), \
                "net_radiation must be an ee.Image"

        return self._net_radiation.rename(['net_radiation'])

    @lazy_property
    def _daily_sw_radiation_clear_sky(self):
        """Daily average incoming shortwave radiation for the image date (W/m^2)."""
        return net_radiation.calculate_daily_rso_flat(self)

    @lazy_property
    def toa_reflectance(self):

        l5_spacecraft_id = 'LANDSAT_5'
        l7_spacecraft_id = 'LANDSAT_7'
        l8_spacecraft_id = 'LANDSAT_8'

        satellite = self._image_raw.get('SPACECRAFT_ID')

        rename_band = ee.Dictionary({
            l5_spacecraft_id: ['B1', 'B2', 'B3', 'B4', 'B5', 'B6_1', 'B7'],
            l7_spacecraft_id: ['B1', 'B2', 'B3', 'B4', 'B5', 'B6_VCID_1_1', 'B7'],
            l8_spacecraft_id: ['B2', 'B3', 'B4', 'B5', 'B6', 'B10_1', 'B7']
        })
        add_band = ee.Dictionary({
            l5_spacecraft_id: ['B6'],
            l7_spacecraft_id: ['B6_VCID_1'],
            l8_spacecraft_id: ['B10']
        })

        toa = ee.Algorithms.Landsat.TOA(self._image_raw)\
            .addBands(self._image_raw.select(add_band.get(satellite)))\
            .select(rename_band.get(satellite), self._LANDSAT_BANDS)

        shared_mask = toa.select('blue')\
            .And(toa.select('green'))\
            .And(toa.select('red'))\
            .And(toa.select('nir'))\
            .And(toa.select('swir1'))\
            .And(toa.select('thermal'))\
            .And(toa.select('swir2'))

        return toa.updateMask(shared_mask)

    @lazy_property
    def _sensible_heat_flux_product(self):
        return sensible_heat_flux.calculate_sensible_heat_flux_flat(self, ts_model='default')

    @lazy_property
    def etrf_instant(self):
        """Fraction of ASCE tall reference ET at satellite overpass."""
        return etrf_et24.calculate_etrf(self)

    @lazy_property
    def daily_net_radiation_slob(self):
        """Daily net radiation with the Slob method (W/m^2)."""
        return etrf_et24.calculate_rn_slob(self, mountain=False).rename(['daily_net_radiation_slob'])


class EEFluxPreCalibrated(EEFlux):
    """Class uses pre-computed calibration parameters.

    :authors: Philip Blankenau, Charles Morton
    """

    def __init__(
            self,
            eeflux,
            precomputed_calibration_parameters,
            dem=None,
            instant_air_temperature=None,
            instant_specific_humidity=None,
            instant_wind_speed_u=None,
            instant_wind_speed_v=None,
            instant_incoming_sw_clear_sky=None,
            daily_weather_series=None,
            land_use=None,
            surface_reflectance=None,
            albedo=None,
            ndvi=None,
            net_radiation=None,
            soil_heat_flux=None,
            surface_temperature=None,
            daily_evaporation_bare_soil=None,
            aerodynamic_roughness=None,
            leaf_area_index=None,
            soil_wilting_point=None,
            soil_field_capacity=None):
        super(EEFluxPreCalibrated, self).__init__(
            eeflux,
            dem,
            instant_air_temperature,
            instant_specific_humidity,
            instant_wind_speed_u,
            instant_wind_speed_v,
            instant_incoming_sw_clear_sky,
            daily_weather_series,
            land_use,
            surface_reflectance,
            albedo,
            ndvi,
            net_radiation,
            soil_heat_flux,
            surface_temperature,
            daily_evaporation_bare_soil,
            aerodynamic_roughness,
            leaf_area_index,
            soil_wilting_point,
            soil_field_capacity
            )

        self._hidden_calibration_parameters = precomputed_calibration_parameters

    @property
    def _calibration_parameters(self):
        def mock_auto_pixel_selection_values(calibration_parameters_image):
            # Duplicates the return values from calling
            img = ee.Image(calibration_parameters_image)
            hot_pixels = ee.Feature(
                ee.Geometry.Point([img.get('LON_HOT'), img.get('LAT_HOT')]),
                {
                    'kc': img.get('KC_HOT'),
                    'rating': img.get('RATE_HOT'),
                    'surface_temperature_dem': img.get('TSDEM_HOT'),
                    'elevation': img.get('ELEV_HOT'),
                    'lai': img.get('LAI_HOT'),
                    'longitude': img.get('LON_HOT'),
                    'surface_temperature': img.get('TS_HOT'),
                    'latitude': img.get('LAT_HOT')
                    }
                )

            cold_pixels = ee.Feature(
                ee.Geometry.Point([img.get('LON_COLD'), img.get('LAT_COLD')]),
                {
                    'kc': img.get('KC_COLD'),
                    'rating': img.get('RATE_COLD'),
                    'surface_temperature_dem': img.get('TSDEM_COLD'),
                    'elevation': img.get('ELEV_COLD'),
                    'lai': img.get('LAI_COLD'),
                    'longitude': img.get('LON_COLD'),
                    'surface_temperature': img.get('TS_COLD'),
                    'latitude': img.get('LAT_COLD')
                    }
                )

            return ee.List([
                ee.FeatureCollection([hot_pixels]),
                ee.FeatureCollection([cold_pixels])
                ])

        calib_params = mock_auto_pixel_selection_values(self._hidden_calibration_parameters)

        return (ee.FeatureCollection(ee.List(calib_params).get(0)),
                ee.FeatureCollection(ee.List(calib_params).get(1)))

    @property
    def _ab(self):
        calib_params = ee.Feature(self._hidden_calibration_parameters)
        return ee.Image.constant(calib_params.get('A')).rename(['a']).addBands(
               ee.Image.constant(calib_params.get('B')).rename(['b']))

    @property
    def hot_and_cold_pixels(self):
        calib_params = ee.Feature(self._hidden_calibration_parameters)
        return ee.List([
            ee.Feature(
                ee.Geometry.Point([
                    calib_params.get('LON_HOT'),
                    calib_params.get('LAT_HOT')
                    ])
                ),
            ee.Feature(
                ee.Geometry.Point([
                    calib_params.get('LON_COLD'),
                    calib_params.get('LAT_COLD')
                    ])
                )
            ])


class EEFluxFlatPreCalibrated(EEFluxFlat):
    """Class uses pre-computed calibration parameters.

    :authors: Philip Blankenau, Charles Morton
    """

    def __init__(
            self,
            image_raw,
            precomputed_calibration_parameters,
            dem=None,
            instant_air_temperature=None,
            instant_specific_humidity=None,
            instant_wind_speed_u=None,
            instant_wind_speed_v=None,
            instant_incoming_sw_clear_sky=None,
            daily_weather_series=None,
            land_use=None,
            surface_reflectance=None,
            albedo=None,
            ndvi=None,
            net_radiation=None,
            soil_heat_flux=None,
            surface_temperature=None,
            daily_evaporation_bare_soil=None,
            aerodynamic_roughness=None,
            leaf_area_index=None,
            soil_wilting_point=None,
            soil_field_capacity=None):
        super(EEFluxFlatPreCalibrated, self).__init__(
            image_raw,
            dem,
            instant_air_temperature,
            instant_specific_humidity,
            instant_wind_speed_u,
            instant_wind_speed_v,
            instant_incoming_sw_clear_sky,
            daily_weather_series,
            land_use,
            surface_reflectance,
            albedo,
            ndvi,
            net_radiation,
            soil_heat_flux,
            surface_temperature,
            daily_evaporation_bare_soil,
            aerodynamic_roughness,
            leaf_area_index,
            soil_wilting_point,
            soil_field_capacity
            )

        self._hidden_calibration_parameters = precomputed_calibration_parameters

    @property
    def _calibration_parameters(self):
        def mock_auto_pixel_selection_values(calibration_parameters_image):
            # Duplicates the return values from calling
            img = ee.Image(calibration_parameters_image)
            hot_pixels = ee.Feature(
                ee.Geometry.Point([img.get('LON_HOT'), img.get('LAT_HOT')]),
                {
                    'kc': img.get('KC_HOT'),
                    'rating': img.get('RATE_HOT'),
                    'surface_temperature_dem': img.get('TSDEM_HOT'),
                    'elevation': img.get('ELEV_HOT'),
                    'lai': img.get('LAI_HOT'),
                    'longitude': img.get('LON_HOT'),
                    'surface_temperature': img.get('TS_HOT'),
                    'latitude': img.get('LAT_HOT')
                    }
                )

            cold_pixels = ee.Feature(
                ee.Geometry.Point([img.get('LON_COLD'), img.get('LAT_COLD')]),
                {
                    'kc': img.get('KC_COLD'),
                    'rating': img.get('RATE_COLD'),
                    'surface_temperature_dem': img.get('TSDEM_COLD'),
                    'elevation': img.get('ELEV_COLD'),
                    'lai': img.get('LAI_COLD'),
                    'longitude': img.get('LON_COLD'),
                    'surface_temperature': img.get('TS_COLD'),
                    'latitude': img.get('LAT_COLD')
                    }
                )

            return ee.List([
                ee.FeatureCollection([hot_pixels]),
                ee.FeatureCollection([cold_pixels])
                ])

        calib_params = mock_auto_pixel_selection_values(self._hidden_calibration_parameters)

        return (ee.FeatureCollection(ee.List(calib_params).get(0)),
                ee.FeatureCollection(ee.List(calib_params).get(1)))

    @property
    def _ab(self):
        calib_params = ee.Feature(self._hidden_calibration_parameters)
        return ee.Image.constant(calib_params.get('A')).rename(['a']).addBands(
               ee.Image.constant(calib_params.get('B')).rename(['b']))

    @property
    def hot_and_cold_pixels(self):
        calib_params = ee.Feature(self._hidden_calibration_parameters)
        return ee.List([
            ee.Feature(
                ee.Geometry.Point([
                    calib_params.get('LON_HOT'),
                    calib_params.get('LAT_HOT')
                    ])
                ),
            ee.Feature(
                ee.Geometry.Point([
                    calib_params.get('LON_COLD'),
                    calib_params.get('LAT_COLD')
                    ])
                )
            ])


class EEFluxExportCalibrations():
    def __init__(self, eeflux):
        self.eeflux = eeflux
        """Class for exporting calibration parameters.

        :authors: Philip Blankenau, Charles Morton
        """

    @lazy_property
    def calibration_parameters_dict(self):
        property_names_dict = {
            'kc': 'KC',
            'rating': 'RATE',
            'surface_temperature_dem': 'TSDEMLATLON',
            'elevation': 'ELEV',
            'lai': 'LAI',
            'longitude': 'LON',
            'surface_temperature': 'TS',
            'latitude': 'LAT',
        }
        return property_names_dict

    @lazy_property
    def _compute_calibration_parameters(self):

        hot_pixel, cold_pixel = self.eeflux._calibration_parameters

        ab_stats = ee.Image(self.eeflux._ab).rename(['A', 'B']).reduceRegion(
            reducer=ee.Reducer.first(), scale=1,
            geometry=ee.Geometry.Point(0.5, 0.5))

        # Map EEFlux property names to names in calibration collection
        # These were shortened to fit in a shapefile
        property_names_dict = self.calibration_parameters_dict

        names = sorted(property_names_dict.keys())

        hot_pixels = ee.Feature(hot_pixel.first()).select(
            names, [property_names_dict[n] + '_HOT' for n in names]
            )

        cold_pixels = ee.Feature(cold_pixel.first()).select(
            names, [property_names_dict[n] + '_COLD' for n in names]
            )

        combined_feature = ee.Image()\
            .copyProperties(hot_pixels)\
            .copyProperties(cold_pixels)\
            .setMulti(ab_stats)\
            .setMulti({
                'LANDSAT_PRODUCT_ID': self.eeflux._image_raw.get('LANDSAT_PRODUCT_ID'),
                'QUALITY': self.eeflux.calibration_rating,
                'CLOUD_COVER_LAND': self.eeflux._image_raw.get('CLOUD_COVER_LAND'),
            })

        return combined_feature

    @lazy_property
    def additional_parameters_dict(self):
        property_names_dict = {
            'ndvi': 'NDVI',
            'LU': 'LANDUSE',
            'static_rating': 'STATIC_RATING',
            'slope': 'SLOPE',
            'surface_temperature_dem': 'TSDEM',
            'albedo': 'ALBEDO',
            'G': 'G',
            'Rn': 'Rn',
            'H': 'H',
            'etr_inst': 'ETR_INST',
        }
        return property_names_dict

    @lazy_property
    def _additional_calibration_parameters(self):

        hot_pixel, cold_pixel = self.eeflux.calibration_props_for_export

        # Map EEFlux property names to names used as metadata in the export collection
        property_names_dict = self.additional_parameters_dict

        names = sorted(property_names_dict.keys())

        hot_pixels = ee.Feature(hot_pixel.first()).select(
            names, [property_names_dict[n] + '_HOT' for n in names]
            )

        cold_pixels = ee.Feature(cold_pixel.first()).select(
            names, [property_names_dict[n] + '_COLD' for n in names]
            )

        combined_feature = ee.Image()\
            .copyProperties(hot_pixels)\
            .copyProperties(cold_pixels)

        return combined_feature


class EEFluxFlatExportCalibrations():
    def __init__(self, eefluxflat):
        self.eefluxflat = eefluxflat
    """Class for exporting calibration parameters.

    :authors: Philip Blankenau, Charles Morton
    """

    @lazy_property
    def _compute_calibration_parameters(self):

        hot_pixel, cold_pixel = self.eefluxflat._calibration_parameters

        ab_stats = ee.Image(self.eefluxflat._ab).rename(['A', 'B']).reduceRegion(
            reducer=ee.Reducer.first(), scale=1,
            geometry=ee.Geometry.Point(0.5, 0.5))

        # Map EEFlux property names to names in calibration collection
        # These were shortened to fit in a shapefile
        property_names_dict = {
            'kc': 'KC',
            'rating': 'RATE',
            'surface_temperature_dem': 'TSDEM',
            'elevation': 'ELEV',
            'lai': 'LAI',
            'longitude': 'LON',
            'surface_temperature': 'TS',
            'latitude': 'LAT',
        }

        names = sorted(property_names_dict.keys())

        hot_pixels = ee.Feature(hot_pixel.first()).select(
            names, [property_names_dict[n] + '_HOT' for n in names]
        )

        cold_pixels = ee.Feature(cold_pixel.first()).select(
            names, [property_names_dict[n] + '_COLD' for n in names]
        )

        combined_feature = ee.Image()\
            .copyProperties(hot_pixels)\
            .copyProperties(cold_pixels)\
            .setMulti(ab_stats)\
            .setMulti({
                'LANDSAT_PRODUCT_ID': self.eefluxflat._image_raw.get('LANDSAT_PRODUCT_ID'),
                'QUALITY': self.eefluxflat.calibration_rating,
                'CLOUD_COVER_LAND': self.eefluxflat._image_raw.get('CLOUD_COVER_LAND'),
        })\
            .copyProperties(self.eefluxflat._image_raw, ['system:time_start'])

        return combined_feature
