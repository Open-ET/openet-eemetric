# -*- coding: utf-8 -*-
"""Module for computing surface reflectance.

:authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
"""

import ee
import math


def calculate_radiance(img):
    LS_rad = ee.Image(ee.Algorithms.Landsat.calibratedRadiance(img))
    return LS_rad


def calculate_surface_reflectance_mm(self):
    return calculate_surface_reflectance_mm_general(
        self.image,
        self._doy,
        self._ea,
        self._cos_theta,
        self._cos_theta_mountain,
        self.dem
        )


def calculate_surface_reflectance_mm_general(img, doy, ea, cos_theta_flat, cos_theta_mm, dem):
    #  function that calculates the surface reflectance for anywhere in the globe

    #  Explicit casting for the image type
    img = ee.Image(img)

    radiance = calculate_radiance(img)

    #  surface reflectance calculation
    c1 = ee.Number(img.get('c1'))
    c2 = ee.Number(img.get('c2'))
    c3 = ee.Number(img.get('c3'))
    c4 = ee.Number(img.get('c4'))
    c5 = ee.Number(img.get('c5'))
    cb = ee.Number(img.get('cb'))
    Kt = ee.Image(1.0)
    ESUN = ee.Number(img.get('ESUN'))

    nbt_in = dem.expression(
        '(c1*exp(c2*(101.3*pow((293-0.0065*b())/293,5.26))\
        /Kt/cos_theta-(c3*(0.14*ea*(101.3*pow((293-0.0065*b())/293,5.26))\
        +2.1)+c4)/cos_theta)+c5)', {
            'c1': c1,
            'c2': c2,
            'Kt': Kt,
            'cos_theta': cos_theta_flat,
            'c3': c3,
            'ea': ea,
            'c4': c4,
            'c5': c5
        })

    nbt_out = dem.expression(
        '(c1*exp(c2*(101.3*pow((293-0.0065*b())/293,5.26))\
        /Kt-(c3*(0.14*ea*(101.3*pow((293-0.0065*b())/293,5.26))\
        +2.1)+c4))+c5)', {
            'c1': c1,
            'c2': c2,
            'Kt': Kt,
            'c3': c3,
            'ea': ea,
            'c4': c4,
            'c5': c5
        })

    sun_azimuth = ee.Number(img.get('SUN_AZIMUTH'))
    terrain_reflectance_nadir = [0.03, 0.05, 0.055, 0.2, 0.17, 0.5, 0.14]
    a1b = [0.7, 0.7, 0.7, 0.68, 0.68, 0.68, 0.68]
    a2b = [0.74, 0.74, 0.74, 0.76, 0.76, 0.76, 0.76]
    slope = ee.Algorithms.Terrain(dem).select(['slope'])
    aspect = ee.Algorithms.Terrain(dem).select(['aspect'])

    tran_diffuse = ((nbt_in.expression('(a1b-a2b*b())/(1-a2b)',{
        'a1b': a1b,
        'a2b': a2b
    }).max(0.001)).min(nbt_in))

    tran_beam = (nbt_in.expression('b() - tran_diffuse', {
        'tran_diffuse': tran_diffuse
    }).max(0.001))

    terrain_reflectance_1 = slope.expression(
        '(tan(b())/(1+tan(b())))', {
        })

    terrain_reflectance_2 = (aspect.expression('0.0-cos(abs(b()-sun_azimuth)*pi/180.0)', {
        'sun_azimuth': sun_azimuth,
        'pi': math.pi
    }).max(0.0))

    terrain_reflectance = terrain_reflectance_1.expression('terrain_reflectance_nadir*(1+0.007*atan(b())*terrain_reflectance_2)', {
        'terrain_reflectance_nadir': terrain_reflectance_nadir, 
        'terrain_reflectance_2': terrain_reflectance_2
    })

    #  Calculates Landsat radiance to surface reflectance
    mem_1 = (radiance.expression(
        '(pi * b()/(1+0.033*cos(doy*2*pi/365))/esun-1*Cb*(1-nbt_in)*cos_theta_flat)', {
            'pi': math.pi,
            'doy': doy,
            'esun': ESUN,
            'Cb': cb,
            'nbt_in': nbt_in,
            'cos_theta_flat': cos_theta_flat
        })
        .max(radiance.expression('(0.3*pi*b()/(1.0+0.033*cos(doy*2.0*pi/365.0))/esun)', {
            'pi': math.pi,
            'doy': doy,
            'esun': ESUN
        })))

    surface_reflectance = mem_1.expression(
        'b()*cos(slope*pi/180)/nbt_out/(cos_theta_mm*cos(slope*pi/180)*tran_beam\
        +cos_theta_flat*tran_diffuse*(0.75+0.25*cos(slope*pi/180)-0.5*slope/180)\
        +terrain_reflectance*cos_theta_flat*nbt_in*(1-(0.75+0.25*cos(slope*pi/180)-0.5*slope/180)))', {
            'slope': slope,
            'pi': math.pi,
            'nbt_out': nbt_out,
            'cos_theta_mm': cos_theta_mm,
            'tran_beam': tran_beam,
            'cos_theta_flat': cos_theta_flat,
            'tran_diffuse': tran_diffuse,
            'terrain_reflectance': terrain_reflectance,
            'nbt_in': nbt_in
        }).set({
            'K1': img.get('K1'),
            'K2': img.get('K2'),
            'SPACECRAFT_ID': img.get('SPACECRAFT_ID'),
            'system:time_start': img.get("system:time_start")
            })

    return surface_reflectance


def calculate_toa_reflectance_mm(self):
    return calculate_TOA_reflectance_mm_general(
        self.image, self.dem, self._cos_theta, self._ea, self.surface_reflectance)


def calculate_TOA_reflectance_mm_general(img, dem, cos_theta_flat, ea, surface_reflectance):
    #  Explicit casting for the image type
    img = ee.Image(img)

    #  surface reflectance calculation
    c1 = ee.Number(img.get('c1'))
    c2 = ee.Number(img.get('c2'))
    c3 = ee.Number(img.get('c3'))
    c4 = ee.Number(img.get('c4'))
    c5 = ee.Number(img.get('c5'))
    cb = ee.Number(img.get('cb'))
    Kt = ee.Image(1.0)
    ESUN = ee.Number(img.get('ESUN'))

    nbt_in = dem.expression(
        '(c1*exp(c2*(101.3*pow((293-0.0065*b())/293,5.26))\
        /Kt/cos_theta-(c3*(0.14*ea*(101.3*pow((293-0.0065*b())/293,5.26))\
        +2.1)+c4)/cos_theta)+c5)', {
            'c1': c1,
            'c2': c2,
            'Kt': Kt,
            'cos_theta': cos_theta_flat,
            'c3': c3,
            'ea': ea,
            'c4': c4,
            'c5': c5
        })

    nbt_out = dem.expression(
        '(c1*exp(c2*(101.3*pow((293-0.0065*b())/293,5.26))\
        /Kt-(c3*(0.14*ea*(101.3*pow((293-0.0065*b())/293,5.26))\
        +2.1)+c4))+c5)', {
            'c1': c1,
            'c2': c2,
            'Kt': Kt,
            'c3': c3,
            'ea': ea,
            'c4': c4,
            'c5': c5
        })

    toa_reflectance = surface_reflectance.expression(
        'b()*nbt_out*nbt_in+(cb*(1-nbt_in))', {
            'nbt_out': nbt_out,
            'nbt_in': nbt_in,
            'cb': cb
        })
    
    return toa_reflectance


def calculate_toa_reflectance(self):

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


def calculate_surface_reflectance(self):
    """Computes surface reflectance.

    .. topic:: References

        - `"Satellite-Based Energy Balance for Mapping
          Evapotranspiration with Internalized Calibration (METRIC)—Model"
          <https://doi.org/10.1061/(ASCE)0733-9437(2007)133:4(380)>`_
          Allen R.G., Tasumi M., Trezza R., (2007)

    :param self.image: Landsat image to be processed
    :param ea: Near surface vapor pressure (kPa)
    :param cos_theta: Cos Theta
    :param datum: Mean Elevation (m)
    :return: Surface Reflectance
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk
    """

    # toa_reflectance = self.toa_reflectance
    toa_reflectance = calculate_toa_reflectance(self)

    # surface reflectance calculation
    c1 = ee.Number(self.image.get('c1'))
    c2 = ee.Number(self.image.get('c2'))
    c3 = ee.Number(self.image.get('c3'))
    c4 = ee.Number(self.image.get('c4'))
    c5 = ee.Number(self.image.get('c5'))
    cb = ee.Number(self.image.get('cb'))
    kt = ee.Image(1.0)

    # equation 12
    nbt_in = kt.expression('(c1*exp(c2*(101.3*pow((293-0.0065*datum)/293,5.26))/\
        (cos_theta * b())-(c3*(0.14*ea*(101.3*pow((293-0.0065*datum)/\
        293,5.26))+2.1)+c4)/cos_theta)+c5)',
            {
                'c1': c1,
                'c2': c2,
                'datum': self._datum,
                'cos_theta': self._cos_theta,
                'c3': c3,
                'ea': self._ea,
                'c4': c4,
                'c5': c5
            })

    # equation 13
    nbt_out = kt.expression(
        '(c1*exp(c2*(101.3*pow((293-0.0065*datum)/293,5.26))'
        '/ (cos_theta * b())-(c3*(0.14*ea*(101.3*pow((293-0.0065*datum)/293,5.26))'
        '+ 2.1)+c4))+c5)',
        {
                'c1': c1,
                'c2': c2,
                'datum': self._datum,
                'cos_theta': self._cos_theta,
                'c3': c3,
                'ea': self._ea,
                'c4': c4,
                'c5': c5
            }
        )

    # Calibrates Landsat DN to Surface Reflectance
    # equations 11, 14
    surface_reflectance = toa_reflectance.expression(
        '(b()+cb*(NBT_in-1))/(NBT_in*NBT_out)',
        {
            'cb': cb,
            'NBT_in': nbt_in,
            'NBT_out': nbt_out
        }
        ).set({
                  'K1': toa_reflectance.get('K1'),
                  'K2': toa_reflectance.get('K2'),
                  'SPACECRAFT_ID': toa_reflectance.get('SPACECRAFT_ID'),
                  'system:time_start': toa_reflectance.get("system:time_start")
              })


    return surface_reflectance.clip(self.image.geometry())
