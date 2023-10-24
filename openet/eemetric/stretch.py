# -*- coding: utf-8 -*-
"""
Module that acts as the manual API. Calls everything else to generate ETrF.

:authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
"""

import ee

#  Please Do Not Distribute this code/Script outside of Earth Engine Developers Group
#  This script contains Copyright and Proprietary information

#  EEFLUX Team
#  Co-Developer : Baburao Kamble and  Charles Morton
#  University of Nebraska-Lincoln (Ayse Kilic, Baburao Kamble, Ian C. Ratcliffe)
#  Desert Research Institute (Justin Huntington, Charles Morton)
#  University of Idaho (Richard Allen, Clarence Robison, Ricardo Trezza)

#  Works on Landsat 5/7/8 collections

# Model for ETrF
def eeflux_manual(eeflux_obj, AdjHigh, AdjLow):
    """
    Operates the eeflux manual algorithm

    :param img: Landsat image to be processed with the parameters attached
    :return: ETrF, Actual ET
    :rtype: ee.Image, ee.Image
    :authors: Philip Blankenau, Samuel Orlando Ortega Salazar
    """

    etrf = eeflux_obj.etrf.select('etrf').expression(
        'b()+(AdjLow*(1-b()))+(AdjHigh*b())',
        {
            'AdjLow': AdjLow,
            'AdjHigh': AdjHigh
        }
    )

    return etrf

# TODO: figure out a better way to make these other stretch calculations.
# Perhaps eliminate the functions and just compute in-place where needed?
def eta_stretched(eeflux_obj, etrf_stretched):
    """

    :authors: Philip Blankenau, Samuel Orlando Ortega Salazar
    """
    return etrf_stretched.expression(
        'b() * daily_etr',
        {
            'daily_etr': eeflux_obj.daily_reference_etr
        }
    ).rename(['eta'])

def etof_stretched(eeflux_obj, eta_stretched):
    """

    :authors: Philip Blankenau, Samuel Orlando Ortega Salazar
    """
    return eta_stretched.expression(
        'b() / daily_eto',
        {
            'daily_eto': eeflux_obj.daily_reference_eto
        }
    ).rename(['etof'])
