import ee
import pytest

# import openet.eemetric.eeflux as eeflux
# import openet.eemetric.etrf_et24 as etrf_et24
# import openet.eemetric.openet_utils as utils
# # TODO: import utils from openet.core
# # import openet.core.utils as utils


# def test_calculate_etrf():
#     eeflux_obj = eeflux.EEFlux.from_landsat_c2_sr(sr_image='LANDSAT/LC08/C02/T1_L2/LC08_037030_20220611')
#     output = etrf_et24.calculate_etrf(eeflux_obj)
#     print(output.getInfo())
#     assert False


# def test_calculate_etrf_et24():
#     eeflux_obj = eeflux.EEFlux.from_landsat_c2_sr(sr_image='LANDSAT/LC08/C02/T1_L2/LC08_037030_20220611')
#     # , cloudmask_args={}, **kwargs)
#     output = etrf_et24.calculate_etrf_et24(eeflux_obj)
#     print(output.getInfo())
#     assert False
