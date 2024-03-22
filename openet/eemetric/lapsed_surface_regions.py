#!/usr/bin/env python2.7
#-*- coding: utf-8 -*-
#@Filename : lapsed_surface_regions
#@Date : 2019-05-21
#@Poject: EEFlux_develop_stable
#@AUTHOR : Peter ReVelle

import ee
from .automated_pixel_selection import rational_function


def count_filter_blocks(ndvi, remapped, mesh):
    ag_mask = remapped.eq(81)
    high_ndvi_mask = ndvi.gt(0.8)

    top_ndvi = ndvi.updateMask(high_ndvi_mask)
    top_ndvi = top_ndvi.updateMask(ag_mask)

    top_forest_ndvi = ndvi.updateMask(high_ndvi_mask.And(remapped.eq(41)))
    top_forest_ndvi = top_forest_ndvi.rename('forest')
    ag_areas = ndvi.updateMask(remapped.eq(81).And(ndvi.gte(0.2)))
    ag_areas = ag_areas.rename('ag_areas')

    top_ndvi = top_ndvi.rename('ag')
    top_ndvi = top_ndvi.addBands(top_forest_ndvi)
    top_ndvi = top_ndvi.addBands(ag_areas)

    top_ndvi_counts = top_ndvi.reduceRegions(
        mesh, ee.Reducer.count(),
        scale=120)

    # Pre-filter blocks so don't include blocks with 0 in statistics
    full_cover_blocks = top_ndvi_counts.filter(
        ee.Filter.Or(
            ee.Filter.gte(
                'forest',
                1),
            ee.Filter.gte(
                'ag',
                1),
            ee.Filter.gte(
                'ag_areas',
                1)
        )
    )

    forest_max_count = ee.Number(top_ndvi_counts.aggregate_max('forest'))
    forest_test = ee.Dictionary({'forest_max_count': 0})
    forest_result = ee.Dictionary({'forest_max_count': forest_max_count})
    forest_count = forest_result.combine(forest_test, False)

    forest_max_count = ee.Number(forest_count.get('forest_max_count'))
    forest_min_count = forest_max_count.divide(10).ceil()

    min_pixels_fc_blocks = full_cover_blocks.filter(
        ee.Filter.Or(
            ee.Filter.gte(
                'forest',
                forest_min_count),
            ee.Filter.gte(
                'forest',
                20),
            ee.Filter.gte(
                'ag',
                1),
            ee.Filter.gte(
                'ag_areas',
                1)
        )
    )

    return min_pixels_fc_blocks, top_ndvi_counts


def filter_ag_or_forest_blocks(min_pixels_fc_blocks, top_ndvi_counts):

    # Conditionally filter out forest blocks depending on ag_block_check

    full_cover_ag_pixels = ee.Number(min_pixels_fc_blocks.aggregate_sum('ag'))
    # tot_ag_pixels = ee.Number(top_ndvi_counts.aggregate_sum('ag_areas'))
    tot_ag_blocks = ee.Number(top_ndvi_counts.aggregate_count('ag_areas'))

    # forest_count = ee.Number(min_pixels_fc_blocks.aggregate_sum('forest'))
    forest_min = ee.Number(min_pixels_fc_blocks.aggregate_min('forest'))
    forest_max = ee.Number(min_pixels_fc_blocks.aggregate_max('forest'))

    # forest_min_max_test = ee.Dictionary({'forest_min': 0, 'forest_max': 0})
    forest_test = ee.Dictionary({'forest_min': 0, 'forest_max': 0})

    # forest_min = ee.Feature(None, forest_min).toDictionary()
    forest_result = ee.Dictionary({'forest_min': forest_min, 'forest_max': forest_max})

    forest_min_max = forest_result.combine(forest_test, False)

    # Set forest min to min - 1 so filtering gt will include blocks with min
    forest_min = ee.Number(forest_min_max.get('forest_min')).subtract(1)
    forest_max = ee.Number(forest_min_max.get('forest_max'))

    ag_block_check = full_cover_ag_pixels.gt(1).And(tot_ag_blocks.gt(10))

    one = ee.Number(1)
    forest_filter = forest_max.multiply(ag_block_check).add(forest_min.multiply(one.subtract(ag_block_check)))

    # Filter out forest if Ag pixels
    min_pixels_fc_blocks = min_pixels_fc_blocks.filter(
        ee.Filter.Or(
            ee.Filter.gt(
                'forest',
                forest_filter),
            ee.Filter.gt(
                'ag',
                0),
            ee.Filter.gt(
                'ag_areas',
                0)
        )
    )

    # Number of forest blocks (if not filtered out)
    tot_forest_blocks = ee.Number(min_pixels_fc_blocks.aggregate_count('forest'))

    # Check if sufficient number of blocks, search for effective coldest temps instead of median
    high_block_check = tot_ag_blocks.gt(40).Or(tot_forest_blocks.gt(40))

    return min_pixels_fc_blocks, ag_block_check, high_block_check


def get_full_cover_temperatures(self, mesh, landuse, surface_temperature_dem):
    """
    Calculates a surface temperature estimate for full cover ndvi for each block in the gridded mesh of an image.
    Conditionally switches between using a landuse mask for only Ag or only Forest depending
    on what is found in an image.

    :param mesh:  Image divided into 16 x 16 blocks [ee.FeatureCollection]
    :param landuse:  self.land_use_mode [ee.Image]
    :param surface_temperature_dem: surface temperature delapsed based on elevation [ee.Image]
    :return: full_cover_temps: full cover NDVI ts_dem percentiles for each block
             ag_elev_blocks: elevation of blocks with active Ag areas
             high_block_check: boolean to switch masked NDVI range for temperature estimate if number of Ag / Forest
                               blocks less than threshold
             ag_block_check: boolean to switch between estimating temperatures for Ag / nonAg based on #
                             Ag blocks and Ag blocks with full cover
    :rtype: ee.List([ee.FeatureCollection, ee.FeatureCollection, ee.Number, ee.Number])
    :authors: Peter ReVelle
    """

    albedo = self.albedo
    ndvi = self.ndvi
    remapped = landuse.remap(
        [11, 12, 21, 22, 23, 24, 31, 32, 41, 42, 43,
         51, 52, 71, 72, 73, 74, 81, 82, 90, 94, 95],
        [0, 0, 0, 0, 0, 0, 0, 0, 41, 41, 41,
         0, 0, 0, 0, 0, 0, 81, 81, 0, 0, 0])

    # Count blocks with full cover Ag, forest, and active Ag areas
    min_pixels_fc_blocks, top_ndvi_counts = count_filter_blocks(ndvi, remapped, mesh)

    # Use full cover Ag, forest, and active Ag area counts to conditionally filter out Forest blocks
    min_pixels_fc_blocks, ag_block_check, high_block_check = filter_ag_or_forest_blocks(min_pixels_fc_blocks, top_ndvi_counts)

    # Switch LU mask to be only Ag when full cover Ag and forest and Ag otherwise
    landcheck = remapped.eq(81).Or(remapped.eq(41))
    landcheck = landcheck.where(ag_block_check, remapped.eq(81))

    # Use standard albedo range to limit pixels included in full cover blocks
    albedo_mask = albedo.gt(0.18).And(albedo.lt(0.25))
    top_top_ndvi_mask = ndvi.gt(0.80).And(ndvi.lt(0.85))

    # Switch full cover ndvi mask to include up to 1 when forest or sufficient Ag blocks
    top_top_ndvi_mask = top_top_ndvi_mask.where(ag_block_check.neq(1).Or(high_block_check), ndvi.gt(0.80))

    albedo_mask = albedo_mask.where(ag_block_check.neq(1), albedo.gt(0.10))

    cloud_mask = self.bqa_mask
    cloud_mask = cloud_mask.eq(0)
    elev = self.dem
    slope = self._slope

    # Calculate weights / apply mask for full cover temp estimate
    slope_rating = rational_function(slope, 0.01) \
        .multiply(2) \
        .clamp(0.01, 1.0)

    slope_rating = slope_rating
    slope_rating2 = slope_rating

    # Use initial slope mask as upper limit and slope_rating to weight lower slopes
    slope_mask = slope.lt(5)
    # Minimum temp mask to to help avoid clouds / snow in image
    min_temp_mask = self.surface_temperature.gt(275)

    ts_dem = surface_temperature_dem
    ts_dem = ts_dem.updateMask(top_top_ndvi_mask)
    ts_dem = ts_dem.updateMask(cloud_mask)
    ts_dem = ts_dem.addBands(elev)
    ts_dem = ts_dem.addBands(slope_rating)
    ts_dem = ts_dem.addBands(slope_rating2)
    ts_dem = ts_dem.updateMask(landcheck)
    ts_dem = ts_dem.updateMask(slope_mask)
    ts_dem = ts_dem.updateMask(min_temp_mask)
    ts_dem = ts_dem.updateMask(albedo_mask)

    reducer = ee.Reducer.percentile([10, 50]).combine(ee.Reducer.mean())

    full_cover_temps = ts_dem.reduceRegions(
        min_pixels_fc_blocks,
        reducer.setOutputs(['ts_dem10', 'ts_dem', 'elev']).splitWeights(),
        scale=120)

    full_cover_temps = full_cover_temps.filterMetadata('elev', 'not_equals', None)

    # Pull out ag block elevation estimates
    ag_elev_blocks = full_cover_temps

    # Filters out blocks with Ag areas that do not have full cover NDVI (> 0.80)
    full_cover_temps = full_cover_temps.filterMetadata('ts_dem', 'not_equals', None)

    return ee.List([full_cover_temps, ag_elev_blocks, high_block_check, ag_block_check])


def filter_ag_blocks(full_cover_temps, ag_elev_blocks):
    # Filter blocks with full cover ag pixels to help elminate outliers
    full_cover_ag_pixels = ee.Number(full_cover_temps.aggregate_mean('ag'))

    fc_ag_pix_test = ee.Dictionary({'full_cover_ag_pixels': 0})
    fc_ag_pix_result = ee.Dictionary({'full_cover_ag_pixels': full_cover_ag_pixels})
    fc_ag_pix = fc_ag_pix_result.combine(fc_ag_pix_test, False)

    full_cover_ag_pixels = ee.Number(fc_ag_pix.get('full_cover_ag_pixels'))
    full_cover_ag_pixels = full_cover_ag_pixels.ceil()

    min_fc_ag_pixels = full_cover_ag_pixels.divide(10).ceil()

    # Filter full cover Ag blocks with not a min num of pixels to help guard against outliers and breaking statistics
    # Filter after get_full_cover_temperatures so can separate ag / forest (without including ag areas)
    full_cover_temps = full_cover_temps.filter(
        ee.Filter.Or(
            ee.Filter.gt(
                'ag',
                min_fc_ag_pixels),
            ee.Filter.gte(
                'ag',
                10),
            ee.Filter.gt(
                'forest',
                0)
        )
    )

    ag_areas_pixels = ee.Number(full_cover_temps.aggregate_mean('ag_areas'))

    # Filter blocks with any ag pixels to help eliminate outliers

    # Set fall back value since dividing by a number and not guranteed to return value
    ag_pixels_test = ee.Dictionary({'ag_areas': 0})
    ag_pixels_result = ee.Dictionary({'ag_areas': ag_areas_pixels})
    ag_pixels = ag_pixels_result.combine(ag_pixels_test, False)
    ag_areas_pixels = ee.Number(ag_pixels.get('ag_areas'))

    min_ag_pixels = ag_areas_pixels.divide(10).ceil()

    # Filter Ag blocks with not a min num of pixels to help guard against outliers and breaking statistics
    ag_elev_blocks = ag_elev_blocks.filter(
        ee.Filter.gt(
            'ag_areas',
            min_ag_pixels)
    )

    return full_cover_temps, ag_elev_blocks, ag_areas_pixels


def set_fallback_datum_block(full_cover_temps, ts_dem, block_counts, datum):
    # Flag to make center img block count to switch to 1 when no blocks found, 0 otherwise
    one = ee.Number(1)
    non_zero_flag = block_counts.gte(1)
    non_zero_pixels_test = ee.Number(1).multiply(one.subtract(non_zero_flag))

    scene_geo = ts_dem.geometry()
    single_block = ee.Feature(scene_geo)

    single_block = single_block\
        .set({'ts_dem': non_zero_pixels_test, 'ts_dem10': non_zero_pixels_test, 'elev': datum})
    single_block_fc = ee.FeatureCollection(single_block)

    merged = single_block_fc.merge(full_cover_temps)

    # Filter out center block if other blocks found so doesn't break regression
    full_cover_temps = merged.filter(
            ee.Filter.gte(
                'ts_dem',
                1)
    )

    return full_cover_temps


def find_datum_block(full_cover_temps):
    agg_mean_elev = ee.Number(full_cover_temps.aggregate_mean('elev'))

    # Filter the blocks that are less than or equal to the mean elevation
    full_cover_temps = full_cover_temps.filter(
        ee.Filter.lte(
            'elev',
            agg_mean_elev
        )
    )

    # Use block close to mean elevation to measure distances from for regression checks
    full_cover_temps.sort('elev', False)
    datum_block = ee.FeatureCollection(full_cover_temps).first()
    datum_block = ee.Feature(datum_block)

    return datum_block


def calculate_ag_areas_and_full_cover_distances(ts_dem, datum_block, ag_elev_blocks, full_cover_temps):
    ts_dem_proj = ts_dem.projection()
    crs = ts_dem_proj.crs()

    def calc_block_distances(block):
        dist = datum_block.distance(block, maxError=1000, proj=crs)
        return block.set('distance', dist)

    ag_elev_blocks = ee.FeatureCollection(ag_elev_blocks.map(calc_block_distances))

    ag_max_dist = ee.Number(ag_elev_blocks.aggregate_max('distance'))

    ag_mean_elev = ee.Number(ag_elev_blocks.aggregate_mean('elev'))
    ag_min_elev = ee.Number(ag_elev_blocks.aggregate_min('elev'))

    ag_sd_elev = ee.Number(ag_elev_blocks.aggregate_total_sd('elev'))

    full_cover_blocks = ee.FeatureCollection(full_cover_temps.map(calc_block_distances))
    cold_max_dist = ee.Number(full_cover_blocks.aggregate_max('distance'))
    cold_median_dist = ee.Number(full_cover_blocks.reduceColumns(ee.Reducer.median(), ['distance']))

    cold_mean_elev = ee.Number(full_cover_blocks.aggregate_mean('elev'))
    cold_min_elev = ee.Number(full_cover_blocks.aggregate_min('elev'))
    cold_sd_elev = ee.Number(full_cover_blocks.aggregate_total_sd('elev'))

    # Create fall back dictionary and combine with dictionary of returned values to prevent errors with arithmetic

    block_props_test = ee.Dictionary({
        'ag_mean_elev': 0, 'ag_min_elev': 0, 'ag_sd_elev': 0, 'ag_max_dist': 0, 'ag_median_dist': 0,
        'cold_mean_elev': 0, 'cold_min_elev': 0, 'cold_sd_elev': 0, 'cold_max_dist': 0})
    block_props_result = ee.Dictionary({
        'ag_mean_elev': ag_mean_elev, 'ag_min_elev': ag_min_elev, 'ag_sd_elev': ag_sd_elev, 'ag_max_dist': ag_max_dist,
        'cold_median_dist': cold_median_dist, 'cold_mean_elev': cold_mean_elev, 'cold_min_elev': cold_min_elev,
        'cold_sd_elev': cold_sd_elev, 'cold_max_dist': cold_max_dist})

    block_elev_dist = block_props_result.combine(block_props_test, False)

    return block_elev_dist


def calc_regression_checks(
        self,
        block_elev_dist,
        ag_elev_blocks,
        full_cover_temps,
        ag_areas_pixels,
        cold_sd_ts_dem,
        toggle,
        ag_block_check,
        block_counts):

    one = ee.Number(1)
    cold_mean_elev = ee.Number(block_elev_dist.get('cold_mean_elev'))
    cold_min_elev = ee.Number(block_elev_dist.get('cold_min_elev'))
    cold_sd_elev = ee.Number(block_elev_dist.get('cold_sd_elev'))
    cold_max_dist = ee.Number(block_elev_dist.get('cold_max_dist'))
    ag_sd_elev = ee.Number(block_elev_dist.get('ag_sd_elev'))
    ag_mean_elev = ee.Number(block_elev_dist.get('ag_mean_elev'))
    ag_max_dist = ee.Number(block_elev_dist.get('ag_max_dist'))

    cold_elev_diff = (cold_sd_elev.add(cold_mean_elev)).subtract(cold_min_elev)

    # Use one mean +- 1 SD for majority (~70 % of Ag areas)
    ag_elev_diff = ag_sd_elev.multiply(2.0)

    # TODO: may need to modify this in scenes where no Ag for the regression check
    cold_vs_tot_elev_diff = ag_elev_diff.subtract(cold_elev_diff)
    cold_frac_tot_dist = cold_max_dist.divide(ag_max_dist)

    # Add switch when no ag pixels for fraction of total distance that uses estimate from ag areas
    ag_pixels_check = ag_areas_pixels.gt(0)
    cold_frac_tot_dist = cold_frac_tot_dist.multiply(ag_pixels_check).add(one.subtract(ag_pixels_check).multiply(1))

    # Calculate Ag and Full Cover blocks geometry coverage percent differences
    ag_blocks_feat_geo = ee.Feature(ag_elev_blocks.geometry())
    fc_blocks_feat_geo = ee.Feature(full_cover_temps.geometry())
    ag_blocks_area = ag_blocks_feat_geo.area(1000)

    # TODO: Set filter so if full cover blocks contains Forest that it doesn't compare to Ag
    # TODO: Compare ag blocks not in full cover blocks by elevation?
    ag_fc_geo_diff = ag_blocks_feat_geo.difference(fc_blocks_feat_geo, 1000)
    ag_fc_geo_diff_area = ag_fc_geo_diff.area(1000)

    perc_diff_area = ag_fc_geo_diff_area.divide(ag_blocks_area).multiply(100)

    # Elev difference and scene in mountains
    elev_diff_check = cold_vs_tot_elev_diff.gt(500).And(toggle)

    # Max distance difference
    tot_dist_check = cold_frac_tot_dist.lt(0.75).Or(cold_max_dist.lt(50000))

    # Prevent over fitting and fitting noise when doesn't need to be lapsed above / below major mountain regions
    # Min avg full cover temp sd to prevent if differences may be more because of crop, etc and not lapse / air mass
    # (if significant mountain terrain using spatial lapse in this case can have large negative effect)
    min_variance_check = cold_sd_ts_dem.lt(1).And(cold_elev_diff.gt(1000).And(toggle))

    # Disabled for now
    # Ag vs full cover blocks area coverage percent check
    # # TODO: Test percent thresholds for mts vs flat ag areas
    # area_diff_check = perc_diff_area.gt(25) \
    #     .And(cold_elev_diff.gt(500)
    #          .And(toggle)
    #          .And(ag_block_check)
    #          .And(cold_max_dist.lt(100000))) \
    #     .Or(perc_diff_area.gt(50)
    #         .And(cold_elev_diff.lt(500)
    #              .And(ag_elev_diff.lt(500))
    #              .And(ag_block_check)
    #              .And(cold_max_dist.lt(100000)))
    #         )

    # # Combined blocks counts with cloud cover to reduce block number required if significant cloud cover
    cc_land = ee.Number(self.image.get('CLOUD_COVER_LAND'))
    #
    # # Underdetermined or not enough degrees freedom per predictor (guard against over-fitting)
    # # Reduce requirement if more than 50 % cloudy
    block_counts_check = \
        block_counts.lt(10).And(cc_land.lte(50))\
        .Or(
        block_counts.lt(5).And(cc_land.gt(50))
        )

    failed_checks = elev_diff_check.Or(tot_dist_check).Or(min_variance_check).Or(block_counts_check)

    return failed_checks, ag_elev_diff


def calculate_lapsed_surface_min_max(self, lapsed_surface, ts_full_dif):
    # TODO: Need to use different landcover outside of the US or will fail for exports
    ts_dem = self.surface_temperature_dem
    cloud_mask = self.bqa_mask
    cloud_mask = cloud_mask.eq(0)

    # Use openet ocean mask to calculate min / max of surface since values over water should be masked out
    landmask = ee.Image('projects/openet/assets/features/water_mask').neq(1)
    # landmask = ee.Image('projects/openet/ocean_mask').mask()

    lapsed_surface = lapsed_surface.addBands(ts_full_dif)

    masked_lapsed_surface = lapsed_surface.updateMask(cloud_mask)
    masked_lapsed_surface = masked_lapsed_surface.updateMask(landmask)

    lapse_surface_range = masked_lapsed_surface.reduceRegion(
        ee.Reducer.minMax(), ts_dem.geometry(), scale=self.scale.multiply(8))

    # Set fallback dictionary in case mask leaves no valid pixels for scene
    lapse_surface_test = ee.Dictionary({'ts_lapsed_full_cover_min': 0, 'ts_lapsed_full_cover_max': 0})
    lapse_surface_result = ee.Feature(None, lapse_surface_range).toDictionary()
    lapse_surface_range = lapse_surface_result.combine(lapse_surface_test, False)

    return lapse_surface_range


def calculate_lapsed_surface(self):
    """
    Calculates a spatially lapsed surface using full cover ndvi estimates of ts_dem across an image for each
    block. Checks are applied to ensure the regression output is reasonable. The estimate of the
    distributed full cover temperature (the lapsed surface) is then used to delapse ts_dem to a single datum.

    :return: ts_dem_latlon incorporating the spatial delapsing or original ts_dem if delapsing not applied
    :rtype: ee.Image
    :authors: Peter ReVelle

    """

    ts_dem = self.surface_temperature_dem
    toggle = ee.Number(self._mt_toggle)
    datum = self._datum

    full_cover_list = get_full_cover_temperatures(self, self._mesh, self.land_use_mode, ts_dem)

    full_cover_temps = ee.FeatureCollection(full_cover_list.get(0))
    ag_elev_blocks = ee.FeatureCollection(full_cover_list.get(1))
    high_block_check = ee.Number(full_cover_list.get(2))
    ag_block_check = ee.Number(full_cover_list.get(3))

    # Filter min number of Ag and Ag areas blocks
    full_cover_temps, ag_elev_blocks, ag_areas_pixels = filter_ag_blocks(full_cover_temps, ag_elev_blocks)

    block_counts = ee.Number(full_cover_temps.aggregate_count('ts_dem'))

    # Set a datum block to use for delapsing (reverts to center of image if no full cover blocks)
    full_cover_temps = set_fallback_datum_block(full_cover_temps, ts_dem, block_counts, datum)

    coldest_flag = high_block_check
    one = ee.Number(1)

    def set_block_values(block):
        center_img = block.centroid(30)
        temp10 = ee.Number(block.get('ts_dem10'))
        temp50 = ee.Number(block.get('ts_dem'))

        # Switch to use ts_dem10 instead of median
        temp = temp10.multiply(coldest_flag).add(one.subtract(coldest_flag).multiply(temp50))

        elev = ee.Number(block.get('elev'))
        center_lon = ee.Number(center_img.geometry().coordinates().get(0))
        center_lat = ee.Number(center_img.geometry().coordinates().get(1))

        constant_one = ee.Number(1.0)

        props = {
                 'ts_dem': temp,
                 'elev': elev,
                 'constant': constant_one,
                 'longitude': center_lon,
                 'latitude': center_lat,
                }

        return block.set(props)

    full_cover_temps = ee.FeatureCollection(full_cover_temps.map(set_block_values))

    cold_sd_ts_dem = ee.Number(full_cover_temps.aggregate_total_sd('ts_dem'))
    min_ts_dem = ee.Number(full_cover_temps.aggregate_min('ts_dem'))
    mean_ts_dem = ee.Number(full_cover_temps.aggregate_mean('ts_dem'))
    max_ts_dem = ee.Number(full_cover_temps.aggregate_max('ts_dem'))

    cold_ts_dem_test = ee.Dictionary(
        {'cold_sd_ts_dem': 0, 'cold_min_ts_dem': 0,
         'cold_mean_ts_dem': 0, 'cold_max_ts_dem': 0})
    cold_ts_dem_result = ee.Dictionary(
        {'cold_sd_ts_dem': cold_sd_ts_dem, 'cold_min_ts_dem': min_ts_dem,
         'cold_mean_ts_dem': mean_ts_dem, 'cold_max_ts_dem': max_ts_dem})

    cold_ts_dem_stats = cold_ts_dem_result.combine(cold_ts_dem_test, False)
    cold_sd_ts_dem = ee.Number(cold_ts_dem_stats.get('cold_sd_ts_dem'))
    # cold_min_ts_dem = ee.Image.constant(cold_ts_dem_stats.get('cold_min_ts_dem'))
    # cold_max_ts_dem = ee.Image.constant(cold_ts_dem_stats.get('cold_max_ts_dem'))
    # cold_sd_ts_dem = ee.Image.constant(cold_sd_ts_dem)

    datum_block = find_datum_block(full_cover_temps)

    # Calculate distances between ag areas and distances between full cover blocks
    block_elev_dist = calculate_ag_areas_and_full_cover_distances(ts_dem, datum_block, ag_elev_blocks, full_cover_temps)
    # cold_median_dist = ee.Number(ee.Dictionary(block_elev_dist.get('cold_median_dist')).get('median'))

    # Calculate statistics and apply checks for applying spatial regression
    failed_checks, ag_elev_diff = calc_regression_checks(self, block_elev_dist, ag_elev_blocks, full_cover_temps,
                                                         ag_areas_pixels, cold_sd_ts_dem, toggle, ag_block_check,
                                                         block_counts)

    # Calculate spatial regression using full cover ts_dem block estimates
    constant = ee.Image.constant(1)
    regress_coeffs = full_cover_temps.reduceColumns(
        ee.Reducer.robustLinearRegression(3, 1), ['longitude', 'latitude', 'constant', 'ts_dem'])

    coefs_tsdem_test = ee.Dictionary({'coefficients': [[0], [0], [0]],
                                      'residuals': [0]})

    coefs_tsdem = ee.Feature(None, regress_coeffs).toDictionary()
    regress_coeffs = coefs_tsdem.combine(coefs_tsdem_test, False)

    lapsed_surface = ee.Image.pixelLonLat() \
        .select(['longitude']) \
        .multiply(ee.Image.constant((ee.Array(regress_coeffs.get(
        'coefficients'))
                                        .get([0, 0])))) \
        .add(
        ee.Image.pixelLonLat()
            .select(['latitude'])
            .multiply(ee.Image.constant(ee.Array(regress_coeffs.get(
            'coefficients'))
                                        .get([1, 0])))) \
        .add(constant
             .multiply(ee.Image.constant(ee.Array(regress_coeffs.get(
        'coefficients'))
                                         .get([2, 0])))) \
        .select([0], ['lapsed_surface'])

    necessary_bands = lapsed_surface

    ts_proj = self.surface_temperature.projection()
    proj = ts_proj.crs()

    datum_img_props = datum_block.centroid(30)
    datum_pt_geo = datum_img_props.geometry()

    sampled_bands = necessary_bands.reduceRegion(ee.Reducer.first(), datum_pt_geo, crs=proj,
                                                 scale=self.scale)

    center_pt = sampled_bands
    datum_ts_cold = ee.Number(center_pt.get('lapsed_surface'))

    # Check conditions for making reasonable regression
    lapsed_surface = ee.Image(lapsed_surface).select([0], ['ts_lapsed_full_cover'])
    ts_full_dif = lapsed_surface.subtract(datum_ts_cold)
    ts_full_dif = ts_full_dif.rename(['spatial_lapse'])

    # Calculate min / max values of surface to save as metadata properties
    lapsed_surface_min_max = calculate_lapsed_surface_min_max(self, lapsed_surface, ts_full_dif)
    lapsed_surface_min_max = ee.Dictionary(lapsed_surface_min_max)
    cold_ts_dem_stats = cold_ts_dem_stats.combine(lapsed_surface_min_max)

    spatial_lapse_raw = ts_full_dif.multiply(-1)

    # min_tsdem_lapse_surface = ee.Image.constant(cold_ts_dem_stats.get('ts_lapsed_full_cover_min'))
    # max_tsdem_lapse_surface = ee.Image.constant(cold_ts_dem_stats.get('ts_lapsed_full_cover_max'))
    # # Setup function for reducing spatial lapse amount beyond limits of full cover block temps
    # high_lapse_reduction = rational_function(lapsed_surface, cold_max_ts_dem) \
    #     .multiply(cold_sd_ts_dem) \
    #     .clamp(0, 1)
    #
    # low_lapse_reduction = rational_function(lapsed_surface, cold_min_ts_dem) \
    #     .multiply(cold_sd_ts_dem) \
    #     .clamp(0, 1)
    #
    # # Reduce the effective lapse beyond the limits of the min and max cold full cover temps
    # ts_full_dif = ts_full_dif\
    #     .where(lapsed_surface.lt(cold_min_ts_dem), ts_full_dif.multiply(low_lapse_reduction))\
    #     .where(lapsed_surface.gt(cold_max_ts_dem), ts_full_dif.multiply(high_lapse_reduction))

    # const_one = ee.Image.constant(1)
    #
    # high_lapse_slope = const_one.divide(cold_max_ts_dem.subtract(max_tsdem_lapse_surface))
    # high_lapse_intercept = const_one.subtract(high_lapse_slope.multiply(cold_max_ts_dem))
    #
    # low_lapse_slope = const_one.divide(cold_min_ts_dem.subtract(min_tsdem_lapse_surface))
    # low_lapse_intercept = const_one.subtract(low_lapse_slope.multiply(cold_min_ts_dem))
    #
    # # high_lapse_reduction = lapsed_surface.multiply(high_lapse_slope).add(high_lapse_intercept)
    # # low_lapse_reduction = lapsed_surface.multiply(low_lapse_slope).add(low_lapse_intercept)
    #
    # high_lapse_reduction = lapsed_surface.multiply(high_lapse_slope).add(high_lapse_intercept)
    # low_lapse_reduction = lapsed_surface.multiply(low_lapse_slope).add(low_lapse_intercept)

    # lon_term = ee.Image.pixelLonLat() \
    #     .select(['longitude']) \
    #     .multiply(ee.Image.constant((ee.Array(regress_coeffs.get(
    # '   coefficients')).get([0, 0]))))
    #
    # lat_term = ee.Image.pixelLonLat()\
    #     .select(['latitude']) \
    #     .multiply(ee.Image.constant(ee.Array(regress_coeffs.get(
    #     'coefficients')).get([1, 0])))
    #
    # const_term = constant\
    #      .multiply(ee.Image.constant(ee.Array(regress_coeffs.get(
    #     'coefficients')).get([2, 0])))

    # lapsed_surface = lapsed_surface\
    #     .where(lapsed_surface.lte(cold_min_ts_dem),
    #            lon_term.multiply(low_lapse_reduction).add(lat_term.multiply(low_lapse_reduction)).add(const_term))\
    #     .where(lapsed_surface.gte(cold_max_ts_dem),
    #            lon_term.multiply(high_lapse_reduction).add(lat_term.multiply(high_lapse_reduction)).add(const_term))

    # lapsed_surface_min_max = calculate_lapsed_surface_min_max(self, lapsed_surface, ts_full_dif)
    #
    #
    # # Linearly reduce the effective lapse beyond the limits of the min and max cold full cover temps
    # ts_full_dif = ts_full_dif\
    #     .where(lapsed_surface.lt(cold_min_ts_dem), ts_full_dif.multiply(low_lapse_reduction))\
    #     .where(lapsed_surface.gt(cold_max_ts_dem), ts_full_dif.multiply(high_lapse_reduction))

    # low_mask = lapsed_surface.lt(cold_min_ts_dem)
    # high_mask = lapsed_surface.gt(cold_max_ts_dem)

    # Regression failed test to flag to not evaluate whether to apply regression so values don't break evaluating statement
    residuals_value = ee.Array(regress_coeffs.get('residuals')).get([0])
    longitude_value = ee.Array(regress_coeffs.get('coefficients')).get([0, 0])
    latitude_value = ee.Array(regress_coeffs.get('coefficients')).get([1, 0])

    regress_failed = residuals_value.add(longitude_value).eq(0)

    # Check for high residuals
    high_residuals = residuals_value.gt(3)

    # Limit total value of longitude, latitude coefficients to 10
    lat_long_total = longitude_value.abs().add(latitude_value.abs())
    lat_lon_total_check = lat_long_total.gt(10)

    # Check range of lapse surface min / max to range of ts_dem full cover cold blocks
    cold_max_ts_dem = ee.Number(cold_ts_dem_stats.get('cold_max_ts_dem'))
    cold_min_ts_dem = ee.Number(cold_ts_dem_stats.get('cold_min_ts_dem'))
    lapsed_surface_max = ee.Number(cold_ts_dem_stats.get('ts_lapsed_full_cover_max'))
    lapsed_surface_min = ee.Number(cold_ts_dem_stats.get('ts_lapsed_full_cover_min'))

    max_cold_vs_lapsed_diff = lapsed_surface_max.subtract(cold_max_ts_dem)
    min_cold_vs_lapsed_diff = lapsed_surface_min.subtract(cold_min_ts_dem)

    lapsed_cold_range_diff_check = max_cold_vs_lapsed_diff.gt(4).Or(min_cold_vs_lapsed_diff.lt(-4))

    failed_checks = failed_checks.Or(high_residuals).Or(lat_lon_total_check).Or(lapsed_cold_range_diff_check)
    # Change spatial adjustment to 0 if failed or doesn't pass checks
    ts_full_dif = ts_full_dif\
        .where(regress_failed.Or(failed_checks),
               0)

    regress_failed = regress_failed.Or(failed_checks)

    # Calculate ts_dem_latlon by subtracting the spatial trend
    ts_dem_latlon = ts_dem.subtract(ts_full_dif)
    ts_dem_latlon = ee.Image(ts_dem_latlon)

    # To keep lapse sign consistent when using outside function, change sign
    spatial_lapse = ts_full_dif.multiply(-1)

    regress_success = regress_failed.eq(0)

    # TODO: pass full cover nonAg blocks to get_ideal_cold_temperature to increase performance for scenes with no Ag
    lapsed_surface_dict = ee.Dictionary(
        {'lapsed_surface': lapsed_surface, 'ts_dem_latlon': ts_dem_latlon, 'regress_coeffs': regress_coeffs,
         'block_counts': block_counts, 'full_cover_temps': full_cover_temps, 'regress_success': regress_success,
         'datum_img_props': datum_img_props, 'spatial_lapse': spatial_lapse, 'spatial_lapse_raw': spatial_lapse_raw,
         'ag_elev_diff': ag_elev_diff, 'cold_ts_dem_stats': cold_ts_dem_stats}
    )

    return lapsed_surface_dict


def set_spatial_regress_coeffs(self):
    regress_prop = self.spatial_lapse_props.get('regress_coeffs')
    block_counts = self.spatial_lapse_props.get('block_counts')
    regress_prop = ee.Dictionary(regress_prop)

    coeffs = ee.Array(regress_prop.get('coefficients'))
    residuals = ee.Array(regress_prop.get('residuals'))

    regress_prop_dict = ee.Dictionary(
        {'lon_coeff': coeffs.get([0, 0]), 'lat_coeff': coeffs.get([1, 0]),
         'const_coeff': coeffs.get([2, 0]), 'regress_resid': residuals.get([0]),
         'regress_blocks': block_counts, 'SPATIAL_DELAPSING': self.spatial_delapsing_applied})

    return regress_prop_dict

