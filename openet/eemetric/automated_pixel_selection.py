# -*- coding: utf-8 -*-
"""
Module for automated pixel selection procedures.

The pixel selection procedure is loosely based on a 2013 paper by Allen et al.,
Automated Calibation of the METRIC-Landsat Evapotranspiration Process.

:authors: Baburao Kamble, Doruk Ozturk, Peter ReVelle, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
"""

import ee
import math
from . import soil_water_balance

# Gridded automated calibration

# Scale for the reductions
# Less then 90 can cause problems
SCALE = 120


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


class PixelSelection(object):
    """Class encapsulating the pixel selection procedure.
    :authors: Peter ReVelle, Philip Blankenau
    """

    def __init__(self, eeflux_obj):
        self.model = eeflux_obj
        self.land_use = eeflux_obj.land_use_mode
        self.mesh = create_mesh(self.model._image_raw)
        self.min_pix_thresh = ee.Number(20)
        self.selection_method = self.select_method
        self.method_name = eeflux_obj.pixel_selection

    @property
    def select_method(self):
        if self.model.pixel_selection == 'dynamic':
            selection_method = select_pixels_dynamic_ratings(self, self.model)
        elif self.model.pixel_selection == 'static':
            selection_method = select_pixels_static_ratings(self.model)
        return selection_method

    @lazy_property
    def preset_ratings(self):
        """For the dyanmic pixel selection,
        preset ratings used for the dynamic pixel selection that aren't changed
        """
        slope = self.model._slope

        # Land Use Rating
        coldLandUseRating = self.land_use.remap(
            [11, 12, 21, 22, 23, 24, 31, 32, 41, 42, 43,
             51, 52, 71, 72, 73, 74, 81, 82, 90, 94, 95],
            [500, 1, 200, 100, 50, 20, 10, 10, 200, 250, 250,
             150, 150, 200, 700, 300, 300, 1000, 1000, 700, 200, 650]
        ) \
            .double() \
            .multiply(0.001) \
            .select([0], ['cold_land_use_rating'])

        hotLandUseRating = self.land_use.remap(
            [11, 12, 21, 22, 23, 24, 31, 32, 41, 42, 43,
             51, 52, 71, 72, 73, 74, 81, 82, 90, 94, 95],
            [200, 1, 200, 100, 50, 20, 10, 10, 200, 250, 250,
             150, 150, 400, 400, 300, 300, 1000, 1000, 200, 200, 200]
        ) \
            .double() \
            .multiply(0.001) \
            .select([0], ['hot_land_use_rating'])

        slope_rating = ee.Image.constant(127.0) \
            .divide(slope.pow(3).add(ee.Number(100.0))) \
            .clamp(0, 1) \
            .select([0], ['slope'])

        ratings = ee.Dictionary(
            {'cold_land_use_rating': coldLandUseRating,
             'hot_land_use_rating': hotLandUseRating,
             'slope_rating': slope_rating}
        )

        return ratings

    @lazy_property
    def ndvi_percentile_weights(self):
        """For the dynamic pixel selection,
        land use weights for the ndvi percentile calculation that are not changed
        """
        coldLandUseWeights = self.land_use.remap(
            [11, 12, 21, 22, 23, 24, 31, 32, 41, 42, 43,
             51, 52, 71, 72, 73, 74, 81, 82, 90, 94, 95],
            [1, 1, 200, 100, 50, 20, 10, 10, 1000000, 1000000, 1000000,
             150, 150, 200, 700, 300, 300, 1000000, 1000000, 50000, 200, 50000]
        ) \
            .double() \
            .multiply(0.001) \
            .select([0], ['cold_land_use_rating'])

        hotLandUseWeights = self.land_use.remap(
            [11, 12, 21, 22, 23, 24, 31, 32, 41, 42, 43,
             51, 52, 71, 72, 73, 74, 81, 82, 90, 94, 95],
            [1, 1, 200, 100, 50, 20, 10, 10, 200, 250, 250,
             500000, 500000, 1000000, 1000000, 300, 300, 1000000, 1000000, 200, 200, 200]
        ) \
            .double() \
            .multiply(0.001) \
            .select([0], ['hot_land_use_rating'])

        landuse_weights = ee.Dictionary(
            {'cold_land_use_weights': coldLandUseWeights,
             'hot_land_use_weights': hotLandUseWeights}
        )

        return landuse_weights

    @lazy_property
    def alfalfa_albedo(self):
        """Equation for calculating albedo of alfalfa
        .. topic:: References

        - `"Automated Calibration of the METRIC‐Landsat Evapotranspiration Process"
          < https://doi.org/10.1111/jawr.12056>`_
          Allen R.G., Burnett B., Krambler W., (2013)
          """

        target_albedo = ee.Image.constant(self.model.image.get('SUN_ELEVATION')).expression(
            '0.03 + 0.001343 * b() + 0.3281 * exp(-0.0188 * b())'
        )

        return target_albedo

    @lazy_property
    def hot_cold_ag_blocks(self):
        """  Determines the blocks to be included for the pixel selection and whether to include Ag or nonAg
        """
        land_use = self.model.land_use_mode

        top_bot_ag_counts, tot_ag_list, hot_blocks, cold_blocks, all_hot_blocks, all_cold_blocks = hot_cold_LU_mask(
            self.model, land_use, self.model._mesh, self.min_pix_thresh)

        return ee.List([top_bot_ag_counts, tot_ag_list, hot_blocks, cold_blocks, all_hot_blocks, all_cold_blocks])

    @lazy_property
    def has_sufficient_hot_ag_pix(self):
        """Returns bool that is true if there are enough low ndvi ag pixels.
        
        There needs to be a miniumum number of unclouded, ag pixels
        to focus all pixel selection statistics on ag pixels.
        """

        hot_cold_blocks = self.hot_cold_ag_blocks
        ndvi_ag_counts = ee.Dictionary(hot_cold_blocks.get(1))
        low_ndvi_ag_cnts = ee.Number(ndvi_ag_counts.get('tot_hot_ag'))

        return low_ndvi_ag_cnts.gte(self.min_pix_thresh)

    @lazy_property
    def has_sufficient_cold_ag_pix(self):
        """Returns bool that is true (1) if there are enough high ndvi ag pixels.

        There needs to be a miniumum number of unclouded, ag pixels
        to focus all pixel selection statistics on ag pixels.
        """

        hot_cold_blocks = self.hot_cold_ag_blocks
        ndvi_ag_counts = ee.Dictionary(hot_cold_blocks.get(1))
        high_ndvi_ag_cnts = ee.Number(ndvi_ag_counts.get('tot_cold_ag'))

        return high_ndvi_ag_cnts.gte(self.min_pix_thresh)

    @lazy_property
    def landcheck_cold(self):
        """Returns landuse mask for cold pixel selection based on boolean for sufficient Ag pixels
        """
        landuse = self.land_use
        sufficient_cold_ag_pix = ee.Image.constant(self.has_sufficient_cold_ag_pix)

        landuse_check_cold = landuse \
            .where(sufficient_cold_ag_pix.eq(1), landuse.eq(81).Or(landuse.eq(82)))\
            .where(sufficient_cold_ag_pix.neq(1), landuse.neq(11).Or(landuse.neq(12)))

        return landuse_check_cold

    @lazy_property
    def landcheck_hot(self):
        """Returns landuse mask for cold pixel selection based on boolean for sufficient Ag pixels
        """
        landuse = self.land_use
        sufficient_hot_ag_pix = ee.Image.constant(self.has_sufficient_hot_ag_pix)

        landuse_check_hot = landuse \
            .where(sufficient_hot_ag_pix.eq(1), landuse.eq(81).Or(landuse.eq(82)))\
            .where(sufficient_hot_ag_pix.neq(1), landuse.neq(11).Or(landuse.neq(12)))

        return landuse_check_hot

    @lazy_property
    def has_spatially_lapsed_temperature(self):
        """True if spatial lapsing of surface temperature is applied"""
        spatially_lapsed = ee.Number(self.model.spatial_delapsing_applied)

        return spatially_lapsed
    
    # Filtered meshes
    def filter_mesh_for_(self):
        pass

    # Higher level methods
    def select_pixels(self):
        pass

    @lazy_property
    def calibration_rating(self):
        """

        :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Peter ReVelle, Samuel Orlando Ortega Salazar, Ian Ratcliffe
        """

        eeflux_obj = self.model
        hot_candidate = ee.Feature(eeflux_obj._hot_candidates.first())
        cold_candidate = ee.Feature(eeflux_obj._cold_candidates.first())

        # Temperature threshold.  Temperature difference should be more than 4 C.
        temperature_dem_diff = ee.Number(hot_candidate.get('surface_temperature_dem'))\
            .subtract(cold_candidate.get('surface_temperature_dem'))

        temperature_rating = temperature_dem_diff.gt(4.0)

        # a/b theshold.  a coeff should be < 2 and > 0
        ab = eeflux_obj._ab.reduceRegion(ee.Reducer.first(), eeflux_obj.image.geometry(), 10000)
        a = ee.Number(ab.get('a'))
        a_rating = a.lt(1.0).And(a.gt(0.01))

        # Combine pixel selection ratings.
        if eeflux_obj.pixel_selection == 'dynamic':
            max_val = 20.0
        elif eeflux_obj.pixel_selection == 'static':
            max_val = 10.0

        hot_rating = ee.Number(hot_candidate.get('rating')).divide(max_val).min(1.0).max(0.0)
        cold_rating = ee.Number(cold_candidate.get('rating')).divide(max_val).min(1.0).max(0.0)

        hot_cold_rating = hot_rating.multiply(cold_rating)

        return hot_cold_rating.multiply(temperature_rating).multiply(a_rating)


def create_mesh(image):
    """

    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    def half(points):
        line = ee.Geometry.LineString(points)
        firstLine = line.cutLines([line.length().divide(2)]).geometries().get(0)
        return ee.Geometry(firstLine).coordinates().get(1)

    def quarter(geometry):
        centroid = ee.Geometry(geometry).centroid().coordinates()
        xctr = ee.Number(centroid.get(0))
        yctr = ee.Number(centroid.get(1))

        # Compute the distance from each coordinate to the centroid
        def distance(pnt):
            x = ee.Number(ee.List(pnt).get(0))
            y = ee.Number(ee.List(pnt).get(1))
            dist = x.subtract(xctr).pow(2).add(y.subtract(yctr).pow(2)).sqrt()
            return [x, y, dist]
        coords = ee.Array(ee.List(ee.Geometry(geometry).coordinates().get(0)).map(distance))

        # Group the coordinates by corner location
        ul_coords = coords.mask(coords.cut([-1, 0]).lt(xctr).And(coords.cut([-1, 1]).gt(yctr)))
        ur_coords = coords.mask(coords.cut([-1, 0]).gt(xctr).And(coords.cut([-1, 1]).gt(yctr)))
        lr_coords = coords.mask(coords.cut([-1, 0]).gt(xctr).And(coords.cut([-1, 1]).lt(yctr)))
        ll_coords = coords.mask(coords.cut([-1, 0]).lt(xctr).And(coords.cut([-1, 1]).lt(yctr)))

        # Select the coordinate in each corner that is furthest away
        ul = ee.List(ul_coords.sort(ul_coords.cut([-1, 2])).toList().get(-1)).slice(0, 2)
        ur = ee.List(ur_coords.sort(ur_coords.cut([-1, 2])).toList().get(-1)).slice(0, 2)
        lr = ee.List(lr_coords.sort(lr_coords.cut([-1, 2])).toList().get(-1)).slice(0, 2)
        ll = ee.List(ll_coords.sort(ll_coords.cut([-1, 2])).toList().get(-1)).slice(0, 2)

        center = half([half([ul, ur]), half([lr, ll])])
        # center = half([half([ur, lr]), half([lr, ul])])

        return [
            ee.Geometry.Polygon([ul, half([ul, ur]), center, half([ll, ul])]),
            ee.Geometry.Polygon([ur, half([ur, lr]), center, half([ul, ur])]),
            ee.Geometry.Polygon([lr, half([lr, ll]), center, half([ur, lr])]),
            ee.Geometry.Polygon([ll, half([ll, ul]), center, half([lr, ll])])
        ]

    # # CGM - This approach doesn't work correctly for the NRT images
    # #   or any Landsat image that doesn't have the default "rotated" footprint
    # def quarter(geometry):
    #     # Sort the coordinates to get the 4 corners
    #     # (there can be more than 4 pts in the list).
    #     coords = ee.Array(ee.Geometry(geometry).coordinates().get(0))
    #     h = coords.sort(coords.cut([-1, 0]))
    #     v = coords.sort(coords.cut([-1, 1]))
    #     ll = [h.get([0, 0]), h.get([0, 1])]
    #     lr = [v.get([0, 0]), v.get([0, 1])]
    #     ur = [h.get([-1, 0]), h.get([-1, 1])]
    #     ul = [v.get([-1, 0]), v.get([-1, 1])]
    #
    #     top = [ul, ur]
    #     right = [ur, lr]
    #     bottom = [lr, ll]
    #     left = [ll, ul]
    #     center = half([half(left), half(right)])
    #
    #     return [
    #         ee.Geometry.Polygon([ul, half(top), center, half(left)]),
    #         ee.Geometry.Polygon([ur, half(right), center, half(top)]),
    #         ee.Geometry.Polygon([lr, half(bottom), center, half(right)]),
    #         ee.Geometry.Polygon([ll, half(left), center, half(bottom)])
    #         ]

    # 256 x 256 grid for image
    multipoly = ee.Geometry.MultiPolygon(
        ee.Geometry.MultiPolygon(quarter(image.geometry()))
            .geometries()
            .map(quarter)
            .flatten()
            .map(quarter)
            .flatten()
            .map(quarter)
            .flatten()
    )

    def coords_to_feature(coords):
        return ee.Feature(ee.Geometry.Polygon(coords))

    return ee.FeatureCollection(multipoly.coordinates().map(coords_to_feature))


def create_mesh_static(image):
    """

    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    def half(points):
        line = ee.Geometry.LineString(points)
        firstLine = line.cutLines([line.length().divide(2)]).geometries().get(0)
        return ee.Geometry(firstLine).coordinates().get(1)

    def quarter(geometry):
        # Sort the coordinates to get the 4 corners
        # (there can be more than 4 pts in the list).
        coords = ee.Array(ee.Geometry(geometry).coordinates().get(0))
        h = coords.sort(coords.cut([-1, 0]))
        v = coords.sort(coords.cut([-1, 1]))
        ll = [h.get([0, 0]), h.get([0, 1])]
        lr = [v.get([0, 0]), v.get([0, 1])]
        ur = [h.get([-1, 0]), h.get([-1, 1])]
        ul = [v.get([-1, 0]), v.get([-1, 1])]

        top = [ul, ur]
        right = [ur, lr]
        bottom = [lr, ll]
        left = [ll, ul]
        center = half([half(left), half(right)])

        return [
            ee.Geometry.Polygon([ul, half(top), center, half(left)]),
            ee.Geometry.Polygon([ur, half(right), center, half(top)]),
            ee.Geometry.Polygon([lr, half(bottom), center, half(right)]),
            ee.Geometry.Polygon([ll, half(left), center, half(bottom)])
            ]

    # 16 x 16 grid for image
    multipoly = ee.Geometry.MultiPolygon(
        ee.Geometry.MultiPolygon(quarter(image.geometry()))
        .geometries()
        .map(quarter)
        .flatten()
        )

    def coords_to_feature(coords):
        return ee.Feature(ee.Geometry.Polygon(coords))

    return ee.FeatureCollection(multipoly.coordinates().map(coords_to_feature))


def rational_function(value, target):
    """
    Calculates the rational function on each image pixel.

    :param value: Image on which the function will be computed
    :param target: Target value which will recieve a value of one
    :param maximum: Value of the function that will be clamped to one
    :return: Image on which the rational function has been computed
    :rtype: ee.Image
    :authors: Philip Blankenau
    """

    return ee.Image.constant(1.0)\
        .divide((value.subtract(target)).abs())


def detectEdges(ndvi):
    """
    Detects the edges using a morphological standard deviation
    reducer with a kernel size of 7 pixels.

    :param ndvi: Normalized Difference Vegetation Index
    :return: Morphologically Reduced Image with the standard deviation
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    stdevNdvi = ndvi.reduceNeighborhood(
        ee.Reducer.stdDev(), ee.Kernel.square(1.5, "pixels"), skipMasked=True, optimization='window')

    return stdevNdvi.subtract(1.0).abs()


def set_cold_ndvi_mask_ranges(ndvi, top_cold_ndvi, top_ag_ndvi):
    """
    :param ndvi: Image NDVI
    :param top_cold_ndvi: Dictionary containing computed NDVI percentiles for cold pixel selection
    :param top_ag_ndvi: Count of Ag pixels > 0.5 NDVI (ee.Image)
    :return: masked NDVI interval for pixel selection
    :rtype: ee.Image
    :authors: Peter ReVelle
    """

    top_top_ndvi95 = top_cold_ndvi.get('top95')
    top_top_ndvi99 = top_cold_ndvi.get('top99')
    top_top_ndvi995 = top_cold_ndvi.get('top995')
    top_top_ndvi100 = top_cold_ndvi.get('top100')

    # Create fall back dictionary and combine with dictionary of returned values to prevent errors/returning None

    top_ndvi_test = ee.Dictionary({
        'top95': 0, 'top99': 0, 'top995': 0, 'top100': 0})
    top_ndvi_result = ee.Dictionary({
        'top95': top_top_ndvi95, 'top99': top_top_ndvi99, 'top995': top_top_ndvi995, 'top100': top_top_ndvi100})

    top_ndvi = top_ndvi_result.combine(top_ndvi_test, False)

    top_top_ndvi95 = ee.Image.constant(top_ndvi.get('top95'))
    top_top_ndvi99 = ee.Image.constant(top_ndvi.get('top99'))
    top_top_ndvi995 = ee.Image.constant(top_ndvi.get('top995'))
    top_top_ndvi100 = ee.Image.constant(top_ndvi.get('top100'))

    ndvi95 = ee.Number(top_ndvi.get('top95'))
    ndvi99 = ee.Number(top_ndvi.get('top99'))
    ndvi995 = ee.Number(top_ndvi.get('top995'))
    ndvi100 = ee.Number(top_ndvi.get('top100'))

    ndvi_list = ee.List([ndvi95, ndvi99, ndvi995, ndvi100])

    ndvi95_99_diff = top_top_ndvi99.subtract(top_top_ndvi95).abs()

    # Expand the ndvi intervals when saturated NDVI,
    # Subtract 0.15 to increase sampling range if 95% to 99 % difference is less than 0.05 NDVI
    # Subtract 0.20 to ensure difference if percentiles are equal and ensure unmasked pixels
    ndvi95 = top_top_ndvi95 \
        .where(ndvi95_99_diff.lt(0.05).And(top_top_ndvi95.gt(0.95)), top_top_ndvi100.subtract(0.20).clamp(0.80, 1)) \
        .where(ndvi95_99_diff.lt(0.05).And(top_top_ndvi95.gt(0.80)), top_top_ndvi99.subtract(0.15).clamp(0.80, 1))\
        .where(top_top_ndvi95.eq(top_top_ndvi99), top_top_ndvi99.subtract(0.20))

    # Reassign 99% to be 0.10 greater than 95 % if changed 95% to ensure sufficient difference
    ndvi99 = top_top_ndvi99 \
        .where(ndvi95_99_diff.lt(0.05).And(top_top_ndvi95.gt(0.95)), top_top_ndvi95.add(0.10).min(1.0))

    # Expand the ndvi intervals when very low NDVI
    ndvi95 = ndvi95 \
        .where(top_top_ndvi95.lt(0.50).And(top_ag_ndvi.lt(20)),
               top_top_ndvi99.min(0.95))

    top_top_ndvi_mask = ndvi.gte(ndvi95).And(ndvi.lte(top_top_ndvi100))

    return top_top_ndvi_mask, ndvi95, ndvi99, top_top_ndvi100, ndvi_list


def assign_cold_reducer_weights(self, top_top_ndvi95, landuse, slope_rating):
    """
    :param top_top_ndvi95: Top 95 % NDVI (May be for Ag or nonAg and adjusted from original value for some images)
    :param landuse: self.land_use_mode
    :param slope_rating: slope rating from preset ratings
    :return: temp_weight: Image added as band for weighting the ideal temperature percentile,
             edge_rating_cold: Image for multiplying into the cold pixel rating
    :rtype: ee.Image, ee.Image
    :authors: Peter ReVelle
    """

    edge = self.edge_stdev
    max = ee.Image.constant(1.001)  # Add 0.001 so don't get divide by zero errors resulting in none

    # Limit where edge rating starts to decrease as a function of the 95 % percentile of NDVI
    edge_lim = top_top_ndvi95.multiply(0.15)

    edge_rating_cold = rational_function(edge, max) \
        .multiply(edge_lim) \
        .clamp(0.01, 1.0)

    edge_rating = edge_rating_cold.where(edge_rating_cold.lt(0.5), 0.1)

    edge_rating = edge_rating.multiply(slope_rating)

    coldLandUseRating = landuse.remap(
        [11, 12, 21, 22, 23, 24, 31, 32, 41, 42, 43,
         51, 52, 71, 72, 73, 74, 81, 82, 90, 94, 95],
        [1, 1, 200, 100, 50, 20, 10, 10, 2000, 2000, 2000,
         150, 150, 200, 700, 300, 300, 10000, 10000, 1000, 200, 1000]
    ) \
        .double() \
        .multiply(0.001) \
        .select([0], ['cold_land_use_rating'])

    # Assign weights for weighted reducers for temperature estimate and block counts
    edge_rating = edge_rating.multiply(coldLandUseRating)
    temp_weight = edge_rating

    return temp_weight, edge_rating_cold


def count_filter_min_cold_blocks(self, img, mesh, top_ag_ndvi_num):
    """
    :param img: NDVI Image for the pixel selection that has included all the previous masks
    :param mesh: 16 x 16 grid
    :param top_ag_ndvi_num: Count of Ag pixels > 0.5 NDVI (ee.Number)
    :return: blocks_with_min_pixels: Filtered blocks from mesh contained min number of pixels after applying masks
             tot_count: Total number of pixels contained in blocks_with_min_pixels
    :rtype: ee.FeatureCollection, ee.Number

    :authors: Peter ReVelle
    """

    # Calculate count in top ag ndvi interval for each block
    pixel_counts = img.reduceRegions(mesh,
        ee.Reducer.count(),
        scale=self.scale)

    # Eliminate blocks that do not contain pixels defined by the NDVI, landuse and other masks
    pixel_counts = pixel_counts.filterMetadata('count', 'not_equals', None)

    total_count = ee.Number(pixel_counts.aggregate_mean('count'))
    # Assign relative minimum for filtering blocks to 10 % of max found in one block
    min_count = total_count.divide(4).ceil()

    # Use check to prevent filtering for blocks with min pixels if already filtered initially when Ag pixels found
    # Removed for now since filtering within narrow ndvi range
    # ag_blocks_check = top_ag_ndvi_num.lt(20)
    # one = ee.Number(1)
    # min_count = min_count.multiply(ag_blocks_check).add(one.subtract(ag_blocks_check).multiply(one))

    # TODO: adjust '100' value based on possible pixels in block depending on grid size (e.g. 8 x 8)
    # Filter blocks with greater than relative (min count) or absolute limits (100) to include in blocks
    blocks_with_min_pixels = pixel_counts.filter(
        ee.Filter.Or(
            ee.Filter.gte(
            'count',
            min_count),
        ee.Filter.gte(
            'count',
            100)
        )
    )

    tot_count = ee.Number(blocks_with_min_pixels.aggregate_sum('count'))

    return blocks_with_min_pixels, tot_count


def weight_ideal_cold_temps(ideal_temps):
    """
    :param ideal_temps: Collection of temperature percentiles for each selected block
    :return: Collection of weighted temperatures for each block
    :rtype: ee.FeatureCollection
    :authors: Peter ReVelle
    """
    tot_count = ee.Number(ideal_temps.aggregate_sum('count'))

    def set_cold_temp_weights(block):
        # Calculates the weight for each block based on the total number of pixels across all selected blocks
        # Weights each ts_dem percentile for each block based on the weight for the block

        block_count = ee.Number(block.get('count'))
        weight = ee.Number(block_count.divide(tot_count))

        block_p5 = ee.Number(block.get('p5'))
        block_p10 = ee.Number(block.get('p10'))

        weighted_p5 = block_p5.multiply(weight)
        weighted_p10 = block_p10.multiply(weight)

        props = {'weighted_p5': weighted_p5,
                 'weighted_p10': weighted_p10,
                 'weight': weight,
                 }
        feat = ee.Feature(block.geometry(), props)

        return feat

    weighted_temps = ideal_temps.map(set_cold_temp_weights)

    return weighted_temps


def create_aoi_around_top_cold_block(ideal_temps, most_pixels_feat):
    # TODO: Currently not used, delete?
    # Finds the block in the ideal temps fc that is the block with the most pixels
    # Joins surrounding blocks within 15 km and returns the aggregate p10, p20 values and intersected blocks

    # TODO: use a join instead of a map / containedIn check?
    def set_containing_block(block):
        check_contained = most_pixels_feat.containedIn(block.geometry())

        props = {'contained': check_contained,
                 }

        return block.set(props)

    set_blocks = ee.FeatureCollection(ideal_temps.map(set_containing_block))

    containing_block = set_blocks.filter(
        ee.Filter.eq(
            'contained',
            True
        )
    )

    containing_block = ee.Feature(containing_block.first())

    distFilter = ee.Filter.withinDistance(
        15000,
        leftField='.geo',
        rightField='.geo')

    distSaveAll = ee.Join.saveAll(
        matchesKey='blocks')

    # Join the most pixels with surrounding selected blocks
    spatialJoined = distSaveAll.apply(containing_block, ideal_temps, distFilter)

    intersected = ee.FeatureCollection(ee.List(spatialJoined.first().get('blocks')))
    intersected_aoi = intersected

    cold_aoi_p20 = ee.Number(intersected.aggregate_mean('p20'))
    cold_aoi_p10 = ee.Number(intersected.aggregate_mean('p10'))

    return cold_aoi_p20, cold_aoi_p10, intersected_aoi


def calc_new_cold_alb_target(
        spatially_lapsed, albedo, albedo_targ_est, alfalfa_albedo, top_ag_ndvi, min_pix_thresh, top_top_ndvi95, top_top_ndvi99):
    """
    :param spatially_lapsed: Boolean image for if spatially delapsed was applied to the surface temperature
    :param albedo: Albedo image
    :param albedo_targ_est: Estimated target albedo from population of top coldest NDVI pixels
    :param alfalfa_albedo: Albedo calcualted for alfalfa
    :param top_ag_ndvi: Count of number of Ag pixels > 0.5 NDVI (Image)
    :param min_pix_thresh: Minimum number of pixels / cutoff for pixel selection to select from Ag population
    :param top_top_ndvi95: Top 95 % NDVI (May be for Ag or nonAg and adjusted from original value for some images)
    :param top_top_ndvi99: Top 99 % NDVI (May be for Ag or nonAg and adjusted from original value for some images)
    :return: rating calculated from raster Albedo values
    :rtype: ee.Image
    :authors: Peter ReVelle
    """

    # Assign a fallback value in case since reducer can return none
    # This can occur when too few pixels sometimes in masked range for blocks to differentiate percentile values
    albedo_test = ee.Dictionary({'mean': 0.20})
    albedo_targ_result = ee.Feature(None, albedo_targ_est).toDictionary()

    albedo_est = albedo_targ_result.combine(albedo_test, False)
    albedo_est = ee.Number(albedo_est.get('mean'))
    albedo_est = ee.Image.constant(albedo_est)
    albedo_diff = alfalfa_albedo.subtract(albedo_est).abs()

    # Adjust albedo target based on the difference between the mean albedo found in the intersected aoi and ideal target
    albedo_targ = albedo_est\
        .where(albedo_diff.lt(0.02),
               alfalfa_albedo)\
        .where(albedo_diff.lt(0.04).And(albedo_diff.gte(0.02)),
               alfalfa_albedo.add(albedo_est).divide(2.0))\
        .where(top_top_ndvi95.lt(0.80).And(top_top_ndvi99.gt(0.80)).And(top_ag_ndvi.gte(min_pix_thresh)),
               alfalfa_albedo)\
        .where(albedo_diff.lt(0.08).And(albedo_diff.gte(0.04)).And(top_ag_ndvi.gte(min_pix_thresh)),
               alfalfa_albedo.add(albedo_est).divide(2.0))

    # Clamp the albedo target with min and max limits for Ag and non Ag landcovers
    albedo_targ = albedo_targ\
        .where(top_ag_ndvi.gte(min_pix_thresh),
               albedo_targ.clamp(0.15, 0.30))\
        .where(top_ag_ndvi.lt(min_pix_thresh),
               albedo_targ.clamp(0.10, 0.30))

    # Adjust the plateau width of the albedo function based on the ndvi range and landcover
    multiple = ee.Image.constant(0.01)
    multiple = multiple\
        .where(top_ag_ndvi.lt(min_pix_thresh),
               0.025)

    coldAlbedo = rational_function(albedo.clamp(0.001, 1), albedo_targ) \
        .multiply(multiple) \
        .clamp(0, 1.0) \
        .select([0], ['cold_albedo'])

    return coldAlbedo


def calc_new_cold_ndvi_target(self, top_top_ndvi95, top_top_ndvi99, top_top_ndvi100):
    """
    :param self:
    :param top_top_ndvi95: Top 95 % NDVI (May be for Ag or nonAg and adjusted from original value for some images)
    :param top_top_ndvi99: Top 99 % NDVI (May be for Ag or nonAg and adjusted from original value for some images)
    :param top_top_ndvi100: Top 100 % NDVI (May be for Ag or nonAg and adjusted from original value for some images)
    :return: rating calculated from raster NDVI values
    :rtype: ee.Image
    :authors: Peter ReVelle
    """
    ndvi = self.ndvi

    # Adjust ndvi target based on top ndvi percentiles to fall in the middle of the assigned ranges for the top ndvi mask
    new_ndvi = top_top_ndvi95.add(top_top_ndvi100).divide(2.0)

    # Increase ndvi target to 99 % if it contains full cover when the 95% does not
    # Increase ndvi target to be full cover if full cover available when the 99% does not
    new_ndvi = new_ndvi\
        .where(top_top_ndvi95.lt(0.80).And(top_top_ndvi99.gt(0.80)),
               top_top_ndvi99.add(top_top_ndvi100).divide(2.0))\
        .where(top_top_ndvi99.lt(0.80).And(top_top_ndvi100.gt(0.80)),
               top_top_ndvi99.add(top_top_ndvi100).divide(2.0).subtract(0.05)
               .clamp(0.85, 1))

    # Adjust the plateau of the rational function for the cold ndvi target depending on the ndvi percentiles
    ndvi_threshold = ee.Image.constant(0.10)
    ndvi_threshold = ndvi_threshold.where(top_top_ndvi100.lt(0.80), 0.05)

    # Calculate new coldNdvi rating function based on dynamically adjusted target, threshold values
    coldNdvirating = rational_function(ndvi.clamp(0.001, 1), new_ndvi) \
        .multiply(ndvi_threshold) \
        .clamp(0, 1) \
        .select([0], ['cold_ndvi'])

    return coldNdvirating


def get_ideal_cold_temperature(
        self,
        selection_obj,
        spatially_lapsed,
        min_pix_thresh,
        mesh,
        landuse,
        slope_rating,
        surface_temperature_dem,
        top_ag_ndvi,
        top_ndvi_ag_num,
        top_cold_ndvi):
    """

    :param selection_obj: pixel selection class object
    :param spatially_lapsed: Boolean image for if spatially delapsed was applied to the surface temperature
    :param min_pix_thresh: Minimum number of pixels / cutoff for pixel selection to select from Ag population
    :param mesh: 16 x 16 grid
    :param landuse: self.land_use_mode
    :param slope_rating: slope rating from preset ratings
    :param surface_temperature_dem: surface temperature with elevation and spatial delapsing (if spatially_lapsed)
    :param top_ag_ndvi: Count of number of Ag pixels > 0.5 NDVI (Image)
    :param top_ndvi_ag_num: Count of number of Ag pixels > 0.5 NDVI (Number)
    :param top_cold_ndvi: Dictionary containing computed NDVI percentiles for cold pixel selection
    :return:
    :authors: Peter ReVelle
    """
    rating = ee.Image.constant(1)
    ndvi = self.ndvi
    albedo = self.albedo
    cloud_mask = self.cloud_mask
    cloud_mask = cloud_mask.eq(0)
    slope = self._slope
    slope_mask = slope.lt(5)
    cloud_mask = cloud_mask

    alfalfa_albedo = selection_obj.alfalfa_albedo

    # Switch between masking for Ag (81, 82 NLCD) if >= min number (min_pix_thresh) of Ag pixels in higher NDVI ranges
    landcheck = selection_obj.landcheck_cold

    # Calculate ndvi mask from ndvi percentiles
    top_top_ndvi_mask, top_top_ndvi95, top_top_ndvi99, top_top_ndvi100, ndvi_list = set_cold_ndvi_mask_ranges(ndvi, top_cold_ndvi, top_ag_ndvi)

    # Calculate the edge rating for the cold pixel and the weight used for calculating the temperature percentile
    cold_temp_weight, edge_rating_cold = assign_cold_reducer_weights(self, top_top_ndvi95, landuse, slope_rating)

    # Minimum temp mask to help avoid clouds / snow in image
    min_temp_mask = self.surface_temperature.gt(275)

    image_to_count = ndvi.updateMask(top_top_ndvi_mask)
    image_to_count = image_to_count\
        .updateMask(landcheck).\
        updateMask(cloud_mask).\
        updateMask(slope_mask).\
        updateMask(min_temp_mask)

    # Counts blocks with pixels in ndvi ranges and filters blocks from fc using minimum threshold
    selected_blocks, tot_count = count_filter_min_cold_blocks(self, image_to_count, mesh, top_ndvi_ag_num)

    tot_count = ee.Image.constant(tot_count)

    # Open up masks to all pixels including clouds if no pixels available to prevent errors
    top_top_ndvi_mask = top_top_ndvi_mask.where(tot_count.eq(0), 1)
    landcheck = landcheck.where(tot_count.eq(0), 1)
    cloud_mask = cloud_mask.where(tot_count.eq(0), 1)
    slope_mask = slope_mask.where(tot_count.eq(0), 1)
    min_temp_mask = min_temp_mask.where(tot_count.eq(0), 1)

    edge_rating_cold = edge_rating_cold.where(tot_count.eq(0), 1)
    cold_temp_weight = cold_temp_weight.where(tot_count.eq(0), 1)

    # Mask ts_dem using the ndvi and landcover mask and use the cold_temp_weight to weight the reducer for each block
    temp = surface_temperature_dem
    temp = temp.updateMask(top_top_ndvi_mask)\
        .updateMask(landcheck)\
        .updateMask(min_temp_mask)\
        .updateMask(cloud_mask)\
        .updateMask(slope_mask)\
        .addBands(cold_temp_weight)

    # Calculate the weighted percentiles of ts_dem for each block (using selected blocks features that include counts)
    ideal_temps = temp.reduceRegions(selected_blocks,
        ee.Reducer.percentile([5, 10, 20]).splitWeights(),
        scale=self.scale
    )

    ideal_temps = ideal_temps.filterMetadata('p10', 'not_equals', None)

    block_counts = ee.Number(ideal_temps.aggregate_count('p10'))
    pre_agg20 = ee.Number(ideal_temps.aggregate_mean('p20'))

    ndvi95 = ee.Number(ndvi_list.get(0))
    ndvi99 = ee.Number(ndvi_list.get(1))

    percent_check = ndvi95.gt(0.80).Or(ndvi99.gte(0.90))
    # Switch to further filter blocks if sufficient number of blocks. Multiplying by value of 1000 is arbitrary but
    # sufficiently high to keep all blocks when filtering if block_counts_check is false
    one = ee.Number(1)
    block_counts_check = block_counts.gt(1).And(percent_check)
    pre_agg20 = pre_agg20.multiply(block_counts_check).add(one.subtract(block_counts_check).multiply(1000))

    # Conditionally filter initial set of blocks to narrow ndvi range to contain only colder than the average of the 20%
    #  of ts_dem of blocks. This helps keep ndvi and temperature differences to more likely contain the colder higher
    # ndvi range, otherwise percentiles may not be consistent
    ideal_temps = ideal_temps \
        .filter(
            ee.Filter.lte(
                'p20',
                pre_agg20)
        )

    cold_aoi_p20 = ee.Number(ideal_temps.aggregate_mean('p20'))
    cold_aoi_p10 = ee.Number(ideal_temps.aggregate_mean('p10'))

    # Set cold_p10_stdev fallback value to prevent errors
    cold_p10_stdev = ee.Number(ideal_temps.aggregate_total_sd('p10'))
    cold_p10_stdev = ee.Dictionary({'p10_stdev': cold_p10_stdev})

    cold_p10_stdev_test = ee.Dictionary({'p10_stdev': 1})
    cold_p10_stdev_result = ee.Feature(None, cold_p10_stdev).toDictionary()

    cold_p10_stdev = cold_p10_stdev_result.combine(cold_p10_stdev_test, False)
    cold_p10_stdev = ee.Number(cold_p10_stdev.get('p10_stdev'))

    weighted_temps = weight_ideal_cold_temps(ideal_temps)

    # Calculates the weighted aggregates of each percentile
    aggregate_p5 = ee.Image.constant(ee.Number(weighted_temps.aggregate_sum('weighted_p5')))
    aggregate_p10 = ee.Image.constant(ee.Number(weighted_temps.aggregate_sum('weighted_p10')))

    top_95_99_diff = top_top_ndvi99.subtract(top_top_ndvi95)

    # Changes the ideal temp ts_dem percentile based on the ndvi statistics and landcover mask
    ideal_temp = aggregate_p10 \
        .where(top_95_99_diff.gt(0.10).Or(top_ag_ndvi.lte(min_pix_thresh)),
               aggregate_p5)

    ideal_cold_temp = ideal_temp

    # Use aggregate p20 from filtered blocks as the upper limit to mask temperature for estimating a target albedo
    min_temp_alb_mask = surface_temperature_dem.lte(cold_aoi_p20)
    min_temp_alb_mask = min_temp_alb_mask\
        .where(top_95_99_diff.gt(0.10).Or(top_ag_ndvi.lte(min_pix_thresh)),
               cold_aoi_p10)

    # Mask albedo using temp, landcheck, and ndvi and using the cold_temp_weight to weight the reducer
    albedo_cold = albedo.updateMask(min_temp_mask)\
        .updateMask(min_temp_alb_mask)\
        .updateMask(landcheck)\
        .updateMask(top_top_ndvi_mask)\
        .updateMask(cloud_mask)\
        .updateMask(slope_mask).\
        addBands(cold_temp_weight)

    # Calculate mean albedo in filtered cold blocks
    albedo_targ = albedo_cold.reduceRegion(
        ee.Reducer.mean().splitWeights(),
        ideal_temps.geometry(),
        self.scale,
        maxPixels=350386450
    )

    # Determine updated cold albedo and ndvi target and rational function rating
    coldAlbedo_rating = calc_new_cold_alb_target(
        spatially_lapsed, albedo, albedo_targ, alfalfa_albedo, top_ag_ndvi, min_pix_thresh, top_top_ndvi95, top_top_ndvi99)
    coldNdvi_rating = calc_new_cold_ndvi_target(self, top_top_ndvi95, top_top_ndvi99, top_top_ndvi100)

    # Calculate cold rating using updated targets
    rating = rating.multiply(coldNdvi_rating)
    rating = rating.multiply(coldAlbedo_rating)
    rating = rating.multiply(edge_rating_cold)
    rating = rating.multiply(slope_rating)

    # Update rating to use Ag only or Ag and nonAg depending on what's found in the image
    rating = rating.updateMask(landcheck)
    # Update rating mask of ndvi ranges based on top ndvi percentiles
    rating = rating.updateMask(top_top_ndvi_mask)
    rating = rating.updateMask(slope_mask)
    rating = rating.updateMask(cloud_mask)

    return ideal_cold_temp, rating, ideal_temps, coldNdvi_rating, cold_p10_stdev


def set_hot_ndvi_mask_ranges(self, bot_ndvi, bot_ag_ndvi, min_pix_thresh):
    """
    :param bot_ndvi: Dictionary containing computed NDVI percentiles from population of hot pixel candidates
    :param bot_ag_ndvi: Count of Ag pixels < 0.5 NDVI (ee.Image)
    :param min_pix_thresh: Minimum number of pixels / cutoff for pixel selection to select from Ag population
    :return: bot_ndvi_mask: masked NDVI interval for pixel selection,
             bot_ndvi2: lowest 2 % NDVI estimate that may be adjusted for some scenes,
             bot_ndvi5: lowest 5 % NDVI estiamte that may be adjsuted for some scenes
    :rtype: ee.Image, ee.Image, ee.Image
    :authors: Peter ReVelle
    """
    ndvi = self.ndvi

    bot_ndvi1 = bot_ndvi.get('bot1')
    bot_ndvi2 = bot_ndvi.get('bot2')
    bot_ndvi5 = bot_ndvi.get('bot5')
    bot_ndvi10 = bot_ndvi.get('bot10')
    bot_ndvi25 = bot_ndvi.get('bot25')
    bot_ndvi50 = bot_ndvi.get('bot50')

    # Create fall back dictionary and combine with dictionary of returned values to prevent errors/returning None
    bot_ndvi_test = ee.Dictionary({
        'bot1': 0, 'bot2': 0, 'bot5': 0, 'bot10': 0,
        'bot25': 0, 'bot50': 0})
    bot_ndvi_result = ee.Dictionary({
        'bot1': bot_ndvi1, 'bot2': bot_ndvi2, 'bot5': bot_ndvi5, 'bot10': bot_ndvi10,
        'bot25': bot_ndvi25, 'bot50': bot_ndvi50})

    bot_ndvi = bot_ndvi_result.combine(bot_ndvi_test, False)

    bot_ndvi1 = ee.Image.constant(bot_ndvi.get('bot1'))
    bot_ndvi2 = ee.Image.constant(bot_ndvi.get('bot2'))
    bot_ndvi5 = ee.Image.constant(bot_ndvi.get('bot5'))
    bot_ndvi10 = ee.Image.constant(bot_ndvi.get('bot10'))
    bot_ndvi25 = ee.Image.constant(bot_ndvi.get('bot25'))
    bot_ndvi50 = ee.Image.constant(bot_ndvi.get('bot50'))

    low_max = ee.Image.constant(0.10)
    high_max = ee.Image.constant(0.40)
    bot_lim = ee.Image.constant(0)

    bot_ndvi2_org = bot_ndvi2
    bot_ndvi10_org = bot_ndvi10

    # Adjust bottom 10 % of NDVI to lower percentile value for scenes that have very high ndvi
    # Adjust bottom 10 % of NDVI to upper percentile value for scenes that have very low ndvi
    bot_ndvi10_new = bot_ndvi10 \
        .where(bot_ndvi10.gt(0.40).And(bot_ag_ndvi.lt(min_pix_thresh)), bot_ndvi5) \
        .where(bot_ndvi5.gt(0.40).And(bot_ag_ndvi.lt(min_pix_thresh)), bot_ndvi1.max(low_max))\
        .where(bot_ndvi10.lt(0.20).And(bot_ag_ndvi.lt(min_pix_thresh)), bot_ndvi25)\
        .where(bot_ndvi25.lt(0.20).And(bot_ag_ndvi.lt(min_pix_thresh)), bot_ndvi50.min(high_max))

    bot_10_ndvi_diff = bot_ndvi10_new.subtract(bot_ndvi2)

    # Keep maximum of 0.05 NDVI between bottom 0 and 10 % subtracting from 10 %
    # If ndvi is very high (bot_ndvi5 > 0.40) and changed bot_ndvi10_new to bot_ndvi1, subtract 0.10 to increase interval
    bot_ndvi2 = bot_ndvi2\
        .where(bot_10_ndvi_diff.gte(0.10).And(bot_ndvi10.gt(0.23)), bot_ndvi10_new.subtract(0.10))\
        .where(bot_ndvi10_new.lte(bot_ndvi2), bot_ndvi10_new.subtract(0.10).max(bot_lim)) \
        .where(bot_10_ndvi_diff.gte(0.10), bot_ndvi10_new.subtract(0.10).max(bot_lim))

    # Set bottom 10 % ndvi to include up to limit for bare cover when it's less than 0.23 (at surface NDVI)
    # Difference between 0.20 TOA NDVI and surface NDVI from Roy et al. 2014
    bot_ndvi10_new = bot_ndvi10_new.where(bot_ndvi10_new.lt(0.23), 0.23)

    # if adjust top 10 % or bottom 2 %, reset 5 % to be in middle of two new values
    bot_ndvi5 = bot_ndvi5\
        .where(bot_ndvi2.neq(bot_ndvi2_org).Or(bot_ndvi10_new.neq(bot_ndvi10_org)),
               bot_ndvi2.add(bot_ndvi10_new).divide(2.0))

    # Safety check: Set in case reducer returned no differentiation between ndvi to open interval to prevent errors
    bot_ndvi10_new = bot_ndvi10_new.where(bot_10_ndvi_diff.eq(0).Or(bot_ndvi2.gt(bot_ndvi10_new)), 1)

    bot_ndvi_mask = ndvi.lte(bot_ndvi10_new).And(ndvi.gte(bot_ndvi2))

    return bot_ndvi_mask, bot_ndvi2, bot_ndvi5


def assign_hot_reducer_weights(self, landuse, bot_ag_ndvi, bot_ndvi5, slope_rating):
    """
    Returns an edge rating and a weight image for weighting temperature
    percentile reductions.

    Combines weights from edge, organic matter, slope and land use.
    The organic matter weight is toggled off if bot_ag_ndvi >= 20.
    bot_ag_ndvi is the pixel count of low NDVI, unclouded ag pixels.

    :param landuse: self.land_use_mode
    :param bot_ag_ndvi: Count of Ag pixels < 0.5 NDVI (ee.Image)
    :param bot_ndvi5: bottom 5 % NDVI estimated from hot pixel selection population
    :param slope_rating: slope rating from preset ratings
    :return: temp_weight: Image added as band for weighting the ideal temperature percentile,
             edge_rating_hot: Image for multiplying into the hot pixel rating
    :rtype: ee.Image, ee.Image
    :authors: Peter ReVelle
    """

    edge = self.edge_stdev
    # edge = edge.updateMask(temperature_mask)
    max = ee.Image.constant(1.001)  #Add 0.001 so don't get divide by zero errors resulting in none
    # edge_multiple = ee.Number

    # Set edge limit (plateau range) as 15 % of target (5 % ndvi) value
    edge_lim = bot_ndvi5.multiply(0.15)

    edge_rating_hot = rational_function(edge, max) \
        .multiply(edge_lim) \
        .clamp(0.01, 1.0)

    edge_weight = edge_rating_hot

    edge_weight = edge_weight.where(edge_rating_hot.lt(0.8), 0.1)

    # Percent residue image
    percent_residue = self.surface_reflectance.select('swir1').multiply(788.4) \
        .subtract(self.surface_reflectance.select('swir2').multiply(711.5)) \
        .subtract(ee.Image.constant(39.16)) \
        .clamp(0.0, 100.0)

    om_rating = ee.Image.constant(325) \
        .divide(percent_residue.pow(2).add(ee.Number(100.0))) \
        .clamp(0.01, 1) \
        .select([0], ['om_rating'])

    # Reduce om_rating_weight to increase division once om_rating_weight is significantly far from limit
    om_rating_weight = om_rating.where(om_rating.lt(0.5), 0.05)

    # ag check for using organic matter weight
    ag_check = bot_ag_ndvi.gte(20)
    om_toggle = ag_check

    om_rating_weight = om_rating_weight.multiply(om_toggle)

    hotLandUseRating = landuse.remap(
        [0, 11, 12, 21, 22, 23, 24, 31, 32, 41, 42, 43,
         51, 52, 71, 72, 73, 74, 81, 82, 90, 94, 95],
        [1, 1, 1, 200, 100, 50, 20, 10, 10, 200, 250, 250,
         1500, 4000, 5000, 5000, 300, 300, 10000, 10000, 200, 200, 200]
         )\
        .double()\
        .multiply(1)\
        .select([0], ['hot_land_use_rating'])

    # Multiple ratings into final rating for weighting temperature percentile
    om_slope_rating = om_rating_weight.multiply(10.0).add(slope_rating)
    om_slope_rating = om_slope_rating.max(0.1)

    temp_weight = edge_weight.add(om_slope_rating).multiply(hotLandUseRating)

    return temp_weight, edge_rating_hot


def count_filter_min_hot_blocks(self, img, mesh, bot_ag_num):
    """
    Used to determine pixel counts of an image
    masked for clouds, landcheck (total pixels > min_pix_threshold) and the NDVI mask
    (NDVI masked to be within a certain range) within each mesh block.
    The mesh is then filtered for blocks with more pixels than 1/4 of the mean block count
    or more than 100.

    :param img: NDVI Image for the pixel selection that has included all the previous masks
    :param mesh: 16 x 16 grid
    :return: blocks_with_min_pixels: Filtered blocks from mesh contained min number of pixels after applying masks
             tot_count: Total number of pixels contained in blocks_with_min_pixels
    :rtype: ee.FeatureCollection, ee.Number
    :authors: Peter ReVelle
    """
    count_mean = ee.Reducer.count().setOutputs(['count'])

    # Count pixels in each block
    pixel_counts = img.\
        reduceRegions(mesh,
                      count_mean,
                      self.scale)

    # Eliminate blocks that do not contain pixels defined by the NDVI, landuse and other masks
    pixel_counts = pixel_counts.filterMetadata('count', 'not_equals', None)

    min_count = ee.Number(pixel_counts.aggregate_mean('count')).divide(4).floor()

    # Use check to prevent filtering for blocks with min pixels if already filtered initially when Ag pixels found
    # Removed for now since filtering within narrow ndvi range
    # ag_blocks_check = bot_ag_num.lt(20)
    # one = ee.Number(1)
    # min_count = min_count.multiply(ag_blocks_check).add(one.subtract(ag_blocks_check).multiply(one))

    # Filter blocks with less than absolute (100) and relative pixel counts (total_count)
    blocks_with_min_pixels = pixel_counts \
        .filter(ee.Filter.Or(
        ee.Filter.gte(
            'count',
            min_count),
        ee.Filter.gte(
            'count',
            100)
        )
    )

    tot_count = ee.Number(blocks_with_min_pixels.aggregate_sum('count'))

    return blocks_with_min_pixels, tot_count


def weight_ideal_hot_temps(ideal_temps):
    """
    :param ideal_temps: blocks with estimated temperature percentiles for the hot pixel
    :return: blocks with temperatures weighted by counts across all blocks
    :rtype: ee.FeatureCollection
    :authors: Peter ReVelle
    """
    tot_count = ee.Number(ideal_temps.aggregate_sum('count'))

    def set_hot_temp_weights(block):
        # Calculates the weight for each block based on the total number of pixels across all selected blocks
        # Weights each ts_dem percentile for each block based on the weight for the block

        block_count = ee.Number(block.get('count'))
        weight = ee.Number(block_count.divide(tot_count))

        block_p85 = ee.Number(block.get('p85'))
        block_p90 = ee.Number(block.get('p90'))
        block_p95 = ee.Number(block.get('p95'))
        block_p99 = ee.Number(block.get('p99'))

        weighted_p85 = block_p85.multiply(weight)
        weighted_p90 = block_p90.multiply(weight)
        weighted_p95 = block_p95.multiply(weight)
        weighted_p99 = block_p99.multiply(weight)

        props = {'weighted_p85': weighted_p85,
                 'weighted_p90': weighted_p90,
                 'weighted_p95': weighted_p95,
                 'weighted_p99': weighted_p99,
                 'weight': weight,
                 }
        feat = ee.Feature(block.geometry(), props)

        return feat

    weighted_temps = ideal_temps.map(set_hot_temp_weights)

    return weighted_temps


def calc_new_hot_alb_target(self, weighted_temps, region_temps, min_cover_thresh,
                            hot_albedo,  bot_ndvi2, selected_blocks, spatially_lapsed, suff_hot_ag_pix):
    """
    :param weighted_temps: blocks with temperatures weighted by counts across all blocks
    :param region_temps: ideal hot pixel temperature percentiles calculated using reduceRegion
    :param min_cover_thresh: threshold for change from bare cover to covered with min vegeation
    :param hot_albedo: albedo with masked applied for hot pixel selection
    :param bot_ndvi2: bottom 2 % estimate of NDVI for hot pixel land covers
    :param selected_blocks: blocks selected to use to select from for the hot pixel selection
    :param spatially_lapsed: boolean, true if spatially delapsing was applied to ts_dem
    :param suff_hot_ag_pix: boolean, true if sufficient number of Ag pixels in lower NDVI range
    :return: albedo rating for hot pixel
    :authors: Peter ReVelle
    """
    albedo = self.albedo
    surface_temperature_dem = self.ts_dem_latlon

    region_hot_85temp = ee.Image.constant(region_temps.get('p85'))
    region_hot_90temp = ee.Image.constant(region_temps.get('p90'))
    region_hot_95temp = ee.Image.constant(region_temps.get('p95'))
    region_hot_99temp = ee.Image.constant(region_temps.get('p99'))

    # Set lower, upper temp ranges to mask for albedo estimate
    reg_lower_albedo = region_hot_85temp.where(bot_ndvi2.gt(min_cover_thresh), region_hot_90temp)
    reg_upper_albedo = region_hot_95temp.where(bot_ndvi2.gt(min_cover_thresh), region_hot_99temp)

    ideal_hot_85temp = ee.Image.constant(ee.Number(weighted_temps.aggregate_sum('weighted_p85')))
    ideal_hot_90temp = ee.Image.constant(ee.Number(weighted_temps.aggregate_sum('weighted_p90')))
    ideal_hot_95temp = ee.Image.constant(ee.Number(weighted_temps.aggregate_sum('weighted_p95')))
    ideal_hot_99temp = ee.Image.constant(ee.Number(weighted_temps.aggregate_sum('weighted_p99')))

    # Set lower, upper temp ranges to mask for albedo estimate
    weighted_lower_albedo = ideal_hot_85temp.where(bot_ndvi2.gt(min_cover_thresh), ideal_hot_90temp)
    weighted_upper_albedo = ideal_hot_95temp.where(bot_ndvi2.gt(min_cover_thresh), ideal_hot_99temp)

    albedo_hot_lower = ee.Image.constant(0)
    albedo_hot_lower = albedo_hot_lower\
        .where(spatially_lapsed.eq(1), reg_lower_albedo) \
        .where(spatially_lapsed.eq(0), weighted_lower_albedo)

    albedo_hot_upper = ee.Image.constant(0)
    albedo_hot_upper = albedo_hot_upper\
        .where(spatially_lapsed.eq(1), reg_upper_albedo) \
        .where(spatially_lapsed.eq(0), weighted_upper_albedo)

    upper_low_diff = albedo_hot_lower.subtract(albedo_hot_upper)

    # To prevent ideal_albedo returning None if ts_dem interval is too narrow to help ensure range has unmasked pixels
    albedo_hot_lower = albedo_hot_lower.where(upper_low_diff.lt(0.5), albedo_hot_upper.subtract(2))
    albedo_temp_mask = surface_temperature_dem.gt(albedo_hot_lower).And(surface_temperature_dem.lt(albedo_hot_upper))

    # Mask using +- 5 % of target temperature and calculate mean albedo for same top blocks
    hot_albedo = hot_albedo.updateMask(albedo_temp_mask)

    targ_albedo = hot_albedo.reduceRegion(
        ee.Reducer.mean(),
        selected_blocks.geometry(),
        self.scale,
        maxPixels=150000000
    )

    # Set fallback value to prevent returning none.
    #  e.g. if number of pixels reduced is low and percentile values returned are equal
    albedo_test = ee.Dictionary({'albedo': 0.20})
    targ_albedo_result = ee.Feature(None, targ_albedo).toDictionary()

    targ_albedo = targ_albedo_result.combine(albedo_test, False)
    targ_albedo = ee.Number(targ_albedo.get('albedo'))

    targ_albedo = ee.Image.constant(targ_albedo)

    # Set ideal agricultural albedo average around 0.20
    twenty = ee.Image.constant(0.20)
    ideal_diff = twenty.subtract(targ_albedo).abs()

    # Adjust plateau for albedo rational function depending on difference from ideal agricultural albedo
    multiple = ee.Image.constant(0.025)
    multiple = multiple.\
        where(spatially_lapsed.eq(1).And(suff_hot_ag_pix.eq(1)), 0.015)\
        .where(spatially_lapsed.eq(0).And(suff_hot_ag_pix.eq(0)), 0.05)

    # Adjust target albedo depending on difference from ideal agricultural albedo and land mask (number of ag pixels)
    # Use default value and do not use estimated albedo if spatially delapsed and sufficient num of viable hot Ag pixels
    twenty = twenty\
        .where(ideal_diff.gte(0.04).And(spatially_lapsed.eq(0)).Or(suff_hot_ag_pix.eq(0)),
               targ_albedo.add(twenty).divide(2)) \
        .where(ideal_diff.lt(0.04).And(spatially_lapsed.eq(1)).And(suff_hot_ag_pix.eq(1)),
               targ_albedo) \
        .where(ideal_diff.lt(0.10).And(spatially_lapsed.eq(1)).And(suff_hot_ag_pix.eq(1)),
               targ_albedo.add(twenty).divide(2))

    hotAlbedo = rational_function(albedo.clamp(0.001, 1), twenty) \
        .multiply(multiple) \
        .clamp(0, 1.0) \
        .select([0], ['hot_albedo'])

    return hotAlbedo


def get_ideal_hot_temperature(
        self,
        selection_obj,
        spatially_lapsed,
        min_pix_thresh,
        mesh,
        landuse,
        slope_rating,
        surface_temperature_dem,
        bot_ag_ndvi,
        bot_ag_num,
        bot_hot_ndvi):
    """
    :param selection_obj: pixel selection class object
    :param spatially_lapsed: Boolean image for if spatially delapsed was applied to the surface temperature
    :param min_pix_thresh: Minimum number of pixels / cutoff for pixel selection to select from Ag population
    :param mesh: 16 x 16 grid
    :param landuse: self.land_use_mode
    :param slope_rating: slope rating from preset ratings
    :param surface_temperature_dem: surface temperature with elevation and spatial delapsing (if spatially_lapsed)
    :param bot_ag_ndvi: Count of number of Ag pixels < 0.5 NDVI (Image)
    :param bot_ag_num: Count of number of Ag pixels < 0.5 NDVI (Number)
    :param bot_hot_ndvi: Dictionary containing computed NDVI percentiles for hot pixel selection
    :return: final_hot_temp: target hot pixel temperature,
             rating: base rating used to select for the hot pixel,
             ideal_temps: block areas containing pixels to select from for the hot pixel,
             hot_ndvi_tar: the hot NDVI target for selecting the hot pixel,
             hotNdvi: hot pixel NDVI rating
    :rtype: ee.Image, ee.Image, ee.FeatureCollection, ee.Image, ee.Image
    :authors: Peter ReVelle
    """
    rating = ee.Image.constant(1)

    ag_elev_diff = self.spatial_lapse_props.get('ag_elev_diff')
    ag_elev_diff = ee.Image.constant(ag_elev_diff)
    min_cover_thresh = ee.Number(0.30)

    ndvi = self.ndvi
    albedo = self.albedo
    slope = self._slope
    cloud_mask = self.cloud_mask
    cloud_mask = cloud_mask.eq(0)
    slope_mask = slope.lt(5)
    cloud_mask = cloud_mask

    # Switch between masking for Ag (81, 82 NLCD) if >= min number (min_pix_thresh) of Ag pixels  in lower NDVI ranges
    landcheck = selection_obj.landcheck_hot
    suff_hot_ag_pix = ee.Image.constant(selection_obj.has_sufficient_hot_ag_pix)

    # TODO: need to test further
    # Apply elev mask to limit sampled pixels to be up to 2 SD's below the mean elev and 1 SD above
    # ag_elev_range = elev\
    #     .where(bot_ag_ndvi.gte(min_pix_thresh),
    #            elev.gte(ag_mean_elev.subtract(ag_elev_diff)).And(elev.lte(ag_mean_elev.add(ag_elev_diff.multiply(0.5)))))

    # Calculate ndvi mask from ndvi percentiles
    bot_ndvi_mask, bot_ndvi2, bot_ndvi5 = set_hot_ndvi_mask_ranges(self, bot_hot_ndvi, bot_ag_ndvi, min_pix_thresh)

    # Calculate the edge rating for the hot pixel and the weight used for calculating the temperature percentile
    # TODO: the edge_temp_weight incorporates much more than just the edge into the weights
    hot_temp_weight, edge_rating_hot = assign_hot_reducer_weights(self, landuse, bot_ag_ndvi, bot_ndvi5, slope_rating)

    # Minimum temp mask to further help avoid clouds / snow in image
    min_temp_mask = self.surface_temperature.gt(275)

    image_to_count = ndvi.updateMask(bot_ndvi_mask)\
        .updateMask(landcheck)\
        .updateMask(cloud_mask)\
        .updateMask(slope_mask)\
        .updateMask(min_temp_mask)

    # Counts blocks with pixels in ndvi ranges and filters blocks from fc using minimum threshold
    selected_blocks, tot_count = count_filter_min_hot_blocks(self, image_to_count, mesh, bot_ag_num)

    # Open up masks to all pixels including clouds if no pixels available to prevent errors
    tot_count = ee.Image.constant(tot_count)

    bot_ndvi_mask = bot_ndvi_mask.where(tot_count.eq(0), 1)
    landcheck = landcheck.where(tot_count.eq(0), 1)
    cloud_mask = cloud_mask.where(tot_count.eq(0), 1)
    slope_mask = cloud_mask.where(tot_count.eq(0), 1)
    min_temp_mask = min_temp_mask.where(tot_count.eq(0), 1)

    edge_rating_hot = edge_rating_hot.where(tot_count.eq(0), 1)
    hot_temp_weight = hot_temp_weight.where(tot_count.eq(0), 1)

    temp = surface_temperature_dem
    temp = temp.addBands(hot_temp_weight)
    temp = temp.updateMask(bot_ndvi_mask)
    temp = temp.updateMask(landcheck)
    temp = temp.updateMask(cloud_mask)
    temp = temp.updateMask(slope_mask)
    temp = temp.updateMask(min_temp_mask)
    # temp = temp.updateMask(ag_elev_range) # disabled for now

    # Calculate the weighted percentiles of ts_dem for each block (using selected blocks features that include counts)
    ideal_temps = temp.reduceRegions(
        selected_blocks,
        ee.Reducer.percentile([85, 90, 95, 99]).splitWeights(),
        scale=self.scale)

    ideal_temps = ideal_temps.filterMetadata('p90', 'not_equals', None)

    pre_agg90 = ee.Number(ideal_temps.aggregate_mean('p90'))
    block_counts = ee.Number(ideal_temps.aggregate_count('p90'))

    # Percentile reducer over ts_dem masked for NDVI range, landcheck (ag if available)
    # and weighted by the temperature weight.  Region is filtered mesh area.
    region_temps = temp.reduceRegion(
        ee.Reducer.percentile([85, 90, 95, 99]).splitWeights(),
        selected_blocks.geometry(),
        self.scale,
        maxPixels=150000000
    )

    ideal_hot_90temp = ee.Image.constant(region_temps.get('p90'))
    ideal_hot_95temp = ee.Image.constant(region_temps.get('p95'))

    # Change temperature percentile target from 90 to 95 % for scene if bottom 2 % NDVI is greater than 0.29
    ideal_temp_region = ideal_hot_90temp
    ideal_temp_region = ideal_temp_region.where(bot_ndvi2.gt(min_cover_thresh), ideal_hot_95temp)

    # Switch to further filter blocks if sufficient number of blocks
    # Value of 0 is set to be low enough to keep all blocks when filtering if block_counts_check is false
    one = ee.Number(1)
    block_counts_check = block_counts.gt(1)
    pre_agg90 = pre_agg90.multiply(block_counts_check).add(one.subtract(block_counts_check).multiply(0))

    # Filter initial set of blocks to focus on areas that contain only the average (50%) of hottest blocks
    # done to help subsample from blocks with lowest ndvi that have are more likely to have lowest residual evaporation
    # also passing remaining blocks decreases number of blocks to reduce when find max rated hot pixel

    ideal_temps = ideal_temps \
        .filter(
        ee.Filter.gte(
            'p90',
            pre_agg90)
    )

    weighted_temps = weight_ideal_hot_temps(ideal_temps)

    # Calculates the aggregates of each percentile
    aggregate_p90 = ee.Image.constant(ee.Number(weighted_temps.aggregate_sum('weighted_p90')))
    aggregate_p95 = ee.Image.constant(ee.Number(weighted_temps.aggregate_sum('weighted_p95')))

    # Change temperature percentile target from 90 to 95 % for scene if bottom 2 % NDVI is greater than 0.29
    ideal_temp = aggregate_p90
    ideal_temp = ideal_temp.where(bot_ndvi2.gt(min_cover_thresh), aggregate_p95)

    # Switch from weighting area-wise based on pixels (ideal_temp) to finding scene-wide percentile when spatially lapsed
    final_hot_temp = ee.Image.constant(0)
    final_hot_temp = final_hot_temp\
        .where(spatially_lapsed.eq(1).And(ag_elev_diff.lt(1000)), ideal_temp_region) \
        .where(spatially_lapsed.eq(1).And(ag_elev_diff.gte(1000)), ideal_temp) \
        .where(spatially_lapsed.eq(0), ideal_temp)

    hot_albedo = albedo
    hot_albedo = hot_albedo.updateMask(bot_ndvi_mask)\
        .updateMask(landcheck)\
        .updateMask(cloud_mask)\
        .updateMask(slope_mask)\
        .updateMask(min_temp_mask)

    # Calculates an albedo target within a range of the target hot temperature using the ideal_temps blocks
    hotAlbedo = calc_new_hot_alb_target(
        self, weighted_temps, region_temps, min_cover_thresh, hot_albedo, bot_ndvi2, selected_blocks, spatially_lapsed, suff_hot_ag_pix)

    hot_ndvi_target = bot_ndvi5
    multiple = ee.Image.constant(0.025)

    # Set new hot NDVI target and rating
    hotNdvi = rational_function(ndvi.clamp(0.001, 1), hot_ndvi_target) \
        .multiply(multiple) \
        .clamp(0, 1) \
        .select([0], ['hot_ndvi'])

    # Calculate hot rating using updated targets
    # rating = rating.multiply(hotNdvi)
    rating = rating.multiply(hotAlbedo)
    rating = rating.multiply(edge_rating_hot)
    rating = rating.multiply(slope_rating)

    # Update hot rating to use Ag only or Ag and nonAg depending on what's found in the image
    rating = rating.updateMask(landcheck)
    rating = rating.updateMask(slope_mask)
    rating = rating.updateMask(cloud_mask)

    return final_hot_temp, rating, ideal_temps, hot_ndvi_target, hotNdvi


def get_temperature_rating(surface_temperature_dem, ideal_temp, weight):
    """

    :authors: Philip Blankenau, Peter ReVelle
    """
    # TODO: refactor with the static version so takes same ee data types

    # Get an estimate of what the rational function max should be
    maximum = rational_function(
        ideal_temp.subtract(0.2),
        ideal_temp,
        )

    temp_rating = rational_function(
        surface_temperature_dem.select('surface_temperature_dem'),
        ideal_temp,
        ).divide(maximum).clamp(0.0, 1.0).sqrt()

    return temp_rating.multiply(ee.Image(weight))


def get_temperature_rating_static(surface_temperature_dem, ideal_temp, weight):
    """

    :authors: Philip Blankenau
    """
    ideal_temp = ee.Number(ideal_temp)

    # Get an estimate of what the rational function max should be
    maximum = rational_function(
        ideal_temp.subtract(0.2),
        ideal_temp,
        )

    temp_rating = rational_function(
        surface_temperature_dem.select('surface_temperature_dem'),
        ee.Image.constant(ideal_temp),
        ).divide(maximum).clamp(0.0, 1.0).sqrt()

    return temp_rating.multiply(ee.Number(weight))


def get_soil_moisture_rating(self, spinning_days):
    """

    :authors: Philip Blankenau
    """

    precip_etr = soil_water_balance.daily_precip_etr(self, spinning_days).sum()

    precip_etr_ratio = precip_etr.select('precip')\
        .divide(precip_etr.select('etr'))\
        .rename(['precip_etr_ratio'])

    precip_etr_ratio_min_max = precip_etr_ratio.reduceRegion(
        ee.Reducer.minMax(),
        self.image.geometry(),
        4000
        )\
        .toImage()

    precip_etr_rating = precip_etr_ratio\
        .subtract(precip_etr_ratio_min_max.select('precip_etr_ratio_min'))\
        .divide(precip_etr_ratio_min_max.select('precip_etr_ratio_max'))\
        .clamp(0.0, 1.0)

    return precip_etr_rating.subtract(1.0).abs().rename(['moisture'])


def prepareRatingParams(
        self, ndvi, albedo, landUse, cloudCover,
        slope, surfaceReflectance):
    """
    Prepares the rating parameters for the grand rating total.
    Computes Gaussian Curves, remaps landUse, masks clouds.

    :param img: Landsat image to be processed
    :param ndvi: Normalized Difference Vegetation Index
    :param tsDem: Elvation corrected surface temperature (K)
    :param albedo: Albedo
    :param landUse: Land Cover
    :param cloudCover: Cloud Mask
    :return: Rating bands for each product
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    # TODO: Change function for calculating of rating parameters using new ratings

    # Find target albedo
    target_albedo = ee.Image.constant(self.image.get('SUN_ELEVATION')).expression(
        '0.03 + 0.001343 * b() + 0.3281 * exp(-0.0188 * b())'
        )

    # Percent residue image
    percent_residue = surfaceReflectance.select('swir1').multiply(788.4)\
        .subtract(surfaceReflectance.select('swir2').multiply(711.5))\
        .subtract(ee.Image.constant(39.16))\
        .clamp(0.0, 100.0)

    # Organic matter rating
    om_rating = ee.Image.constant(100.0)\
        .divide((percent_residue.pow(2).add(100)))\
        .select([0], ['om_rating'])

    # Edge detection
    edge = self.edge_stdev\
        .select([0], ['edge'])

    # Land Use Rating
    coldLandUseRating = landUse.remap(
        [11, 12, 21, 22, 23, 24, 31, 32, 41, 42, 43,
         51, 52, 71, 72, 73, 74, 81, 82, 90, 94, 95],
        [500, 1, 200, 100, 50, 20, 10, 10, 200, 250, 250,
         150, 150, 200, 700, 300, 300, 1000, 1000, 700, 200, 650]
         )\
        .double()\
        .multiply(0.001)\
        .select([0], ['cold_land_use_rating'])

    hotLandUseRating = landUse.remap(
        [11, 12, 21, 22, 23, 24, 31, 32, 41, 42, 43,
         51, 52, 71, 72, 73, 74, 81, 82, 90, 94, 95],
        [200, 1, 200, 100, 50, 20, 10, 10, 200, 250, 250,
         150, 150, 400, 400, 300, 300, 1000, 1000, 200, 200, 200]
         )\
        .double()\
        .multiply(0.001)\
        .select([0], ['hot_land_use_rating'])

    # Cold Rating
    coldNdvi = rational_function(ndvi.clamp(0.001, 1), 0.85)\
        .multiply(0.10)\
        .clamp(0, 1)\
        .select([0], ['cold_ndvi'])

    coldAlbedo = rational_function(albedo.clamp(0.001, 1), target_albedo)\
        .multiply(0.03)\
        .clamp(0, 1)\
        .select([0], ['cold_albedo'])

    # Hot Rating
    hotNdvi = rational_function(ndvi.clamp(0.001, 1), 0.20)\
        .multiply(0.10)\
        .clamp(0, 1)\
        .select([0], ['hot_ndvi'])

    hotAlbedo = rational_function(albedo.clamp(0.001, 1), 0.20)\
        .multiply(0.10)\
        .clamp(0, 1)\
        .select([0], ['hot_albedo'])

    # Slope rating
    slope_rating = ee.Image.constant(127.0)\
        .divide(slope.pow(3).add(ee.Number(100.0)))\
        .clamp(0, 1)\
        .select([0], ['slope'])

    return coldLandUseRating.addBands([
        hotLandUseRating, edge, coldNdvi, hotNdvi, coldAlbedo, hotAlbedo, cloudCover,
        slope_rating, om_rating
        ])


def calculate_hot_rating(
        ndvi, albedo, edge, landUse, cloudCover,
        slope, organicMatter, ratingParams, name):
    """
    Calculates the ratings using the weights

    :param ndvi: Normalized Difference Vegetation Index
    :param albedo: Albedo
    :param edge: Edge detection image
    :param landUse: Land Cover
    :param tsDem: Surface Temperature (K)
    :param ratingParams: Weights for the ratings
    :param name: Name of the output band
    :return: Main Rating Images for hot and cold pixels
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    rating = ndvi.expression(
        '(k5*cloudCover) + 10*ndvi*albedo*edge*landUse*slope',
        {
            'ndvi': ndvi,
            'albedo': albedo,
            'edge': edge,
            'landUse': landUse,
            'cloudCover': cloudCover,
            'slope': slope,
            'organicMatter': organicMatter,
            'k1': ee.Number(ratingParams.get("k1")),
            'k2': ee.Number(ratingParams.get("k2")),
            'k3': ee.Number(ratingParams.get("k3")),
            'k4': ee.Number(ratingParams.get("k4")),
            'k5': ee.Number(ratingParams.get("k5")),
            'k6': ee.Number(ratingParams.get("k6")),
            'k7': ee.Number(ratingParams.get("k7")),
        })

    return rating.select([0], [name])


def calculate_cold_rating(
        ndvi, albedo, edge, landUse, cloudCover,
        slope, organicMatter, ratingParams, name):
    """
    Calculates the ratings using the weights

    :param ndvi: Normalized Difference Vegetation Index
    :param albedo: Albedo
    :param edge: Edge detection image
    :param landUse: Land Cover
    :param tsDem: Surface Temperature (K)
    :param ratingParams: Weights for the ratings
    :param name: Name of the output band
    :return: Main Rating Images for hot and cold pixels
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    rating = ndvi.expression(
        '(k5*cloudCover) + 10*ndvi*albedo*edge*landUse*slope',
        {
            'ndvi': ndvi,
            'albedo': albedo,
            'edge': edge,
            'landUse': landUse,
            'cloudCover': cloudCover,
            'slope': slope,
            'organicMatter': organicMatter,
            'k1': ee.Number(ratingParams.get("k1")),
            'k2': ee.Number(ratingParams.get("k2")),
            'k3': ee.Number(ratingParams.get("k3")),
            'k4': ee.Number(ratingParams.get("k4")),
            'k5': ee.Number(ratingParams.get("k5")),
            'k6': ee.Number(ratingParams.get("k6")),
            'k7': ee.Number(ratingParams.get("k7")),
        })

    return rating.select([0], [name])


def generateRatingsStatic(
        self, ndvi, albedo, landUse, cloudCover, slope, surfaceReflectance):
    """
    Calls all the other methods like calculateRating
    and orchestrates the rating calculation procedure

    :param img: Landsat image to be processed
    :param ndvi: Normalized Difference Vegetation Index
    :param tsDem: Surface Temperature (K)
    :param albedo: Albedo
    :param landUse: Land Cover
    :param cloudCover: Cloud Mask
    :return: Hot and Cold Rating images
    :rtype: ee.Image
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    # Hot and Cold Rating Weighting Parameters
    HOT_RATING_PARAMS = ee.Dictionary({
        'k1': 0,
        'k2': 0,
        'k3': 0,
        'k4': 0,
        'k5': -100,
        'k6': 0,
        'k7': 0,
        'k8': 0
    })

    COLD_RATING_PARAMS = ee.Dictionary({
        'k1': 0,
        'k2': 0,
        'k3': 0,
        'k4': 0,
        'k5': -100,
        'k6': 0,
        'k7': 0,
        'k8': 0
    })

    ratingParameters = prepareRatingParams(
        self, ndvi, albedo, landUse, cloudCover, slope, surfaceReflectance
        )

    coldRating = calculate_cold_rating(
        ratingParameters.select('cold_ndvi'),
        ratingParameters.select('cold_albedo'),
        ratingParameters.select('edge'),
        ratingParameters.select('cold_land_use_rating'),
        ratingParameters.select('cloud_mask'),
        ratingParameters.select('slope'),
        ratingParameters.select('om_rating'),
        COLD_RATING_PARAMS, "cold_rating")

    hotRating = calculate_hot_rating(
        ratingParameters.select('hot_ndvi'),
        ratingParameters.select('hot_albedo'),
        ratingParameters.select('edge'),
        ratingParameters.select('hot_land_use_rating'),
        ratingParameters.select('cloud_mask'),
        ratingParameters.select('slope'),
        ratingParameters.select('om_rating'),
        HOT_RATING_PARAMS, "hot_rating")

    return coldRating.addBands(hotRating)


def calculate_kc(fc, ke):
    """
    Calculates a dynamic kc values based on ndvi and ke.

    :param ndvi: Normalized Difference Vegetation Index
    :param ke: Soil Water Balance
    :return: kc values to be assigned
    :rtype: ee.Image
    :authors: Philip Blankenau
    """

    return ee.Image(
        fc.multiply(1.0)
        .add((ee.Image.constant(1.0).subtract(fc)).multiply(ke))
        )


def get_pixels_for_blocks(rating, block, **kwargs):
    # lai, lst, tsDem, elevation, kc, rh, ndvi, albedo, landUse
    """
    For every block reduces the stack of products using the ratings bands
    with a maximum reducer. That means it reduces the image for rating and then
    gets the values that corresponds to the maximum rated pixels location for
    every block

    :param rating: Rating image
    :param mesh: Mesh
    :param kwargs: Images that should be sampled at the hot and cold pixels
    :return: Feature Collection that holds the hot and cold pixel values
    :rtype: ee.FeatureCollection
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """

    images = list(kwargs.values())
    images.insert(0, ee.Image.pixelLonLat())
    names = ['rating', 'longitude', 'latitude']
    names.extend(kwargs.keys())

    rating = rating.addBands(images)

    pixel = rating.reduceRegion(
        ee.Reducer.max(len(names)),
        block.geometry(),
        scale=120,
        maxPixels=15000000
        )

    # Features keep their properties in order
    # useful for naming
    pixel = ee.Feature(block.geometry(), pixel)

    # Give the properties names
    pixel = pixel.select(
        pixel.propertyNames().slice(0, len(names)),
        names
        )

    return pixel


def calculate_hot_pixel_etrf(self, hot_ndvi_targ):
    """

     Calculates the hot pixel EtrF dynamically based on the
     selected hot pixel NDVI using standard bare and full cover
     NDVI values. The NDVI at the hot pixel is buffed around
     the hot target NDVI so the dynamic kc only changes if
     the hot pixel ndvi is greater than +- 0.05 of the target since
     the temperature selected is always based on an NDVI interval
     no greater than 0.10 NDVI.

    :param hot_ndvi_targ: hot pixel NDVI target
    :return: kc hot pixel
    :rtype: ee.Image
    :authors: Philip Blankenau, Peter ReVelle

    """

    hot_ndvi_targ = ee.Image(hot_ndvi_targ)
    full_cover = ee.Image.constant(0.80)
    bare_cover = ee.Image.constant(0.15)
    ndvi = self.ndvi

    # Set NDVI equal to hot ndvi target ndvi if within +- 0.05 since that's the range sampled for target temp / kc
    ndvi = ndvi.where(ndvi.lte(hot_ndvi_targ.add(0.05)).And(ndvi.gte(hot_ndvi_targ.subtract(0.05))), hot_ndvi_targ)

    fc_hot = (ndvi.subtract(bare_cover)).divide(full_cover.subtract(bare_cover)).clamp(0.05, 0.95)

    return fc_hot.rename(['kc_hot'])

def calculate_hot_pixel_etrf_static(self):
    """

    :authors: Philip Blankenau
    """
    fc_hot = (self.ndvi.multiply(1.6).subtract(0.5)).clamp(0.0, 0.95)
    kc_hot = calculate_kc(fc_hot, self.daily_evaporation_bare_soil)

    band_one = ee.List(self._image_raw.bandNames().get(0))
    projection = self._image_raw.select([band_one]).projection().crs()

    # Check if image is generally wet to justify application of Ke
    mean_std_reducer = ee.Reducer.mean().combine(ee.Reducer.stdDev(), None, True)
    # Specifying a CRS avoids the reducer returning null.
    ke_stats = self.daily_evaporation_bare_soil.reduceRegion(
        reducer=mean_std_reducer,
        geometry=self.image.geometry(),
        scale=1000,
        crs=projection
        )\
        .toImage()

    fc_hot = fc_hot.where(
        ke_stats.select('daily_evaporation_bare_soil_mean').gt(0.15).And(
            ke_stats.select('daily_evaporation_bare_soil_stdDev').lt(0.2)),
        kc_hot
        )

    return fc_hot.rename(['kc_hot'])


def calculate_cold_pixel_etrf(self):
    """

    :authors: Philip Blankenau
    """
    return self.ndvi.subtract(0.15).divide(0.65).clamp(0.11, 1.0).rename(['kc_cold'])


def get_max_rated_pixels(self, rating, aoi):
    """
    Finds the top rated pixel by using reducedRegions on the hot and cold aois passed

    :param rating: image containing hot or cold pixel ratings
    :param aoi: featureCollection containing top blocks for selecting the hot or cold pixel
    :return: max_rated_pixel
    :rtype: ee.Image
    :authors: Peter ReVelle, Philip Blankenau
    """

    # TODO: Test if joining hot/cold aois and reducing hot/cold rating bands at once be faster than separately?
    # TODO: Set fallback values in case some unknown reason pixel finding fails?

    names = ['rating', 'longitude', 'latitude']
    rating = rating.addBands([ee.Image.pixelLonLat()])

    # To fix selecting end points on edges of images in some cases where is slightly off the landsat image,
    # Use ts band mask to update the rating band so that it will only select pixels with a valid ts value
    ts = self.surface_temperature
    rating = rating.updateMask(ts)

    blocks_max_rating = rating.reduceRegions(aoi,
        ee.Reducer.max(len(names)).setOutputs(['rating', 'longitude', 'latitude']), self.scale
        )

    block_max_rating = blocks_max_rating.aggregate_max('rating')

    max_rating_pixel = blocks_max_rating.filter(
        ee.Filter.gte(
            'rating',
            block_max_rating)
    )

    max_rated_block = ee.Feature(max_rating_pixel.first())
    max_rated_lat = ee.Number(max_rated_block.get('latitude'))
    max_rated_long = ee.Number(max_rated_block.get('longitude'))
    max_rated_rating = ee.Number(max_rated_block.get('rating'))

    properties = ee.Dictionary(
        {'longitude': max_rated_long,
         'latitude': max_rated_lat,
         'rating':  max_rated_rating})

    max_rated_pixel = ee.Feature(None, properties).setGeometry(
            ee.Geometry.Point([
                max_rated_long,
                max_rated_lat
                ]))

    return max_rated_pixel


def calc_mesh_all(high_res_mesh, min_hot_cold_blocks, tot_hot_ag, tot_cold_ag, min_ag_thresh):
    """
    :param high_res_mesh:
    :param min_hot_cold_blocks:
    :param tot_hot_ag:
    :param tot_cold_ag:
    :param min_ag_thresh:
    :return:
    :authors: Peter ReVelle
    """
    # Flag to switch to 1 when not either not enough cold or hot ag blocks found, 0 otherwise
    # Used to join hot_cold_blocks to original high_res mesh and conditionally filter

    one = ee.Number(1)
    non_zero_flag_all = tot_hot_ag.gte(5).And(tot_cold_ag.gte(min_ag_thresh))
    non_zero_pixels_test_all = one.multiply(one.subtract(non_zero_flag_all).multiply(min_ag_thresh))

    def set_mesh_flag_all(block):
        return block.set({'top_ndvi': non_zero_pixels_test_all, 'bot_ndvi': non_zero_pixels_test_all})

    mesh_with_flag_all = ee.FeatureCollection(high_res_mesh.map(set_mesh_flag_all))

    merged_all = mesh_with_flag_all.merge(min_hot_cold_blocks)

    # Filter out center block if other blocks found so doesn't break regression
    filtered_mesh = merged_all.filter(
        ee.Filter.And(
            ee.Filter.gte(
                'top_ndvi',
                min_ag_thresh),
            ee.Filter.gte(
                'bot_ndvi',
                min_ag_thresh)
        )
    )
    return filtered_mesh


def calc_mesh_cold(mesh, min_cold_blocks, tot_cold_ag, min_ag_thresh):
    """
    Used to join cold_blocks to original mesh and conditionally filter
    Flag and test to switch to when not enough cold ag pixels found
    non_zero_pixels_test_cold is zero if enough ag pixels and filtered, otherwise is 1 and mesh remains in join

    :param mesh: 16 x 16 grid
    :param min_cold_blocks: blocks in image containing min number of Ag pixels in cold NDVI range
    :param tot_cold_ag: total number of Ag pixels aggregated over all blocks > 0.5 NDVI
    :param min_ag_thresh: minimum number of pixels required to filter for only blocks with Ag
    :return: filtered mesh
    :rtype: ee.FeatureColection
    :authors: Peter ReVelle
    """

    # TODO: refactor to combine with calc_mesh_hot to make generic function

    one = ee.Number(1)
    non_zero_flag_cold = tot_cold_ag.gte(min_ag_thresh)
    non_zero_pixels_test_cold = ee.Number(1).multiply(one.subtract(non_zero_flag_cold))

    def set_mesh_flag_cold(block):
        return block.set({'top_ndvi': non_zero_pixels_test_cold})

    mesh_with_flag_cold = ee.FeatureCollection(mesh.map(set_mesh_flag_cold))

    merged_cold = mesh_with_flag_cold.merge(min_cold_blocks)

    # Filter out center block if other blocks found so doesn't break regression
    filtered_mesh_cold = merged_cold.filter(
        ee.Filter.gte(
            'top_ndvi',
            1)
    )

    return filtered_mesh_cold


def calc_mesh_hot(mesh, min_hot_blocks, tot_hot_ag, min_ag_thresh):
    """
    Used to join cold_blocks to original mesh and conditionally filter
    Flag and test to switch to when not enough hot ag pixels found
    non_zero_pixels_test_hot is zero if enough ag pixels and filtered, otherwise is 1 and mesh remains in join

    :param mesh: 16 x 16 grid
    :param min_hot_blocks: blocks in image containing min number of Ag pixels in hot NDVI range
    :param tot_hot_ag: total number of Ag pixels aggregated over all blocks <= 0.5 NDVI
    :param min_ag_thresh: minimum number of pixels required to filter for only blocks with Ag
    :return: filtered mesh
    :rtype: ee.FeatureColection
    :authors: Peter ReVelle
     """

    one = ee.Number(1)

    non_zero_flag_hot = tot_hot_ag.gte(min_ag_thresh)
    non_zero_pixels_test_hot = ee.Number(1).multiply(one.subtract(non_zero_flag_hot))

    def set_mesh_flag_hot(block):
        return block.set({'bot_ndvi': non_zero_pixels_test_hot})

    mesh_with_flag_hot = ee.FeatureCollection(mesh.map(set_mesh_flag_hot))

    merged_hot = mesh_with_flag_hot.merge(min_hot_blocks)

    # Filter out center block if other blocks found so doesn't break regression
    filtered_mesh_hot = merged_hot.filter(
            ee.Filter.gte(
                'bot_ndvi',
                1)
    )

    # TODO: filter out ag blocks from merged if some blocks with ag but less than min_ag_thresh (so don't have duplicates)

    return filtered_mesh_hot


def hot_cold_LU_mask(self, land_use, mesh, min_pix_thresh):
    """
    Counts the number of Ag pixels there are within hot and cold pixel NDVI ranges
    by reducing across the entire image using one band for hot NDVI and a second
    band for cold NDVI ranges.

    :param land_use: self.land_use_mode
    :param mesh: 16 x 16 grid
    :param min_pix_thresh: Minimum number of pixels / cutoff for pixel selection to select from Ag population
    :return: tot_bot_and_top: total number of Ag pixels in hot / cold NDVI ranges as image with separate bands
             tot_ag_list:  total number of Ag pixels in hot / cold NDVI ranges as dictionary of numbers
             filtered_mesh_hot: mesh filtered with blocks containing hot Ag pixels
             filtered_mesh_cold: mesh filtered with blocks containing cold Ag pixels
    :rtype: ee.Image, ee.Dictionary, ee.FeatureCollection, ee.FeatureCollection
    :authors: Peter ReVelle
    """

    ndvi = self.ndvi
    cloud_mask = self.cloud_mask
    cloud_mask = cloud_mask.eq(0)

    # Ag pixels mask
    landuse_mask = land_use.eq(81).Or(land_use.eq(82))

    bot_ag_ndvi_mask = ndvi.gt(0).And(ndvi.lte(0.5))
    bot_ndvi = ndvi.updateMask(bot_ag_ndvi_mask)
    bot_ndvi = bot_ndvi.updateMask(landuse_mask)
    bot_ndvi = bot_ndvi.rename(['bot_ndvi'])

    top_ag_ndvi_mask = ndvi.gt(0.5).And(ndvi.lte(1.0))
    top_ndvi = ndvi.updateMask(top_ag_ndvi_mask)
    top_ndvi = top_ndvi.updateMask(landuse_mask)
    top_ndvi = top_ndvi.rename(['top_ndvi'])

    bot_ndvi = bot_ndvi.updateMask(cloud_mask)
    top_ndvi = top_ndvi.updateMask(cloud_mask)

    top_ag_counts = top_ndvi.reduceRegions(
        mesh,
        ee.Reducer.count().setOutputs(['top_ndvi']),
        self.scale)

    bot_ag_counts = bot_ndvi.reduceRegions(
        mesh,
        ee.Reducer.count().setOutputs(['bot_ndvi']),
        self.scale)

    top_ag_counts.filter(
        ee.Filter.neq(
            'top_ndvi',
            0)
        )

    bot_ag_counts.filter(
        ee.Filter.neq(
            'bot_ndvi',
            0)
        )

    # Filter hot/cold blocks by filtering out blocks < 25 % of mean to help remove blocks
    # that are not surrounded by a large number of similar ndvi pixels or lie on edges of landcover
    mean_hot_ag = ee.Number(bot_ag_counts.aggregate_mean('bot_ndvi'))
    min_hot_count = mean_hot_ag.divide(4).ceil()

    mean_cold_ag = ee.Number(top_ag_counts.aggregate_mean('top_ndvi'))
    min_cold_count = mean_cold_ag.divide(4).ceil()

    min_hot_blocks = bot_ag_counts.filter(
        ee.Filter.Or(
            ee.Filter.gte(
                'bot_ndvi',
                min_hot_count),
            ee.Filter.gte(
                'bot_ndvi',
                100)
        )
    )

    min_cold_blocks = top_ag_counts.filter(
        ee.Filter.Or(
            ee.Filter.gte(
                'top_ndvi',
                min_cold_count),
            ee.Filter.gte(
                'top_ndvi',
                100)
        )
    )

    tot_hot_ag = ee.Number(min_hot_blocks.aggregate_sum('bot_ndvi'))
    tot_cold_ag = ee.Number(min_cold_blocks.aggregate_sum('top_ndvi'))

    # Filtered blocks depending on min number of agricultural pixels in hot/cold ndvi ranges
    min_ag_thresh = ee.Number(min_pix_thresh)
    no_ag_thresh = ee.Number(1)

    # Filter joined hot min blocks to pass to get_ideal_cold_temperature
    filtered_mesh_cold = calc_mesh_cold(mesh, min_cold_blocks, tot_cold_ag, min_ag_thresh)
    filtered_all_cold = calc_mesh_cold(mesh, top_ag_counts, tot_cold_ag, no_ag_thresh)

    # Filter joined hot min blocks to pass to get_ideal_hot_temperature
    filtered_mesh_hot = calc_mesh_hot(mesh, min_hot_blocks, tot_hot_ag, min_ag_thresh)
    filtered_all_hot = calc_mesh_hot(mesh, bot_ag_counts, tot_hot_ag, no_ag_thresh)

    tot_ag_list = ee.Dictionary(
        {'tot_hot_ag': tot_hot_ag,
         'tot_cold_ag': tot_cold_ag}
    )

    tot_hot_ag = ee.Image.constant(tot_hot_ag)
    tot_cold_ag = ee.Image.constant(tot_cold_ag)
    tot_hot_ag = tot_hot_ag.rename('bot_ndvi')
    tot_cold_ag = tot_cold_ag.rename('top_ndvi')

    tot_bot_and_top = tot_hot_ag.addBands(tot_cold_ag)

    return tot_bot_and_top, tot_ag_list, filtered_mesh_hot, filtered_mesh_cold, filtered_all_hot, filtered_all_cold


def calculate_top_bot_ndvi(self, selection_obj, hot_blocks, cold_blocks):
    """
    Using the hot/cold LU mask, calculates the weighted percentile of lowest
    and highest NDVI by reducing across the entire image using one band hot
    LU masked NDVI and cold LU masked NDVI

    :param selection_obj: pixel selection class object
    :param hot_blocks: selected blocks for the hot pixel selection
    :param cold_blocks: selected bocks from the cold pixel selection
    :return: top_ndvi: top ndvi percentiles for the cold pixel selection
         bot_ndvi: bottom ndvi percentiles for the hot pixel selection
    :rtype: ee.Dictionary, ee.Dictionary
    :authors: Peter ReVelle
    """

    ndvi = self.ndvi
    # TODO: Does EEFlux need to be run in scenes containing open water only, this will break it if so
    ndvi_lim = ndvi.gte(0).And(ndvi.lte(1))
    cloud_mask = self.cloud_mask
    cloud_mask = cloud_mask.eq(0)

    landcheck_cold = selection_obj.landcheck_cold
    landcheck_hot = selection_obj.landcheck_hot

    landuse_weights = ee.Dictionary(selection_obj.ndvi_percentile_weights)
    coldLandUseRating = ee.Image(landuse_weights.get('cold_land_use_weights'))
    hotLandUseRating = ee.Image(landuse_weights.get('hot_land_use_weights'))

    cold_ndvi_masked = ndvi.updateMask(landcheck_cold)
    cold_ndvi_masked = cold_ndvi_masked.rename(['cold'])
    hot_ndvi_masked = ndvi.updateMask(landcheck_hot)
    hot_ndvi_masked = hot_ndvi_masked.rename(['hot'])

    cold_ndvi_masked = cold_ndvi_masked.addBands(coldLandUseRating)
    hot_ndvi_masked = hot_ndvi_masked.addBands(hotLandUseRating)

    cold_ndvi_masked = cold_ndvi_masked.updateMask(ndvi_lim)
    cold_ndvi_masked = cold_ndvi_masked.updateMask(cloud_mask)
    hot_ndvi_masked = hot_ndvi_masked.updateMask(ndvi_lim)
    hot_ndvi_masked = hot_ndvi_masked.updateMask(cloud_mask)

    cold_percentiles = ee.Reducer.percentile(
        [95, 99, 99.5, 100],
        ['top95', 'top99', 'top995', 'top100'])
    hot_percentiles = ee.Reducer.percentile(
        [1, 2.5, 5, 10, 25, 50],
        ['bot1', 'bot2', 'bot5', 'bot10', 'bot25', 'bot50'])

    top_ndvi = cold_ndvi_masked.reduceRegion(
        cold_percentiles.splitWeights(),
        cold_blocks.geometry(),
        self.scale,
        maxPixels=150000000
    )

    bot_ndvi = hot_ndvi_masked.reduceRegion(
        hot_percentiles.splitWeights(),
        hot_blocks.geometry(),
        self.scale,
        maxPixels=150000000
    )

    return top_ndvi, bot_ndvi

def get_ideal_temperatures(
        mesh, surface_temperature_dem, overall_rating, percentile, reducer):
    """

    :authors: Philip Blankenau
    """
    rating = ee.Image(overall_rating)

    top_rating = rating.reduceRegion(
        ee.Reducer.percentile([percentile]),
        surface_temperature_dem.geometry(),
        120,
        maxPixels=15000000
        ).toImage()

    temperature_mask = rating.gte(top_rating).where(rating.gte(9.9), 1)

    temperature_masked = surface_temperature_dem.updateMask(temperature_mask)

    ideal_temps = temperature_masked.reduceRegion(
        reducer,
        surface_temperature_dem.geometry(),
        120,
        maxPixels=15000000
        )

    return ideal_temps


def select_pixels_static_ratings(self):
    """

    :param img: Landsat image to be processed
    :param cloudCover: Cloud Mask
    :param ndvi: Normalized Difference Vegetation Index
    :param self.land_use: Land Cover
    :param lst: Surface Temperature (K)
    :param self.surface_temperature_dem: Elevation Corrected Surface Temperature (K)
    :param albedo: Albedo
    :param elevation: Digital Elevation Model (m)
    :param lai: Leaf Area Index
    :param ke: Soil Water Balance
    :param rh: Relative Humidity (%)
    :return: hot_pixel, cold_pixel, hot_candidates, cold_candidates
    :rtype: ee.Feature, ee.Feature, ee.FeatureCollection, ee.FeatureCollection
    :authors: Baburao Kamble, Doruk Ozturk, Philip Blankenau, Samuel Orlando Ortega Salazar, Ian Ratcliffe
    """
    # TODO: Make separate hot and cold pixel finding functions so you just have 1 return value.
    mesh = create_mesh_static(self._image_raw)

    # Assign ts_dem to use the spatial delapsed temperature
    ts_dem = self.ts_dem_latlon

    # Rate the pixels
    ratings = generateRatingsStatic(
        self, self.ndvi,
        self.albedo, self.land_use, self.cloud_mask, self._slope,
        self.surface_reflectance
        )

    # Find temperature ratings
    ideal_cold_temp = get_ideal_temperatures(
        mesh,
        ts_dem,
        ratings.select('cold_rating'),
        99.6,
        ee.Reducer.percentile([0.5])
        ).get('surface_temperature_dem')

    cold_temperature_rating = get_temperature_rating_static(
        ts_dem,
        ideal_cold_temp,
        1.0
        )

    ideal_hot_temp = get_ideal_temperatures(
        mesh,
        ts_dem,
        ratings.select('hot_rating'),
        99.8,
        ee.Reducer.percentile([95])
        ).get('surface_temperature_dem')

    hot_temperature_rating = get_temperature_rating_static(
        ts_dem,
        ideal_hot_temp,
        1.0
        )

    # Incorporate temperature into the overall ratings
    cold_rating = ratings.select('cold_rating')\
        .multiply(cold_temperature_rating)

    hot_rating = ratings.select('hot_rating')\
        .multiply(hot_temperature_rating)

    def get_rated_blocks(rating, mesh):
        # Find top pixel in each block.
        names = ['rating', 'longitude', 'latitude']
        rating = rating.addBands([ee.Image.pixelLonLat()])

        def rate_block(block):
            block_max_rating = rating.reduceRegion(
                ee.Reducer.max(len(names)), block.geometry(), self.scale
                )
            rating_location = ee.Feature(
                None,
                block_max_rating
                )
            rating_location = rating_location.select(rating_location.propertyNames(), names)

            return rating_location

        rated_blocks = mesh.map(rate_block)
        rated_blocks = rated_blocks.filterMetadata('rating', 'not_equals', None)
        rated_blocks = rated_blocks.map(
            lambda feat:  ee.Feature(feat).setGeometry(
                ee.Geometry.Point([
                    feat.get('longitude'),
                    feat.get('latitude')
                    ])
                )
            )

        return rated_blocks

    cold_rated_blocks = get_rated_blocks(cold_rating, mesh)

    max_rated_cold_block = ee.Feature(
        cold_rated_blocks.filter(
            ee.Filter.eq(
                'rating',
                cold_rated_blocks.aggregate_max('rating')
                )
            ).first()
        )

    hot_rated_blocks = get_rated_blocks(hot_rating, mesh)

    max_rated_hot_block = ee.Feature(
        hot_rated_blocks.filter(
            ee.Filter.eq(
                'rating',
                hot_rated_blocks.aggregate_max('rating')
                )
            ).first()
        )

    return ee.List([max_rated_hot_block, max_rated_cold_block])


def adjust_cold_temp_rating(eeflux_obj, alfalfa_albedo, cold_temperature_rating, ideal_cold_temp, cold_p10_stdev, coldndvi_rating):
    """
    Adjust cold temperature rating to give higher preference for a temperature closet to the ideal temperature that is
    within 2 degrees and 0.03 albedo of the calculated alfalfa albedo, giving slightly more weight if the pixel is
    equal or colder to the ideal cold temperature
    """
    ts_dem = eeflux_obj.ts_dem_latlon
    albedo = eeflux_obj.albedo

    ideal_temp_diff = ts_dem.subtract(ideal_cold_temp)
    alfalfa_alb_diff = alfalfa_albedo.subtract(albedo).abs()
    # Limit range based on 2 stdev of the 10 % of cold blocks with a maximum of 4 degrees
    cold_range_lim = cold_p10_stdev.multiply(2.0).min(2.0)

    coldalbedo_weight = rational_function(albedo.clamp(0.001, 1), alfalfa_albedo) \
        .multiply(0.015) \
        .clamp(0, 1.0)

    cold_temperature_rating = cold_temperature_rating \
        .where((ideal_temp_diff.gte(cold_range_lim.multiply(-1)).And(ideal_temp_diff.lt(0))).And(alfalfa_alb_diff.lt(0.03)),
               coldalbedo_weight.multiply(coldndvi_rating).multiply(1.1)) \
        .where((ideal_temp_diff.gte(0).And(ideal_temp_diff.lt(cold_range_lim))).And(alfalfa_alb_diff.lt(0.03)),
               coldalbedo_weight.multiply(coldndvi_rating).multiply(1.2))

    return cold_temperature_rating


def select_pixels_dynamic_ratings(selection_obj, eeflux_obj):
    """
    :param selection_obj: Pixel selection object
    :param eeflux_obj: EEFlux object
    :param img: Landsat image to be processed
    :param cloudCover: Cloud Mask
    :param ndvi: Normalized Difference Vegetation Index
    :param eeflux_obj.land_use_mode: 30 m Land Cover resampled to 240 m from the 30 m NLCD for the US using majority
    :param lst: Land Surface Temperature (K)
    :param eeflux_obj.ts_dem_latlon: Elevation and Spatially Corrected Surface Temperature (K)
    :param albedo: Albedo
    :param elevation: Digital Elevation Model (m)
    :return: hot_pixel, cold_pixel, hot_candidates, cold_candidates, hot_ndvi_tar, ideal_hot_temp, ideal_cold_temp
    :rtype: ee.Feature, ee.Feature, ee.Image, ee.Image, ee.Image, ee.Image, ee.Image
    :authors: Peter ReVelle
    """
    ratings = eeflux_obj.pixel_ratings
    ts_dem = eeflux_obj.ts_dem_latlon
    land_use = eeflux_obj.land_use_mode
    alfalfa_albedo = selection_obj.alfalfa_albedo

    spatially_lapsed = selection_obj.has_spatially_lapsed_temperature
    spatially_lapsed = ee.Image.constant(spatially_lapsed)
    min_pix_thresh = selection_obj.min_pix_thresh

    # Determine hot/cold landcover mask and select blocks if Ag pixels available for hot / cold pixels selection
    hot_cold_blocks = selection_obj.hot_cold_ag_blocks
    top_bot_ag_counts = ee.Image(hot_cold_blocks.get(0))
    top_bot_ag_list = ee.Dictionary(hot_cold_blocks.get(1))
    hot_blocks = ee.FeatureCollection(hot_cold_blocks.get(2))
    cold_blocks = ee.FeatureCollection(hot_cold_blocks.get(3))

    # Static ratings
    preset_ratings = ee.Dictionary(selection_obj.preset_ratings)
    slope_rating = preset_ratings.get('slope_rating')
    hotLandUseRating = preset_ratings.get('hot_land_use_rating')
    coldLandUseRating = preset_ratings.get('cold_land_use_rating')

    # Calculate top and bottom ndvi percentiles using landcover masks
    top_cold_ndvi, bot_hot_ndvi = calculate_top_bot_ndvi(eeflux_obj, selection_obj, hot_blocks, cold_blocks)

    top_ndvi_ag = top_bot_ag_counts.select('top_ndvi')
    bot_ndvi_ag = top_bot_ag_counts.select('bot_ndvi')
    bot_ndvi_ag_num = ee.Number(top_bot_ag_list.get('tot_hot_ag'))
    top_ndvi_ag_num = ee.Number(top_bot_ag_list.get('tot_cold_ag'))

    # Find optimal target hot temperature
    ideal_hot_temp, hot_rating, hot_aoi, hot_ndvi_tar, hotndvi_rating = get_ideal_hot_temperature(
        eeflux_obj,
        selection_obj,
        spatially_lapsed,
        min_pix_thresh,
        hot_blocks,
        land_use,
        slope_rating,
        ts_dem,
        bot_ndvi_ag,
        bot_ndvi_ag_num,
        bot_hot_ndvi,
        )

    temp_weight = ee.Image.constant(10)

    hot_aoi = ee.FeatureCollection(hot_aoi)
    ideal_hot_temp = ee.Image(ideal_hot_temp)

    hot_temperature_rating = get_temperature_rating(
        ts_dem,
        ideal_hot_temp,
        temp_weight
        )

    cloud_cover = eeflux_obj.cloud_mask

    hot_rating = hot_rating.multiply(10)
    hot_rating = hot_rating.add(hot_temperature_rating.multiply(hotLandUseRating).multiply(hotndvi_rating))

    # Apply negative value for clouds so if no unclouded pixels in masked land pixels to flag pixel rating as poor
    hot_rating = hot_rating\
        .add(cloud_cover.multiply(-100))

    max_rated_hot_pixel = get_max_rated_pixels(eeflux_obj, hot_rating, hot_aoi)

    # Find optimal target cold temperature
    ideal_cold_temp, cold_rating, cold_aoi, coldndvi_rating, cold_p10_stdev = get_ideal_cold_temperature(
        eeflux_obj,
        selection_obj,
        spatially_lapsed,
        min_pix_thresh,
        cold_blocks,
        land_use,
        slope_rating,
        ts_dem,
        top_ndvi_ag,
        top_ndvi_ag_num,
        top_cold_ndvi
    )

    ideal_cold_temp = ee.Image(ideal_cold_temp)

    cold_temperature_rating = get_temperature_rating(
        ts_dem,
        ideal_cold_temp,
        temp_weight
    )

    # Disabled needs more testing
    # cold_temperature_rating = adjust_cold_temp_rating(eeflux_obj, alfalfa_albedo, cold_temperature_rating, ideal_cold_temp, cold_p10_stdev, coldndvi_rating)

    cold_aoi = ee.FeatureCollection(cold_aoi)

    cold_rating = cold_rating.multiply(10)
    cold_rating = cold_rating.add(cold_temperature_rating.multiply(coldLandUseRating))

    # Apply negative value for clouds so if no unclouded pixels in masked land pixels to flag pixel rating as poor
    cold_rating = cold_rating\
        .add(cloud_cover.multiply(-100))

    max_rated_cold_pixel = get_max_rated_pixels(eeflux_obj, cold_rating, cold_aoi)

    return ee.List([max_rated_hot_pixel, max_rated_cold_pixel,
                    ratings.select('hot_rating'), ratings.select('cold_rating'),
                    hot_ndvi_tar, ideal_hot_temp, ideal_cold_temp])


def extract_calibration_params(self):
    """

    :authors: Philip Blankenau
    """
    # Extract hot and cold pixel values
    hot_pixel = ee.Feature(ee.List(self.hot_and_cold_pixels).get(0))
    cold_pixel = ee.Feature(ee.List(self.hot_and_cold_pixels).get(1))

    ts_proj = self.surface_temperature.projection()
    proj = ts_proj.crs()

    # TODO: combine hot / cold points into feature collection and use one reduceRegions call instead of reduceRegion

    def extract_values(point, **images):
        image = ee.Image.cat(list(images.values()))
        names = list(images.keys())
        reduced = ee.Feature(None, image.reduceRegion(ee.Reducer.max(), point, crs=proj, scale=self.scale))
        return reduced.select(reduced.propertyNames(), names)

    cold_candidates_kwargs = {
        'lai': self.leaf_area_index, 'surface_temperature': self.surface_temperature,
        'surface_temperature_dem': self.ts_dem_latlon, 'elevation': self.dem,
        'kc': self.cold_pixel_etrf
        }

    cold_candidates = extract_values(cold_pixel.geometry(), **cold_candidates_kwargs)

    hot_candidates_kwargs = {
        'lai': self.leaf_area_index, 'surface_temperature': self.surface_temperature,
        'surface_temperature_dem': self.ts_dem_latlon, 'elevation': self.dem,
        'kc': self.hot_pixel_etrf
        }

    hot_candidates = extract_values(hot_pixel.geometry(), **hot_candidates_kwargs)

    return (ee.FeatureCollection([hot_pixel.copyProperties(hot_candidates)]),
            ee.FeatureCollection([cold_pixel.copyProperties(cold_candidates)]))


def calibration_parameters_for_export(self):
    """

    :authors: Philip Blankenau
    """
    # Extract hot and cold pixel values
    hot_pixel = ee.Feature(ee.List(self.hot_and_cold_pixels).get(0))
    cold_pixel = ee.Feature(ee.List(self.hot_and_cold_pixels).get(1))

    ts_proj = self.surface_temperature.projection()
    proj = ts_proj.crs()

    def extract_values(point, **images):
        image = ee.Image.cat(list(images.values()))
        names = list(images.keys())
        reduced = ee.Feature(None, image.reduceRegion(ee.Reducer.max(), point, crs=proj, scale=self.scale))
        return reduced.select(reduced.propertyNames(), names)

    cold_static_rating = self.pixel_ratings.select('cold_rating')
    hot_static_rating = self.pixel_ratings.select('hot_rating')

    cold_candidates_kwargs = {
        'ndvi': self.ndvi,
        'LU': self.land_use_mode,
        'static_rating': cold_static_rating,
        'slope': self._slope,
        'surface_temperature_dem': self.surface_temperature_dem,
        'albedo': self.albedo,
        'G': self.soil_heat_flux,
        'Rn': self.net_radiation,
        'H': self._dt_props.select('h_cold'),
        'etr_inst': self.instant_reference_etr,
    }

    hot_candidates_kwargs = {
        'ndvi': self.ndvi,
        'LU': self.land_use_mode,
        'static_rating': hot_static_rating,
        'slope': self._slope,
        'surface_temperature_dem': self.surface_temperature_dem,
        'albedo': self.albedo,
        'G': self.soil_heat_flux,
        'Rn': self.net_radiation,
        'H': self._dt_props.select('h_hot'),
        'etr_inst': self.instant_reference_etr,
    }

    cold_candidates = extract_values(cold_pixel.geometry(), **cold_candidates_kwargs)
    hot_candidates = extract_values(hot_pixel.geometry(), **hot_candidates_kwargs)

    return (ee.FeatureCollection([hot_pixel.copyProperties(hot_candidates)]),
            ee.FeatureCollection([cold_pixel.copyProperties(cold_candidates)]))


def etrf_stats_calculation(self):
    """"
    Counts total ag pixels, full cover ag pixels, low NDVI pixels and the resulting percentage of full cover and low NDVI
    ag pixels, ag pixels with high etrf and negative etrf to use as metadata on image exports

    :authors: Peter ReVelle
    """
    etrf = self.etrf_for_stats
    ndvi = self.ndvi
    land_use = self.land_use

    high_etrf_mask = etrf.gte(1.0)
    highest_etrf_mask = etrf.gt(1.1)
    high_ndvi_mask = ndvi.gte(0.80)
    quality_mask = self.cloud_mask.eq(0)
    ag_mask = land_use.eq(81).Or(land_use.eq(82))
    # grass_shrub_mask = land_use.eq(52).Or(land_use.eq(71))

    etrf = etrf.rename(['ag_pixels'])

    high_etrf = etrf.updateMask(high_etrf_mask).rename(['high_etrf_pixels'])
    highest_etrf = etrf.updateMask(highest_etrf_mask).rename(['highest_etrf_pixels'])
    high_ndvi = ndvi.updateMask(high_ndvi_mask).rename('full_cover_ndvi_pixels')
    high_etrf = etrf.addBands(high_etrf).addBands(highest_etrf).addBands(high_ndvi)
    high_etrf = high_etrf.updateMask(quality_mask).updateMask(ag_mask)

    low_etrf_mask = etrf.lt(0)
    low_ndvi_mask = ndvi.lte(0.20)

    etrf = etrf.rename(['ag_pixels'])

    low_etrf = etrf.updateMask(low_etrf_mask).rename(['neg_etrf_pixels'])
    low_ndvi = ndvi.updateMask(low_ndvi_mask).rename('low_ndvi_pixels')
    low_etrf = low_etrf.addBands(low_ndvi)
    low_etrf = low_etrf.updateMask(quality_mask).updateMask(ag_mask)
    # TODO: add non Ag estimates of negative etrf
    # low_nonag_etrf = etrf.updateMask(grass_shrub_mask)

    combined = high_etrf.addBands(low_etrf)

    ag_pixel_counts = combined.reduceRegion(ee.Reducer.count(), self.image.geometry(), scale=30, maxPixels=500000000)

    # TODO: Set fall back dictionary

    full_cover_percentile = ee.Number(ag_pixel_counts.get('full_cover_ndvi_pixels')) \
        .divide(ee.Number(ag_pixel_counts.get('ag_pixels'))).multiply(100)
    high_etrf_percentile = ee.Number(ag_pixel_counts.get('high_etrf_pixels')) \
        .divide(ee.Number(ag_pixel_counts.get('ag_pixels'))).multiply(100)
    highest_etrf_percentile = ee.Number(ag_pixel_counts.get('highest_etrf_pixels')) \
        .divide(ee.Number(ag_pixel_counts.get('ag_pixels'))).multiply(100)

    low_ndvi_percentile = ee.Number(ag_pixel_counts.get('low_ndvi_pixels')) \
        .divide(ee.Number(ag_pixel_counts.get('ag_pixels'))).multiply(100)
    neg_etrf_percentile = ee.Number(ag_pixel_counts.get('neg_etrf_pixels')) \
        .divide(ee.Number(ag_pixel_counts.get('ag_pixels'))).multiply(100)

    percentiles_dict = ee.Dictionary({'full_cover_percentile_ag': full_cover_percentile,
                                      'high_etrf_percentile_ag': high_etrf_percentile,
                                      'highest_etrf_percentile_ag': highest_etrf_percentile,
                                      'low_ndvi_percentile_ag': low_ndvi_percentile,
                                      'negative_etrf_percentile_ag': neg_etrf_percentile
                                      })

    ag_pixel_counts = ag_pixel_counts.combine(percentiles_dict)

    return ag_pixel_counts
