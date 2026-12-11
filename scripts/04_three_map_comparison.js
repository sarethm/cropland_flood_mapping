
// Secondary agricultural comparison: Sentinel-1, USDA and NASA MODIS.
// Save as: 04_three_map_comparison.js
// Existing full-county 30 m results remain a separate main analysis.
// All numerical results from this script require GEE verification.
//
// Timing: S1 April 4 00:21 UTC = April 3 19:21 CDT. NASA covers April 2–3.
// USDA is labeled April 4. These are NOT simultaneous observations.
// Agreement is not accuracy. USDA and our radar map may share S1 inputs.

// 1. Keep the original VV Test 3 settings and the verified asset IDs.
var settings = {
  vvChangeDb: -3, aprilVvDb: -15, beforeVvDb: -17,
  medianRadiusMeters: 30,
  radar30Cutoff: 0.50, // At least 5 of 9 flagged 10 m cells.
  minCountyCroplandFraction: 0.50, // Fraction of an entire NASA cell.
  coarseFloodCutoff: 0.50, // Fraction of eligible CROPLAND in that cell.
  coverageTolerance: 1e-6
};

var county = ee.FeatureCollection('TIGER/2018/Counties')
  .filter(ee.Filter.eq('GEOID', '31147'));
var region = county.geometry();

var usda = ee.Image(
  'projects/remote-sensing-class-506720/assets/Missouri_Flood_20190404'
).select('b1');

var nasa = ee.Image(
  'projects/remote-sensing-class-506720/assets/NASA_MODIS_20190403_2Day_h08v04_class'
).select([0]).rename('nasa_class');

var nasaValidity = ee.Image(
  'projects/remote-sensing-class-506720/assets/NASA_MODIS_20190403_2Day_h08v04_valid'
).select([0]).rename('nasa_valid');

var before = ee.Image(
  'COPERNICUS/S1_GRD/S1A_IW_GRDH_1SDV_20181006T002127_20181006T002152_024008_029F7D_EEB0'
);

var after = ee.Image(
  'COPERNICUS/S1_GRD/S1A_IW_GRDH_1SDV_20190404T002124_20190404T002149_026633_02FCE5_A8E7'
);

var expectedNasaTransform = [1 / 480, 0, -100, 0, -1 / 480, 50];

// Colorblind-friendly agreement categories.
// Scientific category codes and band names remain unchanged.
var categories = [
  {code: 0, band: 'none_km2', label: 'None flagged (valid)', color: 'F2F2F2'},
  {code: 1, band: 's1_only_km2', label: 'Sentinel-1 only', color: '0072B2'},
  {code: 2, band: 'usda_only_km2', label: 'USDA only', color: 'E69F00'},
  {code: 3, band: 's1_usda_km2', label: 'Sentinel-1 + USDA', color: '009E73'},
  {code: 4, band: 'nasa_only_km2', label: 'NASA only', color: 'CC79A7'},
  {code: 5, band: 's1_nasa_km2', label: 'Sentinel-1 + NASA', color: '56B4E9'},
  {code: 6, band: 'usda_nasa_km2', label: 'USDA + NASA', color: 'D55E00'},
  {code: 7, band: 'all_three_km2', label: 'All three', color: '3B3B3B'}
];

// 2. Read grid metadata before constructing the analysis.
var grids = {};
var gridFailure = false;

function readGrid(label, image) {
  image.projection().evaluate(function(grid, error) {
    if (error || !grid) {
      gridFailure = true;
      print('STOP: cannot read ' + label + ' grid', error);
      return;
    }

    grids[label] = grid;

    if (!gridFailure && Object.keys(grids).length === 3) {
      var u = grids.usda;
      var t = u.transform;

      var usdaOK = u.crs === 'EPSG:5070' && t && t.length === 6 &&
        Math.abs(t[0] - 30) < 1e-6 && Math.abs(t[4] + 30) < 1e-6 &&
        Math.abs(t[1]) < 1e-6 && Math.abs(t[3]) < 1e-6;

      function nasaGridOK(g) {
        return g.crs === 'EPSG:4326' &&
          g.transform && g.transform.length === 6 &&
          g.transform.every(function(value, i) {
            return Math.abs(value - expectedNasaTransform[i]) < 1e-12;
          });
      }

      print('01 Input grid checks (all must be true)', {
        usda: usdaOK,
        nasa_class: nasaGridOK(grids.nasa),
        nasa_valid: nasaGridOK(grids.nasa_valid)
      });

      print('Input grid metadata', grids);

      if (!usdaOK || !nasaGridOK(grids.nasa) ||
          !nasaGridOK(grids.nasa_valid)) {
        print('STOP: input grid differs from the verified grid. No comparison built.');
        return;
      }

      buildComparison(u, grids.nasa);
    }
  });
}

readGrid('usda', usda);
readGrid('nasa', nasa);
readGrid('nasa_valid', nasaValidity);


function buildComparison(usdaGrid, nasaGrid) {
  var tolerance = settings.coverageTolerance;

  var usdaProjection = ee.Projection(
    usdaGrid.crs, usdaGrid.transform
  );

  var nasaProjection = ee.Projection(
    nasaGrid.crs, nasaGrid.transform
  );

  var t = usdaGrid.transform;

  var radarProjection = ee.Projection(usdaGrid.crs, [
    t[0] / 3, t[1] / 3, t[2],
    t[3] / 3, t[4] / 3, t[5]
  ]);

  // 3. Recreate radar classification on the nested 10 m grid.
  var bufferedRegion = region.buffer(60, 1);

  var beforeVV = before.select('VV')
    .clip(bufferedRegion).reproject(radarProjection);

  var afterVV = after.select('VV')
    .clip(bufferedRegion).reproject(radarProjection);

  var beforeValid10 = beforeVV.mask().gt(0).unmask(0, false);
  var afterValid10 = afterVV.mask().gt(0).unmask(0, false);

  var kernel = {
    radius: settings.medianRadiusMeters,
    units: 'meters'
  };

  var beforeSmooth = beforeVV.focalMedian(kernel);
  var afterSmooth = afterVV.focalMedian(kernel);

  var floodTest = afterSmooth.subtract(beforeSmooth)
    .lt(settings.vvChangeDb)
    .and(afterSmooth.lt(settings.aprilVvDb))
    .and(beforeSmooth.gt(settings.beforeVvDb));

  var radarValid10 = beforeValid10.and(afterValid10)
    .and(floodTest.mask().gt(0).unmask(0, false));

  var radarFlood10 = floodTest.updateMask(radarValid10)
    .rename('radar_flood_10m')
    .reproject(radarProjection);

  var radarFractions30 = ee.Image.cat([
    radarValid10.rename('radar_valid_fraction'),
    radarFlood10.unmask(0, false)
      .rename('radar_flooded_fraction')
  ]).toFloat().reproject(radarProjection)
    .reduceResolution({
      reducer: ee.Reducer.mean(),
      maxPixels: 64,
      bestEffort: false
    }).reproject(usdaProjection);

  var radarCoverage30 = radarFractions30
    .select('radar_valid_fraction');

  var radarFraction30 = radarFractions30
    .select('radar_flooded_fraction');

  var fullyObserved30 = radarCoverage30.gte(1 - tolerance);
  var radarFlooded30 = radarFraction30
    .gte(settings.radar30Cutoff);

  // 4. USDA-defined cropland and persistent-water exclusion.
  var usdaValid = usda.mask().gt(0).unmask(0, false);

  var usdaCropland = usda.eq(10).or(usda.eq(11))
    .unmask(0, false).and(usdaValid);

  var persistentWater = ee.Image(
    'JRC/GSW1_4/GlobalSurfaceWater'
  ).select('seasonality')
    .gte(10).unmask(0, false)
    .reproject(usdaProjection);

  var eligible30 = usdaCropland.and(persistentWater.not());
  var originalShared30 = eligible30.and(fullyObserved30);
  var usdaFlooded30 = usda.eq(11).unmask(0, false);

  // Baseline checks on the original native 30 m grid.
  var radarCounts = radarFractions30.multiply(9);

  var offNinths = radarCounts
    .subtract(radarCounts.round()).abs()
    .reduce(ee.Reducer.max()).gt(1e-5);

  var exceedsCoverage30 = radarFraction30
    .gt(radarCoverage30.add(tolerance));

  var baseline = ee.Image.cat([
    eligible30.rename('eligible_cropland_km2'),
    originalShared30.rename('original_shared_cropland_km2'),
    eligible30.and(fullyObserved30.not())
      .rename('radar_gap_km2'),
    usdaCropland.and(offNinths)
      .rename('fraction_not_in_ninths_km2'),
    usdaCropland.and(exceedsCoverage30)
      .rename('flood_exceeds_coverage_km2')
  ]).multiply(ee.Image.pixelArea().divide(1e6))
    .reduceRegion({
      reducer: ee.Reducer.sum(),
      geometry: region,
      crs: usdaGrid.crs,
      crsTransform: usdaGrid.transform,
      maxPixels: 1e8,
      tileScale: 4
    });

  print('02 Original 30 m baseline areas (km2)', baseline);
  print('Prior verified shared baseline (km2; reference only)',
    921.0290665317545);

  print('Settings and observation periods',
    settings,
    before.date().format('yyyy-MM-dd HH:mm:ss', 'UTC'),
    after.date().format('yyyy-MM-dd HH:mm:ss', 'UTC'),
    'NASA April 2–3; USDA April 4 label');

  // 5. Aggregate indicators, never original class numbers.
  // County membership is rasterized at 30 m before aggregation.
  var source30 = ee.Image.cat([
    eligible30.rename('eligible_crop_fraction'),
    originalShared30.rename('observed_crop_fraction'),
    originalShared30.and(radarFlooded30)
      .rename('s1_flood_crop_fraction'),
    eligible30.and(usdaFlooded30)
      .rename('usda_flood_crop_fraction')
  ]).toFloat()
    .reproject(usdaProjection)
    .clip(region)
    .unmask(0, false)
    .reproject(usdaProjection);

  var fractions = source30.reduceResolution({
    reducer: ee.Reducer.mean(),
    maxPixels: 1024,
    bestEffort: false
  }).reproject(nasaProjection);

  var cropFraction = fractions.select('eligible_crop_fraction');
  var observedCropFraction = fractions
    .select('observed_crop_fraction');

  var hasCrop = cropFraction.gt(0);

  var cropKm2 = cropFraction.multiply(
    ee.Image.pixelArea().divide(1e6)
  );

  var safeCropFraction = cropFraction.max(1e-12);

  var radarCoverage = observedCropFraction
    .divide(safeCropFraction);

  var s1Fraction = fractions.select('s1_flood_crop_fraction')
    .divide(safeCropFraction);

  var usdaFraction = fractions.select('usda_flood_crop_fraction')
    .divide(safeCropFraction);

  var enoughCrop = cropFraction
    .gte(settings.minCountyCroplandFraction);

  var fullRadarCoverage = radarCoverage
    .gte(1 - tolerance).and(hasCrop);

  print('03 Aggregated grid matches NASA (both true)',
    ee.Dictionary({
      same_crs: ee.Algorithms.IsEqual(
        fractions.projection().crs(),
        nasa.projection().crs()
      ),
      same_transform: ee.Algorithms.IsEqual(
        fractions.projection().transform(),
        nasa.projection().transform()
      )
    }));

  // 6. NASA classification and validity.
  // Only codes 0 and 3 enter the primary agreement domain.
  // Reference/recurring water is excluded separately.
  var nasaCode = nasa.unmask(255, false)
    .reproject(nasaProjection);

  var nasaValidFlag = nasaValidity.unmask(0, false)
    .eq(1).reproject(nasaProjection);

  var legalNasaClass = nasaCode.gte(0)
    .and(nasaCode.lte(3));

  var nasaUsable = nasaValidFlag.and(legalNasaClass);

  var nasaComparable = nasaUsable.and(
    nasaCode.eq(0).or(nasaCode.eq(3))
  );

  var nasaReference = nasaUsable.and(nasaCode.eq(1));
  var nasaRecurring = nasaUsable.and(nasaCode.eq(2));

  var shared = hasCrop.and(nasaComparable)
    .and(enoughCrop)
    .and(fullRadarCoverage);

  // Sequential exclusions.
  var excludedMissing = hasCrop.and(nasaUsable.not());

  var excludedLowCrop = hasCrop.and(nasaComparable)
    .and(enoughCrop.not());

  var excludedRadar = hasCrop.and(nasaComparable)
    .and(enoughCrop)
    .and(fullRadarCoverage.not());

  var sharedCropKm2 = cropKm2.multiply(shared);

  var s1Flag = s1Fraction
    .gte(settings.coarseFloodCutoff);

  var usdaFlag = usdaFraction
    .gte(settings.coarseFloodCutoff);

  var nasaFlag = nasaCode.eq(3);

  // 7. Eight mutually exclusive agreement categories.
  // S1 = 1; USDA = 2; NASA = 4.
  // Code 0 means all three products have valid negatives.
  var agreement = s1Flag
    .add(usdaFlag.multiply(2))
    .add(nasaFlag.multiply(4))
    .updateMask(shared)
    .rename('agreement')
    .toByte()
    .reproject(nasaProjection);

  // 8. Area estimates and pairwise agreement.
  var areaBands = [];

  function addWeighted(name, indicator, weight) {
    areaBands.push(
      indicator.unmask(0, false).toDouble()
        .multiply(weight).rename(name)
    );
  }

  addWeighted('eligible_crop_km2',
    ee.Image.constant(1), cropKm2);

  addWeighted('nasa_observed_crop_km2',
    nasaUsable, cropKm2);

  addWeighted('excluded_nasa_unavailable_km2',
    excludedMissing, cropKm2);

  addWeighted('excluded_reference_water_km2',
    nasaReference, cropKm2);

  addWeighted('excluded_recurring_flood_km2',
    nasaRecurring, cropKm2);

  addWeighted('excluded_low_cropland_km2',
    excludedLowCrop, cropKm2);

  addWeighted('excluded_incomplete_radar_km2',
    excludedRadar, cropKm2);

  addWeighted('shared_crop_km2',
    shared, cropKm2);

  addWeighted('s1_fine_classified_crop_km2',
    s1Fraction, sharedCropKm2);

  addWeighted('usda_fine_classified_crop_km2',
    usdaFraction, sharedCropKm2);

  addWeighted('s1_coarse_footprint_crop_km2',
    s1Flag, sharedCropKm2);

  addWeighted('usda_coarse_footprint_crop_km2',
    usdaFlag, sharedCropKm2);

  addWeighted('nasa_coarse_footprint_crop_km2',
    nasaFlag, sharedCropKm2);

  categories.forEach(function(category) {
    addWeighted(
      category.band,
      agreement.eq(category.code),
      cropKm2
    );
  });

  var pairs = [
    {name: 'S1_USDA', a: s1Flag, b: usdaFlag},
    {name: 'S1_NASA', a: s1Flag, b: nasaFlag},
    {name: 'USDA_NASA', a: usdaFlag, b: nasaFlag}
  ];

  pairs.forEach(function(pair) {
    addWeighted(
      pair.name + '_intersection_km2',
      pair.a.and(pair.b),
      sharedCropKm2
    );

    addWeighted(
      pair.name + '_union_km2',
      pair.a.or(pair.b),
      sharedCropKm2
    );
  });

  // Quality assurance indicators.
  var importedClassMask = nasa.mask()
    .unmask(0, false).gt(0);

  var nasaMaskMismatch = nasaValidFlag
    .neq(importedClassMask);

  var fractionError = cropFraction.lt(-tolerance)
    .or(cropFraction.gt(1 + tolerance))
    .or(radarCoverage.lt(-tolerance))
    .or(radarCoverage.gt(1 + tolerance))
    .or(s1Fraction.lt(-tolerance))
    .or(s1Fraction.gt(1 + tolerance))
    .or(usdaFraction.lt(-tolerance))
    .or(usdaFraction.gt(1 + tolerance));

  addWeighted('qa_nasa_mask_mismatch_km2',
    nasaMaskMismatch, cropKm2);

  addWeighted('qa_fraction_out_of_range_km2',
    fractionError, cropKm2);

  addWeighted('qa_bad_nasa_in_shared_km2',
    nasaComparable.not(), sharedCropKm2);

  addWeighted('qa_incomplete_radar_in_shared_km2',
    fullRadarCoverage.not(), sharedCropKm2);

  areaBands.push(
    shared.unmask(0, false)
      .rename('retained_nasa_cell_count')
  );

  // Use a padded envelope, not another county-boundary weight.
  var envelope = region.bounds(1).buffer(1000, 1);

  var totals = ee.Image.cat(areaBands).reduceRegion({
    reducer: ee.Reducer.sum(),
    geometry: envelope,
    crs: nasaGrid.crs,
    crsTransform: nasaGrid.transform,
    maxPixels: 1e8,
    tileScale: 4
  });

  function number(name) {
    return ee.Number(totals.get(name, 0));
  }

  function percent(part, whole) {
    return ee.Algorithms.If(
      whole.gt(0),
      part.divide(whole.max(1e-30)).multiply(100),
      'Undefined: no eligible area'
    );
  }

  var eligibleArea = number('eligible_crop_km2');
  var sharedArea = number('shared_crop_km2');

  print('04 Coverage and exclusion budget (km2; sequential exclusions)',
    totals.select([
      'eligible_crop_km2',
      'nasa_observed_crop_km2',
      'excluded_nasa_unavailable_km2',
      'excluded_reference_water_km2',
      'excluded_recurring_flood_km2',
      'excluded_low_cropland_km2',
      'excluded_incomplete_radar_km2',
      'shared_crop_km2',
      'retained_nasa_cell_count'
    ]));

  print('05 Eligible cropland coverage (%)',
    ee.Dictionary({
      nasa_observed_before_other_filters:
        percent(number('nasa_observed_crop_km2'), eligibleArea),
      final_shared: percent(sharedArea, eligibleArea)
    }));

  print('06 Area estimates on the SAME shared domain (km2)',
    totals.select([
      's1_fine_classified_crop_km2',
      'usda_fine_classified_crop_km2',
      's1_coarse_footprint_crop_km2',
      'usda_coarse_footprint_crop_km2',
      'nasa_coarse_footprint_crop_km2'
    ]));

  print('07 Eight-category eligible cropland areas (km2)',
    ee.FeatureCollection(
      categories.map(function(category) {
        return ee.Feature(null, {
          code: category.code,
          category: category.label,
          cropland_km2: number(category.band)
        });
      })
    ));

  print('08 Pairwise CROPLAND-AREA-WEIGHTED binary IoU',
    ee.FeatureCollection(
      pairs.map(function(pair) {
        var intersection = number(
          pair.name + '_intersection_km2'
        );
        var union = number(
          pair.name + '_union_km2'
        );

        return ee.Feature(null, {
          pair: pair.name,
          intersection_km2: intersection,
          union_km2: union,
          shared_cropland_km2: sharedArea,
          defined: union.gt(0),
          iou: ee.Algorithms.If(
            union.gt(0),
            intersection.divide(union.max(1e-30)),
            'Undefined: neither map flags inundation'
          )
        });
      })
    ));

  // 9. Conservation and mask checks.
  var categorySum = ee.Number(0);

  categories.forEach(function(category) {
    categorySum = categorySum.add(
      number(category.band)
    );
  });

  var exclusionSum = number('excluded_nasa_unavailable_km2')
    .add(number('excluded_reference_water_km2'))
    .add(number('excluded_recurring_flood_km2'))
    .add(number('excluded_low_cropland_km2'))
    .add(number('excluded_incomplete_radar_km2'));

  function sumCodes(codes) {
    var sum = ee.Number(0);

    codes.forEach(function(code) {
      sum = sum.add(number(categories[code].band));
    });

    return sum;
  }

  print('09 Conservation / mask checks (expect 0 or tiny residuals)',
    ee.Dictionary({
      category_sum_minus_shared_km2:
        categorySum.subtract(sharedArea),

      exclusion_budget_residual_km2:
        eligibleArea.subtract(exclusionSum)
          .subtract(sharedArea),

      s1_category_minus_direct_km2:
        sumCodes([1, 3, 5, 7])
          .subtract(number('s1_coarse_footprint_crop_km2')),

      usda_category_minus_direct_km2:
        sumCodes([2, 3, 6, 7])
          .subtract(number('usda_coarse_footprint_crop_km2')),

      nasa_category_minus_direct_km2:
        sumCodes([4, 5, 6, 7])
          .subtract(number('nasa_coarse_footprint_crop_km2')),

      nasa_mask_mismatch_km2:
        number('qa_nasa_mask_mismatch_km2'),

      fraction_out_of_range_km2:
        number('qa_fraction_out_of_range_km2'),

      bad_nasa_in_shared_km2:
        number('qa_bad_nasa_in_shared_km2'),

      incomplete_radar_in_shared_km2:
        number('qa_incomplete_radar_in_shared_km2')
    }));

  var rasterizedFineArea = source30
    .select('eligible_crop_fraction')
    .multiply(ee.Image.pixelArea().divide(1e6))
    .reduceRegion({
      reducer: ee.Reducer.sum(),
      geometry: envelope,
      crs: usdaGrid.crs,
      crsTransform: usdaGrid.transform,
      maxPixels: 1e8,
      tileScale: 4
    });

  var fineSupportArea = ee.Number(
    rasterizedFineArea.get('eligible_crop_fraction')
  );

  print('10 County boundary / aggregation diagnostics (km2)',
    ee.Dictionary({
      original_30m_eligible:
        baseline.get('eligible_cropland_km2'),

      rasterized_county_30m_support:
        fineSupportArea,

      aggregated_nasa_crop_support:
        eligibleArea,

      aggregation_minus_rasterized:
        eligibleArea.subtract(fineSupportArea),

      rasterized_minus_original_boundary:
        fineSupportArea.subtract(
          ee.Number(baseline.get('eligible_cropland_km2'))
        )
    }));

  print('11 Fractions on retained cells',
    ee.Image.cat([
      cropFraction.rename('crop_fraction'),
      radarCoverage.rename('radar_coverage'),
      s1Fraction.rename('s1_crop_flood_fraction'),
      usdaFraction.rename('usda_crop_flood_fraction')
    ]).updateMask(shared).reduceRegion({
      reducer: ee.Reducer.minMax(),
      geometry: envelope,
      crs: nasaGrid.crs,
      crsTransform: nasaGrid.transform,
      maxPixels: 1e8,
      tileScale: 4
    }));

  print('Interpretation: IoU uses thresholded NASA-cell labels weighted by eligible cropland,');
  print('not subpixel truth. Fine-area and coarse-footprint estimates need not be equal.');
  print('If shared_crop_km2 is zero, no agreement result is interpretable.');

  // 10. Colorblind-friendly display.
  // Analytical masks and calculations above remain unchanged.
  var excludedColors = {
    unavailable: '888888',
    referenceWater: '332288',
    lowCropland: 'E6D2AA',
    radarGap: 'D62728'
  };

  Map.setOptions('SATELLITE');
  Map.centerObject(county, 9);

  Map.addLayer(
    excludedMissing.selfMask().clip(region),
    {palette: [excludedColors.unavailable]},
    'Excluded: NASA unavailable', true, 0.95
  );

  Map.addLayer(
    nasaReference.or(nasaRecurring)
      .and(hasCrop).selfMask().clip(region),
    {palette: [excludedColors.referenceWater]},
    'Excluded: reference / recurring water', true, 0.95
  );

  Map.addLayer(
    excludedLowCrop.selfMask().clip(region),
    {palette: [excludedColors.lowCropland]},
    'Excluded: less than 50% eligible county cropland',
    true, 0.90
  );

  Map.addLayer(
    excludedRadar.selfMask().clip(region),
    {palette: [excludedColors.radarGap]},
    'Excluded: incomplete radar coverage', true, 0.95
  );

  Map.addLayer(
    agreement.clip(region),
    {
      min: 0,
      max: 7,
      palette: categories.map(function(category) {
        return category.color;
      })
    },
    'Three-map agreement (retained cropland cells)',
    true, 1.0
  );

  // Optional diagnostic layers.
  Map.addLayer(
    s1Fraction.updateMask(shared).clip(region),
    {min: 0, max: 1, palette: ['FFFFFF', '0072B2']},
    'S1 cropland flooded fraction', false
  );

  Map.addLayer(
    usdaFraction.updateMask(shared).clip(region),
    {min: 0, max: 1, palette: ['FFFFFF', '0072B2']},
    'USDA cropland flooded fraction', false
  );

  Map.addLayer(
    nasaCode.updateMask(nasaUsable).clip(region),
    {
      min: 0,
      max: 3,
      palette: [
        'F0E7C8', '332288', 'CC79A7', '0072B2'
      ]
    },
    'Original NASA classes (all observed; optional)',
    false
  );

  // County boundary.
  Map.addLayer(
    county.style({
      color: 'FFFFFF',
      fillColor: '00000000',
      width: 2
    }),
    {},
    'Richardson County boundary',
    true
  );

  // 11. Map title.
  var title = ui.Panel({
    style: {
      position: 'top-left',
      padding: '12px',
      backgroundColor: 'FFFFFF'
    }
  });

  title.add(ui.Label(
    'Three-Map Agricultural Flood Agreement',
    {
      fontSize: '16px',
      fontWeight: 'bold',
      color: '#222222',
      margin: '0 0 6px 0'
    }
  ));

  title.add(ui.Label(
    'Richardson County, Nebraska',
    {
      fontSize: '13px',
      color: '#444444',
      margin: '0 0 4px 0'
    }
  ));

  title.add(ui.Label(
    'NASA Apr 2-3; Sentinel-1 / USDA Apr 4 (UTC / label)',
    {
      fontSize: '11px',
      color: '#666666',
      margin: '0'
    }
  ));

  Map.add(title);

  // 12. Colorblind-friendly legend.
  var legend = ui.Panel({
    style: {
      position: 'bottom-left',
      padding: '10px',
      backgroundColor: 'FFFFFF',
      width: '295px'
    }
  });

  legend.add(ui.Label(
    'Flood-detection agreement',
    {
      fontSize: '14px',
      fontWeight: 'bold',
      margin: '0 0 5px 0'
    }
  ));

  legend.add(ui.Label(
    'Retained cells with all three products comparable',
    {
      fontSize: '10px',
      color: '#555555',
      margin: '0 0 7px 0'
    }
  ));

  function legendRow(label, color) {
    legend.add(ui.Panel([
      ui.Label('', {
        backgroundColor: '#' + color,
        padding: '7px',
        margin: '2px 8px 2px 0'
      }),
      ui.Label(label, {
        fontSize: '11px',
        color: '#333333',
        margin: '2px 0'
      })
    ], ui.Panel.Layout.Flow('horizontal')));
  }

  // Eight valid agreement categories.
  categories.forEach(function(category) {
    legendRow(category.label, category.color);
  });

  legend.add(ui.Label(
    'Excluded from agreement calculation',
    {
      fontSize: '12px',
      fontWeight: 'bold',
      margin: '8px 0 4px 0'
    }
  ));

  legendRow(
    'NASA unavailable',
    excludedColors.unavailable
  );

  legendRow(
    'Reference / recurring water',
    excludedColors.referenceWater
  );

  legendRow(
    'Less than 50% eligible cropland',
    excludedColors.lowCropland
  );

  legendRow(
    'Incomplete radar coverage',
    excludedColors.radarGap
  );

  Map.add(legend);
}
