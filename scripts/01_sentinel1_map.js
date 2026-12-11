
/*
=================================================
SENTINEL-1 AGRICULTURAL INUNDATION MAP
Richardson County, Nebraska
2019 Midwest Floods

Colorblind-Friendly Presentation Version

Methods:
- Sentinel-1 VV change detection at 10 m
- Aggregation to USDA 30 m grid
- 5-of-9 majority rule
- Full paired radar coverage
- Persistent water exclusion

Expected inundation area: approximately 21.89 km2

IMPORTANT:
This script recreates the Sentinel-1 classification.
Check the computed result against the original
verified research output before publication.
=================================================
*/


// ===============================================
// 1. COLORBLIND-FRIENDLY COLORS
// ===============================================

var floodColor = '0072B2';
var cropColor = 'F0E7C8';
var waterColor = '332288';
var noRadarColor = '888888';
var boundaryColor = 'FFFFFF';


// ===============================================
// 2. STUDY AREA
// ===============================================

var county = ee.FeatureCollection(
  'TIGER/2018/Counties'
).filter(
  ee.Filter.eq('GEOID', '31147')
);

var region = county.geometry();

// 60 m buffer for radar smoothing near boundaries
var processingRegion = region.buffer(60);


// ===============================================
// 3. USDA CROPLAND AND 30 m GRID
// ===============================================

var usda = ee.Image(
  'projects/remote-sensing-class-506720/assets/Missouri_Flood_20190404'
).select(0);

var usdaProj = usda.projection();

var fineProj = usdaProj.atScale(10);

// Persistent surface water exclusion
var persistentWater = ee.Image(
  'JRC/GSW1_4/GlobalSurfaceWater'
)
.select('seasonality')
.unmask(0)
.gte(10);

// USDA:
// 10 = Non-inundated cropland
// 11 = Inundated cropland

var cropland = usda.eq(10)
  .or(usda.eq(11))
  .and(persistentWater.not())
  .clip(region);


// ===============================================
// 4. SENTINEL-1 IMAGERY
// ===============================================

var s1 = ee.ImageCollection('COPERNICUS/S1_GRD')
  .filterBounds(processingRegion)
  .filter(ee.Filter.eq('instrumentMode', 'IW'))
  .filter(
    ee.Filter.eq(
      'orbitProperties_pass',
      'ASCENDING'
    )
  )
  .filter(
    ee.Filter.eq(
      'relativeOrbitNumber_start',
      136
    )
  )
  .filter(
    ee.Filter.listContains(
      'transmitterReceiverPolarisation',
      'VV'
    )
  )
  .select('VV');

// October 6, 2018
var beforeCollection = s1.filterDate(
  '2018-10-06T00:20:00',
  '2018-10-06T00:23:00'
);

// April 4, 2019 (UTC)
var afterCollection = s1.filterDate(
  '2019-04-04T00:20:00',
  '2019-04-04T00:23:00'
);

print(
  'October scene count:',
  beforeCollection.size()
);

print(
  'April scene count:',
  afterCollection.size()
);

var before = ee.Image(beforeCollection.first());
var after = ee.Image(afterCollection.first());

print(
  'October scene:',
  before.get('system:index')
);

print(
  'April scene:',
  after.get('system:index')
);


// ===============================================
// 5. PREPARE 10 m VV IMAGES
// ===============================================

var before10m = before
  .clip(processingRegion)
  .reproject({crs: fineProj});

var after10m = after
  .clip(processingRegion)
  .reproject({crs: fineProj});

// 30 m radius median smoothing
var beforeVV = before10m.focal_median({
  radius: 30,
  kernelType: 'circle',
  units: 'meters'
});

var afterVV = after10m.focal_median({
  radius: 30,
  kernelType: 'circle',
  units: 'meters'
});


// ===============================================
// 6. 10 m FLOOD CLASSIFICATION
// ===============================================

// Change in VV backscatter
var vvChange = afterVV.subtract(beforeVV);

// Pixels observed on both dates
var valid10m = beforeVV.mask()
  .and(afterVV.mask())
  .unmask(0)
  .rename('valid10m');

// Established VV thresholds
var flood10m = vvChange.lt(-3)
  .and(afterVV.lt(-15))
  .and(beforeVV.gt(-17))
  .and(valid10m)
  .rename('flood10m');

// Zero-fill for the aggregation numerator only
var floodIndicator10m = flood10m.unmask(0);


// ===============================================
// 7. AGGREGATE TO USDA 30 m GRID
// ===============================================

// Fraction observed at 10 m
var validFrac30m = valid10m
  .reduceResolution({
    reducer: ee.Reducer.mean(),
    maxPixels: 1024
  })
  .reproject({crs: usdaProj});

// Fraction classified as flooded
var floodFrac30m = floodIndicator10m
  .reduceResolution({
    reducer: ee.Reducer.mean(),
    maxPixels: 1024
  })
  .reproject({crs: usdaProj});


// ===============================================
// 8. FINAL 30 m CLASSIFICATION
// ===============================================

// At least 5 of 9 smaller pixels flagged
var majorityFlood = floodFrac30m.gte(0.5);

// Full radar coverage required
var fullRadarCoverage = validFrac30m.gte(
  1 - 0.000001
);

// Final binary inundation classification
var sentinelFlood30m = majorityFlood
  .and(fullRadarCoverage)
  .updateMask(cropland)
  .rename('sentinel_flood_30m')
  .clip(region);

// Display only flooded pixels
var inundatedDisplay = sentinelFlood30m
  .selfMask();

// Optional radar gap visualization
var noRadar = fullRadarCoverage.not()
  .updateMask(cropland)
  .selfMask()
  .clip(region);


// ===============================================
// 9. MAP DISPLAY
// ===============================================

Map.setOptions('SATELLITE');

Map.centerObject(county, 9);

// Eligible cropland
Map.addLayer(
  cropland.selfMask(),
  {
    palette: [cropColor]
  },
  'Eligible cropland',
  true,
  0.65
);

// Persistent surface water
Map.addLayer(
  persistentWater.selfMask()
    .clip(region.buffer(3000)),
  {
    palette: [waterColor]
  },
  'Persistent surface water',
  true,
  0.95
);

// Incomplete radar coverage
Map.addLayer(
  noRadar,
  {
    palette: [noRadarColor]
  },
  'Incomplete radar coverage',
  false,
  0.85
);

// Sentinel-1 potential inundation
Map.addLayer(
  inundatedDisplay,
  {
    palette: [floodColor]
  },
  'Sentinel-1 potential inundation (30 m)',
  true,
  1.0
);

// County boundary
Map.addLayer(
  county.style({
    color: boundaryColor,
    fillColor: '00000000',
    width: 2
  }),
  {},
  'Richardson County boundary',
  true
);


// ===============================================
// 10. MAP TITLE
// ===============================================

var title = ui.Panel({
  style: {
    position: 'top-left',
    padding: '12px',
    backgroundColor: 'FFFFFF'
  }
});

title.add(
  ui.Label(
    'Sentinel-1 Agricultural Inundation',
    {
      fontSize: '17px',
      fontWeight: 'bold',
      color: '#222222',
      margin: '0 0 6px 0'
    }
  )
);

title.add(
  ui.Label(
    'Richardson County, Nebraska',
    {
      fontSize: '13px',
      color: '#444444',
      margin: '0 0 4px 0'
    }
  )
);

title.add(
  ui.Label(
    'October 2018 vs. April 2019 | 30 m',
    {
      fontSize: '12px',
      color: '#666666',
      margin: '0'
    }
  )
);

Map.add(title);


// ===============================================
// 11. MAP LEGEND
// ===============================================

var legend = ui.Panel({
  style: {
    position: 'bottom-left',
    padding: '12px',
    backgroundColor: 'FFFFFF'
  }
});

legend.add(
  ui.Label(
    'Map Legend',
    {
      fontSize: '15px',
      fontWeight: 'bold',
      color: '#222222',
      margin: '0 0 10px 0'
    }
  )
);

function legendItem(color, name) {

  var colorBox = ui.Label('', {
    backgroundColor: '#' + color,
    padding: '9px',
    margin: '0 10px 6px 0'
  });

  var description = ui.Label(name, {
    fontSize: '12px',
    color: '#333333',
    margin: '0 0 6px 0'
  });

  legend.add(
    ui.Panel(
      [colorBox, description],
      ui.Panel.Layout.Flow('horizontal')
    )
  );
}

legendItem(
  floodColor,
  'Potentially inundated cropland'
);

legendItem(
  cropColor,
  'Other eligible cropland'
);

legendItem(
  waterColor,
  'Persistent surface water'
);

legendItem(
  noRadarColor,
  'Incomplete radar coverage (optional)'
);

Map.add(legend);


// ===============================================
// 12. NUMERICAL CHECKS
// ===============================================

// Calculate flood area in square kilometers
var floodAreaImage = ee.Image.pixelArea()
  .divide(1e6)
  .multiply(sentinelFlood30m.unmask(0))
  .updateMask(cropland)
  .rename('flood_area_km2');

var floodArea = floodAreaImage.reduceRegion({
  reducer: ee.Reducer.sum(),
  geometry: region,
  crs: usdaProj,
  maxPixels: 1e9,
  tileScale: 4
});

print(
  'Presentation Sentinel-1 area (km2):',
  floodArea
);

print(
  'Verified research area to compare (km2):',
  21.889189
);

print('USDA projection:', usdaProj);

print('10 m projection:', fineProj);

print(
  '30 m flood classification:',
  sentinelFlood30m
);
