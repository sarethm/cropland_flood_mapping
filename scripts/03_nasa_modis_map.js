
/*
=================================================
NASA MODIS AGRICULTURAL INUNDATION MAP
Richardson County, Nebraska
2019 Midwest Floods

Colorblind-Friendly Presentation Version

NASA product:
MCDWD_L3 Flood_2Day_250m
April 2-3, 2019

Colors:
Blue        = Potential inundation
Pale beige  = Eligible cropland
Dark indigo = Persistent/reference water
Gray        = NASA unavailable
Pink        = Recurring flooding

IMPORTANT:
- This is an individual NASA map.
- It does not calculate three-map agreement.
- NASA classification values are unchanged.
- At least 50% of each NASA cell must be
  eligible county cropland for NASA overlays.
- This is a visualization, not an independent
  estimate of flooded cropland area.
=================================================
*/


// ===============================================
// 1. COLORBLIND-FRIENDLY COLORS
// ===============================================

var floodColor = '0072B2';
var cropColor = 'F0E7C8';
var waterColor = '332288';
var recurringColor = 'CC79A7';
var missingColor = '888888';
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


// ===============================================
// 3. USDA CROPLAND MASK
// ===============================================

var usda = ee.Image(
  'projects/remote-sensing-class-506720/assets/Missouri_Flood_20190404'
).select(0);

var usdaProjection = usda.projection();

// USDA classes:
// 10 = Non-inundated cropland
// 11 = Inundated cropland

var usdaCropland = usda.eq(10)
  .or(usda.eq(11));


// ===============================================
// 4. PERSISTENT WATER EXCLUSION
// ===============================================

// Same JRC persistent-water exclusion
// used in the Sentinel-1 and USDA maps.

var persistentWater = ee.Image(
  'JRC/GSW1_4/GlobalSurfaceWater'
)
.select('seasonality')
.unmask(0)
.gte(10);

// Eligible cropland excludes persistent water.

var cropland = usdaCropland
  .and(persistentWater.not())
  .clip(region);


// ===============================================
// 5. NASA MODIS ASSETS
// ===============================================

var classAsset = ee.Image(
  'projects/remote-sensing-class-506720/assets/NASA_MODIS_20190403_2Day_h08v04_class'
);

var validAsset = ee.Image(
  'projects/remote-sensing-class-506720/assets/NASA_MODIS_20190403_2Day_h08v04_valid'
);

var nasaClass = classAsset
  .select([0])
  .rename('nasa_class');

var nasaValid = validAsset
  .select([0])
  .rename('nasa_valid');

var nasaProjection = nasaClass.projection();


// ===============================================
// 6. AGGREGATE CROPLAND TO NASA GRID
// ===============================================

// NASA pixels are coarser than USDA pixels.
//
// Calculate the eligible county-cropland
// fraction within each NASA cell.

var crop30m = cropland
  .unmask(0, false)
  .reproject(usdaProjection)
  .clip(region)
  .unmask(0, false)
  .reproject(usdaProjection);

var cropFraction = crop30m
  .toFloat()
  .reduceResolution({
    reducer: ee.Reducer.mean(),
    maxPixels: 1024,
    bestEffort: false
  })
  .reproject(nasaProjection);

// Keep cells with at least 50% eligible
// county cropland for NASA classification
// overlays.

var enoughCropland = cropFraction.gte(0.50);


// ===============================================
// 7. NASA CLASSIFICATIONS
// ===============================================

// Original NASA classification codes:
//
// 0 = Observed non-water
// 1 = Reference water
// 2 = Recurring flooding
// 3 = Unusual flooding
// 255 = Missing / unavailable

var nasaCode = nasaClass
  .unmask(255, false);

var validObservation = nasaValid
  .unmask(0, false)
  .eq(1);

// Exclude missing and invalid observations.

var usableNASA = validObservation
  .and(nasaCode.gte(0))
  .and(nasaCode.lte(3));


// ===============================================
// 8. PREPARE DISPLAY LAYERS
// ===============================================

// NASA Class 3: unusual flooding

var nasaFlood = nasaCode.eq(3)
  .and(usableNASA)
  .and(enoughCropland)
  .selfMask()
  .clip(region);


// NASA Class 1: reference water

var nasaReferenceWater = nasaCode.eq(1)
  .and(usableNASA)
  .and(enoughCropland)
  .selfMask()
  .clip(region);


// NASA Class 2: recurring flooding

var nasaRecurring = nasaCode.eq(2)
  .and(usableNASA)
  .and(enoughCropland)
  .selfMask()
  .clip(region);


// Unavailable NASA observations
// within cells meeting the cropland threshold.

var nasaMissing = usableNASA.not()
  .and(enoughCropland)
  .selfMask()
  .clip(region);


// ===============================================
// 9. MAP DISPLAY
// ===============================================

Map.setOptions('SATELLITE');

Map.centerObject(county, 9);


// Eligible cropland background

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


// NASA unavailable

Map.addLayer(
  nasaMissing,
  {
    palette: [missingColor]
  },
  'NASA unavailable observations',
  true,
  0.95
);


// NASA reference water

Map.addLayer(
  nasaReferenceWater,
  {
    palette: [waterColor]
  },
  'NASA reference water',
  true,
  0.95
);


// NASA recurring flooding

Map.addLayer(
  nasaRecurring,
  {
    palette: [recurringColor]
  },
  'NASA recurring flooding',
  true,
  0.95
);


// NASA potential inundation

Map.addLayer(
  nasaFlood,
  {
    palette: [floodColor]
  },
  'NASA potential agricultural inundation',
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
    'NASA MODIS Agricultural Inundation',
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
    'April 2-3, 2019 | ~250 m nominal',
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


// Reusable legend function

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


// Map legend entries

legendItem(
  floodColor,
  'Potential inundation (NASA Class 3)'
);

legendItem(
  cropColor,
  'Eligible cropland'
);

legendItem(
  waterColor,
  'Persistent / reference water'
);

legendItem(
  missingColor,
  'NASA unavailable'
);

legendItem(
  recurringColor,
  'Recurring flooding (Class 2)'
);

Map.add(legend);


// ===============================================
// 12. CONSOLE CHECKS
// ===============================================

print(
  'Study area:',
  county
);

print(
  'USDA cropland asset:',
  usda
);

print(
  'NASA class asset:',
  nasaClass
);

print(
  'NASA validity asset:',
  nasaValid
);

print(
  'NASA projection:',
  nasaProjection
);

print(
  'Cropland threshold:',
  'At least 50% of each NASA cell'
);

print(
  'NASA observation period:',
  'April 2-3, 2019'
);

print(
  'Important:',
  'NASA Class 3 indicates unusual flooding ' +
  'within a coarse satellite pixel. ' +
  'It does not identify exactly which ' +
  'cropland areas inside that pixel flooded.'
);
