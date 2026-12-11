
/*
=================================================
USDA AGRICULTURAL INUNDATION MAP
Richardson County, Nebraska
April 4, 2019

Colorblind-Friendly Presentation Version

Colors:
Blue       = Potentially inundated cropland
Pale beige = Other eligible cropland
Indigo     = Persistent surface water
White      = County boundary

IMPORTANT:
This script displays the original USDA
inundation classes. Only visualization
settings have been updated.
=================================================
*/


// ===============================================
// 1. COLORBLIND-FRIENDLY COLORS
// ===============================================

var floodColor = '0072B2';
var cropColor = 'F0E7C8';
var waterColor = '332288';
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
// 3. LOAD USDA FLOOD PRODUCT
// ===============================================

var usda = ee.Image(
  'projects/remote-sensing-class-506720/assets/Missouri_Flood_20190404'
).select(0);

// USDA classes:
// 10 = Non-inundated cropland
// 11 = Inundated cropland


// ===============================================
// 4. EXCLUDE PERSISTENT WATER
// ===============================================

var persistentWater = ee.Image(
  'JRC/GSW1_4/GlobalSurfaceWater'
)
.select('seasonality')
.unmask(0)
.gte(10);


// ===============================================
// 5. ELIGIBLE CROPLAND
// ===============================================

var cropland = usda.eq(10)
  .or(usda.eq(11))
  .and(persistentWater.not())
  .clip(region);


// ===============================================
// 6. USDA INUNDATED CROPLAND
// ===============================================

var floodedCropland = usda.eq(11)
  .and(cropland)
  .selfMask()
  .clip(region);


// ===============================================
// 7. MAP DISPLAY
// ===============================================

Map.setOptions('SATELLITE');

Map.centerObject(county, 9);


// Eligible cropland: pale beige
Map.addLayer(
  cropland.selfMask(),
  {
    palette: [cropColor]
  },
  'Eligible cropland',
  true,
  0.65
);


// Persistent surface water: dark indigo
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


// USDA potential inundation: blue
Map.addLayer(
  floodedCropland,
  {
    palette: [floodColor]
  },
  'USDA potential inundation (30 m)',
  true,
  1.0
);


// County boundary: white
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
// 8. MAP TITLE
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
    'USDA Agricultural Inundation',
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
    'April 4, 2019 | 30 m',
    {
      fontSize: '12px',
      color: '#666666',
      margin: '0'
    }
  )
);

Map.add(title);


// ===============================================
// 9. MAP LEGEND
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


// Legend entries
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

Map.add(legend);


// ===============================================
// 10. CONSOLE CHECKS
// ===============================================

print('Study area:', county);

print('USDA flood image:', usda);

print(
  'USDA inundation layer:',
  floodedCropland
);

print(
  'USDA projection:',
  usda.projection()
);
