var aoi = ee.Geometry.Point([79.42, 13.63]).buffer(8000);   // temporary test circle
Map.centerObject(aoi, 11);
var USABLE = [
  '2022-03-22','2022-03-30','2022-04-07','2022-04-15','2022-05-01','2022-05-17',
  '2023-03-01','2023-04-02','2023-04-10','2023-04-18','2023-04-26','2023-05-04','2023-05-20',
  '2024-03-03','2024-03-11','2024-03-19','2024-03-27','2024-04-04','2024-04-20',
  '2024-04-28','2024-05-06','2024-05-14','2024-05-30',
  '2025-03-06','2025-03-14','2025-03-30','2025-04-07','2025-04-23','2025-05-09'
];

// ---- Cloud / saturation mask, LST in Celsius ----
function maskLandsat(img) {
  img = ee.Image(img);
  var qa = img.select('QA_PIXEL');
  var clear = qa.bitwiseAnd(1 << 1).eq(0)
    .and(qa.bitwiseAnd(1 << 2).eq(0))
    .and(qa.bitwiseAnd(1 << 3).eq(0))
    .and(qa.bitwiseAnd(1 << 4).eq(0));
  var unsat = img.select('QA_RADSAT').eq(0);
  var lst = img.select('ST_B10').multiply(0.00341802).add(149.0).subtract(273.15)
    .rename('LST_C');
  return ee.Image(lst.updateMask(clear).updateMask(unsat));
}

// ---- One merged image per date ----
var landsat = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
  .filterBounds(aoi)
  .filter(ee.Filter.eq('PROCESSING_LEVEL', 'L2SP'));

var byDate = ee.ImageCollection(ee.List(USABLE).map(function (d) {
  var start = ee.Date(d);
  var day = landsat.filterDate(start, start.advance(1, 'day'));
  return ee.Image(ee.ImageCollection(day.map(maskLandsat)).mosaic()).set('date', d);
}));
print('Dates used:', byDate.size());

// ---- Valid observations per pixel (0 = never valid) ----
var nValid = byDate.select('LST_C').count().unmask(0).clip(aoi).rename('n_valid');

// ---- Console summary ----
var summary = nValid.reduceRegion({
  reducer: ee.Reducer.min()
    .combine(ee.Reducer.percentile([5, 50]), '', true)
    .combine(ee.Reducer.max(), '', true),
  geometry: aoi, scale: 30, maxPixels: 1e9
});
print('Valid dates per pixel (min, p5, median, max):', summary);

var hist = nValid.reduceRegion({
  reducer: ee.Reducer.fixedHistogram(0, 30, 30),
  geometry: aoi, scale: 30, maxPixels: 1e9
});
print('Histogram [value, pixels], 0 to 29 dates:', hist.get('n_valid'));

var fracLow = nValid.lt(5).reduceRegion({
  reducer: ee.Reducer.mean(), geometry: aoi, scale: 30, maxPixels: 1e9
});
var fracZero = nValid.eq(0).reduceRegion({
  reducer: ee.Reducer.mean(), geometry: aoi, scale: 30, maxPixels: 1e9
});
print('Share of pixels with fewer than 5 valid dates:', fracLow.get('n_valid'));
print('Share of pixels never valid (0 dates):', fracZero.get('n_valid'));

// ---- Map ----
Map.addLayer(nValid, {min: 0, max: 29, palette: ['red', 'yellow', 'green']},
  'Valid dates per pixel (0-29)');
Map.addLayer(nValid.eq(0).selfMask(), {palette: ['black']}, 'Never valid (0 dates)');
