var aoi = ee.Geometry.Point([79.42, 13.63]).buffer(8000);
var YEARS = [2022, 2023, 2024, 2025];
var START_MD = '-03-01', END_MD = '-06-01';   // March–May (end date exclusive)
Map.centerObject(aoi, 11);
Map.addLayer(aoi, {color: 'red'}, 'AOI');

// ---------------- LANDSAT 8 + 9 ----------------
// QA_PIXEL bits: 1 dilated cloud, 2 cirrus, 3 cloud, 4 cloud shadow
function maskLandsat(img) {
  img = ee.Image(img);                                   // FIX
  var qa = img.select('QA_PIXEL');
  var clear = qa.bitwiseAnd(1 << 1).eq(0)
    .and(qa.bitwiseAnd(1 << 2).eq(0))
    .and(qa.bitwiseAnd(1 << 3).eq(0))
    .and(qa.bitwiseAnd(1 << 4).eq(0));
  var unsat = img.select('QA_RADSAT').eq(0);
  var lst = img.select('ST_B10').multiply(0.00341802).add(149.0).subtract(273.15)
    .rename('LST_C');
  return ee.Image(lst.updateMask(clear).updateMask(unsat)   // FIX
    .copyProperties(img, ['system:time_start', 'SPACECRAFT_ID', 'CLOUD_COVER']));
}

function landsatYear(y) {
  var s = ee.Date(y + START_MD), e = ee.Date(y + END_MD);
  var col = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
    .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
    .filterBounds(aoi).filterDate(s, e)
    .filter(ee.Filter.eq('PROCESSING_LEVEL', 'L2SP'));
  return col;
}

// Per-scene stats: valid-pixel fraction and median LST inside AOI
function sceneStats(raw) {
  raw = ee.Image(raw);                                   // FIX
  var img = ee.Image(maskLandsat(raw));                  // FIX
  var stats = img.reduceRegion({
    reducer: ee.Reducer.count().combine(ee.Reducer.median(), '', true),
    geometry: aoi, scale: 30, maxPixels: 1e9
  });
  var total = ee.Image.constant(1).reduceRegion({
    reducer: ee.Reducer.count(), geometry: aoi, scale: 30, maxPixels: 1e9
  }).get('constant');
  return ee.Feature(null, {
    date: raw.date().format('YYYY-MM-dd'),
    sensor: raw.get('SPACECRAFT_ID'),
    scene_cloud_cover: raw.get('CLOUD_COVER'),
    valid_frac: ee.Number(stats.get('LST_C_count')).divide(total),
    median_lst_c: stats.get('LST_C_median')
  });
}

var allScenes = ee.FeatureCollection([]);
YEARS.forEach(function (y) {
  var col = landsatYear(y);
  var fc = ee.FeatureCollection(col.map(sceneStats));
  var usable = fc.filter(ee.Filter.gte('valid_frac', 0.7));
  print('Landsat ' + y + ' | scenes:', col.size(), '| usable (≥70% clear):', usable.size());
  allScenes = allScenes.merge(fc);
});
print('Per-scene Landsat stats (all years):', allScenes);

Export.table.toDrive({
  collection: allScenes,
  description: 'tirupati_landsat_scene_stats_MarMay_2022_2025',
  folder: '03_Heat_Data_Person_A',
  fileFormat: 'CSV'
});

// Quick visual: median LST composite for 2024 (sanity check only)
var lst2024 = ee.ImageCollection(landsatYear(2024).map(maskLandsat))   // FIX
  .median().clip(aoi);
Map.addLayer(lst2024, {min: 30, max: 55, palette: ['blue', 'yellow', 'red']}, 'LST 2024 median (°C)');

// ---------------- SENTINEL-2 (Cloud Score+) ----------------
var csPlus = ee.ImageCollection('GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED');
var CS_THRESHOLD = 0.6;  // higher = stricter; common starting value, tune after inspection

function s2Year(y) {
  var s = ee.Date(y + START_MD), e = ee.Date(y + END_MD);
  return ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
    .filterBounds(aoi).filterDate(s, e)
    .linkCollection(csPlus, ['cs_cdf']);
}

YEARS.forEach(function (y) {
  var col = s2Year(y);
  print('Sentinel-2 ' + y + ' | scenes:', col.size());
});

var s2_2024 = ee.ImageCollection(s2Year(2024).map(function (img) {   // FIX
    img = ee.Image(img);
    return img.updateMask(img.select('cs_cdf').gte(CS_THRESHOLD));
  }))
  .median().clip(aoi);
var ndvi = s2_2024.normalizedDifference(['B8', 'B4']).rename('NDVI');
Map.addLayer(ndvi, {min: 0, max: 0.8, palette: ['brown', 'yellow', 'green']}, 'NDVI 2024');
