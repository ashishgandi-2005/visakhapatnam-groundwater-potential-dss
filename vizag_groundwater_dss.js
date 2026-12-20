// VISAKHAPATNAM 25-YEAR GROUNDWATER POTENTIAL DSS (2001–2026)
// 6-Factor AHP | 26-Year OLS Trend | Priority Recharge Zones | Live Weights
var aoi = ee.FeatureCollection('projects/tidy-fort-494905-s0/assets/Visakhapatnam');
var aoiGeom = aoi.geometry();
var outline = ee.Image().byte().paint({featureCollection: aoi, color: 1, width: 2});

// 1. STATIC HYDROGEOLOGICAL FACTORS (30m & 250m)
var dem = ee.Image('USGS/SRTMGL1_003').clip(aoi);
var slope = ee.Terrain.slope(dem);
var slopeScore = ee.Image(1).subtract(slope.unitScale(0, 30).clamp(0, 1)).rename('Slope');

// Soil Sand Fraction at 30cm depth (higher sand % = higher infiltration permeability)
var soilSand = ee.Image('OpenLandMap/SOL/SOL_SAND-WFRACTION_USDA-3A1A1A_M/v02')
  .select('b30').unmask(40).clip(aoi);
var soilScore = soilSand.unitScale(15, 75).clamp(0, 1).rename('Soil');

// 2. LANDSAT C2 HARMONIZATION (2001–2026) + CHIRPS RAINFALL
function maskC2(img) {
  var qa = img.select('QA_PIXEL');
  var mask = qa.bitwiseAnd(1 << 3).eq(0).and(qa.bitwiseAnd(1 << 4).eq(0));
  return img.updateMask(mask);
}

function prepL57(img) {
  var s = maskC2(img).select(['SR_B2', 'SR_B3', 'SR_B4', 'SR_B5']).multiply(0.0000275).add(-0.2);
  return s.normalizedDifference(['SR_B4', 'SR_B3']).rename('NDVI')
    .addBands(s.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDBI'))
    .addBands(s.normalizedDifference(['SR_B2', 'SR_B5']).rename('MNDWI'))
    .copyProperties(img, ['system:time_start']);
}

function prepL89(img) {
  var s = maskC2(img).select(['SR_B3', 'SR_B4', 'SR_B5', 'SR_B6']).multiply(0.0000275).add(-0.2);
  return s.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI')
    .addBands(s.normalizedDifference(['SR_B6', 'SR_B5']).rename('NDBI'))
    .addBands(s.normalizedDifference(['SR_B3', 'SR_B6']).rename('MNDWI'))
    .copyProperties(img, ['system:time_start']);
}

var l5 = ee.ImageCollection('LANDSAT/LT05/C02/T1_L2')
  .filterBounds(aoi).filterDate('2001-01-01', '2011-12-31').map(prepL57);
var l7 = ee.ImageCollection('LANDSAT/LE07/C02/T1_L2')
  .filterBounds(aoi)
  .filter(ee.Filter.or(
    ee.Filter.date('2001-01-01', '2003-05-30'),
    ee.Filter.date('2012-01-01', '2012-12-31')
  )).map(prepL57);
var l8 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .filterBounds(aoi).filterDate('2013-01-01', '2026-12-31').map(prepL89);
var l9 = ee.ImageCollection('LANDSAT/LC09/C02/T1_L2')
  .filterBounds(aoi).filterDate('2022-01-01', '2026-12-31').map(prepL89);

var landsatAll = l5.merge(l7).merge(l8).merge(l9)
  .filter(ee.Filter.calendarRange(1, 4, 'month'));
var chirps = ee.ImageCollection('UCSB-CHG/CHIRPS/DAILY').filterBounds(aoi);

// Pre-build normalized annual factor stack (computed once, re-weighted live!)
var yearList = ee.List.sequence(2001, 2026);
var baseFactors = ee.ImageCollection.fromImages(yearList.map(function(y) {
  y = ee.Number(y);
  var raw = landsatAll.filter(ee.Filter.calendarRange(y, y, 'year')).median();
  var filled = raw.focalMean(2, 'square', 'pixels').blend(raw).clip(aoi);

  var veg      = filled.select('NDVI').unitScale(-0.1, 0.7).clamp(0, 1).rename('Veg');
  var pervious = ee.Image(1).subtract(filled.select('NDBI').unitScale(-0.3, 0.3).clamp(0, 1)).rename('Pervious');
  var moisture = filled.select('MNDWI').unitScale(-0.4, 0.3).clamp(0, 1).rename('Moisture');
  var rainMM   = chirps.filter(ee.Filter.calendarRange(y, y, 'year')).sum().clip(aoi).rename('Rain_mm');
  var rain     = rainMM.unitScale(500, 1800).clamp(0, 1).rename('Rain');

  return slopeScore.addBands(soilScore).addBands(pervious).addBands(veg)
    .addBands(rain).addBands(moisture).addBands(rainMM)
    .set('year', y)
    .set('system:time_start', ee.Date.fromYMD(y, 6, 1).millis());
}));

// 3. DYNAMIC MODEL BUILDER (Supports Live AHP Weight Sensitivity)
var state = {
  leftYear: 2001,
  rightYear: 2026,
  mode: '5-Class Potential Zones',
  clickedPt: null,
  weights: {Slope: 20, Soil: 15, Pervious: 25, Veg: 15, Rain: 15, Moisture: 10}
};

var annualData, trendPerDecade, rechargePriority;

function rebuildModel() {
  var w = state.weights;
  var total = w.Slope + w.Soil + w.Pervious + w.Veg + w.Rain + w.Moisture;
  if (total === 0) total = 1;

  annualData = baseFactors.map(function(img) {
    var gwpi = img.select('Slope').multiply(w.Slope / total)
      .add(img.select('Soil').multiply(w.Soil / total))
      .add(img.select('Pervious').multiply(w.Pervious / total))
      .add(img.select('Veg').multiply(w.Veg / total))
      .add(img.select('Rain').multiply(w.Rain / total))
      .add(img.select('Moisture').multiply(w.Moisture / total))
      .rename('GWPI');

    var gwClass = ee.Image(1)
      .where(gwpi.gte(0.40).and(gwpi.lt(0.48)), 2)
      .where(gwpi.gte(0.48).and(gwpi.lt(0.56)), 3)
      .where(gwpi.gte(0.56).and(gwpi.lt(0.64)), 4)
      .where(gwpi.gte(0.64), 5)
      .rename('GW_Class').clip(aoi);

    var tBand = ee.Image.constant(ee.Number(img.get('year'))).toFloat().rename('t');
    return img.addBands(gwpi).addBands(gwClass).addBands(tBand);
  });

  // 26-Year OLS Linear Regression Slope (Change per Decade)
  var fit = annualData.select(['t', 'GWPI']).reduce(ee.Reducer.linearFit());
  trendPerDecade = fit.select('scale').multiply(10).clip(aoi).rename('Trend_Decade');

  // Actionable Priority Recharge Zones: Declining trend (<-0.015/decade) + Gentle Slope (<10 deg)
  var declining = trendPerDecade.lt(-0.015);
  var flatTerrain = slope.lt(10);
  rechargePriority = declining.and(flatTerrain).selfMask().clip(aoi);
}

// Visualization palettes
var visContinuous = {min: 0.30, max: 0.72, palette: ['#b2182b', '#ef8a62', '#f7f7bf', '#67a9cf', '#2166ac']};
var visClasses    = {min: 1, max: 5, palette: ['#b2182b', '#ef8a62', '#f7f7bf', '#67a9cf', '#2166ac']};
var visChange     = {min: -0.18, max: 0.18, palette: ['#b2182b', '#f4a582', '#f7f7f7', '#92c5de', '#0571b0']};
var visTrend      = {min: -0.06, max: 0.06, palette: ['#b2182b', '#f4a582', '#f7f7f7', '#92c5de', '#0571b0']};
var visPriority   = {palette: ['#00e5ff']};
// 4. INTERACTIVE SPLIT-MAP UI
ui.root.clear();

var leftMap = ui.Map();
var rightMap = ui.Map();
leftMap.setOptions('HYBRID');
rightMap.setOptions('HYBRID');
leftMap.setControlVisibility({layerList: false, zoomControl: true, fullscreenControl: false});
rightMap.setControlVisibility({layerList: false, zoomControl: false, fullscreenControl: false});

var linker = ui.Map.Linker([leftMap, rightMap]);
leftMap.centerObject(aoi, 10);

var splitPanel = ui.SplitPanel({
  firstPanel: leftMap,
  secondPanel: rightMap,
  wipe: true,
  style: {stretch: 'both'}
});

var leftBadge = ui.Label('2001', {
  position: 'top-left', fontWeight: 'bold', fontSize: '15px',
  backgroundColor: 'rgba(13,59,102,0.85)', color: '#ffffff', padding: '5px 10px'
});
var rightBadge = ui.Label('2026', {
  position: 'top-right', fontWeight: 'bold', fontSize: '15px',
  backgroundColor: 'rgba(13,59,102,0.85)', color: '#ffffff', padding: '5px 10px'
});
leftMap.add(leftBadge);
rightMap.add(rightBadge);

function renderMaps() {
  var imgL = annualData.filter(ee.Filter.eq('year', state.leftYear)).first();
  var imgR = annualData.filter(ee.Filter.eq('year', state.rightYear)).first();
  var layersL = [], layersR = [];

  if (state.mode === '5-Class Potential Zones') {
    layersL.push(ui.Map.Layer(imgL.select('GW_Class'), visClasses, 'Zones ' + state.leftYear));
    layersR.push(ui.Map.Layer(imgR.select('GW_Class'), visClasses, 'Zones ' + state.rightYear));
    leftBadge.setValue(state.leftYear + ' AHP Zones');
    rightBadge.setValue(state.rightYear + ' AHP Zones');
  } else if (state.mode === 'Continuous GWPI') {
    layersL.push(ui.Map.Layer(imgL.select('GWPI'), visContinuous, 'GWPI ' + state.leftYear));
    layersR.push(ui.Map.Layer(imgR.select('GWPI'), visContinuous, 'GWPI ' + state.rightYear));
    leftBadge.setValue(state.leftYear + ' GWPI');
    rightBadge.setValue(state.rightYear + ' GWPI');
  } else if (state.mode === 'Net Change (Right − Left)') {
    var diff = imgR.select('GWPI').subtract(imgL.select('GWPI'));
    layersL.push(ui.Map.Layer(imgL.select('GWPI'), visContinuous, 'Baseline ' + state.leftYear));
    layersR.push(ui.Map.Layer(diff, visChange, 'Net Change'));
    leftBadge.setValue(state.leftYear + ' Baseline');
    rightBadge.setValue('Change (' + state.rightYear + ' − ' + state.leftYear + ')');
  } else if (state.mode === '25-Year OLS Trend (2001–2026)') {
    layersL.push(ui.Map.Layer(imgR.select('GW_Class'), visClasses, 'Current Zones'));
    layersR.push(ui.Map.Layer(trendPerDecade, visTrend, '25-Year Trend'));
    leftBadge.setValue(state.rightYear + ' AHP Zones');
    rightBadge.setValue('25-Year OLS Trend / Decade');
  } else {
    layersL.push(ui.Map.Layer(trendPerDecade, visTrend, '25-Year Trend'));
    layersR.push(ui.Map.Layer(imgR.select('GW_Class'), visClasses, 'Current Zones', true, 0.45));
    layersR.push(ui.Map.Layer(rechargePriority, visPriority, 'Priority Recharge Sites'));
    leftBadge.setValue('25-Year OLS Trend');
    rightBadge.setValue('Priority Recharge Zones (Cyan)');
  }

  layersL.push(ui.Map.Layer(outline, {palette: ['ffffff']}, 'Visakhapatnam'));
  layersR.push(ui.Map.Layer(outline, {palette: ['ffffff']}, 'Visakhapatnam'));

  if (state.clickedPt) {
    var pin = ee.FeatureCollection([ee.Feature(state.clickedPt)]).style({
      color: '#ffeb3b', pointSize: 7, width: 2, fillColor: '#d32f2f'
    });
    layersL.push(ui.Map.Layer(pin, {}, 'Selected Point'));
    layersR.push(ui.Map.Layer(pin, {}, 'Selected Point'));
  }

  leftMap.layers().reset(layersL);
  rightMap.layers().reset(layersR);
  updateLegend();
}
// 5. SIDE ANALYTICS & DECISION-SUPPORT PANEL
var sidePanel = ui.Panel({
  style: {width: '380px', padding: '12px', backgroundColor: '#ffffff'}
});

sidePanel.add(ui.Label({
  value: 'Visakhapatnam Groundwater DSS',
  style: {fontSize: '18px', fontWeight: 'bold', color: '#0d3b66', margin: '0 0 2px 0'}
}));
sidePanel.add(ui.Label({
  value: '6-Factor AHP • 25-Yr OLS Trend • Recharge Suitability (2001–2026)',
  style: {fontSize: '11px', color: '#555555', margin: '0 0 10px 0'}
}));

// Display Mode Selector
var modeSelect = ui.Select({
  items: [
    '5-Class Potential Zones',
    'Continuous GWPI',
    'Net Change (Right − Left)',
    '25-Year OLS Trend (2001–2026)',
    'Priority Recharge Zones (Action Map)'
  ],
  value: state.mode,
  onChange: function(val) { state.mode = val; renderMaps(); },
  style: {stretch: 'horizontal', margin: '0 0 8px 0'}
});
sidePanel.add(ui.Label('1. Analytical Layer Mode', {fontWeight: 'bold', fontSize: '12px', margin: '0 0 2px 0'}));
sidePanel.add(modeSelect);

// Year Selectors
var yearsStr = [];
for (var yr = 2001; yr <= 2026; yr++) { yearsStr.push(String(yr)); }
var leftSelect = ui.Select({items: yearsStr, value: '2001', style: {stretch: 'horizontal'},
  onChange: function(v) { state.leftYear = parseInt(v, 10); renderMaps(); }});
var rightSelect = ui.Select({items: yearsStr, value: '2026', style: {stretch: 'horizontal'},
  onChange: function(v) { state.rightYear = parseInt(v, 10); renderMaps(); }});

sidePanel.add(ui.Panel({
  widgets: [
    ui.Panel([ui.Label('Left Year', {fontWeight: 'bold', fontSize: '11px'}), leftSelect], null, {stretch: 'horizontal'}),
    ui.Panel([ui.Label('Right Year', {fontWeight: 'bold', fontSize: '11px'}), rightSelect], null, {stretch: 'horizontal'})
  ],
  layout: ui.Panel.Layout.flow('horizontal'),
  style: {margin: '0 0 8px 0'}
}));

// Quick-Jump Case Study Bookmarks
var hotspots = {
  'District Overview': null,
  'Madhurawada (Urban Growth)': [83.356, 17.812, 13],
  'Gajuwaka (Industrial)': [83.208, 17.690, 13],
  'Kambalakonda (Forest)': [83.332, 17.786, 13],
  'Bheemili Coast': [83.452, 17.890, 13]
};
var jumpSelect = ui.Select({
  items: Object.keys(hotspots),
  placeholder: 'Fly to a Visakhapatnam hotspot...',
  style: {stretch: 'horizontal', margin: '0 0 8px 0'},
  onChange: function(name) {
    var loc = hotspots[name];
    if (!loc) { leftMap.centerObject(aoi, 10); }
    else { leftMap.setCenter(loc[0], loc[1], loc[2]); }
  }
});
sidePanel.add(ui.Label('2. Quick-Jump Case Studies', {fontWeight: 'bold', fontSize: '12px', margin: '0 0 2px 0'}));
sidePanel.add(jumpSelect);

// Dynamic Legend
var legendPanel = ui.Panel({style: {margin: '0 0 10px 0', padding: '6px', backgroundColor: '#f4f6f9'}});
function updateLegend() {
  legendPanel.clear();
  if (state.mode === 'Priority Recharge Zones (Action Map)') {
    legendPanel.add(ui.Label('Priority Artificial Recharge / Check-Dam Sites', {fontWeight: 'bold', fontSize: '11px'}));
    legendPanel.add(ui.Panel({
      widgets: [
        ui.Label('', {backgroundColor: '#00e5ff', padding: '7px', margin: '2px 6px 2px 0'}),
        ui.Label('Declining 25-yr GWPI + Gentle Slope (<10°)', {fontSize: '11px'})
      ],
      layout: ui.Panel.Layout.flow('horizontal')
    }));
    return;
  }
  var isDiverging = (state.mode === 'Net Change (Right − Left)' || state.mode === '25-Year OLS Trend (2001–2026)');
  var pal = isDiverging ? visChange.palette : visContinuous.palette;
  legendPanel.add(ui.Label(isDiverging ? 'Depletion vs. Recovery Rate' : 'Groundwater Potential Index (GWPI)', {
    fontWeight: 'bold', fontSize: '11px', margin: '0 0 3px 0'
  }));
  legendPanel.add(ui.Thumbnail({
    image: ee.Image.pixelLonLat().select(0),
    params: {bbox: [0, 0, 1, 0.1], dimensions: '300x14', format: 'png', min: 0, max: 1, palette: pal},
    style: {stretch: 'horizontal', maxHeight: '14px', margin: '2px 0'}
  }));
  legendPanel.add(ui.Panel({
    widgets: [
      ui.Label(isDiverging ? 'Depletion (−)' : 'Very Low', {fontSize: '10px', color: '#b2182b'}),
      ui.Label(isDiverging ? 'Stable (0)' : 'Moderate', {fontSize: '10px', textAlign: 'center', stretch: 'horizontal'}),
      ui.Label(isDiverging ? 'Recovery (+)' : 'Very High', {fontSize: '10px', color: '#0571b0'})
    ],
    layout: ui.Panel.Layout.flow('horizontal')
  }));
}
sidePanel.add(legendPanel);

// Live AHP Sensitivity Weight Sliders (Collapsible)
var weightsBox = ui.Panel({style: {shown: false, padding: '6px', backgroundColor: '#fafafa', border: '1px solid #e0e0e0', margin: '0 0 8px 0'}});
var sliders = {};
['Slope', 'Soil', 'Pervious', 'Veg', 'Rain', 'Moisture'].forEach(function(k) {
  var s = ui.Slider({min: 0, max: 50, value: state.weights[k], step: 5, style: {stretch: 'horizontal'}});
  sliders[k] = s;
  weightsBox.add(ui.Panel({
    widgets: [ui.Label(k, {width: '65px', fontSize: '11px'}), s],
    layout: ui.Panel.Layout.flow('horizontal')
  }));
});
weightsBox.add(ui.Button({
  label: 'Recalculate AHP Model',
  style: {stretch: 'horizontal', margin: '4px 0 0 0'},
  onClick: function() {
    Object.keys(sliders).forEach(function(k) { state.weights[k] = sliders[k].getValue(); });
    rebuildModel();
    renderMaps();
  }
}));

var toggleWeightsBtn = ui.Button({
  label: 'Adjust AHP Weights (Sensitivity Analysis) ▾',
  style: {stretch: 'horizontal', margin: '0 0 6px 0'},
  onClick: function() {
    var visible = !weightsBox.style().get('shown');
    weightsBox.style().set('shown', visible);
    toggleWeightsBtn.setLabel(visible ? 'Hide AHP Weights ▴' : 'Adjust AHP Weights (Sensitivity Analysis) ▾');
  }
});
sidePanel.add(toggleWeightsBtn).add(weightsBox);

// District Area Calculator Button
var areaPanel = ui.Panel({style: {margin: '0 0 8px 0'}});
sidePanel.add(ui.Button({
  label: 'Calculate District Zone Area (sq. km)',
  style: {stretch: 'horizontal', margin: '0 0 6px 0'},
  onClick: function() {
    areaPanel.clear();
    areaPanel.add(ui.Label('Computing ' + state.leftYear + ' vs ' + state.rightYear + ' sq. km...', {fontSize: '11px'}));
    function getZoneAreas(yr) {
      var img = annualData.filter(ee.Filter.eq('year', yr)).first().select('GW_Class');
      return ee.Image.pixelArea().divide(1e6).addBands(img).reduceRegion({
        reducer: ee.Reducer.sum().group({groupField: 1, groupName: 'class'}),
        geometry: aoiGeom, scale: 60, maxPixels: 1e13
      }).get('groups');
    }
    ee.Dictionary({L: getZoneAreas(state.leftYear), R: getZoneAreas(state.rightYear)}).evaluate(function(res) {
      areaPanel.clear();
      if (!res) { areaPanel.add(ui.Label('Retry calculation.', {color: 'red'})); return; }
      var names = {1: 'Very Low', 2: 'Low', 3: 'Moderate', 4: 'High', 5: 'Very High'};
      var toObj = function(arr) { var o = {1:0,2:0,3:0,4:0,5:0}; (arr||[]).forEach(function(i){o[i.class]=i.sum;}); return o; };
      var aL = toObj(res.L), aR = toObj(res.R);
      areaPanel.add(ui.Label('District Area (' + state.leftYear + ' → ' + state.rightYear + ')', {fontWeight: 'bold', fontSize: '11px', color: '#0d3b66'}));
      for (var c = 1; c <= 5; c++) {
        var d = aR[c] - aL[c];
        areaPanel.add(ui.Label(names[c] + ': ' + aL[c].toFixed(1) + ' → ' + aR[c].toFixed(1) + ' km² (' + (d>=0?'+':'') + d.toFixed(1) + ')',
          {fontSize: '11px', margin: '1px 0'}));
      }
    });
  }
})).add(areaPanel);

// Point Diagnostic Inspector (KPI + 3 Charts: GWPI Trend, Factor Breakdown, Rainfall)
var inspectorPanel = ui.Panel({style: {border: '1px solid #d0d7de', padding: '8px', backgroundColor: '#fafafa'}});
inspectorPanel.add(ui.Label('Click anywhere in Visakhapatnam for pixel-level diagnostics (GWPI trend, 6-factor breakdown & rainfall).', {
  fontSize: '11px', color: '#555555', fontStyle: 'italic'
}));
sidePanel.add(inspectorPanel);

function inspectPoint(coords) {
  var pt = ee.Geometry.Point([coords.lon, coords.lat]);
  var buf = pt.buffer(60);
  state.clickedPt = pt;
  renderMaps();

  inspectorPanel.clear();
  var header = ui.Label('Selected Point: ' + coords.lat.toFixed(4) + '°N, ' + coords.lon.toFixed(4) + '°E', {
    fontSize: '11px', fontWeight: 'bold', color: '#0d3b66'
  });
  var kpi = ui.Label('Running pixel diagnostics...', {fontSize: '12px', fontWeight: 'bold', margin: '2px 0 6px 0'});
  inspectorPanel.add(header).add(kpi);

  var imgL = annualData.filter(ee.Filter.eq('year', state.leftYear)).first();
  var imgR = annualData.filter(ee.Filter.eq('year', state.rightYear)).first();

  imgL.select('GWPI').rename('L')
    .addBands(imgR.select('GWPI').rename('R'))
    .addBands(trendPerDecade)
    .addBands(imgR.select(['Slope', 'Soil', 'Pervious', 'Veg', 'Rain', 'Moisture']))
    .reduceRegion({reducer: ee.Reducer.mean(), geometry: buf, scale: 30})
    .evaluate(function(v) {
      if (!v || v.L === null || v.R === null) {
        kpi.setValue('Outside Visakhapatnam boundary — click inside the white outline.');
        kpi.style().set('color', '#777777');
        return;
      }

      var pct = ((v.R - v.L) / v.L) * 100;
      var tr = v.Trend_Decade !== null ? v.Trend_Decade.toFixed(3) : 'N/A';
      kpi.setValue(state.leftYear + ': ' + v.L.toFixed(2) + ' → ' + state.rightYear + ': ' + v.R.toFixed(2) +
        ' (' + (pct >= 0 ? '+' : '') + pct.toFixed(1) + '%) | Trend: ' + tr + '/dec');
      kpi.style().set('color', pct < 0 ? '#b2182b' : '#0571b0');

      // Chart 1: 25-Year GWPI Trend + OLS Regression Line
      inspectorPanel.add(ui.Chart.image.series({
        imageCollection: annualData.select('GWPI'), region: buf, reducer: ee.Reducer.mean(), scale: 60
      }).setOptions({
        title: '25-Year Groundwater Potential (with OLS Trend)',
        hAxis: {format: 'yyyy'}, vAxis: {title: 'GWPI', viewWindow: {min: 0.25, max: 0.8}},
        lineWidth: 2, pointSize: 2, colors: ['#2166ac'],
        trendlines: {0: {color: '#b2182b', lineWidth: 2, opacity: 0.75}},
        legend: {position: 'none'}, height: '155px'
      }));

      // Chart 2: 6-Factor Diagnostic Breakdown (Right Year)
      var scores = [v.Slope || 0, v.Soil || 0, v.Pervious || 0, v.Veg || 0, v.Rain || 0, v.Moisture || 0];
      var labels = ['Slope', 'Soil', 'Pervious', 'Veg', 'Rain', 'Moisture'];
      inspectorPanel.add(ui.Chart.array.values(scores, 0, labels).setChartType('BarChart').setOptions({
        title: state.rightYear + ' Factor Scores (0 = Poor, 1 = Ideal)',
        hAxis: {viewWindow: {min: 0, max: 1}},
        colors: ['#1b7837'], legend: {position: 'none'}, height: '155px'
      }));

      // Chart 3: 25-Year Annual Rainfall Driver (CHIRPS)
      inspectorPanel.add(ui.Chart.image.series({
        imageCollection: annualData.select('Rain_mm'), region: pt, reducer: ee.Reducer.first(), scale: 5000
      }).setChartType('ColumnChart').setOptions({
        title: 'Annual Rainfall Driver (CHIRPS, mm/yr)',
        hAxis: {format: 'yyyy'}, vAxis: {title: 'mm'},
        colors: ['#4393c3'], legend: {position: 'none'}, height: '140px'
      }));
    });
}
leftMap.onClick(inspectPoint);
rightMap.onClick(inspectPoint);

// Assemble & Initialize
ui.root.add(ui.Panel({
  widgets: [sidePanel, splitPanel],
  layout: ui.Panel.Layout.flow('horizontal'),
  style: {stretch: 'both'}
}));

rebuildModel();
renderMaps();
