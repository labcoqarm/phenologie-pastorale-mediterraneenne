// Acquisition Google Earth Engine : EVI2 MODIS et VIIRS, phénologie MCD12Q2 et VNP22Q2, climat ERA5-Land, en CSV et en rasters
// Armand Lecoq, 2026. Mise en place et lancement : section « Relancer l'acquisition GEE » du README
// Plan : 1 à 3 réglages, 4 à 9 briques de calcul, 10 à 18 runners, 19 routage

// RÉGLAGES

// 1. Sélecteur de runner
// Un runner calcule un jeu de données et l'envoie dans son dossier Drive ; 'all' lance tous ceux cochés dans RUNNERS_ACTIFS
// Runners : csv_era5, csv_mcd43a4, csv_mcd12q2, csv_vnp43ia4, csv_vnp22q2, rasters_mcd43a4, rasters_vnp43ia4, rasters_mcd12q2, rasters_vnp22q2

var RUNNER_TO_RUN = 'all';

// 2. Activation par produit : avec 'all', seuls les runners à true sont lancés
var RUNNERS_ACTIFS = {
  // Climat
  csv_era5 : true,
  // Produits bruts et phénologiques
  csv_mcd43a4 : true,
  csv_mcd12q2 : true,
  csv_vnp43ia4 : true,
  csv_vnp22q2 : true,
  // Images annuelles pixel par pixel
  rasters_mcd43a4 : true,
  rasters_vnp43ia4 : true,
  rasters_mcd12q2 : true,
  rasters_vnp22q2 : true
};

// 3. Configuration globale
function rangeJS(a, b) { // années de a à b
  var r = [];
  for (var y = a; y <= b; y++) { r.push(y); }
  return r;
}

// cfg regroupe tous les réglages ; la fonction appelée aussitôt n'expose que ce qui est rangé dans ns

var cfg = (function() {
  var ns = {}; // objet à remplir, puis à renvoyer tout en bas (ns = "namespace")

  ns.CONFIG = {
    periodes : {
      // Plages temporelles par capteur
      modis : {start: '2000-01-01', end: '2026-01-01'}, // Couvre 2000 à 2025
      era5 : {start: '2000-01-01', end: '2026-01-01'},
      viirs : {start: '2012-01-01', end: '2026-01-01'}, // couvre 2012 à 2025
      mcd12 : {start: '2001-01-01', end: '2025-01-01'}, // MCD12Q2 : cycles 2001 à 2024
      vnp22 : {start: '2013-01-01', end: '2025-01-01'} // VNP22Q2 : cycles 2013 à 2024
    },
    // Années parcourues par capteur, sans la première quand elle est incomplète
    annees_modis : rangeJS(2001, 2025), // 2000 écartée : MODIS démarre fin février -> année partielle
    annees_mcd12 : rangeJS(2001, 2024), // MCD12Q2 publie avec un an de retard
    annees_viirs : rangeJS(2012, 2025),
    annees_vnp22 : rangeJS(2013, 2024), // VNP22Q2 : 1er cycle complet en 2013

    // Dossiers de sortie Google Drive :
    dossiers : { // Un dossier par produit, ce sont ces noms que les scripts R vont chercher
      // CSV (séries temporelles, une ligne par date ou par année)
      csv_era5 : 'CAMIN_csv_ERA5land',
      csv_mcd43a4 : 'CAMIN_csv_MCD43A4',
      csv_mcd12q2 : 'CAMIN_csv_MCD12Q2',
      csv_vnp43ia4 : 'CAMIN_csv_VNP43IA4',
      csv_vnp22q2 : 'CAMIN_csv_VNP22Q2',
      // Rasters (images, une valeur par pixel)
      rasters_mcd43a4 : 'CAMIN_rasters_MCD43A4',
      rasters_vnp43ia4 : 'CAMIN_rasters_VNP43IA4',
      rasters_mcd12q2 : 'CAMIN_rasters_MCD12Q2',
      rasters_vnp22q2 : 'CAMIN_rasters_VNP22Q2'
    },

    // Taille du pixel d'origine de chaque capteur, en mètres
    scales : {
      mcd43a4 : 500,
      mcd12q2 : 500,
      era5 : 11132, // 0,1° en mètres ; sans effet, ERA5-Land est lu au centroïde du site
      vnp43ia4 : 500,
      vnp22q2 : 500
    },

    // CRS de sortie : UTM zone 31N (adapté au sud de la France)
    crs_export : 'EPSG:32631',

    // Grille commune [taille, 0, origine x, 0, -taille, origine y] : les rasters des différentes années se superposent pixel à pixel
    crs_transforms : {
      mcd43a4 : [500, 0, 0, 0, -500, 0],
      mcd12q2 : [500, 0, 0, 0, -500, 0],
      vnp43ia4 : [500, 0, 0, 0, -500, 0],
      vnp22q2 : [500, 0, 0, 0, -500, 0]
    },

    // Année découpée en 46 périodes de 8 jours, la cadence de MCD12Q2 (Gray et al., 2022)
    periods_mcd43a4 : 46,
    step_mcd43a4 : 8,

    // Seuils de filtrage qualité :
    seuils : {
      brdf_qa_max : 1 // qualité BRDF gardée : 0 pleine inversion, 1 inversion dégradée (Schaaf et al., 2002, 2024)
    },

    // Paramétrages GEE :
    fill_val : -9999, // Valeur écrite quand une donnée manque (équivalent NA côté R)
    max_pixels : 1e9, // plafond de pixels pour un csv
    max_pixels_rasters : 1e10, // plafond de pixel pour les rasters
    tile_scale : 4 // découpe le calcul en tuile pour éviter le "memory limit exceeded"
  };

  // Sites : chaque emprise est un asset GEE chargé depuis un shapefile
  ns.SITES_CONFIG = [
    { site_id : 'laFage', label : 'LAFAGE', asset : 'projects/cefemodisessai/assets/laFage' },
    { site_id : 'domaineMerle', label : 'MERLE', asset : 'projects/cefemodisessai/assets/domaineMerle' },
    // Autres sites CAMIN à déclarer sur le même modèle : Alpilles, Carmejane, garrigues languedociennes, Corbières-Fenouillèdes (avec pts_asset et pts_buffer_m)
  ];

  // Indice de végétation
  ns.INDICES = {
    mcd43a4 : ['EVI2'],
    vnp43ia4 : ['EVI2'],
  };

  // Date d'export écrite dans les métadonnées, au format AAAA-MM-JJ
  var EXPORT_DATE = (function() {
    var d = new Date();
    var p = function(n) { return (n < 10 ? '0' : '') + n; }; // Ajoute un zéro devant les nombres < 10
    return d.getFullYear() + '-' + p(d.getMonth() + 1) + '-' + p(d.getDate());
  })();

  // Métadonnées communes à chaque export (date, CRS), complétées par celles du produit
  ns.exportMetadata = function(extras) {
    var base = {
      export_date : EXPORT_DATE,
      crs_export : ns.CONFIG.crs_export
    };
    if (extras) {
      Object.keys(extras).forEach(function(k) {
        base[k] = extras[k];
      });
    }
    return base;
  };

  // Emprise de chaque site : asset fusionné en une géométrie, élargi par des tampons autour de points si pts_asset existe, et son centroïde
  ns.loadSites = function() {
    return ns.SITES_CONFIG.map(function(s) {
      var fc = ee.FeatureCollection(s.asset);
      var geom = fc.geometry().dissolve(); // Un seul polygone sans frontières internes
      if (s.pts_asset) {
        var ptsBuf = ee.FeatureCollection(s.pts_asset).geometry().buffer(s.pts_buffer_m || 250);
        geom = geom.union(ptsBuf, 1); // Polygone + buffer des points = une seule emprise
      }
      return {
        site_id : s.site_id,
        label : s.label || s.site_id, // sert à nommer les fichiers de sortie
        asset : s.asset,
        geom : geom,
        centroid : geom.centroid(1) // point central du polygone, utilisée pour l'extraction d'ERA5-Land
      };
    });
  };

  return ns;
})();

var CONFIG = cfg.CONFIG; // Raccourci : CONFIG au lieu de cfg.CONFIG

// BRIQUES DE CALCUL

// 4. EVI2 (Jiang et al., 2008), version à deux bandes de l'EVI ; une fonction par capteur car MODIS et VIIRS n'ont pas les mêmes unités dans GEE
var indices = (function() {
  var ns = {};
  // MCD43A4 : Band1 rouge, Band2 proche infrarouge, réflectances x 10000 ; EVI2 plutôt qu'EVI, qui sature en hiver nuageux (Jin et Eklundh, 2014)
  ns.computeIndicesMCD43A4 = function(image) {
    var red = image.select('Nadir_Reflectance_Band1').toFloat();
    var nir = image.select('Nadir_Reflectance_Band2').toFloat();
    // 2,5 * (PIR - R) / (PIR + 2,4 * R + 1), la constante 1 devenant 10000 avec ces unités
    var evi2 = nir.subtract(red).multiply(2.5).divide(nir.add(red.multiply(2.4)).add(10000)).rename('EVI2').clamp(-1, 1); // Borne le résultat entre -1 et 1

    return ee.Image(image.addBands([evi2]).copyProperties(image, ['system:time_start', 'system:index'])); // Ajoute la bande EVI2 à l'image, en gardant sa date et son identifiant
  };

  // VNP43IA4 : I1 rouge, I2 proche infrarouge, réflectances entre 0 et 1, 500 m après rééchantillonnage des 375 m (Vermote et al., 2023 ; Schaaf et al., 2024)
  ns.computeIndicesVNP43IA4 = function(image) {
    var red = image.select('Nadir_Reflectance_I1').toFloat();
    var nir = image.select('Nadir_Reflectance_I2').toFloat();
    var evi2 = nir.subtract(red).multiply(2.5).divide(nir.add(red.multiply(2.4)).add(1)).rename('EVI2').clamp(-1, 1);

    return ee.Image(image.addBands([evi2]).copyProperties(image, ['system:time_start', 'system:index']));
  };
  return ns;
})();

// 5. MODIS : MCD43A4, réflectance NBAR journalière à 500 m (Schaaf et al., 2002), et MCD12Q2, phénologie annuelle à 500 m (Gray et al., 2022)
// NBAR : réflectance ramenée au nadir et au midi solaire par correction BRDF (Lucht et al., 2000), comparable d'une date à l'autre
var modis = (function() {
  var ns = {};
  var periode = CONFIG.periodes.modis;

  // Chargement des collections
  ns.mcd43a4 = ee.ImageCollection('MODIS/061/MCD43A4').filterDate(periode.start, periode.end).select(['Nadir_Reflectance_Band1','Nadir_Reflectance_Band2', 'BRDF_Albedo_Band_Mandatory_Quality_Band1', 'BRDF_Albedo_Band_Mandatory_Quality_Band2']);
  ns.mcd12q2 = ee.ImageCollection('MODIS/061/MCD12Q2').filterDate(CONFIG.periodes.mcd12.start, CONFIG.periodes.mcd12.end);

  // Filtre qualité BRDF sur les deux bandes ; au lieu d'un masque binaire, un poids sert à choisir le meilleur pixel de chaque période
  ns.applyQaMCD43A4 = function(image) {
    var qa1 = image.select('BRDF_Albedo_Band_Mandatory_Quality_Band1');
    var qa2 = image.select('BRDF_Albedo_Band_Mandatory_Quality_Band2');

    var validBoth = qa1.lte(CONFIG.seuils.brdf_qa_max).and(qa2.lte(CONFIG.seuils.brdf_qa_max)); // qualité acceptable sur les deux bandes

    var qaMax = qa1.max(qa2); // la moins bonne des deux bandes est retenue
    var qaWeight = ee.Image(1).where(qaMax.eq(1), 0.5).updateMask(validBoth).rename('qa_weight'); // poids 1, ou 0,5 si l'inversion est dégradée

    return ee.Image(image.updateMask(validBoth).addBands(qaWeight).copyProperties(image, ['system:time_start', 'system:index']));
  };

  // Filtre qualité puis EVI2 sur chaque image
  ns.mcd43a4Proc = ns.mcd43a4.map(ns.applyQaMCD43A4).map(indices.computeIndicesMCD43A4);

  return ns;
})();

// 6. ERA5-Land : six bandes journalières converties en °C et en mm, plus l'humidité relative
var era5land = (function() {
  var ns = {};

  var BANDES_ERA5 = [
    'temperature_2m',
    'temperature_2m_min',
    'temperature_2m_max',
    'dewpoint_temperature_2m',
    'total_precipitation_sum',
    'potential_evaporation_sum',
  ];

  ns.era5 = ee.ImageCollection('ECMWF/ERA5_LAND/DAILY_AGGR').filterDate(CONFIG.periodes.era5.start, CONFIG.periodes.era5.end).select(BANDES_ERA5);

  // Convertit une image journalière : les 6 bandes brutes deviennent 6 variables exploitables
  ns.convertER5 = function(img) {
    var date = img.date();
    var doy = date.getRelative('day', 'year').add(1); // jour de l'année

    // Températures en kelvins, converties en °C
    var tmean = img.select('temperature_2m').subtract(273.15).rename('Tmean_C');
    var tmin = img.select('temperature_2m_min').subtract(273.15).rename('Tmin_C');
    var tmax = img.select('temperature_2m_max').subtract(273.15).rename('Tmax_C');

    var precip = img.select('total_precipitation_sum').multiply(1000).rename('P_mm'); // mètres en mm
    // pev d'ERA5-Land exporté pour archive seulement : 2 à 5 fois l'ETP de Hargreaves-Samani, à ne pas prendre pour une ETP
    var pet = img.select('potential_evaporation_sum').abs().multiply(1000).rename('PET_mm');

    var tdC = img.select('dewpoint_temperature_2m').subtract(273.15);

    // Humidité relative par la formule de Magnus, rapport des pressions de vapeur à la rosée et à l'air, bornée entre 0 et 100
    var rh = ee.Image(100).multiply(tdC.multiply(17.625).divide(tdC.add(243.04)).exp().divide(tmean.multiply(17.625).divide(tmean.add(243.04)).exp())).min(100).max(0).rename('RH_pct');

    // Six variables en une image, avec la date, l'année, le mois, le jour et le jour de l'année en propriétés
    return ee.Image(ee.Image.cat([tmean, tmin, tmax, precip, pet, rh]).copyProperties(img, ['system:time_start']).set({year: date.get('year'), month: date.get('month'), day: date.get('day'), doy: doy}));
  };

  ns.era5Conv = ns.era5.map(ns.convertER5);

  return ns;
})();

// 7. VIIRS, relais de MODIS en fin de vie (Justice et al., 2013) : VNP43IA4 pour MCD43A4 (Schaaf et al., 2024), VNP22Q2 pour MCD12Q2 (Zhang et al., 2018)
// VNP22Q2 ne recoupe pas exactement MCD12Q2 en zone subméditerranéenne : algorithme, source de l'EVI2 et orbite diffèrent (Tran et al., 2025)
var viirs = (function() {
  var ns = {};
  var periodeSnpp = CONFIG.periodes.viirs;

  // Réflectance NBAR : rouge, infrarouge et qualité BRDF
  ns.vnp43ia4 = ee.ImageCollection('NASA/VIIRS/002/VNP43IA4').filterDate(periodeSnpp.start, periodeSnpp.end).select(['Nadir_Reflectance_I1', 'Nadir_Reflectance_I2','BRDF_Albedo_Band_Mandatory_Quality_I1','BRDF_Albedo_Band_Mandatory_Quality_I2']);
  ns.vnp22q2 = ee.ImageCollection('NOAA/VIIRS/001/VNP22Q2').filterDate(CONFIG.periodes.vnp22.start, CONFIG.periodes.vnp22.end);

  // Filtrage qualité BRDF, identique à MCD43A4
  ns.applyQaVNP43IA4 = function(image) {
    var qa1 = image.select('BRDF_Albedo_Band_Mandatory_Quality_I1');
    var qa2 = image.select('BRDF_Albedo_Band_Mandatory_Quality_I2');

    var validBoth = qa1.lte(CONFIG.seuils.brdf_qa_max).and(qa2.lte(CONFIG.seuils.brdf_qa_max)); // les deux bandes doivent passer le seuil de qualité

    var qaMax = qa1.max(qa2); // La moins bonne des deux bandes
    var qaWeight = ee.Image(1).where(qaMax.eq(1), 0.5).updateMask(validBoth).rename('qa_weight');

    return ee.Image(image.updateMask(validBoth).addBands(qaWeight).copyProperties(image, ['system:time_start', 'system:index']));
  };

  // VNP43IA4 prête à l'emploi : filtre qualité puis calcul de l'EVI2
  ns.vnp43ia4Proc = ns.vnp43ia4.map(ns.applyQaVNP43IA4).map(indices.computeIndicesVNP43IA4);

  return ns;
})();

// 8. Extracteurs : réduction d'une ImageCollection en FeatureCollection par site
var extractors = (function() {
  var ns = {};
  var MAX_PIXELS = CONFIG.max_pixels;
  var TILE_SCALE = CONFIG.tile_scale;
  var FILL_VAL = CONFIG.fill_val;

  // ERA5-Land (maille d'environ 9 km) : valeur au centroïde, une feature par jour
  ns.extractERA5 = function(site) {
    var siteId = site.site_id;
    var pt = site.centroid;

    return era5land.era5Conv.map(function(img) {
      var valeurs = img.reduceRegion({
        reducer : ee.Reducer.first(),
        geometry: pt,
        scale : CONFIG.scales.era5,
        maxPixels : MAX_PIXELS,
        tileScale : TILE_SCALE
      });
      return ee.Feature(null, valeurs
        .set('date', img.date().format('YYYY-MM-dd'))
        .set('year', img.get('year'))
        .set('month', img.get('month'))
        .set('day', img.get('day'))
        .set('doy', img.get('doy'))
        .set('site_id', siteId));
    });
  };
  return ns;
})();

// 9. Piles annuelles : pour chaque période, le pixel de meilleure qualité BRDF (qualityMosaic sur qa_weight)
// doy_pNN garde le jour réel du pixel retenu, pas le jour central de la période (Testa et al., 2014) ; qa_pNN porte le poids 1 ou 0,5 (Schaaf et al., 2002, 2024)
var rasters = (function() {
  var ns = {};
  var MAX_PIXELS_R = CONFIG.max_pixels_rasters;
  var TILE_SCALE = CONFIG.tile_scale;
  var FILL_VAL = CONFIG.fill_val;

  // Étiquette de période sur deux chiffres : 1 devient p01
  function periodLabel(pnum) {
    pnum = ee.Number(pnum);
    var s = pnum.format('%d');
    return ee.String(ee.Algorithms.If(pnum.lt(10), ee.String('p0').cat(s), ee.String('p').cat(s)));
  }

  // Composite d'une période : meilleur pixel par qualityMosaic et son jour réel ; image masquée si la période est vide
  function periodComposite(icPeriod, ind, pLabel, yearStart) {
    var bandsOut = ind.concat(['doy', 'qa_weight']);

    // Ajoute à chaque image son DOY comme bande
    var icWithDoy = icPeriod.map(function(img) {
      // Jour compté depuis le 1er janvier de l'année traitée : la 46e période déborde sur les jours 367 et 368
      var doyVal = ee.Date(img.get('system:time_start')).difference(yearStart, 'day').floor().add(1);
      var doyImg = ee.Image.constant(doyVal).rename('doy').toFloat();
      return ee.Image(img.addBands(doyImg).copyProperties(img, ['system:time_start']));
    });

    var dummy = ee.Image.constant(ee.List.repeat(0, bandsOut.length)).rename(bandsOut).updateMask(ee.Image.constant(0)); // Période vide

    var mosaic = ee.Image(ee.Algorithms.If(
      icWithDoy.size().gt(0),
      icWithDoy.qualityMosaic('qa_weight').select(bandsOut), // garde le pixel de meilleure qualité
      dummy
    ));

    // Renomme les bandes avec le suffixe de période : EVI2_pNN, doy_pNN, qa_pNN
    var bandsStd = ind.concat(['doy', 'qa']);
    var newNames = bandsStd.map(function(b) {
      return ee.String(b).cat('_').cat(pLabel);
    });

    return mosaic.select(bandsOut, newNames).set(ee.String('nimg_').cat(pLabel), icWithDoy.size());
  }

  // Série du site : médiane non pondérée des pixels (Tian et al., 2021), une ligne par période, datée par le jour réel médian (Testa et al., 2014)
  ns.reduceSeriePeriodique = function(site, ic, ind, stepDays, nPeriods, annees, sensorLabel, scale) {
    var geom = site.geom, sid = site.label, med = ee.Reducer.median().unweighted();
    var bandsStd = ind.concat(['doy', 'qa']);
    var feats = ee.List(annees).map(function(year) {
      year = ee.Number(year);
      var yearStart = ee.Date.fromYMD(year, 1, 1);
      return ee.List.sequence(1, nPeriods).map(function(pnum) {
        pnum = ee.Number(pnum);
        var pLabel = periodLabel(pnum);
        var idx = pnum.subtract(1);
        var pStart = yearStart.advance(idx.multiply(stepDays), 'day');
        var pEnd = yearStart.advance(pnum.multiply(stepDays), 'day');
        var comp = periodComposite(ic.filterDate(pStart, pEnd), ind, pLabel, yearStart);
        var sfx = ee.String('_').cat(pLabel);
        var named = comp.select(bandsStd.map(function(b){ return ee.String(b).cat(sfx); }), bandsStd);
        var stats = named.reduceRegion({
          reducer: med,
          geometry: geom,
          scale: scale,
          maxPixels: MAX_PIXELS_R,
          tileScale: TILE_SCALE });
        // Si aucune donnée, retombe sur le DOY central de la période
        var doyEff = ee.Number(ee.Algorithms.If(stats.get('doy'), stats.get('doy'), idx.multiply(stepDays).add(1)));
        var dateEff = yearStart.advance(doyEff.subtract(1), 'day');
        return ee.Feature(null, stats.set('site_id', sid).set('sensor', sensorLabel).set('year', year).set('doy', doyEff).set('date', dateEff.format('YYYY-MM-dd')));
      });
    }).flatten();
    return ee.FeatureCollection(feats);
  };

  // Construit le stack annuel : empile les N composites de période en un seul raster
  ns.buildAnnualStack = function(ic, year, stepDays, nPeriods, ind, kind) {
    var yearStart = ee.Date.fromYMD(year, 1, 1);
    var periods = ee.List.sequence(1, nPeriods);

    var first = ee.Image.constant(0).selfMask(); // "seed" vide pour l'accumulation

    var stack = ee.Image(periods.iterate(function(pnum, acc) {
      pnum = ee.Number(pnum);
      var pLabel = periodLabel(pnum);
      var idx = pnum.subtract(1);
      var pStart = yearStart.advance(idx.multiply(stepDays), 'day');
      var pEnd = yearStart.advance(pnum.multiply(stepDays), 'day');
      var icP = ic.filterDate(pStart, pEnd);

      var composite = periodComposite(icP, ind, pLabel, yearStart);

      return ee.Image(acc).addBands(ee.Image(composite));
    }, first));

    // Reconstruit l'ordre exact des bandes pour nommage final fiable
    var periodLabelsJs = [];
    for (var i = 1; i <= nPeriods; i++) {
      periodLabelsJs.push(i < 10 ? 'p0' + i : 'p' + i);
    }
    var allBandNames = [];
    periodLabelsJs.forEach(function(lbl) {
      ind.forEach(function(k) {
        allBandNames.push(k + '_' + lbl);
      });
      allBandNames.push('doy_' + lbl);
      allBandNames.push('qa_' + lbl);
    });

    // Tout en Float32 : GDAL refuse un GeoTIFF qui mélange Byte (qa_weight), Float32 (indices) et Float64 (constantes)
    return stack.select(allBandNames).toFloat().set({
      'year' : year,
      'n_periods' : nPeriods,
      'step_days' : stepDays,
      'kind' : kind,
      'indices' : ind.join(','),
      'compositing' : 'qualityMosaic_on_qa_weight',
      'doy_convention' : 'DOY_per_pixel',
      'qa_band_meaning' : 'qa_weight_continuous_full_1_magnitude_05',
      'export_dtype' : 'Float32_homogeneous'
    });
  };

  return ns;
})();

// RUNNERS

// 10. CSV ERA5-Land : série climatique journalière par site
function runCsvEra5() {
  var sites = cfg.loadSites();
  var FOLDER = CONFIG.dossiers.csv_era5;
  print('CSV ERA5-Land');

  // Colonnes du CSV et leur ordre
  var selectors = [
    'site_id',
    'date',
    'year',
    'month',
    'day',
    'doy',
    'Tmean_C',
    'Tmin_C',
    'Tmax_C',
    'P_mm',
    'PET_mm',
    'RH_pct'
  ];

  sites.forEach(function(site) {
    var sid = site.site_id;
    var fc = ee.FeatureCollection(extractors.extractERA5(site));

    // Métadonnées
    var meta = cfg.exportMetadata({
      sensor : 'ERA5_LAND_DAILY_AGGR',
      site_id : sid,
      scale_m : CONFIG.scales.era5,
      PET_unit_note : 'm_d_abs_then_x1000',
    });

    fc = fc.map(function(f) {
      return f.set(meta);
    });

    Export.table.toDrive({
      collection : fc,
      description : 'ERA5land_' + sid + '_daily',
      folder : FOLDER,
      fileNamePrefix : 'ERA5land_' + sid + '_daily',
      fileFormat : 'CSV',
      selectors : selectors.concat(Object.keys(meta)) // colonnes fixes + clés de métadonnées
    });
    print('[ERA5] tâche soumise pour ' + sid);
  });
}

// 11. CSV MCD43A4 : EVI2 par période de 8 jours, 46 par an
function runCsvMcd43a4() {
  var sites = cfg.loadSites();
  var FOLDER = CONFIG.dossiers.csv_mcd43a4;
  print('CSV MCD43A4');
  var ind = cfg.INDICES.mcd43a4;
  sites.forEach(function(site) {
    var sid = site.label;
    var fc = rasters.reduceSeriePeriodique(site, modis.mcd43a4Proc, ind, CONFIG.step_mcd43a4, CONFIG.periods_mcd43a4, CONFIG.annees_modis, 'MCD43A4_NBAR', CONFIG.scales.mcd43a4);
    fc = fc.map(function(f) {
      return f.set(cfg.exportMetadata({
        sensor : 'MCD43A4_NBAR',
        site_id : sid,
        scale_m : CONFIG.scales.mcd43a4,
        compositing : 'qualityMosaic_qa_weight_8j',
        reduction : 'spatial_median_unweighted_intersecting_pixels',
        doy_conv : 'DOY_per_pixel'
      }));
    });
    var sel = ['site_id','sensor','date','year','doy'].concat(ind).concat(['qa','reduction','doy_conv','compositing','export_date','crs_export']);
    Export.table.toDrive({ collection: fc, description: 'MCD43A4_' + sid + '_daily_2001_2025', folder: FOLDER, fileNamePrefix: 'MCD43A4_' + sid + '_daily_2001_2025', fileFormat: 'CSV', selectors: sel });
    print('[MCD43A4 CSV] serie 8 j soumise pour ' + sid);
  });
}

// 12. CSV MCD12Q2 : une ligne par année et par cycle, dates en jours depuis 1970 converties dans R, valeur 32767 masquée avant la médiane
function runCsvMcd12q2() {
  var sites = cfg.loadSites();
  var FOLDER = CONFIG.dossiers.csv_mcd12q2;
  print('CSV MCD12Q2');
  var BASES = ['Greenup','MidGreenup','Maturity','Peak','Senescence','MidGreendown','Dormancy','EVI_Amplitude','EVI_Area','QA_Overall'];
  var med = ee.Reducer.median().unweighted();
  var annees = ee.List(CONFIG.annees_mcd12);
  sites.forEach(function(site) {
    var sid = site.label, region = site.geom;
    var feats = annees.map(function(y) {
      y = ee.Number(y);
      var ic = modis.mcd12q2.filterBounds(region).filterDate(ee.Date.fromYMD(y,1,1), ee.Date.fromYMD(y.add(1),1,1));
      // Deux cycles possibles par an : lecture des bandes _1 puis _2
      return ee.List([1,2]).map(function(c) {
        c = ee.Number(c);
        var bnds = BASES.map(function(b){ return ee.String(b).cat(ee.String('_').cat(c.format('%d'))); });
        // Année vide : dictionnaire de fill_val, pour garder les mêmes colonnes
        var stats = ee.Dictionary(ee.Algorithms.If(
          ic.size().gt(0),
          ee.Image(ic.first()).select(bnds, BASES).updateMask(ee.Image(ic.first()).select(bnds, BASES).neq(32767)).reduceRegion({reducer: med, geometry: region, scale: CONFIG.scales.mcd12q2, maxPixels: CONFIG.max_pixels, tileScale: CONFIG.tile_scale}),
          ee.Dictionary.fromLists(BASES, ee.List.repeat(CONFIG.fill_val, BASES.length))
        ));
        return ee.Feature(null, stats.set('site_id', sid).set('sensor','MCD12Q2').set('year', y).set('cycle', c));
      });
    }).flatten();
    var fc = ee.FeatureCollection(feats).map(function(f) {
      return f.set(cfg.exportMetadata({ sensor:'MCD12Q2', site_id:sid, scale_m:CONFIG.scales.mcd12q2 }));
    });
    var sel = ['site_id','sensor','year','cycle'].concat(BASES).concat(['export_date','crs_export']);
    Export.table.toDrive({ collection: fc, description: 'MCD12Q2_' + sid + '_annual_2001_2024', folder: FOLDER, fileNamePrefix: 'MCD12Q2_' + sid + '_annual_2001_2024', fileFormat: 'CSV', selectors: sel });
    print('[MCD12Q2 CSV] soumis pour ' + sid);
  });
}

// 13. CSV VNP43IA4 : relais VIIRS de MCD43A4, EVI2 sur 8 jours
function runCsvVnp43ia4() {
  var sites = cfg.loadSites();
  var FOLDER = CONFIG.dossiers.csv_vnp43ia4;
  print('CSV VNP43IA4');
  var ind = cfg.INDICES.vnp43ia4;
  sites.forEach(function(site) {
    var sid = site.label;
    var fc = rasters.reduceSeriePeriodique(site, viirs.vnp43ia4Proc, ind, CONFIG.step_mcd43a4, CONFIG.periods_mcd43a4, CONFIG.annees_viirs, 'VNP43IA4_NBAR_SNPP', CONFIG.scales.vnp43ia4);
    fc = fc.map(function(f) {
      return f.set(cfg.exportMetadata({
        sensor:'VNP43IA4_NBAR_SNPP',
        site_id:sid,
        scale_m:CONFIG.scales.vnp43ia4,
        compositing:'qualityMosaic_qa_weight_8j',
        reduction:'spatial_median_unweighted_intersecting_pixels' }));
    });
    var sel = ['site_id','sensor','date','year','doy'].concat(ind).concat(['qa','reduction','compositing','export_date','crs_export']);
    Export.table.toDrive({ collection: fc, description: 'VNP43IA4_' + sid + '_daily_2012_2025', folder: FOLDER, fileNamePrefix: 'VNP43IA4_' + sid + '_daily_2012_2025', fileFormat: 'CSV', selectors: sel });
    print('[VNP43IA4 CSV] serie 8 j soumise pour ' + sid);
  });
}

// 14. CSV VNP22Q2 : relais VIIRS de MCD12Q2, à partir de 2013
function runCsvVnp22q2() {
  var sites = cfg.loadSites();
  var FOLDER = CONFIG.dossiers.csv_vnp22q2;
  print('CSV VNP22Q2');
  var BASES = ['Onset_Greenness_Increase','Date_Mid_Greenup_Phase','Onset_Greenness_Maximum','Onset_Greenness_Decrease','Date_Mid_Senescence_Phase','Onset_Greenness_Minimum','EVI2_Growing_Season_Area','Greenness_Agreement_Growing_Season','PGQ_Growing_Season'];
  var med = ee.Reducer.median().unweighted();
  var annees = ee.List(CONFIG.annees_vnp22);
  sites.forEach(function(site) {
    var sid = site.label, region = site.geom;
    var feats = annees.map(function(y) {
      y = ee.Number(y);
      var ic = viirs.vnp22q2.filterBounds(region).filterDate(ee.Date.fromYMD(y,1,1), ee.Date.fromYMD(y.add(1),1,1));
      return ee.List([1,2]).map(function(c) {
        c = ee.Number(c);
        var bnds = BASES.map(function(b){ return ee.String(b).cat(ee.String('_').cat(c.format('%d'))); });
        var stats = ee.Dictionary(ee.Algorithms.If(
          ic.size().gt(0),
          ee.Image(ic.first()).select(bnds, BASES).updateMask(ee.Image(ic.first()).select(bnds, BASES).neq(32767)).reduceRegion({reducer: med, geometry: region, scale: CONFIG.scales.vnp22q2, maxPixels: CONFIG.max_pixels, tileScale: CONFIG.tile_scale}),
          ee.Dictionary.fromLists(BASES, ee.List.repeat(CONFIG.fill_val, BASES.length))
        ));
        return ee.Feature(null, stats.set('site_id', sid).set('sensor','VNP22Q2').set('year', y).set('cycle', c));
      });
    }).flatten();
    var fc = ee.FeatureCollection(feats).map(function(f) {
      return f.set(cfg.exportMetadata({ sensor:'VNP22Q2', site_id:sid, scale_m:CONFIG.scales.vnp22q2 }));
    });
    var sel = ['site_id','sensor','year','cycle'].concat(BASES).concat(['export_date','crs_export']);
    Export.table.toDrive({ collection: fc, description: 'VNP22Q2_' + sid + '_annual_2013_2024', folder: FOLDER, fileNamePrefix: 'VNP22Q2_' + sid + '_annual_2013_2024', fileFormat: 'CSV', selectors: sel });
    print('[VNP22Q2 CSV] soumis pour ' + sid);
  });
}

// 15. Rasters MCD43A4 : pile de 46 périodes de 8 jours
function runRastersMcd43a4() {
  var sites = cfg.loadSites();
  var FOLDER = CONFIG.dossiers.rasters_mcd43a4;
  print('RASTERS MCD43A4');
  var annees = CONFIG.annees_modis;
  var ind = cfg.INDICES.mcd43a4;
  sites.forEach(function(site) {
    var sid = site.site_id;
    var region = site.geom;

    annees.forEach(function(year) {
      var stack = rasters.buildAnnualStack(modis.mcd43a4Proc, year, CONFIG.step_mcd43a4, CONFIG.periods_mcd43a4, ind, 'mcd43a4');
      stack = stack.set(cfg.exportMetadata({
        sensor : 'MCD43A4_NBAR',
        site_id : sid,
        compositing : 'qualityMosaic_on_qa_weight_continuous',
        qa_weight_ref : 'BRDF_Mandatory_Quality_le_1',
        brdf_algo : 'RossThick_Li_Sparse_Reciprocal',
        nbar_geometry : 'common_view_geometry_nadir_local_solar_noon',
        doy_convention : 'DOY_per_pixel',
        indices : ind.join(','),
      }));

      // découpe sur le rectangle englobant, pour garder les pixels de bordure
      Export.image.toDrive({
        image : stack.clip(region.bounds()),
        description : 'MCD43A4_' + sid + '_' + year + '_stack8d',
        folder : FOLDER,
        fileNamePrefix : 'MCD43A4_' + sid + '_' + year + '_stack8d',
        region : region,
        scale : CONFIG.scales.mcd43a4,
        crs : CONFIG.crs_export,
        crsTransform : CONFIG.crs_transforms.mcd43a4,
        maxPixels : CONFIG.max_pixels_rasters,
        formatOptions : {cloudOptimized: true}
      });
    });

    print('[MCD43A4] ' + annees.length + ' rasters pour ' + sid);
  });
}

// 16. Rasters VNP43IA4 : même pile de 8 jours
function runRastersVnp43ia4() {
  var sites = cfg.loadSites();
  var FOLDER = CONFIG.dossiers.rasters_vnp43ia4;
  print('RASTERS VNP43IA4');
  var annees = CONFIG.annees_viirs;
  var ind = cfg.INDICES.vnp43ia4;
  sites.forEach(function(site) {
    var sid = site.site_id;
    var region = site.geom;

    annees.forEach(function(year) {
      var stack = rasters.buildAnnualStack(viirs.vnp43ia4Proc, year, CONFIG.step_mcd43a4, CONFIG.periods_mcd43a4, ind, 'vnp43ia4');
      stack = stack.set(cfg.exportMetadata({
        sensor : 'VNP43IA4_NBAR_SNPP',
        site_id : sid,
        compositing : 'qualityMosaic_on_qa_weight_continuous',
        qa_weight_ref : 'VNP43IA4_V002_UG_Mandatory_Quality_le_1',
        brdf_algo : 'RossThick_Li_Sparse_Reciprocal',
        nbar_geometry : 'common_view_geometry_nadir_local_solar_noon',
        plateforme : 'SNPP_only',
        doy_convention : 'DOY_per_pixel',
        indices : ind.join(','),
        continuity_ref : 'VNP43_designed_for_MODIS_BRDF_continuity'
      }));

      // découpe sur le rectangle englobant, pour garder les pixels de bordure
      Export.image.toDrive({
        image : stack.clip(region.bounds()),
        description : 'VNP43IA4_' + sid + '_' + year + '_stack8d',
        folder : FOLDER,
        fileNamePrefix : 'VNP43IA4_' + sid + '_' + year + '_stack8d',
        region : region,
        scale : CONFIG.scales.vnp43ia4,
        crs : CONFIG.crs_export,
        crsTransform : CONFIG.crs_transforms.vnp43ia4,
        maxPixels : CONFIG.max_pixels_rasters,
        formatOptions : {cloudOptimized: true}
      });
    });

    print('[VNP43IA4] ' + annees.length + ' rasters pour ' + sid);
  });
}

// 17. Rasters MCD12Q2 : six dates de transition, amplitude, aire et QA, pour deux cycles (Gray et al., 2022) ; 32767 vaut NA, converti dans R
function runRastersMcd12q2() {
  var sites = cfg.loadSites();
  var FOLDER = CONFIG.dossiers.rasters_mcd12q2;

  print('RASTERS MCD12Q2');

  var annees = CONFIG.annees_mcd12;

  var BANDES_PHENO = [
    'Greenup_1',
    'Greenup_2',
    'MidGreenup_1',
    'MidGreenup_2',
    'Maturity_1',
    'Maturity_2',
    'Peak_1',
    'Peak_2',
    'Senescence_1',
    'Senescence_2',
    'MidGreendown_1',
    'MidGreendown_2',
    'Dormancy_1',
    'Dormancy_2',
    'EVI_Amplitude_1',
    'EVI_Amplitude_2',
    'EVI_Area_1',
    'EVI_Area_2',
    'QA_Overall_1',
    'QA_Overall_2'
  ];

  sites.forEach(function(site) {
    var sid = site.site_id;
    var region = site.geom;

    annees.forEach(function(year) {
      var yearStart = ee.Date.fromYMD(year, 1, 1);
      var yearEnd = ee.Date.fromYMD(year + 1, 1, 1);

      var ic = modis.mcd12q2.filterBounds(region).filterDate(yearStart, yearEnd);

      // Les années non-publiées sont sautées
      if (ic.size().getInfo() === 0) {
        print('[MCD12Q2] Année ' + year + ' vide pour ' + sid + ', ignorée');
        return;
      }

      var img = ic.first().select(BANDES_PHENO); // MCD12Q2 annuel : une image par an

      var stack = img.set(cfg.exportMetadata({
        sensor : 'MCD12Q2',
        site_id : sid,
        year : year,
        algorithm : 'HPLM_cubic_spline_thresholds',
        cycles : '2_cycles_max_par_an',
        fill_value : '32767',
        continuity_note : 'VNP22Q2_HPLM_curvature_divergence'
      }));

      Export.image.toDrive({
        image : stack.toFloat().clip(region.bounds()),
        description : 'MCD12Q2_' + sid + '_' + year,
        folder : FOLDER,
        fileNamePrefix : 'MCD12Q2_' + sid + '_' + year,
        region : region,
        scale : CONFIG.scales.mcd12q2,
        crs : CONFIG.crs_export,
        crsTransform : CONFIG.crs_transforms.mcd12q2,
        maxPixels : CONFIG.max_pixels_rasters,
        formatOptions : {cloudOptimized: true}
      });
    });

    print('[MCD12Q2] rasters soumis pour ' + sid);
  });
}

// 18. Rasters VNP22Q2 : modèle HPLM (Zhang et al., 2018) sur l'EVI2 de VNP43IA4, six dates de transition par cycle, EVI2 aux transitions, aire et qualité
function runRastersVnp22q2() {
  var sites = cfg.loadSites();
  var FOLDER = CONFIG.dossiers.rasters_vnp22q2;

  print('RASTERS VNP22Q2');

  var annees = CONFIG.annees_vnp22;

  var BANDES_PHENO = [
    'Onset_Greenness_Increase_1',
    'Onset_Greenness_Increase_2',
    'Date_Mid_Greenup_Phase_1',
    'Date_Mid_Greenup_Phase_2',
    'Onset_Greenness_Maximum_1',
    'Onset_Greenness_Maximum_2',
    'Onset_Greenness_Decrease_1',
    'Onset_Greenness_Decrease_2',
    'Date_Mid_Senescence_Phase_1',
    'Date_Mid_Senescence_Phase_2',
    'Onset_Greenness_Minimum_1',
    'Onset_Greenness_Minimum_2',
    'EVI2_Onset_Greenness_Increase_1',
    'EVI2_Onset_Greenness_Maximum_1',
    'EVI2_Growing_Season_Area_1',
    'EVI2_Growing_Season_Area_2',
    'Greenness_Agreement_Growing_Season_1',
    'Greenness_Agreement_Growing_Season_2',
    'PGQ_Growing_Season_1',
    'PGQ_Growing_Season_2'
  ];

  sites.forEach(function(site) {
    var sid = site.site_id;
    var region = site.geom;

    annees.forEach(function(year) {
      var yearStart = ee.Date.fromYMD(year, 1, 1);
      var yearEnd = ee.Date.fromYMD(year + 1, 1, 1);

      var ic = viirs.vnp22q2.filterBounds(region).filterDate(yearStart, yearEnd);

      if (ic.size().getInfo() === 0) {
        print('[VNP22Q2] Année ' + year + ' vide pour ' + sid + ', ignorée');
        return;
      }

      var img = ee.Image(ic.first()).select(BANDES_PHENO);

      var stack = img.set(cfg.exportMetadata({
        sensor : 'VNP22Q2',
        site_id : sid,
        year : year,
        algorithm : 'HPLM_Hybrid_Piecewise_Logistic_Model',
        evi2_source : 'VNP43IA4_NBAR_500m',
        cycles : '2_cycles_max_par_an',
        transition_def : 'extrema_derivee_courbure_K_prime_t',
        continuity_ref : 'MCD12Q2_HPLM_diff',
      }));

      Export.image.toDrive({
        image : stack.toFloat().clip(region.bounds()),
        description : 'VNP22Q2_' + sid + '_' + year,
        folder : FOLDER,
        fileNamePrefix : 'VNP22Q2_' + sid + '_' + year,
        region : region,
        scale : CONFIG.scales.vnp22q2,
        crs : CONFIG.crs_export,
        crsTransform : CONFIG.crs_transforms.vnp22q2,
        maxPixels : CONFIG.max_pixels_rasters,
        formatOptions : {cloudOptimized: true}
      });
    });

    print('[VNP22Q2] rasters soumis pour ' + sid);
  });
}

// ROUTAGE

// 19. Routage final
print('RUNNER_TO_RUN :', RUNNER_TO_RUN);

var RUNNERS = {
  'csv_era5' : runCsvEra5,
  'csv_mcd43a4' : runCsvMcd43a4,
  'csv_mcd12q2' : runCsvMcd12q2,
  'csv_vnp43ia4' : runCsvVnp43ia4,
  'csv_vnp22q2' : runCsvVnp22q2,
  'rasters_mcd43a4' : runRastersMcd43a4,
  'rasters_vnp43ia4': runRastersVnp43ia4,
  'rasters_mcd12q2' : runRastersMcd12q2,
  'rasters_vnp22q2' : runRastersVnp22q2
};

if (RUNNERS[RUNNER_TO_RUN]) {
  RUNNERS[RUNNER_TO_RUN]();
} else if (RUNNER_TO_RUN === 'all') {
  Object.keys(RUNNERS).forEach(function(nom) {
    if (RUNNERS_ACTIFS[nom]) RUNNERS[nom]();
  });
} else {
  print('ERREUR : RUNNER_TO_RUN inconnu = ' + RUNNER_TO_RUN);
  print('Options valides : ' + Object.keys(RUNNERS).join(', ') + ', all');
}
