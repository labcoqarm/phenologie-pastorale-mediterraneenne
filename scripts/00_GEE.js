// Mise en place de Google Earth Engine

// Ce script tourne dans le Code Editor (code.earthengine.google.com) ; il lit les emprises des sites depuis des assets et ecrit des CSV/rasters sur un Google Drive personnel.

// Pour le faire tourner de zero :
  // A. Accès (à faire une fois) :
    // 1. Compte Google + projet Cloud enregistré pour Earth Engine.
    // 2. Inscription : code.earthengine.google.com/register. Usage NONCOMMERCIAL eligible : gratuit, aucun compte de facturation a configurer. Depuis le 26/09/2025 le questionnaire d'eligibilite noncommercial est requis pour garder l'acces.
  // B. Emprise des sites :
    // SITES_CONFIG ci-dessous pointe vers des assets (ex. projects/cefemodisessai/assets/laFage).
      //Pour les recreer :
        // 1. Code Editor > onglet Assets (panneau gauche) > NEW > Table upload > Shapefile.
          // Charger le .shp + .shx + .dbf + .prj de chaque site.
          // L'asset atterrit dans projects/<PROJECT_ID>/assets/<nom>.
        // 2. Remplacer les chemins 'asset' de SITES_CONFIG par le nom qu'on veut.
        // 3. Verifier en haut du Code Editor que le projet Cloud actif est bien celui qui contient les assets (cliquer sur l'icone de compte si besoin).
  // C. Lancer :
    // 1. Coller ce script dans un fichier du Code Editor (onglet Scripts > NEW).
    // 2. Choisis quoi lancer :
      // un seul produit : RUNNER_TO_RUN = 'csv_mcd43a4' (par ex.) ;
      // toute la chaîne : RUNNER_TO_RUN = 'all', puis cocher 'true' les produits voulus dans RUNNERS_ACTIFS (les 'false' sont sautés).
    // 3. Cliquer sur  Run. Puis aller dans l'onglet Tasks (panneau droit) et cliquer sur RUN sur chaque tache. Confirmer les parametres (les garder tels quels) et valider.
// D. Récupérer les sorties :
  // Chaque runner ecrit dans un dossier Drive distinct (CONFIG.dossiers) :
    // CAMIN_csv_ERA5land, CAMIN_csv_MCD43A4, CAMIN_csv_MCD12Q2,CAMIN_csv_VNP43IA4, ...
    // CAMIN_rasters_MCD43A4, CAMIN_rasters_MCD12Q2, ...
  // Telecharger ces dossiers depuis Google Drive et les déposer dans fichiers/00_GEE/ (l'arborescence que lisent DIR_GEE_CSV / DIR_IN_* sur R).
  // Les noms de fichiers (MCD43A4_<sid>_daily_2000_2025.csv, etc.) sont ceux qu'attendent les file_pat des scripts R : ne pas les renommer.
// E. Quotas et durées :
  // Les CSV (reduction au polygone) sont légers et rapides. Les rasters (pixel-a-pixel, une image par année et par site) sont lourds : les lancer par lots et surveiller l'onglet Tasks.
  // tile_scale = 4 est deja regle pour limiter "User memory limit exceeded".
  // En cas de quota EECU mensuel epuise, les taches continuent en mode plus lent (pas de perte).

// ====================================================================
// ACQUISITION GEE - rasters et csv des produits satellitaires et climatiques
// Auteur : Armand Lecoq, 2026
// --------------------------------------------------------------------
// A. RÉGLAGES
//  1. Sélecteur de runner
//  2. Activation par produit
//  3. Configuration globale (+ index RÉGLAGES)
// B. BRIQUES
//  4. Indice EVI2
//  5. Collection MODIS
//  6. ERA5-Land
//  7. VIIRS
//  8. Extracteurs
//  9. Stacks annuels rasters
// C. RUNNERS
//  10. CSV ERA5
//  11. CSV MCD43A4
//  12. CSV MCD12Q2
//  13. CSV VNP43IA4
//  14. CSV VNP22Q2
//  15/16 Rasters MCD43A4/VNP43IA4
//  17/18 Rasters MCD12Q2/VNP22Q2
// D. ROUTAGE
//  19. Routage final
// ====================================================================

// ============================================================
// RÉGLAGES
// ============================================================

// ===== 1. Sélecteur de runner =====
// Le script est découpé en "runners".
// Chaque runner est une tâche autonome qui calcule un jeu de données et l'envoie sur Google Drive (un dossier par produit).
// On lance soit un seul produit, soit tous.

// Instructions :
  // Pour ne lancer qu'un runner : mettre son nom (entre quotes) dans RUNNER_TO_RUN.
  // Pour tout enchaîner : mettre 'all', et le script lance les runners cochés 'true' dans le bloc RUNNERS_ACTIFS.

// Runners disponibles :
  // CSV - une série temporelle par site :
    // 'csv_era5' : 6 variables de climat journalières (ERA5-Land)
    // 'csv_mcd43a4' : produit MODIS, EVI2 tous les 8 jours
    // 'csv_mcd12q2' : produit phénologique MODIS
    // 'csv_VNP43IA4' : produit VIIRS, EVI2 tous les 8 jours
  // Rasters - images annuelles, une valeur par pixel :
    // 'rasters_mcd43a4' : piles annuelles MODIS EVI2
    // 'rasters_vnp43ia4' : piles annuelles VIIRS EVI2
    // 'rasters_mcd12q2' : produit phénologique MODIS pixel par pixel
    // 'rasters_vnp22q2' : produit phénologique VIIRS pixel par pixel
  // 'all' enchaîne tous les runners marqués 'true' dans RUNNERS_ACTIFS

var RUNNER_TO_RUN = 'all';

// ===== 2. Activation par produit =====
// Cette section sert "d'interrupteurs". Quand "all" est lancé, le script parcourt cette liste, et n'exécute que les runners marqués 'true'. Les 'false' sont sautés.
  // true = produit calculé et exporté sur le drive
  // false = produit ignoré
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

// ===== 3. Configuration globale =====
function rangeJS(a, b) { // rangeJS(a, b) fabrique la liste des annees [a, a+1, ..., b].
  var r = []; // liste vide
  for (var y = a; y <= b; y++) { r.push(y); } // ajout de chaque année
  return r; // renvoie de la liste remplie
}

// cfg regroupe TOUS les reglages du script (periodes, dossiers Drive, echelles, liste des sites...).
// L'ecriture (function(){ ... })() execute le bloc et ne rend visible que ce qu'on range dans "ns" ; tout le reste reste prive.
// Intért : un seul endroit à modifier pour changer un parametre, et aucun risque que deux sections du script reutilisent par accident le meme nom de variable.

// ---- RÉGLAGES : les boutons à toucher (valeurs réelles dans CONFIG) ----
// Qualité BRDF :
//  brdf_qa_max = 1
//  0 = pleine inversion seule ; 1 ajoute la dégradée (Schaaf et al., 2002)
// Compositing :
//  step_mcd43a4 = 8 -> pas du composite, en jours
//  periods_mcd43a4 = 46 -> nombre de tranches sur l'année, calé sur MCD12Q2 (Gray et al., 2022)
// Mémoire :
//  tile_scale = 4 -> monter à 8/16 si "User memory limit exceeded"
// Période MODIS :
//  annees_modis = 2001..2025
//  annees_mcd12 = 2001..2024
// Période VIIRS :
//  annees_viirs = 2012..2025
//  annees_vnp22 = 2013..2024
// Sorties Drive :
//  CONFIG.dossiers -> noms lus tels quels par R, ne pas renommer
// ----------------------------------------------------------------------------------

var cfg = (function() {
  var ns = {}; // objet à remplir, puis à renvoyer tout en bas (ns = "namespace")

  ns.CONFIG = {
periodes : {
      // Plages temporelles de chaque capteur :
      modis : {start: '2000-01-01', end: '2026-01-01'}, // Couvre 2000 à 2025
      era5 : {start: '2000-01-01', end: '2026-01-01'},
      viirs : {start: '2012-01-01', end: '2026-01-01'}, // couvre 2012 à 2025
      mcd12 : {start: '2001-01-01', end: '2025-01-01'}, // MCD12Q2 : cycles 2001 à 2024
      vnp22 : {start: '2013-01-01', end: '2025-01-01'} // VNP22Q2 : cycles 2013 à 2024
    },
    // Années à parcourir par capteur :
      // Liste d'années sur les boucles annuelles.
      // La première année de chaque capteur est écartée quand elle est incomplète (les capteurs sont lancés en cours d'année)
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

    // Résolution de chaque capteur, en mètres :
      // Taille d'un pixel à sa résolution d'origine
    scales : {
      mcd43a4 : 500,
      mcd12q2 : 500,
      era5 : 11132, // longueur d'un degré en mètres, pas la maille ERA5-Land (~9 km) ; sans effet car extraction ponctuelle au centroïde
      vnp43ia4 : 500,
      vnp22q2 : 500
    },

    // CRS de sortie : UTM zone 31N (adapté au sud de la France)
    crs_export : 'EPSG:32631',

    // Fixation de la grille des rasters :
      // Force chaque raster sur la même grille (alignée sur l'origine 0,0 en UTM 31N), pour que les images des différentes années se superposent pixel sur pixel.
      // Format [largeur_pixel, 0, origine_x, 0, -hauteur_pixel, origine_y]
    crs_transforms : {
      mcd43a4 : [500, 0, 0, 0, -500, 0],
      mcd12q2 : [500, 0, 0, 0, -500, 0],
      vnp43ia4 : [500, 0, 0, 0, -500, 0],
      vnp22q2 : [500, 0, 0, 0, -500, 0]
    },

    // Découpage de l'année en période (pour les rasters empilés) :
      // Chaque année est tranchée en périodes égales, et garde une image par période :
        // MODIS Standard : 23 tranches de 16 jours
        // MCD43A4 seul : 46 tranches de 8 jours (suit la cadence de MCD12Q2) (Gray et al., 2022)
    periods_mcd43a4 : 46,
    step_mcd43a4 : 8,

    // Seuils de filtrage qualité :
    seuils : {
      brdf_qa_max : 1
      // Qualité BRDF de MCD43A4/VNP43IA4 (Schaaf et al., 2002, 2024)
        // 0 (meilleure inversion) et 1 (inversion degradée mais exploitable) sont gardés
        // 255 (pixel vide) est jeté
    },

    // Paramétrages GEE :
    fill_val : -9999, // Valeur écrite quand une donnée manque (équivalent NA côté R)
    max_pixels : 1e9, // plafond de pixels pour un csv
    max_pixels_rasters : 1e10, // plafond de pixel pour les rasters
    tile_scale : 4 // découpe le calcul en tuile pour éviter le "memory limit exceeded"
  };

  // Liste des sites à traiter
    // Chaque site pointe vers un asset GEE (une emprise, chargée comme shapefile)
    // Pour ajouter un site : recréer son asset dans le projet et le déclarer ici
  ns.SITES_CONFIG = [
    { site_id : 'laFage', label : 'LAFAGE', asset : 'projects/cefemodisessai/assets/laFage' }, // entree de configuration : 1 site (asset, label, geom)
    { site_id : 'domaineMerle', label : 'MERLE', asset : 'projects/cefemodisessai/assets/domaineMerle' },
    // { site_id : 'ALPILLES', label : 'ALPILLES', asset : 'projects/cefemodisessai/assets/ALPILLES' },
    // { site_id : 'CARMEJANE', label : 'CARMEJANE', asset : 'projects/cefemodisessai/assets/CARMEJANE' },
    // { site_id : 'GARRIGUES_LANGUEDOCIENNES', label : 'GARRIGUES_LANGUEDOCIENNES', asset : 'projects/cefemodisessai/assets/GARRIGUES_LANGUEDOCIENNES' },
    // { site_id : 'CORBIERES_FENOUILLEDES', label : 'CORBIERES_FENOUILLEDES', asset : 'projects/cefemodisessai/assets/CORBIERES_FENOUILLEDES',
      // pts_asset : 'projects/cefemodisessai/assets/PTS_CORB_FEN', pts_buffer_m : 250 } // pts_asset = 'projects/cefemodisessai/assets/PTS_CORB_F
  ];

  // Indice de végétation
  ns.INDICES = {
    mcd43a4 : ['EVI2'],
    vnp43ia4 : ['EVI2'],
  };

  // Date d'export :
    // Ecrite dans les métadonnées de chaque sorte
    // Calculée une fois au format AAAA-MM-JJ avec l'horloge du navigateur
  var EXPORT_DATE = (function() {
    var d = new Date();
    var p = function(n) { return (n < 10 ? '0' : '') + n; };  // Ajoute un zéro devant les nombres < 10
    return d.getFullYear() + '-' + p(d.getMonth() + 1) + '-' + p(d.getDate());
  })();

    // Prépare le bloc de métadonnées attaché à chaque export (date + système de coordonnées), en y ajoutant les champs propres à chaque produit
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

    // Fusionne deux jeux de métadonnées en un seul :
  ns.mergeMeta = function(base, extras) {
    var result = {};
    for (var k1 in base) {
      if (base.hasOwnProperty(k1)) result[k1] = base[k1];
    }
    if (extras) {
      for (var k2 in extras) {
        if (extras.hasOwnProperty(k2)) result[k2] = extras[k2];
      }
    }
    return result;
  };

  // Chargement des emprises des sites :
    // Pour chaque site :
      // Chargement de l'asset
      // Fusion des morceau en une seule géométrie
      // Calcule son centroïde
      // Cas de Corbières-Fenouillèdes : l'emprise est faite de buffer, à partir des points, avant de les fusionner
  ns.loadSites = function() {
    return ns.SITES_CONFIG.map(function(s) {
      var fc = ee.FeatureCollection(s.asset);
      var geom = fc.geometry().dissolve(); // Un seul polygone sans frontières internes
      if (s.pts_asset) { //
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

// ============================================================
// BRIQUES DE CALCUL
// ============================================================

// ===== 4. Indice de végétation =====
  // EVI2 (Jiang et al., 2008) :
    // Version à deux bandes de l'EVI, rouge et proche infrarouge, sans la bande bleue
    // Les deux fonctions calculent le même indice mais corrigent une différence d'unités entre MODIS et VIIRS dans le catalogue GEE
var indices = (function() { // module indices (IIFE : encapsule l'etat interne, expose ns)
  var ns = {};
  // EVI2 pour MCD43A4 (MODIS) :
    // Bandes utilisées :
      // Band1 = rouge ; band2 = proche infrarouge, à 500m
      // Sur GEE, ces rélfectances sont en entier *10000
    // EVI2 (2 bandes) choisi plutôt qu'EVI (3 bandes) :
      // L'EVI sature en hiver nuageux (Jin et Eklundh, 2014)
      // L'EVI2 n'utilise que rouge + infrarouge -> reste stable
  ns.computeIndicesMCD43A4 = function(image) {
    var red = image.select('Nadir_Reflectance_Band1').toFloat();
    var nir = image.select('Nadir_Reflectance_Band2').toFloat();
    // Formule (Jiang et al., 2008) : 2,5 * (NIR - Rouge) / (NIR + 2,4 * Rouge + 1)
    // Les réflectances sont en *10000 : la constante +1 devient +10000
    var evi2 = nir.subtract(red).multiply(2.5).divide(nir.add(red.multiply(2.4)).add(10000)).rename('EVI2').clamp(-1, 1); // Borne le résultat entre -1 et 1

    return ee.Image(image.addBands([evi2]).copyProperties(image, ['system:time_start', 'system:index'])); // Ajoute la bande EVI2 à l'image, en gardant sa date et son identifiant
  };

  // EVI2 pour VNP43IA4 (VIIRS) :
    // VNP43IA4 livre déjà ses réflectances entre 0 et 1.
    // Bandes utilisées (Vermote et al., 2023 ; Schaaf et al., 2024) :
      // I1 = Rouge
      // I2 = proche infrarouge
      // 500 m après rééchantillonnage depuis les 375 m d'origine
  ns.computeIndicesVNP43IA4 = function(image) {
    var red = image.select('Nadir_Reflectance_I1').toFloat();
    var nir = image.select('Nadir_Reflectance_I2').toFloat();
    var evi2 = nir.subtract(red).multiply(2.5).divide(nir.add(red.multiply(2.4)).add(1)).rename('EVI2').clamp(-1, 1);

    return ee.Image(image.addBands([evi2]).copyProperties(image, ['system:time_start', 'system:index']));
  };
return ns;
})();

// ===== 5. Collection MODIS =====
  // Deux produits MODIS mobilisés :
    // MCD43A4 : réflectance NBAR journalière à 500 m (Schaaf et al., 2002, 2004)
    // MCD12Q2 : phénologie annuelle à 500 m (Gray et al., 2022)
  // Choix NBAR :
    // Réflectance corrigée des effets d'angle de visée (correction BRDF, Lucht et al., 2000 ; Schaaf et al., 2002)
    // Ramenée a une géométrie stable "NADIR + midi solaire local"
    // Deux dates peuvent être comparables sans biais lié à la position du satellite
var modis = (function() {
  var ns = {};
  var periode = CONFIG.periodes.modis;

  // Chargement des collections
  ns.mcd43a4 = ee.ImageCollection('MODIS/061/MCD43A4').filterDate(periode.start, periode.end).select(['Nadir_Reflectance_Band1','Nadir_Reflectance_Band2', 'BRDF_Albedo_Band_Mandatory_Quality_Band1', 'BRDF_Albedo_Band_Mandatory_Quality_Band2']);
          // charge la collection                      // restriction de la collection à une plage de date et sélectionne les bandes utiles
  ns.mcd12q2 = ee.ImageCollection('MODIS/061/MCD12Q2').filterDate(CONFIG.periodes.mcd12.start, CONFIG.periodes.mcd12.end);

  // Filtrage qualité BRDF de MCD43A4 :
    // Exigence d'une qualité de 1 sur les deux bandes
    // Au lieu d'un masque binaire, un poids est attribué à chaque pixel : le poids sert à choisir sur une période le meilleur pixel disponible
  ns.applyQaMCD43A4 = function(image) {
    var qa1 = image.select('BRDF_Albedo_Band_Mandatory_Quality_Band1');
    var qa2 = image.select('BRDF_Albedo_Band_Mandatory_Quality_Band2');

    var validBoth = qa1.lte(CONFIG.seuils.brdf_qa_max).and(qa2.lte(CONFIG.seuils.brdf_qa_max)); // qualité acceptable sur les deux bandes

    var qaMax = qa1.max(qa2);  // la moins bonne des deux bandes est retenue
    var qaWeight = ee.Image(1).where(qaMax.eq(1), 0.5).updateMask(validBoth).rename('qa_weight');
                  // poids de 1, ramené à 0.5 si la qualité est dégradée, et garde seulement les pixels validés

    return ee.Image(image.updateMask(validBoth).addBands(qaWeight).copyProperties(image, ['system:time_start', 'system:index']));
  };

  // Final MCD43A4
    // Application du filtre qualité, puis calcul de l'EVI2 sur chaque image de la série
  ns.mcd43a4Proc = ns.mcd43a4.map(ns.applyQaMCD43A4).map(indices.computeIndicesMCD43A4);

  return ns;
})();

// ===== 6. ERA5-Land =====
  // Chargement et mise en forme des variables climatiques
  // 6 bandes brutes ERA5-Land converties en °C ou mm + calcul humidité relative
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
    var doy  = date.getRelative('day', 'year').add(1); // jour de l'année (1 à 365)

    // ERA5 donne les températures en Kelvin -> passage en °C
    var tmean = img.select('temperature_2m').subtract(273.15).rename('Tmean_C');
    var tmin = img.select('temperature_2m_min').subtract(273.15).rename('Tmin_C');
    var tmax = img.select('temperature_2m_max').subtract(273.15).rename('Tmax_C');

    var precip = img.select('total_precipitation_sum').multiply(1000).rename('P_mm'); // mètres -> mm
    // ATTENTION : pev ERA5-Land, écarté comme PET (ratio 2-5x vs Hargreaves-Samani).
    // Exporté pour archive/comparaison seulement.
    // Ne pas prendre cette colonne pour une PET.
    var pet = img.select('potential_evaporation_sum').abs().multiply(1000).rename('PET_mm');

    var tdC = img.select('dewpoint_temperature_2m').subtract(273.15);

    // Humidité relative :
      // Rapport des pressions de vapeur à la rosée et à l'air (formule de Magnus)
      // Le rapport élimine la constante 6.1094, et restent 17.625 et 243,04
      // Bornée entre 0 et 100
    var rh = ee.Image(100).multiply(  // rh := ee.Image(100).multiply(
      tdC.multiply(17.625).divide(tdC.add(243.04)).exp().divide(tmean.multiply(17.625).divide(tmean.add(243.04)).exp())  // operation arithmetique bande a bande
    ).min(100).max(0).rename('RH_pct');

    // Rassemble les 6 variables en une image
    // Garde la date
    // Noté en année/mois/jour/jour de l'année dans les métadonnées
    return ee.Image(ee.Image.cat([tmean, tmin, tmax, precip, pet, rh]) // valeur retournee
      .copyProperties(img, ['system:time_start']).set({year: date.get('year'), month: date.get('month'), day: date.get('day'),  doy:   doy})); // attache des proprietes (metadonnees d'export)
  };

  ns.era5Conv = ns.era5.map(ns.convertER5);

  return ns;
})();

// ===== 7. VIIRS =====
  // Désactivé ici, mais VIIRS devrait prendre le relais de MODIS, en fin de vie
  // Continuité voulue par la NASA (Justice et al., 2013)
  // Deux produits :
    // VNP43IA4 : réflectance NBAR 500 m, relais de MCD43A4 (Schaaf et al., 2024)
    // VNP22Q2 : phénologie 500 m, relais de MCD12Q2 (Zhang et al., 2018)
  // La phénologie VNP22Q2 ne se superpose pas exactement à MCD12Q2 en zone sub-méditerranéenne (Tran et al., 2025)
  // Trois causes : algorithmes différents, source EVI2 différentes et orbitagraphie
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

    var validBoth = qa1.lte(CONFIG.seuils.brdf_qa_max).and(qa2.lte(CONFIG.seuils.brdf_qa_max));  // combine les conditions (ET/OU logique)

    var qaMax = qa1.max(qa2); // La moins bonne des deux bandes
    var qaWeight = ee.Image(1).where(qaMax.eq(1), 0.5).updateMask(validBoth).rename('qa_weight');

    return ee.Image(image.updateMask(validBoth).addBands(qaWeight).copyProperties(image, ['system:time_start', 'system:index'])); // valeur retournee
  };

  // VNP43IA4 prête à l'emploi : filtre qualité puis calcul de l'EVI2
  ns.vnp43ia4Proc = ns.vnp43ia4.map(ns.applyQaVNP43IA4).map(indices.computeIndicesVNP43IA4);

  return ns;
})();

// ===== 8. Extracteurs =====
  // Réduction d'une ImageCollection en FeatureCollection par site
var extractors = (function() {
  var ns = {};
  var MAX_PIXELS = CONFIG.max_pixels;
  var TILE_SCALE = CONFIG.tile_scale;
  var FILL_VAL   = CONFIG.fill_val;

// ERA5-Land (maille ~9 km, lue au centroïde) :
    // Lecture de la valeur au centroïde (Reducer.first) ; une feature par jour
  ns.extractERA5 = function(site) {
    var siteId = site.site_id;
    var pt = site.centroid;

    return era5land.era5Conv.map(function(img) {
      var valeurs = img.reduceRegion({
        reducer : ee.Reducer.first(),
        geometry  : pt,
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

// ===== 9. Stacks annuels des rasters =====
  // Pour chaque periode, le pixel retenu est celui de meilleure qualite BRDF (qualityMosaic sur qa_weight).
  // Une bande doy_pNN garde le DOY effectif du pixel choisi, qui n'est pas le DOY central de la periode (Testa et al. 2014).
  // La bande qa_pNN porte le poids : 1.0 pleine inversion, 0.5 inversion degradée (Schaaf et al., 2002, 2024).
var rasters = (function() {
  var ns = {};
  var MAX_PIXELS_R = CONFIG.max_pixels_rasters;
  var TILE_SCALE = CONFIG.tile_scale;
  var FILL_VAL = CONFIG.fill_val;

  // Label de période zéro-padde : 1 devient p01, 12 devient p12
  function periodLabel(pnum) {
    pnum = ee.Number(pnum);
    var s = pnum.format('%d');
    return ee.String(ee.Algorithms.If(pnum.lt(10), ee.String('p0').cat(s), ee.String('p').cat(s)));
  }

  // Composite d'une période :
    // meilleur pixel par qualityMosaic + DOY effectif
    // Si la période est vide, renvoie d'une image masquée
  function periodComposite(icPeriod, ind, pLabel, yearStart) {
    var bandsOut = ind.concat(['doy', 'qa_weight']);

    // Ajoute à chaque image son DOY comme bande
    var icWithDoy = icPeriod.map(function(img) {
      // DOY compté depuis le 1er janvier de l'année traitée : la 46e période déborde sur l'année suivante (367, 368...)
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

  // Réduction série :
    // CSV contient la médiane spatiale non-pondérée des pixels du site (Tian et al., 2021)
    // Une ligne par période
    // la date est portée par le DOY effectif médian (Testa et al., 2014)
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

    // Float32 obligatoire, sinon mélange de Byte (qa_weight), de Float32 (indices) et Float64 (Constantes)
    // GDAL refuse les bandes hétérogènes dans un même GeoTIFF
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

// ============================================================
// RUNNERS
// ============================================================

// ===== 10. CSV ERA5-Land =====
  // Série climatique journalière par site, exportée en CSV
function runCsvEra5() {
  var sites  = cfg.loadSites();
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

// ===== 11. CSV MCD43A4 =====
  // Série EVI2 composite 8 jours (46 périodes/an), exportée en CSV
function runCsvMcd43a4() {
  var sites  = cfg.loadSites();
  var FOLDER = CONFIG.dossiers.csv_mcd43a4;
  print('CSV MCD43A4');
  var ind = cfg.INDICES.mcd43a4;
  sites.forEach(function(site) {
    var sid = site.label;
    var fc = rasters.reduceSeriePeriodique(site, modis.mcd43a4Proc, ind, CONFIG.step_mcd43a4, CONFIG.periods_mcd43a4, CONFIG.annees_modis, 'MCD43A4_NBAR', CONFIG.scales.mcd43a4);
    fc = fc.map(function(f) {
      return f.set(cfg.exportMetadata({
        sensor : 'MCD43A4_NBAR', site_id : sid, scale_m : CONFIG.scales.mcd43a4,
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

// ===== 12. CSV MCD12Q2 =====
  // Phénologie (une ligne par année * cycle)
  // Dates en jours-depuis-1970, qui seront converties sur R
  // Fill 32767 masque avant la médiane
function runCsvMcd12q2() {
  var sites  = cfg.loadSites();
  var FOLDER = CONFIG.dossiers.csv_mcd12q2;
  print('CSV MCD12Q2');
  var BASES = ['Greenup','MidGreenup','Maturity','Peak','Senescence','MidGreendown','Dormancy','EVI_Amplitude','EVI_Area','QA_Overall'];  // BASES := ['Greenup','MidGreenup','Maturity','Peak','Sen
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
        // Année vide -> dictionnaire de fill_val, pour garder le même schéma de colonne
        var stats = ee.Dictionary(ee.Algorithms.If(ic.size()
        .gt(0),ee.Image(ic.first()).select(bnds, BASES)
        .updateMask(ee.Image(ic.first()).select(bnds, BASES).neq(32767))
        .reduceRegion({ reducer: med, geometry: region, scale: CONFIG.scales.mcd12q2, maxPixels: CONFIG.max_pixels, tileScale: CONFIG.tile_scale }), ee.Dictionary.fromLists(BASES, ee.List.repeat(CONFIG.fill_val, BASES.length))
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

// ===== 13. CSV VNP43IA4 (relais VIIRS de MCD43A4, EVI2 8 j) =====
function runCsvVnp43ia4() {
  var sites = cfg.loadSites();
  var FOLDER = CONFIG.dossiers.csv_vnp43ia4;
  print('CSV VNP43IA4');
  var ind = cfg.INDICES.vnp43ia4;
  sites.forEach(function(site) {
    var sid = site.label;
    var fc = rasters.reduceSeriePeriodique(site, viirs.vnp43ia4Proc, ind, 8, 46, CONFIG.annees_viirs, 'VNP43IA4_NBAR_SNPP', CONFIG.scales.vnp43ia4);
    fc = fc.map(function(f) {
      return f.set(cfg.exportMetadata({
        sensor:'VNP43IA4_NBAR_SNPP',
        site_id:sid,
        scale_m:CONFIG.scales.vnp43ia4,
        compositing:'qualityMosaic_qa_weight_8j',
        reduction:'spatial_median_unweighted_intersecting_pixels' }));
    });
    var sel = [
      'site_id',
      'sensor',
      'date',
      'year',
      'doy'
    ].concat(ind)
    .concat([
      'qa',
      'reduction',
      'compositing',
      'export_date',
      'crs_export'
    ]);
    Export.table.toDrive({ collection: fc, description: 'VNP43IA4_' + sid + '_daily_2012_2025', folder: FOLDER, fileNamePrefix: 'VNP43IA4_' + sid + '_daily_2012_2025', fileFormat: 'CSV', selectors: sel });
    print('[VNP43IA4 CSV] serie 8 j soumise pour ' + sid);
  });
}

// ===== 14. CSV VNP22Q2 (relais VIIRS de MCD12Q2, dès 2013) =====
function runCsvVnp22q2() {
  var sites  = cfg.loadSites();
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
        var stats = ee.Dictionary(ee.Algorithms.If(ic.size().gt(0),
          ee.Image(ic.first()).select(bnds, BASES)
            .updateMask(ee.Image(ic.first()).select(bnds, BASES).neq(32767))
            .reduceRegion({ reducer: med, geometry: region, scale: CONFIG.scales.vnp22q2, maxPixels: CONFIG.max_pixels, tileScale: CONFIG.tile_scale }),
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

// ===== 15. Rasters MCD43A4 (stack 8 j, 46 périodes) =====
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

      // clip sur les bounds -> évite de perdre les pixels de bordure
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

// ===== 16. Rasters VNP43IA4 (même stack 8 j) =====
function runRastersVnp43ia4() {
  var sites = cfg.loadSites();
  var FOLDER = CONFIG.dossiers.rasters_vnp43ia4;
  print('RASTER VNP43IA4');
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

      // clip sur les bounds -> évite de perdre les pixels de bordure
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

// ===== 17. Rasters MCD12Q2 =====
  // Bandes exportées (Gray et al., 2022) -> six dates de transition + amplitude/aire + QA, en deux cycles :
    // Greenup : reprise de végétation
    // MidGreenup : mi-verdissement
    // Maturity : maximum de verdissement
    // Peak : pic d'EVI2
    // Senescence : début de sénescence
    // MidGreendown : mi-senescence
    // Dormancy : entrée en Dormance
    // EVI_Amplitude
    // EVI_Area
    // QA_Overall
  // Fill 32767 = NA (Gray et al., 2022) : masque avant la médiane, et converti dans R
function runRastersMcd12q2() {
  var sites = cfg.loadSites();
  var FOLDER = CONFIG.dossiers.rasters_mcd12q2;

  print('RASTER MCD12Q2');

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
        print('[MCD12Q2] Année ' + year + ' vide pour ' + sid + ' — skip');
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

    print('[MCD12Q2] ' + annees.length + ' rasters + 1 CSV stats pour ' + sid);
  });
}

// ===== 18. Rasters VNP22Q2 =====
  // HPLM (Zhang et al., 2018) sur EVI2 issu de VNP43IA4
  // Six dates de transition par cycle :
    // Onset_Greenness_Increase : reprise de vegetation
    // Date_Mid_Greenup_Phase : mi-verdissement
    // Onset_Greenness_Maximum : maximum de verdissement
    // Onset_Greenness_Decrease : debut de senescence
    // Date_Mid_Senescence_Phase : mi-senescence
    // Onset_Greenness_Minimum : entree en dormance
    // + EVI2 aux transitions, aire de saison, et qualité (Greenness_Agreement, PGQ).
function runRastersVnp22q2() {
  var sites  = cfg.loadSites();
  var FOLDER = CONFIG.dossiers.rasters_vnp22q2;

  print('Runner rasters_vnp22q2');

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
    'PGQ_Growing_Season_1', 'PGQ_Growing_Season_2'
  ];

  sites.forEach(function(site) {
    var sid = site.site_id;
    var region = site.geom;

    annees.forEach(function(year) {
      var yearStart = ee.Date.fromYMD(year, 1, 1);
      var yearEnd = ee.Date.fromYMD(year + 1, 1, 1);

      var ic = viirs.vnp22q2.filterBounds(region).filterDate(yearStart, yearEnd);

      if (ic.size().getInfo() === 0) {
        print('[VNP22Q2] Année ' + year + ' vide pour ' + sid + ' — skip');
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

    print('[VNP22Q2] ' + annees.length + ' rasters + 1 CSV stats pour ' + sid);  // log dans la console GEE
  });
}

// ============================================================
//  ROUTAGE
// ============================================================

// ===== 19. Routage final =====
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
  if (RUNNERS_ACTIFS.csv_era5)
  runCsvEra5();
  if (RUNNERS_ACTIFS.csv_mcd43a4)
  runCsvMcd43a4();
  if (RUNNERS_ACTIFS.csv_mcd12q2)
  runCsvMcd12q2();
  if (RUNNERS_ACTIFS.csv_vnp43ia4)
  runCsvVnp43ia4();
  if (RUNNERS_ACTIFS.csv_vnp22q2)
  runCsvVnp22q2();
  if (RUNNERS_ACTIFS.rasters_mcd43a4)
  runRastersMcd43a4();
  if (RUNNERS_ACTIFS.rasters_vnp43ia4)
  runRastersVnp43ia4();
  if (RUNNERS_ACTIFS.rasters_mcd12q2)
  runRastersMcd12q2();
  if (RUNNERS_ACTIFS.rasters_vnp22q2)
  runRastersVnp22q2();
} else {
  print('ERREUR : RUNNER_TO_RUN inconnu = ' + RUNNER_TO_RUN);
  print('Options valides :');
  print('csv_era5,');
  print(' rasters_mcd43a4, rasters_vnp43ia4,');
  print(' rasters_mcd12q2, rasters_vnp22q2,');
  print(' all');
}