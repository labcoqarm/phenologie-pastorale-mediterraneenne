# Armand Lecoq, 2026
# Script 2 : bioclimat

# ============================================================
# SOMMAIRE
# ------------------------------------------------------------
# 0. Bootstrap :
# 0.1 Packages
# 0.2 Chemins
# 0.3 Sites
# 0.4 Période
# 0.5 Constantes calcul
# 1. Helpers calculs :
# 1.1 PET Hargreaves-Samani
# 1.2 Agrégation par pas de temps :
# 2. Chargement des sources :
# 2.1 ERA5-Land daily
# 2.2 SAFRAN SIM2 quotidien
# 3. Boucle par site (enrichissement ERA5 + SAFRAN, agrégations) :
# 4. Graphiques
# ============================================================

# 0. Bootstrap :

# ---- RÉGLABLES : boutons à toucher ----
# Période :
# ANNEE_DEBUT = 2000
# ANNEE_FIN = 2025 (années couvertes)
# ------------------------------------------------------------------------------

# 0.1 Packages :
paquets <- c("tidyverse", "lubridate", "ggplot2", "patchwork", "here", "sf", "data.table")
for (pkg in paquets) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}
if (!requireNamespace("R.utils", quietly = TRUE))
  install.packages("R.utils", repos = "https://cloud.r-project.org")

# Thème commun à toutes les figures : fond blanc, grille légère, titre aligné à gauche, légende en haut
theme_pheno <- function(base_size = 10, family = "sans") {
  ggplot2::theme_minimal(base_size = base_size, base_family = family) +
    ggplot2::theme(
      plot.title.position = "plot",
      plot.caption.position = "plot",
      plot.title = ggplot2::element_text(face = "bold"),
      plot.subtitle = ggplot2::element_text(colour = "grey35"),
      plot.caption = ggplot2::element_text(colour = "grey45", hjust = 0),
      strip.text = ggplot2::element_text(face = "bold", hjust = 0),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "grey90", linewidth = 0.3),
      legend.position = "top",
      legend.justification = "left",
      plot.background = ggplot2::element_rect(fill = "white", colour = NA))
}
# Nom des sites dans les titres, et nombres à virgule décimale dans les annotations
NOM_SITE <- c(LAFAGE = "à la Fage", MERLE = "au Merle")
nom_site <- function(sid) if (sid %in% names(NOM_SITE)) NOM_SITE[[sid]] else paste("sur le site", sid)
virgule <- function(x, n) formatC(x, format = "f", digits = n, decimal.mark = ",")

# 0.2 Chemins :
resoudre_dir_fichiers <- function() {
  v_env <- Sys.getenv("CAMIN_DIR", unset = "")
  if (v_env != "" && dir.exists(v_env)) return(v_env)
  args <- commandArgs(trailingOnly = TRUE)
  arg_dir <- grep("^--dir=", args, value = TRUE)
  if (length(arg_dir) > 0) {
    v_cli <- sub("^--dir=", "", arg_dir[1])
    if (dir.exists(v_cli)) return(v_cli)
  }
  if (requireNamespace("here", quietly = TRUE)) {
    v_here <- file.path(here::here(), "fichiers")
    if (dir.exists(v_here)) return(v_here)
  }
  stop("Dossier fichiers/ introuvable : ouvrir le projet .Rproj, ou définir CAMIN_DIR, ou passer --dir=")
}

DIR_FICHIERS <- resoudre_dir_fichiers()

DIR_ERA5 <- file.path(DIR_FICHIERS, "00_GEE", "CAMIN_csv_ERA5land") # à adapter : sous-dossiers d'entrée
DIR_METEO <- file.path(DIR_FICHIERS, "meteoData") # à adapter : dossier SAFRAN (QUOT_SIM2)
DIR_SAFRAN_PRIMARY <- file.path(DIR_METEO, "SAFRAN")
DIR_SAFRAN_FALLBACK <- DIR_METEO
DIR_SAFRAN <- if (
  dir.exists(DIR_SAFRAN_PRIMARY) &&
  length(list.files(DIR_SAFRAN_PRIMARY,
                    pattern = "QUOT_SIM2",
                    ignore.case = TRUE)) > 0) {
  DIR_SAFRAN_PRIMARY
} else {
  DIR_SAFRAN_FALLBACK
}


# Sortie
DIR_SORTIE <- file.path(DIR_FICHIERS, "02_bioclimat")
dir.create(DIR_SORTIE, recursive = TRUE, showWarnings = FALSE)

# 0.3 Sites :
RUN_FIG_ERA5_SAFRAN <- TRUE # figures comparaison ERA5-Land et SAFRAN (biais/RMSE)
  # à adapter : FALSE pour sauter les figures ERA5 vs SAFRAN

# à adapter : sid_gee = nom dans les fichiers GEE ; lat/lon = maille SAFRAN + ET0 Hargreaves ; alt = métadonnée
SITES_CONFIG <- list(
  list(site_id = "LAFAGE", sid_gee = "laFage", lat = 43.9266, lon = 3.0981, alt = 790),
  list(site_id = "MERLE", sid_gee = "domaineMerle", lat = 43.66, lon = 4.99, alt = 25)
)
SITES_ID <- vapply(SITES_CONFIG, `[[`, character(1), "site_id")
# Identifiant des fichiers exportés par GEE
SID_GEE <- setNames(vapply(SITES_CONFIG, function(x) x$sid_gee, character(1)), SITES_ID)

# 0.4 Période
ANNEE_DEBUT <- 2000L
ANNEE_FIN <- 2025L # à adapter : période couverte (cohérente avec les fichiers dispo)

# 0.5 Constantes calcul :
# Profondeurs ERA5-Land CHTESSEL (Munoz-Sabater et al., 2021) :
  # SWC1 0-7 cm, SWC2 7-28 cm, SWC3 28-100 cm, SWC4 100-289 cm.
  # Humidité du sol SAFRAN/SIM2 : WG_RACINE_Q, réserve racinaire intégrale SURFEX
  # (typiquement 0-50 cm), comparable à la moyenne pondérée ERA5 SWC2+SWC3.
# Opérateur null-coalescing (au cas où rlang est absent) :
`%||%` <- function(a, b) if (is.null(a)) b else a

# 1. Helpers calculs :

# 1.1 PET Hargreaves-Samani :
  # Hargreaves & Samani, 1985 : ET0 = 0.0023 (Tmean + 17.8) sqrt(Tmax-Tmin) Ra
  # Allen et al., 1998 : Ra (latitude x DOY), conversion 0.408 mm/MJ.
  # Allen et al., 1998 : Penman-Monteith plus précis en climat semi-aride mais nécessite vent + humidité fiables (ERA5 limité à 9 km insuffisant).

# ET0 de référence, utilisée en repli quand SAFRAN ne fournit pas d'ETP, et pour l'indice d'aridité P/PET.
calc_pet_hargreaves_daily <- function(df, lat_deg) {
  lat_rad <- lat_deg * pi / 180
  df |>
    dplyr::mutate(
      dr_HS = 1 + 0.033 * cos(2 * pi * doy / 365),
      delta_HS = 0.409 * sin(2 * pi * doy / 365 - 1.39),
      ws_HS = acos(pmin(pmax(-tan(lat_rad) * tan(delta_HS), -1), 1)),
      Ra_MJm2_HS = (24 * 60 / pi) * 0.0820 * dr_HS * (ws_HS * sin(lat_rad) * sin(delta_HS) + cos(lat_rad) * cos(delta_HS) * sin(ws_HS)),
      Ra_mm_HS = Ra_MJm2_HS * 0.408,
      TD_HS = pmax(Tmax_C - Tmin_C, 0),
      PET_mm = 0.0023 * Ra_mm_HS * sqrt(TD_HS) * (Tmean_C + 17.8)
    ) |>
    dplyr::select(-dr_HS, -delta_HS, -ws_HS, -Ra_MJm2_HS, -Ra_mm_HS, -TD_HS)
}


# 1.2 Agrégation par pas de temps (mensuel/bimestriel/trimestriel)
  # mensuel : 12 valeurs/an (jours 1-fin du mois)
  # bimestriel : 6 valeurs/an (B1=jan-fev ... B6=nov-dec, mois groupés 2 à 2)
  # trimestriel: 4 valeurs/an (T1=jan-mar, T2=avr-juin, T3=juil-sep, T4=oct-dec)
ajouter_pas_de_temps <- function(df) {
  df |>
    dplyr::mutate(
      pas_mens = sprintf("%04d-%02d", year, month),
      pas_bimes = sprintf("%04d-B%d", year, as.integer(ceiling(month / 2))),
      pas_trimes = sprintf("%04d-T%d", year, as.integer(ceiling(month / 3)))
    )
}

# 2. Chargement des sources :

# 2.1 ERA5-Land daily (CSV produits par 00_GEE.js)
lire_era5_site <- function(sid) {
  patt <- sprintf("ERA5land_%s_daily.*\\.csv$", SID_GEE[[sid]]) # à adapter : motif des CSV ERA5 (%s = sid_gee)
  fichiers <- list.files(DIR_ERA5, pattern = patt, full.names = TRUE, ignore.case = TRUE)
  if (length(fichiers) == 0) {
    stop(sprintf("ERA5-Land introuvable pour %s dans %s", sid, DIR_ERA5))
  }
  df <- readr::read_csv(fichiers[1], show_col_types = FALSE, name_repair = "unique_quiet")
  cols_a_virer <- grep("^(site_id|source)(\\.\\.\\.\\d+)?$", names(df), value = TRUE)
  if (length(cols_a_virer) > 0) df <- df[, !names(df) %in% cols_a_virer]
  df <- df |>
    dplyr::mutate(date = as.Date(date), year = as.integer(lubridate::year(date)), month = as.integer(lubridate::month(date)), day = as.integer(lubridate::day(date)), doy = as.integer(lubridate::yday(date)), site_id = sid, source = "ERA5") |>
    dplyr::filter(year >= ANNEE_DEBUT, year <= ANNEE_FIN)
  df
}
era5_list <- lapply(SITES_ID, lire_era5_site)
names(era5_list) <- SITES_ID

# 2.2 SAFRAN SIM2 quotidien (Vidal et al., 2010 ; Habets et al., 2008)
  # Données telechargees depuis meteo.data.gouv.fr/datasets/données-changement-climatique-sim-quotidienne
  # Fichiers attendus :
    # meteoData/SAFRAN/QUOT_SIM2_<période>.csv[.gz] (un fichier par lot 1-10 ans).
    # Coordonnées SAFRAN :
      # Lambert II étendu (EPSG:27572, NTF Paris)
      # unité hm (hectometres) dans les LAMBX/LAMBY
    # Centroïde de la maille en mètres
      # Lambert II = (LAMBX * 100, LAMBY * 100)
      # Détection automatique de l'unité par ordre de grandeur (max LAMBX < 50000 => hectometres).

# Identification de la maille la plus proche du point (lat, lon) WGS84 :
  # 1. Conversion (lon, lat) WGS84 -> Lambert II étendu en mètres via sf.
  # 2. Lecture des coordonnées uniques (LAMBX, LAMBY) du premier fichier (échantillon sur les 100000 premieres lignes suffit pour avoir toutes les mailles France entiere).
  # 3. Distance euclidienne minimale -> maille selectionnee.

# Helper : identifier la maille SAFRAN pour un point WGS84
# Utilise data.table::fread
identifier_maille_safran <- function(fichier, lat_deg, lon_deg) {
  df_coords <- data.table::fread(fichier, sep = ";", select = c("LAMBX", "LAMBY"), showProgress = FALSE, data.table = FALSE)
  if (is.null(df_coords) || nrow(df_coords) == 0) {
    stop(sprintf("Coordonnées LAMBX/LAMBY absentes de %s", fichier))
  }
  coords_uniq <- unique(df_coords[, c("LAMBX", "LAMBY")])
  # Conversion WGS84 -> Lambert II étendu EPSG:27572 (NTF Paris)
  pt_wgs <- sf::st_sfc(sf::st_point(c(lon_deg, lat_deg)), crs = 4326)
  pt_l2e <- sf::st_transform(pt_wgs, crs = 27572)
  coords_l2e <- as.numeric(sf::st_coordinates(pt_l2e))
  X_target_m <- coords_l2e[1]
  Y_target_m <- coords_l2e[2]
  # Détection unité LAMBX/LAMBY (hectometres si max < 50000, sinon mètres)
  max_x <- max(coords_uniq$LAMBX, na.rm = TRUE)
  if (max_x < 50000) {
    X_target <- X_target_m / 100
    Y_target <- Y_target_m / 100
    unite <- "hm"
    facteur <- 100
  } else {
    X_target <- X_target_m
    Y_target <- Y_target_m
    unite <- "m"
    facteur <- 1
  }
  coords_uniq$dist_unite <- sqrt((coords_uniq$LAMBX - X_target)^2 + (coords_uniq$LAMBY - Y_target)^2)
  maille <- coords_uniq[which.min(coords_uniq$dist_unite), ]
  list(
    LAMBX = as.numeric(maille$LAMBX),
    LAMBY = as.numeric(maille$LAMBY),
    unite = unite,
    dist_m = as.numeric(maille$dist_unite) * facteur,
    X_targ_m = X_target_m,
    Y_targ_m = Y_target_m
  )
}

# Lecteur SAFRAN site : lit, filtre, concaténé les fichiers QUOT_SIM2_*
lire_safran_site <- function(sid, cfg) {
  # Cache pré-filtre : écrit dans DIR_SORTIE, lu avant de chercher les fichiers nationaux
  cache_path <- file.path(DIR_SORTIE, sprintf("SIM2_%s_%d_%d.csv", sid, ANNEE_DEBUT, ANNEE_FIN))
  if (file.exists(cache_path)) {
    df <- data.table::fread(cache_path, showProgress = FALSE, data.table = FALSE)
    df$date <- as.Date(df$date)
    return(df)
  }
  if (!dir.exists(DIR_SAFRAN)) {
    stop(sprintf("SAFRAN introuvable pour %s : ni %s ni le dossier %s", sid, cache_path, DIR_SAFRAN))
  }
  # Lister tous fichiers QUOT_SIM2* sans contrainte d'extension stricte
  # data.table::fread gere les deux.
  fichiers_tous <- list.files(DIR_SAFRAN, pattern = "^QUOT_SIM2", full.names = TRUE, ignore.case = TRUE)
  # Exclure les eventuels .7z, .zip non geres par fread
  fichiers_tous <- fichiers_tous[!grepl("\\.(7z|zip)$", fichiers_tous, ignore.case = TRUE)]
  if (length(fichiers_tous) == 0) {
    fichiers_tous <- list.files(DIR_SAFRAN, pattern = sprintf("SIM2_%s.*\\.csv$", sid), full.names = TRUE, ignore.case = TRUE)
    if (length(fichiers_tous) == 0) {
      stop(sprintf("Aucun fichier QUOT_SIM2 ni SIM2_%s dans %s", sid, DIR_SAFRAN))
    }
    pre_filtre <- TRUE
    fichiers <- fichiers_tous
  } else {
    pre_filtre <- FALSE
    # Déduplication par période :
       # si plusieurs fichiers ont la même période : garde le plus gros par période (= le décompressé, plus rapide à lire).
    extraire_periode <- function(nom) {
      bn <- basename(nom)
      m <- regmatches(bn, regexpr("\\d{4}[-_]\\d{4,6}", bn))
      if (length(m) == 0) bn else m
    }
    df_files <- data.frame(
      path = fichiers_tous,
      periode = vapply(fichiers_tous, extraire_periode, character(1)),
      taille = file.info(fichiers_tous)$size,
      stringsAsFactors = FALSE)
    # Garder le plus gros par période
    df_files <- df_files[order(df_files$periode, -df_files$taille), ]
    df_files <- df_files[!duplicated(df_files$periode), ]
    fichiers <- df_files$path
    for (i in seq_len(nrow(df_files))) {
    }
  }
  # Identification maille (sauf si pré-filtre)
  if (!pre_filtre) {
    maille_info <- identifier_maille_safran(fichiers[1], cfg$lat, cfg$lon)
    if (is.null(maille_info)) {
      stop(sprintf("Maille SAFRAN introuvable pour %s", sid))
    }
  } else {
    maille_info <- NULL
  }
  # Lecture + filtrage de chaque fichier (data.table::fread = rapide)
  lire_un_fichier <- function(f) {
    t0 <- Sys.time()
    df <- data.table::fread(f, sep = ";", showProgress = FALSE, data.table = FALSE)
    if (is.null(df) || nrow(df) == 0)
      return(NULL)
    n_total <- nrow(df)
    if (!pre_filtre &&
        all(c("LAMBX", "LAMBY") %in% names(df)) &&
        !is.null(maille_info)) {
      df <- df[df$LAMBX == maille_info$LAMBX & df$LAMBY == maille_info$LAMBY, ]
    }
    dt_s <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    cat(sprintf("    %s : %d lignes maille / %d total (%.1fs)\n", basename(f), nrow(df), n_total, dt_s))
    df
  }
  df_list <- lapply(fichiers, lire_un_fichier)
  df_list <- df_list[!sapply(df_list, is.null)]
  if (length(df_list) == 0) {
    stop(sprintf("Aucune ligne SAFRAN lue pour %s", sid))
  }
  df <- dplyr::bind_rows(df_list)
  # Deduplication finale au cas où les périodes se chevauchent
  df <- df[!duplicated(df[, c("LAMBX", "LAMBY", intersect(c("DATE", "date"), names(df))[1])]), ]
  # Conversion date (format AAAAMMJJ entier ou chaine)
  date_col <- intersect(c("DATE", "date", "Date"), names(df))[1]
  if (is.na(date_col)) {
    stop(sprintf("Colonne de date absente des fichiers SAFRAN de %s", sid))
  }
  df$date <- as.Date(as.character(df[[date_col]]), format = "%Y%m%d")
  if (all(is.na(df$date))) df$date <- as.Date(df[[date_col]])
  # Renommage standardisé
  rename_map <- c(
    # Convention historique avec suffixe _Q
    T_Q = "Tmean_C",
    PRELIQ_Q = "P_liq_mm",
    PRENEI_Q = "P_nei_mm",
    FF_Q = "wind_spd_ms",
    Q_Q = "Q_kgkg",
    DLI_Q = "Rg_IR_Jcm2",
    SSI_Q = "Rg_SW_Jcm2",
    HU_Q = "RH_pct",
    ETP_Q = "PET_SAFRAN_mm",
    WG_RACINE_Q = "SWI",
    RESR_NEIGE6_Q = "SWE_mm",
    SNOW_FRAC_Q = "snow_frac",
    TINF_H_Q = "Tmin_C",
    TSUP_H_Q = "Tmax_C",
    # Convention moderne SANS suffixe _Q
    T = "Tmean_C",
    PRELIQ = "P_liq_mm",
    PRENEI = "P_nei_mm",
    FF = "wind_spd_ms",
    Q = "Q_kgkg",
    DLI = "Rg_IR_Jcm2",
    SSI = "Rg_SW_Jcm2",
    HU = "RH_pct",
    ETP = "PET_SAFRAN_mm",
    WG_RACINE = "SWI",
    RESR_NEIGE6 = "SWE_mm",
    SNOW_FRAC = "snow_frac",
    TINF_H = "Tmin_C",
    TSUP_H = "Tmax_C"
  )
  for (orig in names(rename_map)) {
    if (orig %in% names(df)) {
      cible <- rename_map[[orig]]
      if (cible %in% names(df)) {
        df[[cible]] <- dplyr::coalesce(df[[cible]], df[[orig]])
        df[[orig]] <- NULL
      } else {
        names(df)[names(df) == orig] <- cible
      }
    }
  }
  # Garantir colonnes minimales attendues par enrichir_bioclim
  for (col in c("Tmean_C", "Tmin_C", "Tmax_C", "P_liq_mm", "P_nei_mm")) {
    if (!col %in% names(df)) df[[col]] <- NA_real_
  }
  df <- df |>
    dplyr::mutate(
      site_id = sid,
      source = "SAFRAN",
      year = as.integer(lubridate::year(date)),
      month = as.integer(lubridate::month(date)),
      day = as.integer(lubridate::day(date)),
      doy = as.integer(lubridate::yday(date)),
      P_mm = dplyr::coalesce(P_liq_mm, 0) +
        dplyr::coalesce(P_nei_mm, 0)) |>
    dplyr::filter(year >= ANNEE_DEBUT, year <= ANNEE_FIN) |>
    dplyr::arrange(date)
  if ("Rg_SW_Jcm2" %in% names(df)) df$Rg_MJm2 <- df$Rg_SW_Jcm2 / 100
  # Sauvegarde cache pré-filtre pour les runs suivants
  if (!pre_filtre) {
    data.table::fwrite(df, cache_path)
  }
  df
}
# SAFRAN : lecture fichiers QUOT_SIM2 locaux
safran_list <- lapply(SITES_CONFIG, function(cfg) lire_safran_site(cfg$site_id, cfg))
names(safran_list) <- SITES_ID

# 3. Boucle par site : enrichissement ERA5 et SAFRAN + agrégations BOUCLE PAR SITE

# Enrichissement standardisé quel que soit la source (ERA5 ou SAFRAN).
# Pre-requis : df doit contenir site_id, source, date, year, month, day, doy, Tmean_C, Tmin_C, Tmax_C, P_mm. Optionnel : SWC1, SWC2, RH_pct, Tdew_C, snow_cover_pct.
enrichir_bioclim <- function(df, cfg) {
  if (is.null(df) || nrow(df) == 0)
    return(NULL)
  # Combler colonnes facultatives si absentes
  for (col_opt in c("SWC1", "SWC2", "snow_cover_pct", "Tdew_C", "RH_pct", "wind_spd_ms", "Rg_MJm2")) {
    if (!col_opt %in% names(df)) df[[col_opt]] <- NA_real_
  }
  df <- df |>
    calc_pet_hargreaves_daily(lat_deg = cfg$lat) # ET0 Hargreaves-Samani : repli pour une source sans ETP fournie
  # PET retenue = ETP SAFRAN native (formule Penman Meteo-France, colonne PET_SAFRAN_mm).
  # SAFRAN est la seule source conservée ; Hargreaves ne sert que de repli.
  if ("PET_SAFRAN_mm" %in% names(df) && any(is.finite(df$PET_SAFRAN_mm))) df$PET_mm <- df$PET_SAFRAN_mm
  df <- df |>
    ajouter_pas_de_temps() # pas de temps : conservé
  df
}

# Stockage des résultats par site et par source
clim_long <- list() # tibble daily concaténé toutes sources, par site

# Figures de comparaison ERA5-Land vs SAFRAN
  # Biais MOYEN (ERA5 - SAFRAN), RMSE, MAE, r, regression OLS, sur jours communs par site. Variables generiques.
VARS_ES <- list(
  list(col = "Tmean_C", lab = "Température moyenne", unit = "\u00b0C"),
  list(col = "P_mm", lab = "Précipitations", unit = "mm/j"),
  list(col = "PET_mm", lab = "ETP (Hargreaves-Samani pour ERA5-Land)", unit = "mm/j")
)
figure_era5_vs_safran <- function(sid, era5, safran) {
  if (is.null(era5) || is.null(safran)) {
    return(invisible(NULL))
  }
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE))
    return(invisible(NULL))
  suppressMessages({
    require(ggplot2)
    require(patchwork) })
  FONT <- if (requireNamespace(
    "systemfonts",
    quietly = TRUE) &&
    "Arial" %in% systemfonts::system_fonts()$family) "Arial" else "sans"
  cols <- vapply(VARS_ES, function(v) v$col, character(1))
  cols <- cols[cols %in% names(era5) & cols %in% names(safran)]
  if (length(cols) == 0L) {
    return(invisible(NULL)) }
  e <- as.data.frame(era5)[, c("date", cols)]
  s <- as.data.frame(safran)[, c("date", cols)]
  e <- e[!duplicated(e$date), , drop = FALSE]
  s <- s[!duplicated(s$date), , drop = FALSE]
  j <- merge(e, s, by = "date", suffixes = c("_era5", "_safran"))
  j$month <- as.integer(format(j$date, "%m"))
  f2 <- function(x) virgule(x, 2)
  stats_l <- list()
  sc_l <- list()
  bias_l <- list()
  for (v in VARS_ES) {
    if (!(v$col %in% cols)) next
    xe <- j[[paste0(v$col, "_era5")]]
    xs <- j[[paste0(v$col, "_safran")]]
    keep <- is.finite(xe) &
      is.finite(xs)
    xe <- xe[keep]
    xs <- xs[keep]
    mo <- j$month[keep]
    if (length(xe) < 10L) next
    d <- xe - xs
    fit <- stats::lm(xe ~ xs)
    stats_l[[v$col]] <- data.frame(
      variable = v$lab,
      unite = v$unit,
      n = length(xe),
      biais_moyen = mean(d),
      RMSE = sqrt(mean(d^2)),
      MAE = mean(abs(d)),
      r = stats::cor(xs, xe),
      pente = unname(coef(fit)[2]), ordonnee = unname(coef(fit)[1]),
      stringsAsFactors = FALSE)
    sc_l[[v$col]] <- data.frame(variable = v$lab, safran = xs, era5 = xe, stringsAsFactors = FALSE)
    bm <- tapply(d, mo, mean)
    bias_l[[v$col]] <- data.frame(
      variable = v$lab,
      month = as.integer(names(bm)),
      biais = as.numeric(bm),
      stringsAsFactors = FALSE)
  }
  if (length(stats_l) == 0L) {
    return(invisible(NULL)) }
  tab <- do.call(rbind, stats_l)
  dir_es <- file.path(DIR_SORTIE, "figures_bioclim", sid)
  dir.create(dir_es, recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(tab, file.path(dir_es, sprintf("comparaison_ERA5_SAFRAN_%s.csv", sid)))
  th <- function() theme_pheno(10) +
    ggplot2::theme(
      text = ggplot2::element_text(family = FONT),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(color = "grey90", linewidth = 0.3),
      plot.title = ggplot2::element_text(face = "bold", size = 10))
  scat <- lapply(VARS_ES, function(v) {
    if (is.null(sc_l[[v$col]]))
      return(NULL)
    dd <- sc_l[[v$col]]
    st <- stats_l[[v$col]]
    rng <- range(c(dd$safran, dd$era5), na.rm = TRUE)
    lab <- sprintf(
      "biais = %s   RMSE = %s\nMAE = %s   r = %s   n = %d",
      f2(st$biais_moyen),
      f2(st$RMSE),
      f2(st$MAE),
      f2(st$r),
      st$n)
    ggplot2::ggplot(dd, ggplot2::aes(safran, era5)) +
      ggplot2::geom_abline(slope = 1, intercept = 0, color = "grey55", linetype = "dashed", linewidth = 0.5) +
      ggplot2::geom_point(alpha = 0.18, size = 0.7, color = "#0072B2") +
      ggplot2::geom_smooth(method = "lm", se = FALSE, color = "#D55E00", linewidth = 0.7, formula = y ~ x) +
      ggplot2::annotate("text", x = rng[1], y = rng[2], hjust = 0, vjust = 1, size = 2.9, family = FONT, label = lab) +
      ggplot2::coord_equal(xlim = rng, ylim = rng) +
      ggplot2::labs(title = sprintf("%s (%s)", v$lab, v$unit), x = "SAFRAN", y = "ERA5-Land") +
      th()
  })
  scat <- scat[!sapply(scat, is.null)]
  fig_sc <- patchwork::wrap_plots(scat, nrow = 1) +
    patchwork::plot_annotation(
      title = sprintf("Biais entre ERA5-Land et SAFRAN, jour à jour, %s", nom_site(sid)),
      subtitle = "Points bleus = valeur journalière.\nRégression en orange.\nBiais = moyenne(ERA5 - SAFRAN).",
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = 12, family = FONT),
        plot.subtitle = ggplot2::element_text(size = 8.5, color = "grey30", family = FONT),
        plot.caption = ggplot2::element_text(size = 6.5, color = "grey55", hjust = 0, family = FONT)))
  bf1 <- file.path(dir_es, sprintf("comparaison_ERA5_SAFRAN_scatter_%s", sid))
  ggplot2::ggsave(paste0(bf1, ".png"), fig_sc, width = 4.6 * length(scat), height = 5.2, dpi = 300)
  ggplot2::ggsave(paste0(bf1, ".pdf"), fig_sc, width = 4.6 * length(scat), height = 5.2, device = grDevices::cairo_pdf)
  db <- do.call(rbind, bias_l)
  fig_b <- ggplot2::ggplot(db, ggplot2::aes(factor(month), biais)) +
    ggplot2::geom_hline(yintercept = 0, color = "grey70", linewidth = 0.4) +
    ggplot2::geom_col(fill = "#0072B2", width = 0.7) +
    ggplot2::facet_wrap(~ variable, scales = "free_y", ncol = 1) +
    ggplot2::labs(title = sprintf("Biais mensuel moyen entre ERA5-Land et SAFRAN, %s", nom_site(sid)), subtitle = "Quand la valeur est positive, ERA5-Land est au-dessus de SAFRAN.", x = "Mois", y = "biais moyen (ERA5 - SAFRAN)") +
    th() +
    ggplot2::theme(
      plot.subtitle = ggplot2::element_text(size = 8.5, color = "grey30", family = FONT),
      plot.caption = ggplot2::element_text(size = 6.5, color = "grey55", hjust = 0, family = FONT))
  bf2 <- file.path(dir_es, sprintf("comparaison_ERA5_SAFRAN_biais_mensuel_%s", sid))
  ggplot2::ggsave(paste0(bf2, ".png"), fig_b, width = 7.5, height = 2.6 * length(scat), dpi = 300)
  ggplot2::ggsave(paste0(bf2, ".pdf"), fig_b, width = 7.5, height = 2.6 * length(scat), device = grDevices::cairo_pdf)
  invisible(dir_es)
}

for (cfg in SITES_CONFIG) {
  sid <- cfg$site_id
  era5 <- enrichir_bioclim(era5_list[[sid]], cfg)
  safran <- enrichir_bioclim(safran_list[[sid]], cfg)
  if (isTRUE(RUN_FIG_ERA5_SAFRAN)) {
    figure_era5_vs_safran(sid, era5, safran)
  }
  # Indice d'aridité P/PET annuel (Santo et al., 2026, Berdugo et al., 2020)
  # Aridité sur SAFRAN seul : P et ETP native SAFRAN (ETPP Penman Météo-France).
  ai_src <- if (!is.null(safran) && all(c("P_mm", "PET_mm") %in% names(safran))) safran
  else NULL
  if (!is.null(ai_src) &&
      all(c("P_mm", "PET_mm") %in% names(ai_src))) {
    ai_an <- ai_src |>
      dplyr::group_by(year) |>
      dplyr::summarise(
        P_an = sum(P_mm, na.rm = TRUE),
        # PET_mm = ETPP SAFRAN
        PET_an = sum(PET_mm, na.rm = TRUE),
        .groups = "drop") |>
      dplyr::mutate(AI = ifelse(PET_an > 0, P_an / PET_an, NA_real_))
    readr::write_csv(ai_an, file.path(DIR_SORTIE, sprintf("aridite_P_PET_%s.csv", sid)))
  }
  # Concatenation longue par site
  sources_actives <- list(safran = safran)
  sources_actives <- sources_actives[!sapply(sources_actives, is.null)]
  if (length(sources_actives) == 0) {
    next
  }
  # Harmonisation colonnes : garde l'union des colonnes
  cols_communes <- unique(unlist(lapply(sources_actives, names)))
  sources_aligne <- lapply(sources_actives, function(d) {
    for (c in cols_communes) if (!c %in% names(d)) d[[c]] <- NA
    d[, cols_communes]
  })
  daily_concat <- dplyr::bind_rows(sources_aligne)
  clim_long[[sid]] <- daily_concat
  # Export daily concaténé
  readr::write_csv(daily_concat, file.path(DIR_SORTIE, sprintf("bioclim_%s_daily_long.csv", sid)))
  agg_moy <- intersect(c("Tmin_C", "Tmean_C", "Tmax_C", "SWI", "SWE_mm"), names(daily_concat))
  agg_som <- intersect(c("P_mm", "PET_mm"), names(daily_concat))
  mois_csv <- daily_concat |>
    dplyr::group_by(source, year, month) |>
    dplyr::summarise(
      dplyr::across(dplyr::all_of(agg_moy), ~ mean(.x, na.rm = TRUE)),
      dplyr::across(dplyr::all_of(agg_som), ~ sum(.x, na.rm = TRUE)),
      n_jours = dplyr::n(), .groups = "drop")
  readr::write_csv(mois_csv, file.path(DIR_SORTIE, sprintf("bioclim_%s_monthly.csv", sid)))
  # Agregations mensuelle / bimestrielle / trimestrielle
}

# 4. Graphiques :
SITE_G <- if (length(SITES_ID)) SITES_ID[1] else "LAFAGE"
DIR_OUT_G <- file.path(DIR_SORTIE, "figures_bioclim")
dir.create(DIR_OUT_G, showWarnings = FALSE, recursive = TRUE)
W_IN <- 9.5
H_IN <- 5.6
DPI <- 200
PRODUIRE_FIGURES <- TRUE
SRC_LAB <- c(ERA5 = "ERA5-Land", SAFRAN = "SAFRAN")
C_BLUE <- "#0072B2"
C_VERM <- "#D55E00"
C_GREY <- "#444444"
C_SKY <- "#56B4E9"
C_BLUE <- "#0072B2"
C_VERM <- "#D55E00"
C_GREY <- "#444444"
C_SKY <- "#56B4E9"
C_TEMP <- "#D55E00"

# Police des figures :
FONT <- if (requireNamespace("systemfonts", quietly = TRUE) && "Arial" %in% systemfonts::system_fonts()$family) "Arial" else "sans"
fmean <- function(v) mean(v, na.rm = TRUE)
fmax <- function(v) {
  v <- v[is.finite(v)]
  if (length(v)) max(v)
  else NA_real_ }
fmin <- function(v) {
  v <- v[is.finite(v)]
  if (length(v)) min(v)
  else NA_real_ }
fsum <- function(v) sum(v, na.rm = TRUE)
brks_x <- function(l) {
  pas <- max(1, round((l[2] - l[1]) / 8))
  seq(ceiling(l[1]), floor(l[2]), by = pas) }
ECHELLES <- list(
  ete = list(npa = 1L, court = "été (JJAS)", sub = "Moyenne estivale : juin-juillet-août-septembre (1 valeur/an)"),
  annuel = list(npa = 1L, court = "annuelle", sub = "Échelle annuelle : 1 période/an (année civile)"),
  semestriel = list(
    npa = 2L,
    court = "tous les 6 mois",
    sub = "Échelle semestrielle : 2 périodes/an, six mois groupés (S1=janv-juin, S2=juil-déc)"),
  trimestriel = list(
    npa = 4L,
    court = "tous les 3 mois",
    sub = "Échelle trimestrielle : 4 périodes/an, trois mois groupés (T1=JFM, T2=AMJ, T3=JAS, T4=OND)"),
  bimestriel = list(
    npa = 6L,
    court = "tous les 2 mois",
    sub = "Échelle bimestrielle : 6 périodes/an, deux mois groupés (B1=JF, B2=MA, B3=MJ, B4=JA, B5=SO, B6=ND)"),
  mensuel = list(npa = 12L, court = "mensuelle", sub = "Échelle mensuelle : 12 périodes/an (1 mois)")
)
season_index <- function(scale, y, m, d) {
  if (scale == "ete")
    return(ifelse(m %in% 6:9, 1L, NA_integer_))
  if (scale == "annuel")
    return(rep(1L, length(m)))
  if (scale == "trimestriel")
    return(as.integer(ceiling(m / 3)))
  if (scale == "bimestriel")
    return(as.integer(ceiling(m / 2)))
  if (scale == "semestriel")
    return(as.integer(ceiling(m / 6)))
  if (scale == "mensuel")
    return(as.integer(m))
  stop("échelle inconnue")
}
dec_year <- function(scale, y, season, npa) {
  if (scale %in% c("annuel", "ete")) as.numeric(y)
  else as.numeric(y) + (season - 0.5) / npa
}
# agrège une série journalière (une source) à une échelle, pour une colonne + fun
agreger <- function(daily, scale, col, fun) {
  npa <- ECHELLES[[scale]]$npa
  s <- season_index(scale, daily$year, daily$month, daily$day)
  tmp <- data.frame(year = daily$year, season = s, val = daily[[col]])
  tmp <- dplyr::filter(tmp, is.finite(val), !is.na(season))
  if (nrow(tmp) == 0)
    return(tmp[, c("year", "season")])
  out <- dplyr::summarise(dplyr::group_by(tmp, year, season), value = fun(val), .groups = "drop")
  out$dec <- dec_year(scale, out$year, out$season, npa)
  dplyr::arrange(out, dec)
}
# Theil-Sen + Mann-Kendall saisonniers
  # pentes : médiane des pentes deux à deux INTRA-saison (une valeur/an/saison)
  # MK :
    # S_tot = somme des S par saison
    # Var_tot = somme des variances (avec ties)
    # Z à continuité
    # tau = S_tot / nombre total de paires.
# À l'échelle annuelle (1 saison) -> Theil-Sen et Mann-Kendall ordinaires.
seasonal_trend <- function(df) {
  df <- df[is.finite(df$dec) & is.finite(df$value), , drop = FALSE]
  if (nrow(df) < 3)
    return(list(slope = NA_real_, intercept = NA_real_, tau = NA_real_, p = NA_real_, n = nrow(df), seg = NULL))
  sl <- numeric(0)
  S_tot <- 0
  var_tot <- 0
  npair <- 0
  for (s in unique(df$season)) {
    sub <- df[df$season == s, , drop = FALSE]
    sub <- sub[order(sub$dec), , drop = FALSE]
    ns <- nrow(sub)
    if (ns < 2) next
    yy <- sub$value
    xx <- sub$dec; S <- 0
    for (i in 1:(ns - 1))
      for (j in (i + 1):ns) {
      if (xx[j] != xx[i]) sl <- c(sl, (yy[j] - yy[i]) / (xx[j] - xx[i]))
      S <- S + sign(yy[j] - yy[i])
    }
    tab <- table(yy); tie <- sum(tab * (tab - 1) * (2 * tab + 5))
    var_tot <- var_tot + (ns * (ns - 1) * (2 * ns + 5) - tie) / 18
    S_tot <- S_tot + S
    npair <- npair + ns * (ns - 1) / 2
  }
  if (length(sl) == 0)
    return(list(slope = NA_real_, intercept = NA_real_, tau = NA_real_, p = NA_real_, n = nrow(df), seg = NULL))
  slope <- stats::median(sl, na.rm = TRUE)
  intc <- stats::median(df$value - slope * df$dec, na.rm = TRUE)
  z <- if (var_tot > 0) (S_tot - sign(S_tot)) / sqrt(var_tot)
  else 0
  p <- 2 * stats::pnorm(-abs(z))
  tau <- if (npair > 0) S_tot / npair
  else NA_real_
  seg <- data.frame(x1 = min(df$dec), x2 = max(df$dec), y1 = intc + slope * min(df$dec), y2 = intc + slope * max(df$dec))
  list(slope = slope, intercept = intc, tau = tau, p = p, n = nrow(df), seg = seg)
}
ann_txt <- function(lab, tr, unit) {
  if (!is.finite(tr$slope))
    return(sprintf("%s : Theil-Sen n.d. (n=%d)", lab, tr$n))
  p_txt <- if (tr$p < 0.001) "p < 0,001" else paste("p =", virgule(tr$p, 3))
  sprintf("%s : pente de Theil-Sen %s %s, tau de Kendall %s, %s", lab, sub("^([0-9])", "+\\1", virgule(tr$slope, 3)), unit, virgule(tr$tau, 2), p_txt)
}
VARS <- list(
  list(
    key = "temperature",
    titre = "Température moyenne",
    src = "SAFRAN",
    unit = "°C/an",
    ylab = "Température (°C)",
    courbes = list(list(id = "Tmean", col = "Tmean_C", fun = fmean, lab = "Tmean", color = C_TEMP))),
  list(
    key = "pet",
    titre = "ETP",
    src = "SAFRAN",
    unit = "mm/j/an",
    ylab = "ETP (mm/j)",
    courbes = list(list(id = "PETmean", col = "PET_mm", fun = fmean, lab = "PET moyenne", color = C_BLUE))),
  list(
    key = "swi",
    titre = "Humidité du sol (SWI)",
    src = "SAFRAN",
    unit = "/an",
    ylab = "SWI",
    courbes = list(list(id = "SWImean", col = "SWI", fun = fmean, lab = "SWI moyen", color = C_BLUE))),
  list(
    key = "precip_cumul",
    titre = "Précipitations (cumul)",
    src = "SAFRAN",
    unit = "mm/an",
    ylab = "Cumul de précipitations (mm)",
    courbes = list(list(id = "Psum", col = "P_mm", fun = fsum, lab = "Cumul", color = C_BLUE))),
  list(
    key = "precip_jour",
    titre = "Précipitations journalières (moyenne)",
    src = "SAFRAN",
    unit = "mm/j/an",
    ylab = "Précipitation journalière (mm/j)",
    courbes = list(list(id = "Pmean", col = "P_mm", fun = fmean, lab = "Moyenne journalière", color = C_BLUE))),
  list(
    key = "neige",
    titre = "Équivalent en eau de la neige (SWE)",
    src = "SAFRAN",
    unit = "mm/an",
    ylab = "SWE (mm)",
    courbes = list(list(id = "SWEmean", col = "SWE_mm", fun = fmean, lab = "SWE moyen", color = C_SKY)))
)
for (SITE_G in SITES_ID) {
  DAILY <- readr::read_csv(file.path(DIR_SORTIE, sprintf("bioclim_%s_daily_long.csv", SITE_G)), show_col_types = FALSE)
  if (is.null(DAILY) || nrow(DAILY) == 0) { next }
  DAILY$year <- as.integer(DAILY$year)
  DAILY$month <- as.integer(DAILY$month)
  DAILY$day <- as.integer(DAILY$day)
  srcs_dispo <- unique(as.character(DAILY$source))
  # Figures SAFRAN (analyse SAFRAN seul).
  src_eff <- function(s)
    if ("SAFRAN" %in% srcs_dispo) "SAFRAN"
  else if (s %in% srcs_dispo) s
  else srcs_dispo[1]
  lab_src <- function(s)
    if (s %in% names(SRC_LAB)) SRC_LAB[[s]]
  else s
  DIR_OUT_Gs <- file.path(DIR_OUT_G, SITE_G)
  dir.create(DIR_OUT_Gs, showWarnings = FALSE, recursive = TRUE)
  
  if (PRODUIRE_FIGURES) {
    n_png <- 0L
    for (v in VARS) {
      src_v <- src_eff(v$src)
      d_src <- dplyr::filter(DAILY, source == src_v)
      if (nrow(d_src) == 0) {
        message(sprintf("  [skip] source %s absente (%s, %s)", src_v, v$key, SITE_G))
        next }
      dir_v <- file.path(DIR_OUT_Gs, v$key)
      dir.create(dir_v, showWarnings = FALSE, recursive = TRUE)
      
      for (scale in names(ECHELLES)) {
        long <- list()
        segs <- list()
        anns <- character(0)
        cols_map <- character(0)
        labs_map <- character(0)
        for (cc in v$courbes) {
          if (grepl("max|min", cc$id, ignore.case = TRUE)) next
          if (!(cc$col %in% names(d_src)) || !any(is.finite(d_src[[cc$col]]))) next
          a <- agreger(d_src, scale, cc$col, cc$fun)
          if (is.null(a) || nrow(a) == 0 || !("value" %in% names(a))) next
          a$stat <- cc$id
          long[[cc$id]] <- a
          cols_map[cc$id] <- cc$color
          labs_map[cc$id] <- cc$lab
          tr <- seasonal_trend(a)
          if (!is.null(tr$seg)) segs[[cc$id]] <- dplyr::mutate(tr$seg, stat = cc$id)
          anns <- c(anns, ann_txt(cc$lab, tr, v$unit))
        }
        if (length(long) == 0) next
        df <- dplyr::bind_rows(long)
        sdf <- if (length(segs)) dplyr::bind_rows(segs)
        else NULL
        show_pts <- ECHELLES[[scale]]$npa <= 6L
        
        g <- ggplot2::ggplot(df, ggplot2::aes(dec, value, color = stat)) +
          ggplot2::geom_line(linewidth = 0.5)
        if (show_pts) g <- g +
          ggplot2::geom_point(size = 1.4)
        g <- g +
          ggplot2::scale_color_manual(values = cols_map, labels = labs_map, breaks = names(labs_map)) +
          ggplot2::scale_x_continuous(breaks = brks_x) +
          ggplot2::labs(
            title = sprintf("%s %s (%s), %s", v$titre, nom_site(SITE_G), lab_src(src_v), ECHELLES[[scale]]$court),
            subtitle = ECHELLES[[scale]]$sub, x = "Année", y = v$ylab, color = NULL,
            caption = "Tendance inter-annuelle, période par période : Theil-Sen + Mann-Kendall (droite tiretée)") +
          theme_pheno(11, FONT) +
          ggplot2::theme(
            legend.position = if (length(labs_map) > 1) "top" else "none",
            panel.grid.minor = ggplot2::element_blank(),
            panel.grid.major = ggplot2::element_line(color = "grey90", linewidth = 0.3),
            plot.title = ggplot2::element_text(face = "bold"))
        
        if (!is.null(sdf) && nrow(sdf))
          g <- g + ggplot2::geom_segment(
            data = sdf,
            ggplot2::aes(x = x1, xend = x2, y = y1, yend = y2, color = stat),
            linetype = "dashed",
            linewidth = 0.7,
            inherit.aes = FALSE)
        
        nm <- names(labs_map)
        for (k in seq_along(anns))
          g <- g +
          ggplot2::annotate(
            "text",
            x = -Inf,
            y = Inf,
            hjust = -0.02,
            vjust = 1.4 + 1.5 * (k - 1),
            size = 2.9,
            family = FONT,
            color = unname(cols_map[nm[k]]),
            label = anns[k])
        
        f_out <- file.path(dir_v, sprintf("bioclim_%s_%s.png", v$key, scale))
        ggplot2::ggsave(f_out, g, width = W_IN, height = H_IN, dpi = DPI)
        n_png <- n_png + 1L
        message(sprintf("  %s/%s", v$key, basename(f_out)))
      }
    }
    message(sprintf("OK [%s] : %d PNG écrits dans %s", SITE_G, n_png, DIR_OUT_Gs))
  }
  
  # Aridité P/PET (ratio simple sur période)
    # Indice = somme(P) / somme(PET) par période (annuelle..mensuelle).
    # P et PET pris sur SAFRAN (P_mm + ETP SAFRAN native, formule Penman).
    # Ratio bas = période aride (PET >> P).
    # Tendance Theil-Sen + Mann-Kendall saisonniers.
  if (PRODUIRE_FIGURES) {
    src_ar <- src_eff("SAFRAN")
    d_ar <- dplyr::filter(DAILY, source == src_ar)
    if (nrow(d_ar) > 0 &&
        all(c("P_mm", "PET_mm") %in% names(d_ar))) {
      dir_ar <- file.path(DIR_OUT_Gs, "aridite")
      dir.create(dir_ar, showWarnings = FALSE, recursive = TRUE)
      for (scale in names(ECHELLES)) {
        aP <- agreger(d_ar, scale, "P_mm", fsum)
        aPET <- agreger(d_ar, scale, "PET_mm", fsum)
        if (
          is.null(aP) ||
          nrow(aP) == 0 ||
          !("value" %in% names(aP)) ||
          is.null(aPET) ||
          nrow(aPET) == 0 ||
          !("value" %in% names(aPET))) next
        a <- merge(
          aP[, c("year", "season", "dec", "value")],
          aPET[, c("year", "season", "value")],
          by = c("year", "season"),
          suffixes = c("_P", "_PET"))
        a <- a[is.finite(a$value_PET) & a$value_PET > 0, , drop = FALSE]
        if (nrow(a) == 0) next
        a$value <- a$value_P / a$value_PET
        a <- a[order(a$dec), ]
        tr <- seasonal_trend(a)
        g <- ggplot2::ggplot(a, ggplot2::aes(dec, value)) +
          ggplot2::geom_line(linewidth = 0.5, color = C_BLUE)
        if (ECHELLES[[scale]]$npa <= 6L) g <- g +
          ggplot2::geom_point(size = 1.4, color = C_BLUE)
        if (!is.null(tr$seg)) g <- g + ggplot2::geom_segment(
          data = tr$seg,
          ggplot2::aes(x = x1, xend = x2, y = y1, yend = y2),
          linetype = "dashed",
          linewidth = 0.7,
          color = C_VERM,
          inherit.aes = FALSE)
        g <- g +
          ggplot2::scale_x_continuous(breaks = brks_x) +
          ggplot2::labs(
            title = sprintf("Indice d'aridité %s (%s), %s", nom_site(SITE_G), lab_src(src_ar), ECHELLES[[scale]]$court),
            subtitle = ECHELLES[[scale]]$sub,
            x = "Année",
            y = "AI") +
          ggplot2::annotate(
            "text",
            x = -Inf,
            y = Inf,
            hjust = -0.02,
            vjust = 1.4,
            size = 2.9,
            family = FONT,
            color = C_GREY,
            label = ann_txt("AI", tr, "/an")) +
          theme_pheno(11, FONT) +
          ggplot2::theme(
            panel.grid.minor = ggplot2::element_blank(),
            panel.grid.major = ggplot2::element_line(color = "grey90", linewidth = 0.3),
            plot.title = ggplot2::element_text(face = "bold"))
        ggplot2::ggsave(file.path(dir_ar, sprintf("bioclim_aridite_%s.png", scale)), g, width = W_IN, height = H_IN, dpi = DPI)
        message(sprintf("  aridite/bioclim_aridite_%s.png", scale))
      }
    } else message(sprintf("  [skip] aridité %s : P_mm ou PET_mm absent (%s)", SITE_G, src_ar))
  }
}

# Tendances interannuelles du climat (export CSV)
  # P/PET/AI depuis aridite_P_PET (valeurs du script)
  # T et SWI agrégés du mensuel.
  # seasonal_trend, échelle annuelle.
{
  AN_MIN <- 2001L # aligné sur la fenêtre phénologique ; passe à 2000 pour toute la série SAFRAN
  fichiers <- list.files(DIR_SORTIE, pattern = "^aridite_P_PET_.*\\.csv$", full.names = TRUE)
  lignes <- list()
  for (f in fichiers) {
    sid <- sub("^aridite_P_PET_(.*)\\.csv$", "\\1", basename(f))
    ar <- readr::read_csv(f, show_col_types = FALSE)
    mf <- file.path(DIR_SORTIE, sprintf("bioclim_%s_monthly.csv", sid))
    tt <- NULL
    if (file.exists(mf)) {
      m <- readr::read_csv(mf, show_col_types = FALSE)
      m <- m[m$source == "SAFRAN", ]
      tt <- do.call(rbind, lapply(split(m, m$year), function(g) {
        w <- g$n_jours
        data.frame(
          year = g$year[1],
          Tmean = sum(g$Tmean_C * w, na.rm = TRUE) / sum(w),
          Tmin = sum(g$Tmin_C * w, na.rm = TRUE) / sum(w),
          Tmax = sum(g$Tmax_C * w, na.rm = TRUE) / sum(w),
          SWI = sum(g$SWI * w, na.rm = TRUE) / sum(w))
      }))
    }
    an <- if (is.null(tt)) ar
    else merge(ar, tt, by = "year", all.x = TRUE)
    an <- an[an$year >= AN_MIN, ]
    vars <- intersect(c("Tmean", "Tmin", "Tmax", "SWI", "P_an", "PET_an", "AI"), names(an))
    for (v in vars) {
      df <- data.frame(year = an$year, season = 1L, dec = as.numeric(an$year), value = an[[v]])
      df <- df[is.finite(df$value), ]
      tr <- seasonal_trend(df); pp <- tr$p
      lignes[[length(lignes) + 1L]] <- data.frame(
        site = sid, variable = v, n = tr$n,
        moyenne = mean(df$value, na.rm = TRUE),
        pente_an = tr$slope,
        pente_decennie = tr$slope * 10,
        tau = tr$tau,
        p = pp,
        signif = ifelse(is.na(pp), "NA", ifelse(pp < 0.001, "***", ifelse(pp < 0.01, "**", ifelse(pp < 0.05, "*", "NS")))),
        stringsAsFactors = FALSE)
    }
  }
  tend_cl <- dplyr::bind_rows(lignes)
  readr::write_csv(tend_cl, file.path(DIR_SORTIE, "tendances_climat.csv"), na = "")
}


# 5. Comparaison des deux sites (figures annuelles) :
# Une figure par variable, les sites superposés, échelle annuelle (1 valeur/an).
# Réutilise les helpers de la section 4 : agreger, seasonal_trend, ann_txt, brks_x.
# Theil-Sen + Mann-Kendall calculés site par site (1 saison => tests ordinaires).
# Source SAFRAN (seule source écrite dans bioclim_<site>_daily_long.csv).
{
  ANNEES_2S <- c(ANNEE_DEBUT, ANNEE_FIN) # à adapter : fenêtre des figures 2 sites (ex. c(2001L, 2024L) pour écarter une année tronquée)
  PAL_SITES <- c(C_BLUE, C_VERM, C_GREY, C_SKY) # à adapter : couleur par site, dans l'ordre de SITES_CONFIG
  COL_SITES <- setNames(rep(PAL_SITES, length.out = length(SITES_ID)), SITES_ID)
  LAB_SITES <- c(LAFAGE = "La Fage", MERLE = "Le Merle") # à adapter : nom affiché en légende (site_id -> étiquette)
  lab_site_2s <- function(s) if (s %in% names(LAB_SITES)) unname(LAB_SITES[[s]]) else s
  DIR_OUT_2S <- file.path(DIR_OUT_G, "comparaison_sites")
  dir.create(DIR_OUT_2S, showWarnings = FALSE, recursive = TRUE)
  
  # Séries journalières SAFRAN, un tableau par site
  daily_2s <- list()
  for (sid in SITES_ID) {
    d <- readr::read_csv(file.path(DIR_SORTIE, sprintf("bioclim_%s_daily_long.csv", sid)), show_col_types = FALSE)
    if (is.null(d) || nrow(d) == 0) next
    d$year <- as.integer(d$year)
    d$month <- as.integer(d$month)
    d$day <- as.integer(d$day)
    if ("source" %in% names(d) && "SAFRAN" %in% as.character(d$source)) d <- dplyr::filter(d, source == "SAFRAN")
    d <- dplyr::filter(d, year >= ANNEES_2S[1], year <= ANNEES_2S[2])
    if (nrow(d) == 0) next
    daily_2s[[sid]] <- d
  }
  
  # Série annuelle year/season/dec/value pour une variable donnée
  serie_annuelle_2s <- function(d, key) {
    ok <- function(a) !is.null(a) && nrow(a) > 0 && "value" %in% names(a)
    if (key == "temperature") {
      if (!("Tmean_C" %in% names(d))) return(NULL)
      a <- agreger(d, "annuel", "Tmean_C", fmean)
      if (!ok(a)) return(NULL)
      return(as.data.frame(a)[, c("year", "season", "dec", "value")])
    }
    if (key == "precip_cumul") {
      if (!("P_mm" %in% names(d))) return(NULL)
      a <- agreger(d, "annuel", "P_mm", fsum)
      if (!ok(a)) return(NULL)
      return(as.data.frame(a)[, c("year", "season", "dec", "value")])
    }
    if (key == "aridite") {
      # Indice = somme(P) / somme(PET) sur l'année, PET = ETP SAFRAN native
      if (!all(c("P_mm", "PET_mm") %in% names(d))) return(NULL)
      aP <- agreger(d, "annuel", "P_mm", fsum)
      aPET <- agreger(d, "annuel", "PET_mm", fsum)
      if (!ok(aP) || !ok(aPET)) return(NULL)
      a <- merge(
        as.data.frame(aP)[, c("year", "season", "dec", "value")],
        as.data.frame(aPET)[, c("year", "season", "value")],
        by = c("year", "season"),
        suffixes = c("_P", "_PET"))
      a <- a[is.finite(a$value_PET) & a$value_PET > 0, , drop = FALSE]
      if (nrow(a) == 0) return(NULL)
      a$value <- a$value_P / a$value_PET
      return(a[order(a$dec), c("year", "season", "dec", "value")])
    }
    NULL
  }
  
  VARS_2S <- list(
    list(key = "temperature", titre = "Température moyenne annuelle", ylab = "Température (°C)", unit = "°C/an", unite_dec = "°C", chiffres = 1),
    list(key = "aridite", titre = "Indice d'aridité annuel", ylab = "AI = P / PET", unit = "/an", unite_dec = "", chiffres = 2),
    list(key = "precip_cumul", titre = "Cumul annuel de précipitations", ylab = "Cumul de précipitations (mm)", unit = "mm/an", unite_dec = "mm", chiffres = 0)
  )
  
  # Tendance d'un site en une phrase courte, par décennie, virgule décimale
  A_SITES <- c(LAFAGE = "à la Fage", MERLE = "au Merle")
  phrase_tendance <- function(sid, tr, v) {
    lieu <- if (sid %in% names(A_SITES)) A_SITES[[sid]] else paste("à", sid)
    if (!is.finite(tr$slope)) return(sprintf("tendance non calculable %s", lieu))
    pente <- format(round(10 * tr$slope, v$chiffres), nsmall = v$chiffres, decimal.mark = ",")
    if (tr$slope > 0) pente <- paste0("+", pente)
    signif <- if (tr$p < 0.05) "" else " (non significatif)"
    gsub("  ", " ", sprintf("%s %s par décennie %s%s", pente, v$unite_dec, lieu, signif))
  }
  # Détail des tests en légende, virgule décimale
  detail_test <- function(lab, tr, unit) {
    if (!is.finite(tr$slope)) return(sprintf("%s : test non calculable", lab))
    p_txt <- if (tr$p < 0.001) "p < 0,001" else paste("p =", format(round(tr$p, 3), nsmall = 3, decimal.mark = ","))
    sprintf("%s : pente de Theil-Sen %s %s, tau de Kendall %s, %s", lab, format(round(tr$slope, 3), nsmall = 3, decimal.mark = ","), unit, format(round(tr$tau, 2), nsmall = 2, decimal.mark = ","), p_txt)
  }
  for (v in VARS_2S) {
    long <- list()
    segs <- list()
    anns <- character(0)
    phrases <- character(0)
    cols_map <- character(0)
    labs_map <- character(0)
    for (sid in names(daily_2s)) {
      a <- serie_annuelle_2s(daily_2s[[sid]], v$key)
      if (is.null(a) || nrow(a) == 0) next
      a$site <- sid
      long[[sid]] <- a
      cols_map[sid] <- unname(COL_SITES[[sid]])
      labs_map[sid] <- lab_site_2s(sid)
      tr <- seasonal_trend(a)
      if (!is.null(tr$seg)) segs[[sid]] <- dplyr::mutate(tr$seg, site = sid)
      anns <- c(anns, ann_txt(lab_site_2s(sid), tr, v$unit))
      phrases <- c(phrases, phrase_tendance(sid, tr, v))
      anns[length(anns)] <- detail_test(lab_site_2s(sid), tr, v$unit)
    }
    if (length(long) == 0) {
      message(sprintf("  [skip] 2 sites : %s (données absentes)", v$key))
      next
    }
    df <- dplyr::bind_rows(long)
    sdf <- if (length(segs)) dplyr::bind_rows(segs)
    else NULL
    
    # Nom du site au bout de chaque courbe plutôt qu'une légende, tendances dans le titre
    fin <- df |> dplyr::group_by(site) |> dplyr::slice_max(dec, n = 1, with_ties = FALSE) |> dplyr::ungroup()
    g <- ggplot2::ggplot(df, ggplot2::aes(dec, value, color = site)) +
      ggplot2::geom_line(linewidth = 0.6) +
      ggplot2::geom_point(size = 1.3) +
      ggplot2::geom_text(data = fin, ggplot2::aes(label = labs_map[site]), hjust = -0.15, size = 3.6, family = FONT, fontface = "bold") +
      ggplot2::scale_color_manual(values = cols_map, guide = "none") +
      ggplot2::scale_x_continuous(breaks = brks_x, expand = ggplot2::expansion(mult = c(0.02, 0.12))) +
      ggplot2::labs(
        title = sprintf("%s : %s", v$titre, paste(phrases, collapse = ", ")),
        subtitle = sprintf("SAFRAN, %d-%d ; pointillés : pente de Theil-Sen, significativité testée par Mann-Kendall (p < 0,05)", min(floor(df$dec)), max(floor(df$dec))),
        x = NULL,
        y = v$ylab,
        caption = paste(anns, collapse = "\n")) +
      theme_pheno(11, FONT) +
      ggplot2::theme(
        plot.title.position = "plot",
        plot.caption.position = "plot",
        panel.grid.minor = ggplot2::element_blank(),
        panel.grid.major = ggplot2::element_line(color = "grey90", linewidth = 0.3),
        plot.title = ggplot2::element_text(face = "bold", size = 12.5),
        plot.subtitle = ggplot2::element_text(color = "grey35", size = 9.5, margin = ggplot2::margin(b = 10)),
        plot.caption = ggplot2::element_text(color = "grey45", size = 8, hjust = 0),
        plot.background = ggplot2::element_rect(fill = "white", colour = NA),
        plot.margin = ggplot2::margin(10, 20, 8, 10))
    
    if (!is.null(sdf) && nrow(sdf))
      g <- g + ggplot2::geom_segment(
        data = sdf,
        ggplot2::aes(x = x1, xend = x2, y = y1, yend = y2, color = site),
        linetype = "dashed",
        linewidth = 0.6,
        inherit.aes = FALSE)
    
    f_out <- file.path(DIR_OUT_2S, sprintf("bioclim_2sites_%s_annuel.png", v$key))
    ggplot2::ggsave(f_out, g, width = W_IN, height = H_IN, dpi = DPI)
    message(sprintf("  comparaison_sites/%s", basename(f_out)))
  }
}