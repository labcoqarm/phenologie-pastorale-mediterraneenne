# Armand Lecoq, 2026
# Script 1 : phénologie

# ============================================================
# SOMMAIRE
# ------------------------------------------------------------
# PARTIE A : DÉTECTION PHÉNOLOGIQUE
# 1. Configurations (chemins, sites, période, constantes)
# 2. Utils (normalisation QA)
# 3. Lecture des phénométriques
# 4. Détection des saisons (spline + règles géométriques)
# PARTIE B : COMPARAISON INTER-PRODUITS & RASTERS
# 5. Chargement
# 6. Harmonisation
# 7. Comparaison
# 8. Rasters pixel par pixel
# ============================================================

# Packages requis :
  # Vérification de leur présence sans les charger tous
  # requireNamespace teste la disponibilité, et stop au premier manquant plutôt que d'échouer plus loin
PACKAGES_REQUIS <- c(
  "terra",
  "sf",
  "dplyr",
  "tibble",
  "tidyr",
  "readr",
  "stringr",
  "lubridate",
  "purrr",
  "here",
  "ggplot2",
  "scales",
  "tidyterra",
  "ggspatial",
  "boot",
  "Kendall",
  "ggrepel" )

invisible(lapply(PACKAGES_REQUIS, function(p) {
  if (!requireNamespace(p, quietly = TRUE)) {
    stop(sprintf("Package requis manquant : %s", p))
  }
}))

  # Les quelques packages appelés sans le préfixe :: sont attachés ici
  # Le reste est appelé en pkg::fonction pour garder les origines lisibles
suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(stringr)
  library(lubridate)
})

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

# ============================================================
# PARTIE A : DÉTECTION PHÉNOLOGIQUE
# ============================================================

# 1. Configurations : chemins, sites, période, constantes

# ---- RÉGLAGES : boutons à adapter ----
# Spline :
# SPLINE_DF_PAR_AN = 13 -> ddl/an du lissage (monter = suit, descendre = lisse)
# MARGE_SPLINE_J = 60 -> marge en jours pour tenir les bords
# Saison : SEUIL_SAISON_DOY = 200 -> printemps si POS < 200, sinon automne
# Bootstrap : N_BOOT_BCA = 2000 -> rééchantillons BCa (IC des biais)
# Debug raster : RASTER_N_PIXELS_DEBUG = 500 -> nb de pixels en mode debug
# Années :
# MCD43A4 2001..2025
# VNP43IA4 2012..2025
# MCD12Q2 2001..2024
# VNP22Q2 2013..2024
# --------------------------------------------------------------------------------------

# Racine des fichiers, résolue dans l'ordre
  # Variable d'env CAMIN_DIR, puis argument --dir=, puis le "fichiers" du projet (here), puis le chemin en dur
  # Le premier qui existe est sélectionné, rendant le script portable d'une machine à l'autre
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

# Entrées : CSV produits par 00_GEE (un dossier par capteur)
DIR_GEE_CSV <- file.path(DIR_FICHIERS, "00_GEE") # à adapter : noms des sous-dossiers d'entrée
DIR_IN_MCD43A4 <- file.path(DIR_GEE_CSV, "CAMIN_csv_MCD43A4")
DIR_IN_VNP43IA4 <- file.path(DIR_GEE_CSV, "CAMIN_csv_VNP43IA4")
DIR_IN_MCD12Q2 <- file.path(DIR_GEE_CSV, "CAMIN_csv_MCD12Q2")
DIR_IN_VNP22Q2 <- file.path(DIR_GEE_CSV, "CAMIN_csv_VNP22Q2")

# Consolidation des exports Drive éparpillés (dossiers scindés, zips) sous 00_GEE
# Décompresse les .zip trouvés
for (z in list.files(DIR_GEE_CSV, pattern = "\\.zip$", recursive = TRUE, full.names = TRUE))
  utils::unzip(z, exdir = dirname(z))

# Rapatrie chaque .csv dans le sous-dossier attendu, d'après son préfixe de nom
cibles <- c(MCD43A4 = DIR_IN_MCD43A4, MCD12Q2 = DIR_IN_MCD12Q2, VNP43IA4 = DIR_IN_VNP43IA4, VNP22Q2 = DIR_IN_VNP22Q2)
for (
  f in list.files(
    DIR_GEE_CSV,
    pattern = "\\.csv$",
    recursive = TRUE,
    full.names = TRUE)) {
  prefixe <- sub("_.*$", "", basename(f)) # "MCD43A4_LAFAGE_..." -> "MCD43A4"
  dest_dir <- cibles[prefixe]
  if (is.na(dest_dir)) next # préfixe inconnu : on ne touche pas
  dest <- file.path(dest_dir, basename(f))
  if (normalizePath(f, mustWork = FALSE) == normalizePath(dest, mustWork = FALSE)) next
  dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
  file.copy(f, dest, overwrite = TRUE)
}

# Sortie : arborescence créée si absente
DIR_SORTIE <- file.path(DIR_FICHIERS, "01_phenologie")

dir.create(DIR_SORTIE, recursive = TRUE, showWarnings = FALSE)

# Sites :
SITES_ID <- c("LAFAGE", "MERLE") # à adapter : sites (doivent matcher les noms de fichiers)

# Fenêtre annuelle par capteur
# La première année est écartée quand le capteur démarre en cours d'année (cycle 1 amorcé manqué)
ANNEES_MCD43A4 <- 2001:2025 # à adapter : période couverte
ANNEES_VNP43IA4 <- 2012:2025
ANNEES_MCD12Q2 <- 2001:2024
ANNEES_VNP22Q2 <- 2013:2024

RUN_FIG_EVOLUTION <- TRUE # figure évolution de la courbe
RUN_FIG_ETAPES <- TRUE # séquence étape par étape

# Continuité VIIRS après MODIS (Terra/Aqua fin de vie ~2027)
ACTIVER_VNP43IA4 <- TRUE # à adapter : TRUE pour activer VIIRS (fin de vie MODIS ~2027)
ACTIVER_VNP22Q2 <- TRUE

# Indice calculé :
INDICES_CIBLE <- c("EVI2")

# Configuration des capteurs :
CAPTEURS_CONFIG <- list(
  MCD43A4 = list(
    label = "MCD43A4",
    dir_in = DIR_IN_MCD43A4,
    # à adapter : motif du nom des CSV (%s = site)
    file_pat = "MCD43A4_%s_daily_2001_2025",
    npt = 46L,
    indices = INDICES_CIBLE,
    qa_col = "qa" # médiane spatiale qa_weight
  ),
  VNP43IA4 = list(
    label = "VNP43IA4",
    dir_in = DIR_IN_VNP43IA4,
    file_pat = "VNP43IA4_%s_daily_2012_2025",
    npt = 46L,
    annees = ANNEES_VNP43IA4,
    indices = INDICES_CIBLE,
    qa_col = "qa")
)

# Lissage :
  # spline pénalisée par année, fondue sur toute la série avec une marge aux bords
  # piloté par les df/an
SPLINE_SPAR <- NULL # souplesse de la spline (NULL = GCV ; ~0 colle aux points, ~1 très lisse)
SPLINE_DF_PAR_AN <- 13 # degrés de liberte par an (monter = suit les points ; descendre = lisse)
MARGE_SPLINE_J <- 60L # marge en jours de part et d'autre de l'année pour tenir les bords

# 2. UTILS : normalisation QA

# Normaliser la colonne qa vers un poids de 0 à 1 pour la spline
# La QA des CSV est déjà la médiane spatiale du qa_weight calculé sur GEE, donc déjà un poids continu dans 0.5 à 1
normaliser_qa <- function(qa_vec) {
  if (is.null(qa_vec) || all(is.na(qa_vec))) {
    return(rep(1.0, length(qa_vec)))
  }

  w <- as.numeric(qa_vec)
  w[is.na(w)] <- 0.5
  pmin(pmax(w, 0.0), 1.0)
}

# 3. Lecture des phénométriques des produits phénologiques :
  # Fonction commune, réutilisée au calcul du VI au pic et à la comparaison des phénométriques
  # Recherche un .rds, sinon le .csv, sinon arrêt

lire_turnkey <- function(sid, dir_in, base_pattern) {
  base <- sprintf(base_pattern, sid)
  rds_path <- file.path(dir_in, paste0(base, ".rds"))
  csv_path <- file.path(dir_in, paste0(base, ".csv"))
  if (file.exists(rds_path)) return(readRDS(rds_path))
  if (file.exists(csv_path))
    return(readr::read_csv(csv_path, show_col_types = FALSE))
  stop(sprintf("Produit phénologique introuvable : %s", csv_path))
}

# 4. Détection des saisons :

# Lissage de l'indice par spline pénalisée, puis lecture de la phénologie "à la règle" :
# base = moyenne du lissé sur la fenêtre hivernale (janvier, ou janvier + février)
# POS c1 = max du lissé sur DOY 74-243, ou pic local plus précoce s'il est proéminent (chute >= 0.15 x amp) et substantiel (>= 0.50 x max)
# PB1 = VI_POS1 - base
# SOS c1 = dernier passage montant au-dessus de la base + 0.15 * PB1 avant le pic
# CB1 = (POS1 - SOS1) * PB1 / 2
# EOS c1 = 1er minimum local de la dérivée z(t+1)-z(t) dans les 60 jours post-POS (le 1er décrochage, pas le plus raide ; à défaut, le segment le plus "négatif")
# POS c2 = maximum local le plus proeminent après EOS c1 et à partir de mi-juillet (pas le max global)
# SOS c2 = 1er franchissement du seuil ref + 0.15 x (POS2 - ref), ref = max(creux inter-cycle, base) ; sinon = creux
# CB2 = PB2 * (POS2 - SOS2) / 2
# CBan = CB1 + CB2 (si 2e pic)
# cumule_annuel = PB1 + PB2 (si 2e pic)

GEOM_CAPTEURS <- list(
  MCD43A4 = list(
    label = "MCD43A4",
    dir_in = DIR_IN_MCD43A4,
    # à adapter : motif du nom des CSV (%s = site)
    file_pat = "MCD43A4_%s_daily_2001_2025",
    npt = 46L,
    annees = ANNEES_MCD43A4,
    indice = "EVI2",
    # comparaison
    turnkey = "MCD12Q2",
    raster_dir = file.path(
      DIR_FICHIERS,
      "00_GEE",
      # à adapter
      "CAMIN_rasters_MCD43A4"),
    # à adapter : motif des noms de rasters
    raster_pat = "^MCD43A4_(.+)_(\\d{4})_stack\\d+d\\.tif$",
    annee_min = 2001L)
)

# Continuite VIIRS : VNP43IA4 (miroir de MCD43A4) ajouté à la liste si TRUE

if (isTRUE(ACTIVER_VNP43IA4)) {
  GEOM_CAPTEURS$VNP43IA4 <- list(
    label = "VNP43IA4",
    dir_in = DIR_IN_VNP43IA4,
    file_pat = "VNP43IA4_%s_daily_2012_2025",
    npt = 46L,
    annees = ANNEES_VNP43IA4,
    indice = "EVI2",
    turnkey = "VNP22Q2",
    raster_dir = file.path(DIR_FICHIERS, "00_GEE", "CAMIN_rasters_VNP43IA4"),
    raster_pat = "^VNP43IA4_(.+)_(\\d{4})_stack\\d+d\\.tif$",
    annee_min = 2013L)
}

# Fenêtre hivernale de base par site
mois_base_site <- function(s) # à adapter : mois de base hivernale par site
  if (identical(s, "MERLE")) 1L else c(1L, 2L)

# Série lissée annuelles en phénométriques
detection_geometrique <- function(
    dz,
    fenetre_eos = 60L,
    mois_base = c(1L, 2L)) {
  # dz : data.frame d'UNE année, colonnes date (Date), doy (num), z (num lisse), trie par date, un seul z par date.
  na_out <- list(
    annee = NA_integer_,
    base = NA_real_,
    seuil_SOS1 = NA_real_,
    SOS1 = NA_real_,
    date_SOS1 = as.Date(NA),
    POS1 = NA_real_,
    date_POS1 = as.Date(NA),
    VI_POS1 = NA_real_,
    PB1 = NA_real_,
    CB1 = NA_real_,
    EOS1 = NA_real_,
    date_EOS1 = as.Date(NA),
    LOS1 = NA_real_,
    SOS2 = NA_real_,
    date_SOS2 = as.Date(NA),
    VI_SOS2 = NA_real_,
    POS2 = NA_real_,
    date_POS2 = as.Date(NA),
    VI_POS2 = NA_real_,
    PB2 = NA_real_,
    DLOS2 = NA_real_,
    CB2 = NA_real_,
    pic2 = FALSE,
    CBan = NA_real_,
    cumule_annuel = NA_real_)
  z <- dz$z
  doy <- as.numeric(dz$doy)
  dt <- dz$date
  n <- length(z)
  if (n > 0L) na_out$annee <- as.integer(format(dt[1], "%Y"))
  if (n < 5L || all(!is.finite(z)))
    return(na_out)
  mois <- as.integer(format(dt, "%m"))
  i_jf <- which(mois %in% mois_base & is.finite(z))
  base <- if (length(i_jf) > 0L)
    mean(z[i_jf])
  else NA_real_
  if (!is.finite(base))
    return(na_out)
  # cycle 1
  POS1_DOY_MIN <- 74L # POS1 pas avant mi-mars (15 mars ~ DOY 74)
  POS1_DOY_MAX <- 243L # pic c1 cherche avant fin août (évite le max d'automne)
  POS1_PROM_FRAC <- 0.15 # proéminence min du 1er pic (fraction de l'amplitude fenêtre)
  POS1_HAUT_FRAC <- 0.50 # hauteur min du 1er pic vs max global (sinon = bruit)
  i_win1 <- which(doy >= POS1_DOY_MIN & doy <= POS1_DOY_MAX & is.finite(z)) # fenêtre de recherche du pic c1 (mi-mars-aout)
  if (length(i_win1) == 0L)
    return(na_out) # aucun point exploitable avant fin aout
  # POS1 = max global de la fenetre PAR DEFAUT ; on ne le remplace par un pic plus precoce que si ce dernier est:
    # (a) proeminent (vraie chute jusqu'au max global, >= POS1_PROM_FRAC * amplitude)
      # ET
    # (b) substantiel (hauteur >= POS1_HAUT_FRAC du max).
  premier_pic_proeminent <- function(
    zz,
    prom_frac,
    haut_frac) {
    nz <- length(zz)
    kmax <- which.max(zz)
    if (nz < 3L) return(kmax)
    loc <- which(zz[2:(nz - 1L)] > zz[1:(nz - 2L)] & zz[2:(nz - 1L)] >= zz[3:nz]) + 1L # maxima locaux interieurs
    loc <- loc[loc < kmax] # seulement les pics AVANT le max global
    if (length(loc) == 0L)
      return(kmax)
    floor_w <- min(zz) # plancher de la fenetre (~base hivernale)
    amp_w <- zz[kmax] - floor_w
    if (!is.finite(amp_w) || amp_w <= 0) return(kmax)
    for (pk in loc) {
      col <- min(zz[pk:kmax]) # creux entre ce pic et le max global
      proeminent <- (zz[pk] - col) >= prom_frac * amp_w # vraie chute derriere le pic
      substantiel <- (zz[pk] - floor_w) >= haut_frac * amp_w # pic comparable au max
      if (proeminent && substantiel)
        return(pk) # 1er vrai pic de printemps plus precoce
    }
    kmax # sinon : max global
  }
  i_pos1 <- i_win1[premier_pic_proeminent(z[i_win1], POS1_PROM_FRAC, POS1_HAUT_FRAC)]
  VI_POS1 <- z[i_pos1]
  POS1 <- doy[i_pos1]
  date_POS1 <- dt[i_pos1]
  PB1 <- VI_POS1 - base # amplitude c1 = hauteur du pic au-dessus du plancher
  seuil_SOS1 <- base + 0.15 * PB1 # seuil de depart = base + 15 % de l'amplitude
  SOS1 <- NA_real_; date_SOS1 <- as.Date(NA) # SOS pas encore trouvé
  if (i_pos1 >= 2L) { # il faut au moins un segment avant le pic
    for (i in (i_pos1 - 1L):1L) { # DERNIER franchissement (pas de creux sous la base entre SOS1 et POS1)
      if (is.finite(z[i]) &&
          is.finite(z[i + 1L]) &&
          z[i] < seuil_SOS1 &&
          z[i + 1L] >= seuil_SOS1) { # dernier franchissement montant du seuil avant le pic
        d12 <- z[i + 1L] - z[i] # variation entre les deux points encadrants
        frac <- if (d12 != 0) (seuil_SOS1 - z[i]) / d12
        else 0 # position fractionnaire du croisement entre i et i+1
        SOS1 <- doy[i] + frac * (doy[i + 1L] - doy[i]) # DOY du SOS interpolé linéairement
        date_SOS1 <- dt[i] + frac * as.numeric(dt[i + 1L] - dt[i]) # date du SOS interpolée
        break # garde le dernier croisement (le plus proche du pic)
      }
    }
  }
  CB1 <- if (is.finite(SOS1)) (POS1 - SOS1) * PB1 / 2
  else NA_real_ # aire du flanc montant approximée par un triangle
  # EOS c1 : 1ère inflexion de chute dans la fenêtre post-POS
  EOS1 <- NA_real_
  date_EOS1 <- as.Date(NA) # EOS pas encore trouvé
  if (i_pos1 <= n - 2L) { # il faut de la marge après le pic pour la derivée
    d <- diff(z) # derivée discrète : d[i] = z[i+1]-z[i], rattachée au segment i -> i+1
    in_win <- function(i) { # test : le segment est-il dans la fenetre post-pic ?
      da <- as.numeric(dt[i + 1L] - date_POS1)
      is.finite(da) &&
        da > 0 && da <= fenetre_eos # 0 < délai après POS <= fenetre_eos (60 j)
    }
    i_eos <- NA_integer_ # indice du segment EOS non trouvé
    lo <- max(i_pos1, 2L)
    hi <- n - 2L # bornes de balayage (apres le pic, marge pour i-1 et i+1)
    if (lo <= hi)
      for (i in lo:hi) { # balayage des segments candidats
      if (!in_win(i))
        next # hors fenêtre -> saute
      if (d[i] < 0 && d[i] <= d[i - 1L] && d[i] <= d[i + 1L]) {
        i_eos <- i
        break } # 1er minimum local de la derivée (decrochage) -> EOS
    }
    if (is.na(i_eos)) { # aucun minimum local : repli
      idx <- i_pos1:(n - 1L)
      cand <- idx[vapply(idx, in_win, logical(1))] # segments de la fenêtre
      if (length(cand) > 0L) i_eos <- cand[which.min(d[cand])] # récupération de la chute la plus raide
    }
    if (!is.na(i_eos)) {
      EOS1 <- doy[i_eos + 1L]
      date_EOS1 <- dt[i_eos + 1L] } # EOS = point t+1 du segment retenu
  }
  LOS1 <- if (is.finite(EOS1) && is.finite(SOS1)) EOS1 - SOS1
  else NA_real_ # longueur de saison c1 = EOS - SOS
  # cycle 2 : entre EOS c1 et le 31/12
  POS2 <- NA_real_
  date_POS2 <- as.Date(NA)
  VI_POS2 <- NA_real_ # pic c2 non trouvé
  SOS2 <- NA_real_
  date_SOS2 <- as.Date(NA)
  VI_SOS2 <- NA_real_ # creux c2 non trouvé
  PB2 <- 0
  DLOS2 <- 0
  CB2 <- 0
  pic2 <- FALSE # 2 absent = 0 (grandeurs) ; dates restent NA
  if (is.finite(EOS1)) { # un cycle 2 n'a de sens qu'après un EOS c1 validé
    POS2_DOY_MIN <- 196L # 2e pic cherché à partir de mi-juillet (DOY 196)
    ap <- which(dt > date_EOS1 & doy >= POS2_DOY_MIN & is.finite(z)) # points après l'EOS ET à partir d'aout, jusqu'a fin d'année
    if (length(ap) >= 3L) { # au moins 3 points pour un maximum local
      za <- z[ap]; na <- length(za) # série post-EOS restreinte
      # POS2 = maximum LOCAL après l'EOS (montee puis descente = vrai regain)
      # PAS le maximum global du segment
      # Sinon, quand l'épaule de decrue printaniere reste plus haute que le pic d'automne, which.max attrape l'epaule (point de pente, avant le 2e pic), le creux SOS2 se colle a l'EOS et PB2 <= 0 : 2e pic reel raté
      # Une decrue monotone n'a aucun maximum local, donc l'epaule est ignoree et on tombe sur le regain.
      est_pic <- rep(FALSE, na) # marqueur de pic local
      for (k in 2L:(na - 1L)) # un point domine-t-il ses deux voisins ?
        if (za[k] > za[k - 1L] && za[k] >= za[k + 1L]) est_pic[k] <- TRUE
      cand <- which(est_pic) # pics locaux candidats (indices dans za)
      if (length(cand) > 0L) { # au moins un regain detecté
        prom <- vapply(cand, function(k) za[k] - min(za[seq_len(k)]), numeric(1)) # proéminence = montée depuis le creux precedent
        kbest <- cand[which.max(prom)] # pic d'automne le plus proéminent
        i_pos2 <- ap[kbest] # indice du 2e pic dans la série complete
        VI_POS2 <- z[i_pos2]
        POS2 <- doy[i_pos2]
        date_POS2 <- dt[i_pos2] # valeur, jour, date du 2e pic
        i_trough <- ap[which.min(za[seq_len(kbest)])] # creux inter-cycle (minimum avant le 2e pic)
        VI_trough <- z[i_trough] # VI au creux : sert à confirmer un vrai cycle 2
        if (isTRUE(VI_POS2 > base)) { # cycle 2 réel seulement si le 2e pic repasse AU-DESSUS de la base
          PB2 <- VI_POS2 - base # amplitude c2 au-dessus de la base hivernale
          # SOS2 = 15 % au-dessus du PLANCHER DU CYCLE 2 (creux inter-cycle)
          ref_SOS2 <- max(VI_trough, base) # si le creux inter-cycle passe SOUS la base, repart de la base hivernale
          seuil_SOS2 <- ref_SOS2 + 0.15 * (VI_POS2 - ref_SOS2) # 15 % de la montee (creux ou base, le plus haut) -> 2e pic
          if (i_pos2 > i_trough)
            for (i in i_trough:(i_pos2 - 1L)) { # 1er franchissement montant du seuil entre creux et 2e pic
            if (is.finite(z[i]) &&
                is.finite(z[i + 1L]) &&
                z[i] < seuil_SOS2 &&
                z[i + 1L] >= seuil_SOS2) {
              d12 <- z[i + 1L] - z[i]
              frac <- if (d12 != 0) (seuil_SOS2 - z[i]) / d12
              else 0
              SOS2 <- doy[i] + frac * (doy[i + 1L] - doy[i]) # DOY SOS2 interpole au seuil 15 %
              date_SOS2 <- dt[i] + frac * as.numeric(dt[i + 1L] - dt[i])
              VI_SOS2 <- seuil_SOS2
              break
            }
          }
          if (!is.finite(SOS2)) { # seuil jamais franchi : SOS2 = creux inter-cycle
            SOS2 <- doy[i_trough]
            date_SOS2 <- dt[i_trough]
            VI_SOS2 <- VI_trough
          }
          DLOS2 <- POS2 - SOS2 # duree c2 = SOS2 -> 2e pic
          CB2 <- PB2 * DLOS2 / 2 # aire du regain automnal (triangle)
          pic2 <- TRUE # cycle 2 réel confirmé
        }
      }
    }
  }
  parts <- c(CB1, if (pic2 && is.finite(CB2)) CB2 else NA_real_) # aires à sommer (printemps + automne si pic2)
  CBan <- if (all(is.na(parts))) NA_real_
  else sum(parts, na.rm = TRUE) # production annuelle = somme des triangles
  cumule_annuel <- PB1 + (if (pic2 && is.finite(PB2)) PB2 else 0) # amplitude cumulee = PB1 (+ PB2 si vrai 2e pic)
  list(
    annee = as.integer(format(dt[1], "%Y")),
    base = base,
    seuil_SOS1 = seuil_SOS1,
    SOS1 = SOS1,
    date_SOS1 = date_SOS1,
    POS1 = POS1,
    date_POS1 = date_POS1,
    VI_POS1 = VI_POS1,
    PB1 = PB1,
    CB1 = CB1,
    EOS1 = EOS1,
    date_EOS1 = date_EOS1,
    LOS1 = LOS1,
    SOS2 = SOS2,
    date_SOS2 = date_SOS2,
    VI_SOS2 = VI_SOS2,
    POS2 = POS2,
    date_POS2 = date_POS2,
    VI_POS2 = VI_POS2,
    PB2 = PB2,
    DLOS2 = DLOS2,
    CB2 = CB2,
    pic2 = pic2,
    CBan = CBan,
    cumule_annuel = cumule_annuel)
}

# Lissage spline cubique pénalisé, pondéré QA, ajusté année par année sur (année + marge)
# Fenêtres chevauchantes et fondues (poids 1 dans l'année, rampe linéaire sur la marge) pour une courbe journalière continue sans rupture aux bornes d'année
# Fonction partagée par les séries de site et les pixels des rasters
lisser_spline_journalier <- function(
    dates_full,
    y_full,
    w_full,
    annees_eval,
    df_par_an = SPLINE_DF_PAR_AN,
    marge = MARGE_SPLINE_J,
    spar = SPLINE_SPAR) {
  keep <- is.finite(y_full) &
    !is.na(dates_full)
  dates_full <- dates_full[keep]
  y_full <- y_full[keep]
  w_full <- w_full[keep]
  if (length(y_full) < 6L)
    return(NULL)
  annees_civ <- sort(unique(as.integer(annees_eval)))
  if (!length(annees_civ))
    return(NULL)
  # Grille journalière continue couvrant toutes les années évaluées
  # num/den accumulent le fondu pondéré par des fenêtres voisines
  gj <- seq(as.Date(sprintf("%d-01-01", min(annees_civ))), as.Date(sprintf("%d-12-31", max(annees_civ))), by = "day")
  gn <- as.numeric(gj)
  num <- numeric(length(gj))
  den <- numeric(length(gj))
  for (an in annees_civ) {
    d0 <- as.Date(sprintf("%d-01-01", an))
    d1 <- as.Date(sprintf("%d-12-31", an))
    win0 <- d0 - marge
    win1 <- d1 + marge # année élargie de la marge de chaque côté
    sel <- which(dates_full >= win0 & dates_full <= win1)
    if (length(sel) < 6L)
      next
    xo <- order(dates_full[sel])
    sel <- sel[xo]
    xa <- as.numeric(dates_full[sel])
    ya <- y_full[sel]
    wa <- w_full[sel]
    span_an <- as.numeric(diff(range(dates_full[sel]))) / 365.25 # étendue réelle de la fenêtre, en années
    df_w <- if (!is.null(df_par_an)) min(df_par_an * max(1, span_an), length(sel) - 2L)
    else NULL # df total = df/an * durée, plafonné
    fa <- if (!is.null(df_w)) stats::smooth.spline(xa, ya, w = wa, df = df_w) # df imposé
      else if (!is.null(spar)) stats::smooth.spline(xa, ya, w = wa, spar = spar) # souplesse imposée
      else stats::smooth.spline(xa, ya, w = wa) # GCV automatique
    if (is.null(fa)) next
    ig <- which(gj >= win0 & gj <= win1)
    if (!length(ig)) next
    zt <- as.numeric(stats::predict(fa, x = gn[ig])$y) # spline évaluée sur la grille journalière
    dist_bord <- pmin(as.numeric(gj[ig] - win0), as.numeric(win1 - gj[ig]))
    wt <- pmin(pmax(dist_bord / marge, 0), 1) # poids de fondu : 1 dans l'année, rampe sur la marge
    num[ig] <- num[ig] + wt * zt
    den[ig] <- den[ig] + wt # accumulation pondérée des fenêtres qui se recouvrent
  }
  ok <- den > 0
  if (!any(ok)) return(NULL)
  sm <- data.frame(date = gj[ok], z = num[ok] / den[ok]) # moyenne fondue par an
  sm <- sm[is.finite(sm$z) & !is.na(sm$date), , drop = FALSE]
  sm <- sm[order(sm$date), , drop = FALSE]
  sm$doy <- as.numeric(format(sm$date, "%j"))
  sm$year <- as.integer(format(sm$date, "%Y"))
  sm
}

# Chargement du CSV journalier d'un capteur, pondération par la QA, renvoie de la série lissée (spline fondue) + points bruts
# Consommée par detection_geometrique
charger_serie_lissee <- function(
    site = "LAFAGE",
    indice = "EVI2",
    dir_in = DIR_IN_MCD43A4,
    file_pat = "MCD43A4_%s_daily_2001_2025",
    an_min = 2001L,
    an_max = 2025L) {
  csv <- file.path(dir_in, paste0(sprintf(file_pat, site), ".csv")) # file_pat : %s = site
  if (!file.exists(csv))
    stop(sprintf("Série introuvable : %s", csv))
  df <- readr::read_csv(csv, show_col_types = FALSE)
  if (!"date" %in% names(df) && "t" %in% names(df)) df$date <- df$t # tolere une colonne 't' au lieu de 'date'
  df$date <- as.Date(df$date)
  if (!"year" %in% names(df)) df$year <- lubridate::year(df$date) # reconstruit l'année si absente
  # La 46e fenêtre de 8 jours déborde sur les jours 1 à 3 de l'année suivante, que l'ancien 00_GEE.js datait en janvier de l'année en cours
  df <- df |> dplyr::group_by(year) |> dplyr::mutate(fenetre = dplyr::row_number()) |> dplyr::ungroup()
  deborde <- df$fenetre == 46L & lubridate::year(df$date) == df$year & lubridate::yday(df$date) <= 8
  df$date[deborde] <- df$date[deborde] + lubridate::years(1)
  df <- dplyr::arrange(df, date)
  if (!indice %in% names(df))
    stop(sprintf("Colonne %s absente de %s", indice, csv))
  df_full <- df |> dplyr::filter(!is.na(date), !is.na(.data[[indice]])) # toutes les années servent de marge aux bords
  df <- df_full |> dplyr::filter(year >= an_min, year <= an_max) # période réellement évaluée et exportée
  w <- if ("qa" %in% names(df)) normaliser_qa(df$qa)
  else rep(1, nrow(df)) # poids QA période évaluée
  wf <- if ("qa" %in% names(df_full)) normaliser_qa(df_full$qa)
  else rep(1, nrow(df_full)) # poids QA série complète
  annees_civ <- sort(unique(as.integer(format(df$date, "%Y"))))
  sm <- lisser_spline_journalier(df_full$date, df_full[[indice]], wf, annees_civ) # lissage sur la série complète
  if (is.null(sm))
    return(NULL)
  pts <- data.frame(date = df$date, y = as.numeric(df[[indice]]), w = as.numeric(w)) # points bruts QA (pour les figures)
  list(
    sm = sm,
    pts = pts,
    indice = indice,
    site = site,
    lissage_txt = sprintf("spline df=%s/an", if (is.null(SPLINE_DF_PAR_AN)) "GCV" else format(SPLINE_DF_PAR_AN)))
}

# Figure 6 panneaux : série lissée, repères de saison et métriques d'une année
figure_saisons_geom <- function(
    site = "LAFAGE",
    indice = "EVI2",
    annee_focus = 2016L,
    suffixe = "",
    serie = NULL,
    capteur = "MCD43A4") {
  if (!requireNamespace("ggplot2", quietly = TRUE) ||
      !requireNamespace("patchwork", quietly = TRUE)) {
    return(invisible(NULL))
  }
  suppressMessages({ require(ggplot2)
    require(patchwork) })
  # Charge la série à la demande si l'appelant ne l'a pas déjà fournie
  if (is.null(serie)) {
    gc <- GEOM_CAPTEURS[[capteur]]
    serie <- charger_serie_lissee(
      site = site,
      indice = gc$indice,
      dir_in = gc$dir_in,
      file_pat = gc$file_pat,
      an_min = min(gc$annees),
      an_max = max(gc$annees))
  }
  if (is.null(serie)) return(invisible(NULL))
  lam_lab <- if (!is.null(serie$lissage_txt)) serie$lissage_txt
  else "spline" # sous-titre du panneau (b)
  f3 <- function(x) if (is.finite(x)) formatC(x, format = "f", digits = 3, decimal.mark = ",")
  else "-"
  f0 <- function(x) if (is.finite(x)) sprintf("%.0f", x)
  else "-"
  j1 <- as.Date(sprintf("%d-01-01", annee_focus))
  j2 <- as.Date(sprintf("%d-12-31", annee_focus))
  dz <- serie$sm[serie$sm$date >= j1 & serie$sm$date <= j2, , drop = FALSE] # série lissée restreinte à l'année
  if (nrow(dz) < 5L) {
    return(invisible(NULL)) }
  m <- detection_geometrique(dz, mois_base = mois_base_site(site)) # Les 25 métriques de l'année
  pts <- serie$pts[serie$pts$date >= (j1 - 15) & serie$pts$date <= (j2 + 15), , drop = FALSE] # points bruts, débordent de 15j
  pts$classe <- ifelse(pts$w >= 0.9, "bonne qualité (QA \u2265 0,9)", "qualité moyenne (QA < 0,9)")
  smy <- serie$sm[serie$sm$date >= (j1 - 15) & serie$sm$date <= (j2 + 15), , drop = FALSE]
  # Courbe d'affichage seulement :
    # ré-interpolation journalière de la série lissée pour un tracé continu entre les points de 8 j.
    # la detection reste au pas natif.
  smy_plot <- if (nrow(smy) >= 4L) {
    o <- order(smy$date)
    gj <- seq(min(smy$date), max(smy$date), by = "day")
    zz <- stats::spline(as.numeric(smy$date[o]), smy$z[o], xout = as.numeric(gj), method = "fmm")$y
    if (is.null(zz)) smy
    else data.frame(date = gj, z = zz)
  } else smy
  C_BASE <- "#009E73"
  C_SOS <- "#0072B2"
  C_POS <- "#E69F00"
  C_EOS <- "#D55E00"
  C_TROU <- "#CC79A7"
  C_W <- "#000000"
  xl <- c(j1 - 15, j2 + 15)
  yr <- range(smy$z, na.rm = TRUE)
  ylo <- yr[1]
  yhi <- yr[2] # bornes verticales pour placer les étiquettes
  FONT <- if (requireNamespace("systemfonts", quietly = TRUE) && "Arial" %in% systemfonts::system_fonts()$family) "Arial"
  else "sans"
  # Libellés (région, altitude) pour le titre
  # à adapter : libellé, région et altitude par site
  lib_site <- c(LAFAGE = "La Fage", MERLE = "Le Merle")
  reg_site <- c(LAFAGE = "Larzac", MERLE = "Crau")
  alt_site <- c(LAFAGE = 790, MERLE = 25)
  site_lab <- if (!is.na(lib_site[site])) unname(lib_site[site])
  else gsub("_", " ", site)
  reg_lab <- if (!is.na(reg_site[site])) unname(reg_site[site])
  else ""
  loc_lab <- if (!is.na(alt_site[site])) sprintf("%s (%d m)", site_lab, as.integer(alt_site[site]))
  else site_lab

  sx <- ggplot2::scale_x_date(limits = xl, date_breaks = "1 month", date_labels = "%b")
  sy <- ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.06, 0.18)))
  # Thème commun aux six panneaux
    # show_x n'affiche l'axe des mois que sur le panneau du bas
  th <- function(show_x = FALSE) theme_pheno(10) +
    ggplot2::theme(
      text = ggplot2::element_text(family = FONT),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_line(color = "grey90", linewidth = 0.3),
      panel.grid.major.y = ggplot2::element_line(color = "grey93", linewidth = 0.3),
      plot.title = ggplot2::element_text(face = "bold", size = 9.5, family = FONT),
      legend.position = "top",
      legend.title = ggplot2::element_blank(),
      axis.title.x = ggplot2::element_blank(),
      axis.text.x = if (show_x) ggplot2::element_text(size = 8)
      else ggplot2::element_blank())
  # Trace une ligne verticale à une date de transition, avec son étiquette
  vseg <- function(p, d, col, lab, ylab, lty = "dashed") {
    if (is.null(d) || length(d) == 0L || all(is.na(d)))
      return(p)
    p + ggplot2::geom_vline(xintercept = as.numeric(d), color = col, linetype = lty, linewidth = 0.5) +
      ggplot2::annotate(
        "label",
        linewidth = 0,
        fill = "white",
        alpha = 0.85,
        x = d,
        y = ylab,
        label = lab,
        color = col,
        vjust = -0.5,
        size = 3,
        family = FONT)
  }
  # (a) observations brutes colorées par qualité + base hivernale
  pa <- ggplot2::ggplot(pts, ggplot2::aes(date, y, color = classe)) +
    ggplot2::geom_point(size = 1.6) +
    ggplot2::scale_color_manual(values = c("bonne qualité (QA \u2265 0,9)" = C_SOS, "qualité moyenne (QA < 0,9)" = C_POS)) +
    sx + sy + ggplot2::labs(title = "(a) Observations EVI2, pondérées par la qualité (QA)", y = "EVI2") + th()
  if (is.finite(m$base)) pa <- pa +
    ggplot2::geom_hline(yintercept = m$base, linetype = "dashed", color = C_BASE, linewidth = 0.5) +
    ggplot2::annotate(
      "label",
      linewidth = 0,
      fill = "white",
      alpha = 0.85,
      x = j1,
      y = m$base,
      hjust = 0,
      vjust = -0.4,
      size = 2.8,
      color = C_BASE,
      family = FONT,
      label = sprintf("base hivernale = %s", f3(m$base)))
  # (b) série lissée par-dessus les points
  pb <- ggplot2::ggplot() +
    ggplot2::geom_point(data = pts, ggplot2::aes(date, y), size = 1.0, color = "grey70") +
    ggplot2::geom_line(data = smy_plot, ggplot2::aes(date, z), color = C_W, linewidth = 0.7) +
    sx +
    sy +
    ggplot2::labs(title = sprintf("(b) Série lissée : %s", lam_lab), y = "EVI2") + th()
  # (c) cycle 1 (printemps)
  pc <- ggplot2::ggplot() +
    ggplot2::geom_line(data = smy_plot, ggplot2::aes(date, z), color = C_W, linewidth = 0.8)
  if (is.finite(m$base)) pc <- pc +
    ggplot2::geom_hline(yintercept = m$base, color = C_BASE, linetype = "dashed", linewidth = 0.4)
  if (is.finite(m$seuil_SOS1)) pc <- pc +
    ggplot2::geom_hline(yintercept = m$seuil_SOS1, color = C_SOS, linetype = "dotted", linewidth = 0.4)
  if (is.finite(m$SOS1) &&
      is.finite(m$VI_POS1)) {
    tri <- data.frame(date = c(m$date_SOS1, m$date_POS1, m$date_POS1), y = c(m$base, m$base, m$VI_POS1))
    pc <- pc +
      ggplot2::geom_polygon(data = tri, ggplot2::aes(date, y), fill = C_POS, alpha = 0.18)
  }
  pc <- vseg(pc, m$date_SOS1, C_SOS, "SOS1", ylo)
  pc <- vseg(pc, m$date_POS1, C_POS, "POS1", yhi, lty = "dotted")
  pc <- vseg(pc, m$date_EOS1, C_EOS, "EOS1", ylo)
  pc <- pc + sx + sy + ggplot2::labs(title = "(c) Premier cycle : début (SOS1), pic (POS1), fin (EOS1)", y = "EVI2") + th()
  # (d) cycle 2 (automne)
  pd <- ggplot2::ggplot() +
    ggplot2::geom_line(data = smy_plot, ggplot2::aes(date, z), color = C_W, linewidth = 0.8)
  if (isTRUE(m$pic2) &&
      is.finite(m$VI_SOS2) &&
      is.finite(m$VI_POS2)) {
    tri2 <- data.frame(date = c(m$date_SOS2, m$date_POS2, m$date_POS2), y = c(m$VI_SOS2, m$VI_SOS2, m$VI_POS2))
    pd <- pd +
      ggplot2::geom_polygon(data = tri2, ggplot2::aes(date, y), fill = C_EOS, alpha = 0.18)
  }
  pd <- vseg(pd, m$date_EOS1, C_EOS, "EOS1", ylo)
  pd <- vseg(pd, m$date_SOS2, C_TROU, "SOS2", ylo)
  pd <- vseg(pd, m$date_POS2, C_POS, "POS2", yhi, lty = "dotted")
  titre_d <- if (isTRUE(m$pic2)) "(d) Second cycle d\'automne : reprise (SOS2) et pic (POS2)"
  else "(d) Pas de second cycle (pic d\'automne sous la base)"
  pd <- pd +
    sx +
    sy +
    ggplot2::labs(title = titre_d, y = "EVI2") + th()
  # (e) tous les repères de l'année sur la courbe, avec axe des mois
  pe <- ggplot2::ggplot() + ggplot2::geom_line(data = smy_plot, ggplot2::aes(date, z), color = "#222222", linewidth = 0.8)
  pe <- vseg(pe, m$date_SOS1, C_SOS, "SOS1", ylo)
  pe <- vseg(pe, m$date_POS1, C_POS, "POS1", yhi, lty = "dotted")
  pe <- vseg(pe, m$date_EOS1, C_EOS, "EOS1", ylo)
  if (isTRUE(m$pic2)) {
    pe <- vseg(pe, m$date_SOS2, C_TROU, "SOS2", ylo)
    pe <- vseg(pe, m$date_POS2, C_POS, "POS2", yhi, lty = "dotted")
  }
  pe <- pe + sx + sy + ggplot2::labs(title = "(e) Repères de l\'année sur la courbe lissée", y = "EVI2") +
    th(show_x = TRUE)
  # (f) tableau des métriques
  d_lab <- function(dd)
    if (!is.null(dd) && length(dd) && !all(is.na(dd))) format(as.Date(dd), "%d %b")
  else "-"
  jour <- function(x)
    if (is.finite(x)) sprintf("jour %s", f0(x))
  else "-"
  lignes <- c(
    sprintf("base : %s EVI2", f3(m$base)),
    sprintf("seuil_SOS1 : %s EVI2", f3(m$seuil_SOS1)),
    sprintf("SOS1 : %s, %s", d_lab(m$date_SOS1), jour(m$SOS1)),
    sprintf("POS1 : %s, %s", d_lab(m$date_POS1), jour(m$POS1)),
    sprintf("VI_POS1 : %s", f3(m$VI_POS1)),
    sprintf("EOS1 : %s, %s", d_lab(m$date_EOS1), jour(m$EOS1)),
    sprintf("LOS1 : %s jours", f0(m$LOS1)),
    sprintf("PB1 : %s EVI2", f3(m$PB1)),
    sprintf("CB1 : %s EVI2 \u00d7 jour", f3(m$CB1)))
  if (isTRUE(m$pic2)) lignes <- c(
    lignes,
    sprintf("SOS2 : %s, %s", d_lab(m$date_SOS2), jour(m$SOS2)),
    sprintf("POS2 : %s, %s", d_lab(m$date_POS2), jour(m$POS2)),
    sprintf("VI_POS2 : %s", f3(m$VI_POS2)),
    sprintf("PB2 : %s EVI2", f3(m$PB2)),
    sprintf("DLOS2 : %s jours", f0(m$DLOS2)),
    sprintf("CB2 : %s EVI2 \u00d7 jour", f3(m$CB2)))
  else lignes <- c(lignes, "cycle 2 : non détecté")
  lignes <- c(lignes, sprintf("CBan : %s EVI2 \u00d7 jour", f3(m$CBan)), sprintf("cumul annuel : %s EVI2", f3(m$cumule_annuel)))
  nL <- length(lignes); half <- ceiling(nL / 2) # réparti en deux colonnes de longueur égale
  colA <- paste(lignes[seq_len(half)], collapse = "\n")
  colB <- paste(lignes[(half + 1):nL], collapse = "\n")
  pf <- ggplot2::ggplot() +
    ggplot2::annotate(
      "label",
      linewidth = 0,
      fill = "white",
      alpha = 0.85,
      x = 0.00,
      y = 1,
      label = colA,
      hjust = 0,
      vjust = 1,
      size = 3,
      lineheight = 1.3,
      family = FONT) +
    ggplot2::annotate(
      "label",
      linewidth = 0,
      fill = "white",
      alpha = 0.85,
      x = 0.52,
      y = 1,
      label = colB,
      hjust = 0,
      vjust = 1,
      size = 3,
      lineheight = 1.3,
      family = FONT) +
    ggplot2::scale_x_continuous(limits = c(0, 1)) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(title = "(f) Métriques de l\'année  (EVI2 \u00d7 jour = aire sous la courbe)") +
    ggplot2::theme_void(base_size = 10) +
    ggplot2::theme(
      text = ggplot2::element_text(family = FONT),
      plot.title = ggplot2::element_text(face = "bold", size = 9.5, family = FONT),
      plot.margin = ggplot2::margin(4, 8, 4, 8))
  # Empile les six panneaux et enregistre PDF + PNG
  fig <- pa / pb / pc / pd / pe / pf +
    patchwork::plot_layout(heights = c(1, 1, 1, 1, 1.1, 1.2)) +
    patchwork::plot_annotation(
      title = sprintf("Saisons de végétation sur %s, %s, %d", indice, loc_lab, annee_focus),
      theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 11, family = FONT)))
  dir_fig <- file.path(DIR_SORTIE, "figures")
  dir.create(dir_fig, showWarnings = FALSE, recursive = TRUE)
  base_f <- file.path(dir_fig, sprintf("fig_saisons_geom_%s_%s_%s_%d%s", capteur, indice, site, annee_focus, suffixe))
  ggplot2::ggsave(paste0(base_f, ".pdf"), fig, width = 8, height = 12.5, device = grDevices::cairo_pdf)
  ggplot2::ggsave(paste0(base_f, ".png"), fig, width = 8, height = 12.5, dpi = 300)
  invisible(base_f)
}

# Séquence de détection de la phénologie :
  # Une figure par étape
  # construite sur une année de référence (an focus) avec des années de renfort pour illustrer les cas limites
figure_etapes_geom <- function(
    site = "LAFAGE",
    indice = "EVI2",
    an_focus = 2015L,
    an_precoce = 2011L,
    an_sansc2 = 2003L,
    serie = NULL, capteur = "MCD43A4") {
  if (
    !requireNamespace("ggplot2", quietly = TRUE) ||
    !requireNamespace("patchwork", quietly = TRUE)) {
    return(invisible(NULL))
  }
  suppressMessages({
    require(ggplot2)
    require(patchwork) })
  if (is.null(serie)) {
    gc <- GEOM_CAPTEURS[[capteur]]
    charger_serie_lissee(
      site = sid,
      indice = gc$indice,
      dir_in = gc$dir_in,
      file_pat = gc$file_pat,
      an_min = min(gc$annees),
      an_max = max(gc$annees))
  }
  if (is.null(serie)) return(invisible(NULL))
  FONT <- if (requireNamespace("systemfonts", quietly = TRUE) && "Arial" %in% systemfonts::system_fonts()$family) "Arial" else "sans"
  lib_site <- c(LAFAGE = "La Fage", MERLE = "Le Merle")
  alt_site <- c(LAFAGE = 790, MERLE = 25)
  site_lab <- if (!is.na(lib_site[site])) unname(lib_site[site]) else gsub("_", " ", site)
  loc_lab <- if (!is.na(alt_site[site])) sprintf("%s (%d m)", site_lab, as.integer(alt_site[site])) else site_lab
  f3 <- function(x) if (is.finite(x)) formatC(x, format = "f", digits = 3, decimal.mark = ",") else "-"
  f0 <- function(x) if (is.finite(x)) sprintf("%.0f", x) else "-"
  C_BASE <- "#009E73"
  C_SOS <- "#0072B2"
  C_POS <- "#E69F00"
  C_EOS <- "#D55E00"
  C_TROU <- "#CC79A7"
  C_W <- "#222222"
  C_GLOB <- "#999999" # C_GLOB pour le max global rejete
  th <- function() theme_pheno(10) +
    ggplot2::theme(
      text = ggplot2::element_text(family = FONT),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_line(color = "grey90", linewidth = 0.3),
      panel.grid.major.y = ggplot2::element_line(color = "grey93", linewidth = 0.3),
      plot.title = ggplot2::element_text(face = "bold", size = 10),
      legend.position = "top", legend.title = ggplot2::element_blank(),
      axis.title.x = ggplot2::element_blank())
  # Ré-interpolation journalière de la série lissée, pour l'affichage seulement
  interp_jour <- function(smy) {
    if (nrow(smy) < 4L) return(smy)
    o <- order(smy$date); gj <- seq(min(smy$date), max(smy$date), by = "day")
    zz <- stats::spline(as.numeric(smy$date[o]), smy$z[o], xout = as.numeric(gj), method = "fmm")$y
    if (is.null(zz)) smy else data.frame(date = gj, z = zz)
  }
  # Prépare : détection, courbe d'affichage, points bruts, bornes
  # Renvoie NULL si l'année est trop courte
  prep <- function(an) {
    j1 <- as.Date(sprintf("%d-01-01", an))
    j2 <- as.Date(sprintf("%d-12-31", an))
    dz <- serie$sm[serie$sm$date >= j1 & serie$sm$date <= j2, , drop = FALSE]
    if (nrow(dz) < 5L) return(NULL)
    m <- detection_geometrique(dz, mois_base = mois_base_site(site))
    smy_raw <- serie$sm[serie$sm$date >= (j1 - 15) & serie$sm$date <= (j2 + 15), , drop = FALSE]
    pts <- serie$pts[serie$pts$date >= (j1 - 15) & serie$pts$date <= (j2 + 15), , drop = FALSE]
    pts$classe <- ifelse(pts$w >= 0.9, "bonne qualité (QA \u2265 0,9)", "qualité moyenne (QA < 0,9)")
    yr <- range(smy_raw$z, na.rm = TRUE)
    list(
      an = an,
      j1 = j1,
      j2 = j2,
      dz = dz,
      m = m,
      smy = interp_jour(smy_raw),
      pts = pts,
      xl = c(j1 - 15, j2 + 15),
      ylo = yr[1],
      yhi = yr[2])
  }
  P <- prep(an_focus)
  if (is.null(P))
    return(invisible(NULL))
  m <- P$m
  curve_layer <- function(S, col = C_W, lw = 0.85) ggplot2::geom_line(
    data = S$smy,
    ggplot2::aes(date, z),
    color = col,
    linewidth = lw)
  vseg <- function(p, d, col, lab, ylab, lty = "dashed") { # ligne verticale + étiquette à une transition
    if (is.null(d) || length(d) == 0L || all(is.na(d))) return(p)
    p +
      ggplot2::geom_vline(xintercept = as.numeric(d), color = col, linetype = lty, linewidth = 0.5) +
      ggplot2::annotate(
        "label",
        linewidth = 0,
        fill = "white",
        alpha = 0.85,
        x = d,
        y = ylab,
        label = lab,
        color = col,
        vjust = -0.4,
        size = 3,
        family = FONT)
  }
  cadre <- function(S) list(ggplot2::scale_x_date(
    limits = S$xl,
    date_breaks = "1 month",
    date_labels = "%b"),
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.06, 0.16))))
  dir_fig <- file.path(DIR_SORTIE, "figures", "etapes")
  dir.create(dir_fig, showWarnings = FALSE, recursive = TRUE)
  # Assemble les panneaux d'une étape, ajoute titre + formule, écrit PNG/PDF
  saver <- function(obj, nn, titre, formule, w = 8, h = 4.7) {
    fig <- patchwork::wrap_plots(obj) +
      patchwork::plot_annotation(
      title =
        sprintf("%s, %s, %d", titre, loc_lab, an_focus),
      subtitle = formule,
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = 12.5, family = FONT),
        plot.subtitle = ggplot2::element_text(size = 8, color = "grey25", family = FONT, lineheight = 1.2)))
    bf <- file.path(dir_fig, sprintf("fig_etape_%02d_%s_%s_%s", nn, capteur, indice, site))
    ggplot2::ggsave(paste0(bf, ".png"), fig, width = w, height = h, dpi = 300)
    ggplot2::ggsave(paste0(bf, ".pdf"), fig, width = w, height = h, device = grDevices::cairo_pdf)
  }

  # Etape 1 : points bruts, courbe lissée, fenêtre et ligne de base
  mb <- mois_base_site(site)
  win_end <- if (length(mb) >= 2L) as.Date(sprintf("%d-03-01", an_focus)) - 1
  else as.Date(sprintf("%d-02-01", an_focus)) - 1
  p1 <- ggplot2::ggplot() +
    ggplot2::annotate("rect", xmin = P$j1, xmax = win_end, ymin = P$ylo, ymax = P$yhi, fill = C_BASE, alpha = 0.08) +
    ggplot2::geom_point(data = P$pts, ggplot2::aes(date, y, color = classe), size = 1.5) +
    ggplot2::scale_color_manual(values = c("bonne qualité (QA \u2265 0,9)" = C_SOS, "qualité moyenne (QA < 0,9)" = C_POS)) +
    curve_layer(P) +
    ggplot2::geom_hline(yintercept = m$base, linetype = "dashed", color = C_BASE, linewidth = 0.5) +
    ggplot2::annotate(
      "label",
      linewidth = 0,
      fill = "white",
      alpha = 0.85,
      x = win_end,
      y = m$base,
      hjust = 0,
      vjust = -0.5,
      size = 3,
      color = C_BASE,
      family = FONT,
      label = sprintf("base = %s", f3(m$base))) +
    cadre(P) + ggplot2::labs(title = "(a) Points QA-pondérés, courbe lissée et base hivernale", y = indice) + th()
  saver(p1, 1L, "Étape 1 : Données, lissage et base hivernale", paste0("z(t) = EVI2 lissé par spline cubique pénalisée, pondérée par la qualité (", if (is.null(SPLINE_DF_PAR_AN)) "GCV" else format(SPLINE_DF_PAR_AN), " df/an, années fondues)\n", "base = moyenne de z sur la fenêtre hivernale (janvier", if (length(mb) >= 2L) " + février" else " seul", "), en EVI2"))

  # Etape 2 : POS1 et règle du pic précoce
  amp_seg <- function(p, x, y0, y1, col) p +
    ggplot2::annotate(
      "segment",
      x = x,
      xend = x,
      y = y0,
      yend = y1,
      color = col,
      linewidth = 0.5,
      arrow = grid::arrow(ends = "both", length = grid::unit(0.05, "in")))
  p2a <- ggplot2::ggplot() +
    curve_layer(P) +
    ggplot2::geom_hline(yintercept = m$base, linetype = "dashed", color = C_BASE, linewidth = 0.4)
  p2a <- amp_seg(p2a, m$date_POS1, m$base, m$VI_POS1, C_POS)
  p2a <- vseg(p2a, m$date_POS1, C_POS, "POS1", P$ylo, lty = "dotted")
  p2a <- p2a + ggplot2::annotate("point", x = m$date_POS1, y = m$VI_POS1, color = C_POS, size = 2.4) +
    ggplot2::annotate(
      "label",
      linewidth = 0,
      fill = "white",
      alpha = 0.85,
      x = m$date_POS1,
      y = (m$base + m$VI_POS1) / 2,
      hjust = -0.1,
      size = 3,
      color = C_POS,
      family = FONT,
      label = sprintf("PB1 = %s", f3(m$PB1))) +
    cadre(P) + ggplot2::labs(title = sprintf("(a) %d : POS1 = maximum simple de la fenêtre", an_focus), y = indice) + th()
  # Panneau de contraste : une année où le pic précoce l'emporte sur le max global estival
  Bp <- prep(an_precoce)
  if (!is.null(Bp)) {
    wbin <- which(Bp$dz$doy >= 74 & Bp$dz$doy <= 243 & is.finite(Bp$dz$z))
    i_glob <- wbin[which.max(Bp$dz$z[wbin])]
    p2b <- ggplot2::ggplot() +
      curve_layer(Bp) +
      ggplot2::geom_hline(yintercept = Bp$m$base, linetype = "dashed", color = C_BASE, linewidth = 0.4) +
      ggplot2::annotate("point", x = Bp$dz$date[i_glob], y = Bp$dz$z[i_glob], color = C_GLOB, size = 2.4) +
      ggplot2::annotate(
        "label",
        linewidth = 0,
        fill = "white",
        alpha = 0.85,
        x = Bp$dz$date[i_glob],
        y = Bp$dz$z[i_glob],
        vjust = -0.8,
        size = 2.8,
        color = C_GLOB,
        family = FONT,
        label = "max global (estival)") +
      ggplot2::annotate("point", x = Bp$m$date_POS1, y = Bp$m$VI_POS1, color = C_POS, size = 2.6) +
      ggplot2::annotate(
        "label",
        linewidth = 0,
        fill = "white",
        alpha = 0.85,
        x = Bp$m$date_POS1,
        y = Bp$m$VI_POS1,
        vjust = -0.9,
        size = 3,
        color = C_POS,
        family = FONT,
        label = "POS1 retenu (pic précoce)") +
      cadre(Bp) + ggplot2::labs(
        title = sprintf("(b) %d : pic précoce proéminent et substantiel retenu", an_precoce),
        y = indice) + th()
    p2 <- p2a / p2b
  } else p2 <- p2a
  saver(p2, 2L, "Étape 2 : Pic du cycle 1 et règle du pic précoce", paste0("POS1 (pic du cycle 1) = argmax de z de mi-mars à fin août (DOY 74 à 243)\n", "PB1 (amplitude de printemps) = VI_POS1 - base, en EVI2\n", "pic précoce retenu si proéminence >= 0,15 x amplitude de la fenêtre ET hauteur >= 0,50 x (z_max - plancher)"), h = if (!is.null(Bp)) 8.2 else 4.7)

  # Etape 3 : SOS1 au seuil 15% et triangle de printemps
  p3 <- ggplot2::ggplot() +
    curve_layer(P) +
    ggplot2::geom_hline(yintercept = m$base, color = C_BASE, linetype = "dashed", linewidth = 0.45) +
    ggplot2::geom_hline(yintercept = m$seuil_SOS1, color = C_SOS, linetype = "dotted", linewidth = 0.5)
  if (is.finite(m$SOS1) &&
      is.finite(m$VI_POS1)) {
    tri <- data.frame(date = c(m$date_SOS1, m$date_POS1, m$date_POS1), y = c(m$base, m$base, m$VI_POS1))
    p3 <- p3 +
      ggplot2::geom_polygon(data = tri, ggplot2::aes(date, y), fill = C_POS, alpha = 0.20)
  }
  p3 <- vseg(p3, m$date_SOS1, C_SOS, "SOS1", P$ylo)
  p3 <- vseg(p3, m$date_POS1, C_POS, "POS1", P$ylo, lty = "dotted")
  p3 <- p3 + ggplot2::annotate(
    "label",
    linewidth = 0,
    fill = "white",
    alpha = 0.85,
    x = P$j1,
    y = m$seuil_SOS1,
    hjust = 0,
    vjust = -0.4,
    size = 2.8,
    color = C_SOS,
    family = FONT,
    label = sprintf("seuil = base + 0,15 x PB1 = %s", f3(m$seuil_SOS1))) +
    cadre(P) +
    ggplot2::labs(title = "(a) SOS1 au franchissement du seuil 15 %, aire de printemps", y = indice) + th()
  saver(p3, 3L, "Étape 3 : Départ du cycle 1 et intégrale de printemps", paste0("seuil_SOS1 = base + 0,15 x PB1\n", "SOS1 (début de saison) = dernier franchissement montant de z >= seuil avant POS1 (interpolé)\n", "intégrale de printemps = (POS1 - SOS1) x PB1 / 2 = ", f3(m$CB1), " EVI2 \u00d7 jour"))

  # Etape 4 : EOS1 et LOS1, courbe (a) et sa dérivée (b)
  w0 <- m$date_POS1
  w1 <- m$date_POS1 + 60
  # (a) et (b) tracent la même série de détection (serie$sm)
  # pas la re-spline cosmétique pour que la dérivée de (b) soit exactement celle de la courbe de (a)
  smdet <- serie$sm[serie$sm$date >= (P$j1 - 15) & serie$sm$date <= (P$j2 + 15), c("date", "z")]
  smdet <- smdet[order(smdet$date), , drop = FALSE]
  p4a <- ggplot2::ggplot() +
    ggplot2::annotate("rect", xmin = w0, xmax = w1, ymin = P$ylo, ymax = P$yhi, fill = C_EOS, alpha = 0.07) +
    ggplot2::geom_line(data = smdet, ggplot2::aes(date, z), color = C_W, linewidth = 0.85)
  p4a <- vseg(p4a, m$date_SOS1, C_SOS, "SOS1", P$ylo)
  p4a <- vseg(p4a, m$date_EOS1, C_EOS, "EOS1", P$ylo)
  if (is.finite(m$SOS1) && is.finite(m$EOS1)) {
    ymid <- P$ylo + 0.22 * (P$yhi - P$ylo)
    p4a <- p4a + ggplot2::annotate(
      "segment",
      x = m$date_SOS1,
      xend = m$date_EOS1,
      y = ymid, yend = ymid,
      color = "grey40",
      linewidth = 0.5,
      arrow = grid::arrow(ends = "both", length = grid::unit(0.05, "in"))) +
      ggplot2::annotate(
        "label",
        linewidth = 0,
        fill = "white",
        alpha = 0.85,
        x = m$date_SOS1 + (m$date_EOS1 - m$date_SOS1) / 2,
        y = ymid,
        vjust = -0.5,
        size = 3,
        color = "grey25",
        family = FONT,
        label = sprintf("LOS1 = %s j", f0(m$LOS1)))
  }
  p4a <- p4a + cadre(P) +
    ggplot2::labs(title = "(a) Fenêtre 60 j post-POS, EOS1 et longueur de saison", y = indice) + th()
  dd <- data.frame(date = smdet$date[-1], d = diff(smdet$z)) # dérivée discrète, alignée sur la courbe de (a)
  p4b <- ggplot2::ggplot(dd, ggplot2::aes(date, d)) +
    ggplot2::annotate(
      "rect",
      xmin = w0,
      xmax = w1,
      ymin = min(dd$d, na.rm = TRUE),
      ymax = max(dd$d, na.rm = TRUE),
      fill = C_EOS,
      alpha = 0.07) +
    ggplot2::geom_hline(yintercept = 0, color = "grey70", linewidth = 0.4) +
    ggplot2::geom_line(color = C_W, linewidth = 0.6)
  p4b <- vseg(p4b, m$date_EOS1, C_EOS, "EOS1", min(dd$d, na.rm = TRUE))
  p4b <- p4b +
    cadre(P) +
    ggplot2::labs(title = "(b) Dérivée discrète d(t) = z(t+1) - z(t) : 1er minimum local dans la fenêtre", y = "d(z)") + th()
  saver(p4a / p4b, 4L, "Étape 4 : Fin du cycle 1 et longueur de saison", paste0("d(t) = z(t+1) - z(t)  (dérivée discrète)\n", "EOS1 (fin de saison) = 1er minimum local de d dans [POS1 ; POS1 + 60 j], soit le 1er décrochage\n", "LOS1 (longueur du cycle 1) = EOS1 - SOS1 = ", f0(m$LOS1), " jours"), h = 8.2)

  # Etape 5 : cycle 2, cas détecté et cas rejeté
  p5a <- ggplot2::ggplot() +
    curve_layer(P) +
    ggplot2::geom_hline(yintercept = m$base, color = C_BASE, linetype = "dashed", linewidth = 0.45)
  if (isTRUE(m$pic2)) {
    tri2 <- data.frame(date = c(m$date_SOS2, m$date_POS2, m$date_POS2), y = c(m$base, m$base, m$VI_POS2))
    p5a <- p5a + ggplot2::geom_polygon(data = tri2, ggplot2::aes(date, y), fill = C_EOS, alpha = 0.18)
    p5a <- amp_seg(p5a, m$date_POS2, m$base, m$VI_POS2, C_POS)
    p5a <- p5a + ggplot2::annotate("point", x = m$date_SOS2, y = m$VI_SOS2, color = C_TROU, size = 2.2) +
      ggplot2::annotate(
        "label",
        linewidth = 0,
        fill = "white",
        alpha = 0.85,
        x = m$date_POS2,
        y = (m$base + m$VI_POS2) / 2,
        hjust = -0.1,
        size = 3,
        color = C_POS,
        family = FONT,
        label = sprintf("PB2 = %s", f3(m$PB2)))
  }
  p5a <- vseg(p5a, m$date_EOS1, C_EOS, "EOS1", P$ylo)
  p5a <- vseg(p5a, m$date_SOS2, C_TROU, "SOS2", P$ylo)
  p5a <- vseg(p5a, m$date_POS2, C_POS, "POS2", P$ylo, lty = "dotted")
  p5a <- p5a +
    cadre(P) +
    ggplot2::labs(title = sprintf("(a) %d : 2e pic réel (VI_POS2 > base), aire d'automne", an_focus), y = indice) + th()
  # Cas rejeté : le candidat du 2e pic reste sous la base -> PB2 forcée à 0
  Cn <- prep(an_sansc2)
  if (!is.null(Cn)) {
    p5b <- ggplot2::ggplot() +
      curve_layer(Cn) +
      ggplot2::geom_hline(yintercept = Cn$m$base, color = C_BASE, linetype = "dashed", linewidth = 0.45)
    if (is.finite(Cn$m$VI_POS2) &&
        !is.na(Cn$m$date_POS2)) {
      p5b <- p5b +
        ggplot2::annotate("point", x = Cn$m$date_POS2, y = Cn$m$VI_POS2, color = C_GLOB, size = 2.4) +
        ggplot2::annotate(
          "label",
          linewidth = 0,
          fill = "white",
          alpha = 0.85,
          x = Cn$m$date_POS2,
          y = Cn$m$VI_POS2,
          vjust = 1.6,
          size = 2.8,
          color = C_GLOB,
          family = FONT,
          label = "candidat <= base")
    }
    p5b <- p5b +
      ggplot2::annotate(
        "label",
        linewidth = 0,
        fill = "white",
        alpha = 0.85,
        x = Cn$j1,
        y = Cn$yhi,
        hjust = 0,
        vjust = 1,
        size = 3,
        color = C_EOS,
        family = FONT,
        label = "VI_POS2 <= base  ->  rejeté, PB2 = 0") +
      cadre(Cn) +
      ggplot2::labs(title = sprintf("(b) %d : pas de 2e pic",an_sansc2), y = indice) + th()
    p5 <- p5a / p5b
  } else p5 <- p5a
  saver(p5, 5L, "Étape 5 : Cycle 2 d'automne, durée et intégrale", paste0("POS2 (pic d'automne) = maximum local le plus proéminent après EOS1, à partir de mi-juillet (DOY 196) ; creux = min de z avant POS2\n", "seuil_SOS2 = réf + 0,15 x (VI_POS2 - réf), avec réf = creux ou base hivernale (le plus haut)\n", "PB2 (amplitude d'automne) = VI_POS2 - base, 2e cycle retenu si VI_POS2 > base\n", "durée du cycle 2 = POS2 - SOS2 (jours) ; intégrale d'automne = PB2 x durée / 2 (EVI2 \u00d7 jour)"), h = if (!is.null(Cn)) 8.2 else 4.7)

  # Etape 6 : récapitulatif, courbe annotée (a), tableau des valeurs (b)
  p6 <- ggplot2::ggplot() +
    curve_layer(P) +
    ggplot2::geom_hline(yintercept = m$base, color = C_BASE, linetype = "dashed", linewidth = 0.4)
  if (is.finite(m$SOS1)) {
    tri <- data.frame(date = c(m$date_SOS1, m$date_POS1, m$date_POS1), y = c(m$base, m$base, m$VI_POS1))
    p6 <- p6 + ggplot2::geom_polygon(data = tri, ggplot2::aes(date, y), fill = C_POS, alpha = 0.16)
  }
  if (isTRUE(m$pic2)) {
    tri2 <- data.frame(date = c(m$date_SOS2, m$date_POS2, m$date_POS2), y = c(m$base, m$base, m$VI_POS2))
    p6 <- p6 +
      ggplot2::geom_polygon(data = tri2, ggplot2::aes(date, y), fill = C_EOS, alpha = 0.16)
  }
  p6 <- vseg(p6, m$date_SOS1, C_SOS, "SOS1", P$ylo)
  p6 <- vseg(p6, m$date_POS1, C_POS, "POS1", P$ylo, lty = "dotted")
  p6 <- vseg(p6, m$date_EOS1, C_EOS, "EOS1", P$ylo)
  if (isTRUE(m$pic2)) {
    p6 <- vseg(p6, m$date_SOS2, C_TROU, "SOS2", P$ylo)
    p6 <- vseg(p6, m$date_POS2, C_POS, "POS2", P$ylo, lty = "dotted")
  }
  rl <- c(
    sprintf("SOS1 = jour %s", f0(m$SOS1)),
    sprintf("POS1 = jour %s", f0(m$POS1)),
    sprintf("EOS1 = jour %s", f0(m$EOS1)),
    sprintf("LOS1 = %s jours", f0(m$LOS1)),
    sprintf("PB1 = %s EVI2", f3(m$PB1)),
    sprintf("CB1 = %s EVI2 \u00d7 jour", f3(m$CB1)),
    sprintf("SOS2 = %s", if (isTRUE(m$pic2)) paste("jour", f0(m$SOS2)) else "-"),
    sprintf("POS2 = %s", if (isTRUE(m$pic2)) paste("jour", f0(m$POS2)) else "-"),
    sprintf("PB2 = %s EVI2", if (isTRUE(m$pic2)) f3(m$PB2) else "-"),
    sprintf("DLOS2 = %s jours", if (isTRUE(m$pic2)) f0(m$DLOS2) else "-"),
    sprintf("CB2 = %s EVI2 \u00d7 jour", if (isTRUE(m$pic2)) f3(m$CB2) else "-"),
    sprintf("CBan = %s EVI2 \u00d7 jour", f3(m$CBan)),
    sprintf("cumul annuel = %s EVI2", f3(m$cumule_annuel)))
  # Une colonne par cycle : printemps à gauche, automne et bilan annuel à droite
  rl <- c("Cycle de printemps", rl[1:6], "Cycle d'automne et année", rl[7:13])
  nLr <- length(rl); halfr <- 7L
  p6 <- p6 + cadre(P) +
    ggplot2::labs(title = "(a) Toutes les m\u00e9triques de l'ann\u00e9e", y = indice) + th()
  p6txt <- ggplot2::ggplot() +
    ggplot2::annotate(
      "text",
      x = 0.00,
      y = 1,
      label = paste(rl[seq_len(halfr)], collapse = "\n"),
      hjust = 0,
      vjust = 1,
      size = 3,
      family = FONT,
      lineheight = 1.3) +
    ggplot2::annotate(
      "text",
      x = 0.52,
      y = 1,
      label = paste(rl[(halfr + 1):nLr], collapse = "\n"),
      hjust = 0,
      vjust = 1,
      size = 3,
      family = FONT,
      lineheight = 1.3) +
    ggplot2::scale_x_continuous(limits = c(0, 1)) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(title = "(b) Valeurs des m\u00e9triques") +
    ggplot2::theme_void(base_size = 10) +
    ggplot2::theme(
      text = ggplot2::element_text(family = FONT),
      plot.title = ggplot2::element_text(face = "bold", size = 10, family = FONT),
      plot.margin = ggplot2::margin(2, 8, 2, 8))
  saver((p6 / p6txt) + patchwork::plot_layout(heights = c(2, 1)), 6L, "\u00c9tape 6 : r\u00e9capitulatif des m\u00e9triques annuelles", "production annuelle = aire de printemps + aire d'automne ; indice cumul\u00e9 = PB1 + PB2", h = 6)

  invisible(dir_fig)
}

# Pour chaque capteur et chaque site, charge la série lissée, calcule les métriques année par année, et écrit les CSV et les figures
if (isTRUE(RUN_FIG_EVOLUTION)) {
  for (gc in GEOM_CAPTEURS) {
    for (sid in SITES_ID) {
      serie_geom <- charger_serie_lissee(
          site = sid,
          indice = gc$indice,
          dir_in = gc$dir_in,
          file_pat = gc$file_pat,
          an_min = min(gc$annees),
          an_max = max(gc$annees))
      if (is.null(serie_geom)) next
      # Une ligne de métrique par année
      # les années trop courtes sont écartées
      lignes <- lapply(gc$annees, function(an) {
        j1 <- as.Date(sprintf("%d-01-01", an));
        j2 <- as.Date(sprintf("%d-12-31", an))
        dz <- serie_geom$sm[serie_geom$sm$date >= j1 & serie_geom$sm$date <= j2, , drop = FALSE]
        if (nrow(dz) < 5L)
          return(NULL)
        m <- detection_geometrique(dz, mois_base = mois_base_site(sid))
        data.frame(
          annee = m$annee,
          base = m$base,
          seuil_SOS1 = m$seuil_SOS1,
          SOS1 = m$SOS1,
          date_SOS1 = as.character(m$date_SOS1),
          POS1 = m$POS1,
          date_POS1 = as.character(m$date_POS1),
          VI_POS1 = m$VI_POS1,
          PB1 = m$PB1,
          CB1 = m$CB1,
          EOS1 = m$EOS1,
          date_EOS1 = as.character(m$date_EOS1),
          LOS1 = m$LOS1,
          SOS2 = m$SOS2,
          date_SOS2 = as.character(m$date_SOS2),
          VI_SOS2 = m$VI_SOS2,
          POS2 = m$POS2,
          date_POS2 = as.character(m$date_POS2),
          VI_POS2 = m$VI_POS2,
          PB2 = m$PB2,
          DLOS2 = m$DLOS2,
          CB2 = m$CB2,
          pic2 = m$pic2,
          CBan = m$CBan,
          cumule_annuel = m$cumule_annuel,
          stringsAsFactors = FALSE)
      })
      tab <- do.call(rbind, lignes)

      # VI au pic du produit phénologique, lu sur la même spline au lieu de relisser
      # Evaluation de l'EVI2 lissé au jour de pic donné par le produit phénologie, pour les deux cycles
      # MCD43A4 se compare à MCD12Q2
      # VNP43IA4 se compare à VNP22Q2
      if (!is.null(tab) &&
          nrow(tab) > 0L) {
        col_tk <- gc$turnkey # "MCD12Q2" (MODIS) ou "VNP22Q2" (VIIRS)
        tab[[paste0("VI_pic_", col_tk)]] <- NA_real_ # cycle 1
        tab[[paste0("VI_pic_", col_tk, "_c2")]] <- NA_real_ # cycle 2
        # Pour un cycle donné : va chercher la date de pic du produit phéno et lit z à cette date
        vi_pic_turnkey <- function(tk, col_pic, cyc) {
          if (is.null(tk) || !all(c("year", "cycle", col_pic) %in% names(tk)))
            return(rep(NA_real_, nrow(tab)))
          pk <- tk[tk$cycle == cyc & is.finite(tk[[col_pic]]), c("year", col_pic), drop = FALSE]
          if (nrow(pk) == 0L)
            return(rep(NA_real_, nrow(tab)))
          # dates en jours depuis 1970, parfois en demi-jour (médiane de pixels) : arrondi au jour inférieur pour retrouver la date dans la spline
          d_peak <- as.Date(floor(pk[[col_pic]]), origin = "1970-01-01")
          iz <- match(d_peak, serie_geom$sm$date) # jour exact dans la spline journalière
          vi <- ifelse(is.na(iz), NA_real_, serie_geom$sm$z[iz])
          vi[match(tab$annee, pk$year)] # réaligne sur les années de tab
        }
        if (identical(gc$indice, "EVI2") &&
            identical(col_tk, "MCD12Q2")) {
          tk_mcd <- lire_turnkey(
              sid,
              DIR_IN_MCD12Q2,
              "MCD12Q2_%s_annual_2001_2024") # à adapter : motif du fichier annuel de comparaison
          tab$VI_pic_MCD12Q2 <- vi_pic_turnkey(tk_mcd, "Peak", 1L)
          tab$VI_pic_MCD12Q2_c2 <- vi_pic_turnkey(tk_mcd, "Peak", 2L)
        }
        if (identical(gc$indice, "EVI2") && identical(col_tk, "VNP22Q2")) {
          tk_vnp <- lire_turnkey(sid, DIR_IN_VNP22Q2, "VNP22Q2_%s_annual_2013_2024")
          tab$VI_pic_VNP22Q2 <- vi_pic_turnkey(tk_vnp, "Onset_Greenness_Maximum", 1L)
          tab$VI_pic_VNP22Q2_c2 <- vi_pic_turnkey(tk_vnp, "Onset_Greenness_Maximum", 2L)
        }
      }
      # CSV consommé par la comparaison et par les rasters
      if (!is.null(tab) && nrow(tab) > 0L) {
        f_csv <- file.path(DIR_SORTIE, sprintf("saisons_geom_%s_%s_%s.csv", gc$label, gc$indice, sid))
        readr::write_csv(tab, f_csv, na = "")
      }
      # Une figure 6 panneaux par années (années en échec sautées sans arrêt de la boucle)
      for (an in gc$annees) {
        figure_saisons_geom(site = sid, indice = gc$indice, annee_focus = an, serie = serie_geom, capteur = gc$label)
        }
    }
  }
}

# Séquence étape par étape : MCD43A4 EVI2 sur La Fage
if (isTRUE(RUN_FIG_ETAPES)) {
  gcE <- GEOM_CAPTEURS[["MCD43A4"]]
  serieE <- charger_serie_lissee(
      site = "LAFAGE",
      indice = gcE$indice,
      dir_in = gcE$dir_in,
      file_pat = gcE$file_pat,
      an_min = min(gcE$annees),
      an_max = max(gcE$annees))
  if (!is.null(serieE)) {
    figure_etapes_geom(site = "LAFAGE", indice = gcE$indice, serie = serieE, capteur = gcE$label)
  }
}

# Configuration comparaison + rasters
DIR_CMP <- file.path(DIR_FICHIERS, "01_phenologie") # sorties de comparaison, distinctes de saisons_geom
DIR_OUT_STATS <- file.path(DIR_CMP, "stats")
DIR_OUT_RASTERS <- file.path(DIR_CMP, "rasters")
DIR_OUT_RASTERS_PNG <- file.path(DIR_CMP, "rasters", "png")
DIR_OUT_FIG <- file.path(DIR_CMP, "figures_comp")
DIR_IN_MCD12Q2_RASTERS <- file.path(DIR_FICHIERS, "00_GEE", "CAMIN_rasters_MCD12Q2") # raster MCD12Q2
invisible(lapply(c(
  DIR_CMP,
  DIR_OUT_STATS,
  DIR_OUT_RASTERS,
  DIR_OUT_RASTERS_PNG,
  DIR_OUT_FIG),
  dir.create,
  recursive = TRUE,
  showWarnings = FALSE))

N_BOOT_BCA <- 2000L # Rééchantillons bootstrap BCa (IC des biais)
GRAINE_BOOT <- 2026L # graine du bootstrap : sans elle, les IC changent à chaque exécution
METRICS_COMPARE <- c("SOS", "POS", "EOS", "LOS", "VI_POS") # Métriques comparées

RUN_RASTERS <- TRUE
RASTER_MODE_DEBUG <- FALSE # TRUE : ne traite que RASTER_N_PIXELS_DEBUG pixels
RASTER_N_PIXELS_DEBUG <- 500L

# Configuration raster par capteur : dossier + pattern de fichier et première année complète
# Même détection que pour les séries de site
PATTERNS_RASTERS <- lapply(GEOM_CAPTEURS, function(g) list(dir = g$raster_dir, pat = g$raster_pat))
ANNEE_MIN_PRODUIT <- lapply(GEOM_CAPTEURS, function(g) g$annee_min)
# Phénométriques cartographiées :
PHENOMETRIQUES_RASTER <- c("SOS1", "EOS1", "LOS1", "POS1", "PB1", "GD_SLOPE")
PHENOMETRIQUES_RASTER_C2 <- c("SOS2", "POS2", "PB2", "DLOS2", "CB2")

DIR_VECT <- file.path(DIR_FICHIERS, "vect") # à adapter : dossier des .shp/.gpkg de site

# Helpers communs : BCa, stats de comparaison, doy_epoch :
# Convertit une date (ou un jour-depuis-origine) en jour de l'année
doy_epoch <- function(x, origin) lubridate::yday(as.Date(x, origin = origin))

# IC 95 % de la médiane pour bootstrap BCa (Efron, 1987)
  # Renvoie NA si moins de 5 valeurs, ou si boot / boot.ci échoue
ic95_bca_mediane <- function(x, n_boot = N_BOOT_BCA) {
  x <- x[!is.na(x)]
  if (length(x) < 5) return(c(NA_real_, NA_real_))
  set.seed(GRAINE_BOOT)
  bo <- boot::boot(x, statistic = function(d, i) median(d[i]), R = n_boot)
  if (is.null(bo)) return(c(NA_real_, NA_real_))
  ci <- boot::boot.ci(bo, type = "bca", conf = 0.95)
  if (is.null(ci) || is.null(ci$bca))
    return(c(NA_real_, NA_real_))
  ci$bca[1, c(4, 5)] # bornes basse et haute de l'IC BCa
}

# Compare deux sources sur un site :
  # joint sur (year, site_id, cycle)
  # pour chaque métrique :
    # biais médian a - b
    # IC BCa
    # IQR
    # MAE
    # RMSE
    # r
stats_comparaison <- function(
    df_a,
    df_b,
    label_a,
    label_b,
    sid,
    annees_chevauchement = NULL) {
  by_cols <- intersect(c("year", "site_id", "cycle"), intersect(names(df_a), names(df_b)))
  if (length(by_cols) == 0)
    return(tibble::tibble())

  df_join <- dplyr::inner_join(
    df_a |> dplyr::filter(site_id == sid),
    df_b |> dplyr::filter(site_id == sid),
    by = by_cols,
    suffix = c("_a", "_b"))
  if (!is.null(annees_chevauchement)) {
    df_join <- df_join |> dplyr::filter(year %in% annees_chevauchement) # restreint aux années communes imposées
  }
  if (nrow(df_join) == 0) return(tibble::tibble())

  rows <- list()
  for (m in METRICS_COMPARE) {
    col_a <- paste0(m, "_a")
    col_b <- paste0(m, "_b")
    if (!col_a %in% names(df_join) || !col_b %in% names(df_join)) next

    delta <- df_join[[col_a]] - df_join[[col_b]]
    delta <- delta[!is.na(delta)]
    n <- length(delta)
    if (n < 3) next # trop peu de paires pour une stat

    ic <- ic95_bca_mediane(delta)
    r <- if (n >= 5) suppressWarnings(cor(df_join[[col_a]], df_join[[col_b]], method = "pearson", use = "complete.obs"))
    else NA_real_

    rows[[length(rows) + 1L]] <- tibble::tibble(
      site_id = sid,
      source_label_a = label_a,
      source_label_b = label_b,
      metric = m,
      n = n,
      biais_median = median(delta, na.rm = TRUE),
      iqr = IQR(delta, na.rm = TRUE),
      ci95_low = ic[1],
      ci95_high = ic[2],
      MAE = mean(abs(delta), na.rm = TRUE),
      RMSE = sqrt(mean(delta^2, na.rm = TRUE)),
      r_pearson = r)
  }
  dplyr::bind_rows(rows)
}

# Extrait un cycle donné pour un site
apparier_cycle <- function(df, sid, cycle = 1L) {
  df |> dplyr::filter(site_id == sid, cycle == !!cycle)
}

# Reclassement des cycles par saison
SEUIL_SAISON_DOY <- 200L # POS < 200 = printemps, >= 200 = automne (creux de secheresse estivale ~mi-juillet)
reclasser_saison <- function(df) {
  if (is.null(df) || !nrow(df)) return(df)
  df |>
    dplyr::group_by(site_id, year) |>
    dplyr::arrange(POS, .by_group = TRUE) |>
    dplyr::mutate(
      .saison = ifelse(is.finite(POS) & POS >= SEUIL_SAISON_DOY, 2L, 1L),
      cycle = if (dplyr::n() == dplyr::n_distinct(.saison)) as.integer(.saison)
      else pmin(dplyr::row_number(), 2L)
    ) |>
    dplyr::ungroup() |>
    dplyr::select(-.saison)
}

# Figures : Theil-Sen, Mann-Kendall, format des dates, série comparée
COL_REC <- "#0072B2" # MCD43A4
COL_TK <- "#D55E00" # MCD12Q2
FIG_W <- 9
FIG_H <- 5.6
FIG_DPI <- 200
MOIS_BRK <- c(1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335) # 1er jour de chaque mois, année non bissextile
MOIS_LAB <- c("Janv.", "Févr.", "Mars", "Avr.", "Mai", "Juin", "Juil.", "Août", "Sept.", "Oct.", "Nov.", "Déc.")
MET_LAB <- c(SOS = "SOS", POS = "POS", EOS = "EOS", LOS = "LOS", VI_POS = "VI au pic")

FONT <- if (requireNamespace("systemfonts", quietly = TRUE) && "Arial" %in% systemfonts::system_fonts()$family) "Arial" else "sans"

LIB_SITE <- c(LAFAGE = "La Fage", MERLE = "Le Merle")
ALT_SITE <- c(LAFAGE = 790, MERLE = 25)

# Libellé de site pour les titres
loc_label <- function(sid) {
  s <- if (!is.na(LIB_SITE[sid])) unname(LIB_SITE[sid])
  else gsub("_", " ", sid)
  if (!is.na(ALT_SITE[sid])) sprintf("%s (%d m)", s, as.integer(ALT_SITE[sid]))
  else s
}

# Pente de Theil-Sen :
  # médiane des pentes de toutes les paires de points
  # Insensible aux valeurs extrêmes, adaptée aux petites séries annuelles
theil_sen <- function(x, y) {
  ok <- is.finite(x) &
    is.finite(y)
  x <- x[ok]
  y <- y[ok]
  n <- length(x)
  if (n < 3)
    return(list(slope = NA_real_, intercept = NA_real_, n = n))
  sl <- numeric(0)
  for (i in 1:(n - 1))
    for (j in (i + 1):n)
      if (x[j] != x[i]) sl <- c(sl, (y[j] - y[i]) / (x[j] - x[i]))
  s <- stats::median(sl, na.rm = TRUE)
  list(slope = s, intercept = stats::median(y - s * x, na.rm = TRUE), n = n)
}

# Test de tendance de Mann-Kendall :
  # tau et p-value, sur la série triée par année
mk_stats <- function(x, y) {
  ok <- is.finite(x) &
    is.finite(y)
  o <- order(x[ok])
  yy <- y[ok][o]
  if (length(yy) < 3)
    return(list(tau = NA_real_, p = NA_real_))
  mk <- Kendall::MannKendall(yy)
  list(tau = as.numeric(mk$tau), p = as.numeric(mk$sl))
}

# DOY (1 = 1er janvier) -> date formatée, dans l'année donnée
fmt_date <- function(doy, year) format(as.Date(round(doy) - 1, origin = paste0(year, "-01-01")), "%d/%m/%Y")
fmt_md <- function(doy, year) format(as.Date(round(doy) - 1, origin = paste0(year, "-01-01")), "%d/%m")

# Ligne d'annotation : pente Theil-Sen (+ unité), tau et p de Mann-Kendall
ann_txt <- function(tsa, mk, unit) {
  if (!is.finite(tsa$slope))
    return(sprintf("n=%d : pente non estimable", tsa$n))
  virg <- function(x, n) formatC(x, format = "f", digits = n, decimal.mark = ",", flag = if (n == 2 && x > 0) "+" else "")
  p_txt <- if (mk$p < 0.001) "p < 0,001" else paste("p =", formatC(mk$p, format = "f", digits = 3, decimal.mark = ","))
  sprintf("pente de Theil-Sen %s %s, tau de Kendall %s, %s", virg(tsa$slope, 2), unit, virg(mk$tau, 2), p_txt)
}

# Tendance d'une série :
  # segment à tracer et texte d'annotation
  # yplot = échelle d'affichage (parfois inversée ou décalée), value = échelle réelle
  # le segment se trace sur yplot, la pente annoncée est calculée sur value
stat_serie <- function(d, unit) {
  tsl <- theil_sen(d$year, d$yplot)
  tsa <- theil_sen(d$year, d$value)
  mk <- mk_stats(d$year, d$value)
  seg <- if (is.finite(tsl$slope)) data.frame(
    x1 = min(d$year),
    x2 = max(d$year),
    y1 = tsl$intercept +
      tsl$slope * min(d$year),
    y2 = tsl$intercept +
      tsl$slope * max(d$year))
  else NULL
  list(seg = seg, txt = ann_txt(tsa, mk, unit))
}

# Stats de tendance en légende
cap_stat <- function(s_rec, s_tk) sprintf("Produit recalculé : %s\nProduit prêt à l'emploi : %s", s_rec, s_tk)
THEME_CAP <- function() ggplot2::theme(plot.caption = ggplot2::element_text(hjust = 0, size = 8, color = "grey20", family = FONT))

# Une figure par métrique, MCD43A4 contre MCD12Q2
  # Trois mises en forme : LOS, VI_POS, SOS/POS/EOS
  # Chaque série porte sa tendance Theil-Sen et son test Mann-Kendall
figure_serie_comparee <- function(
    rec,
    tk,
    met,
    lab_rec,
    lab_tk,
    tk_name,
    dir_out,
    sid = NA_character_,
    cycle = 1L,
    rec2 = NULL,
    tk2 = NULL) {
  if (met == "LOS") {
    # Cycle 1
    wr <- dplyr::filter(dplyr::transmute(
      rec,
      year,
      y1 = SOS,
      y2 = EOS,
      los = LOS,
      serie = "recalc"),
      is.finite(y1),
      is.finite(y2))
    wt <- dplyr::filter(dplyr::transmute(
      tk,
      year,
      y1 = SOS,
      y2 = EOS,
      los = LOS,
      serie = "turnkey"),
      is.finite(y1),
      is.finite(y2))
    if (nrow(wr) + nrow(wt) == 0)
      return(NULL)
    wr$x <- wr$year - 0.16
    wt$x <- wt$year + 0.16
    wseg <- dplyr::bind_rows(wr, wt)
    wseg$ymid <- (wseg$y1 + wseg$y2) / 2
    wseg$lab <- sprintf("%d j", round(wseg$los))
    # cycle 2
    mk_c2 <- function(d, ser, dx) {
      if (is.null(d))
        return(NULL)
      z <- dplyr::transmute(d, y1 = SOS, dur = ifelse(is.finite(LOS), LOS, POS - SOS), serie = ser, x = year + dx)
      dplyr::filter(z, is.finite(y1), is.finite(dur), dur > 0)
    }
    wseg2 <- dplyr::bind_rows(mk_c2(rec2, "recalc", -0.16), mk_c2(tk2, "turnkey", 0.16))
    if (nrow(wseg2)) {
      wseg2$y2 <- wseg2$y1 +
        wseg2$dur
      wseg2$ymid <- (wseg2$y1 + wseg2$y2) / 2
      wseg2$lab <- sprintf("%d j", round(wseg2$dur)) }
    # Tendance du LOS, une par série
    sr <- if (nrow(wr) >= 2) stat_serie(transform(wr, value = los, yplot = los), "j/an")
    else list(seg = NULL, txt = sprintf("n=%d : pente non estimable", nrow(wr)))
    st <- if (nrow(wt) >= 2) stat_serie(transform(wt, value = los, yplot = los), "j/an")
    else list(seg = NULL, txt = sprintf("n=%d : pente non estimable", nrow(wt)))
    yr_all <- sort(unique(wseg$year))
    w_los <- min(16, max(FIG_W, 0.55 * length(yr_all)))
    g <- ggplot2::ggplot(wseg, ggplot2::aes(x = x, color = serie)) +
      ggplot2::geom_segment(ggplot2::aes(xend = x, y = y1, yend = y2), linewidth = 1.7, lineend = "round")
    if (nrow(wseg2)) g <- g +
      ggplot2::geom_segment(
        data = wseg2,
        ggplot2::aes(x = x, xend = x, y = y1, yend = y2, color = serie),
        linewidth = 0.9,
        alpha = 0.55,
        lineend = "round",
        inherit.aes = FALSE) +
      ggrepel::geom_text_repel(
        data = wseg2,
        ggplot2::aes(x = x, y = ymid, label = lab, color = serie),
        size = 1.9,
        show.legend = FALSE,
        max.overlaps = Inf,
        min.segment.length = Inf,
        seed = 1,
        family = FONT,
        box.padding = 0.25,
        point.padding = 0.35,
        force = 1,
        force_pull = 1,
        inherit.aes = FALSE)
    g <- g +
      ggrepel::geom_text_repel(
        ggplot2::aes(x = x, y = ymid, label = lab),
        size = 2.0,
        show.legend = FALSE,
        max.overlaps = Inf,
        min.segment.length = Inf,
        seed = 1,
        family = FONT,
        box.padding = 0.3,
        point.padding = 0.4,
        force = 1, force_pull = 1) +
      ggplot2::scale_color_manual(
        values = c(recalc = COL_REC, turnkey = COL_TK),
        labels = c(recalc = lab_rec, turnkey = lab_tk)) +
      ggplot2::scale_x_continuous(breaks = yr_all) +
      ggplot2::scale_y_continuous(
        name = "Fenêtre de saison (mois)",
        breaks = MOIS_BRK,
        labels = MOIS_LAB,
        expand = ggplot2::expansion(mult = c(0.02, 0.08))) +
      ggplot2::labs(
        title = sprintf("%s, %s (cycles 1 et 2)", MET_LAB[[met]], loc_label(sid)),
        subtitle = "Barres épaisses : LOS1.\nBarres fines : LOS2, quand il est détecté.\nUnité : durée en jours (un LOS2 qui dépasse décembre se prolonge l'hiver suivant).",
        x = "Année",
        color = NULL) +
      ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(linewidth = 1.7))) +
      theme_pheno(10, FONT) +
      ggplot2::theme(
        legend.position = "bottom",
        legend.box = "horizontal",
        panel.grid.minor = ggplot2::element_blank(),
        panel.grid.major.x = ggplot2::element_line(color = "grey88", linewidth = 0.3),
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
        plot.title = ggplot2::element_text(face = "bold")) +
      ggplot2::labs(caption = cap_stat(sr$txt, st$txt)) +
      THEME_CAP()
    f_out <- file.path(dir_out, sprintf("comp_geom-%s_%s%s.png", tk_name, met, if (cycle == 2L) "_c2" else ""))
    ggplot2::ggsave(f_out, g, width = w_los, height = FIG_H, dpi = FIG_DPI)
    return(f_out)
  }

# VI_POS : EVI2 au pic lue sur la spline MCD43A4
  if (met == "VI_POS") {
    dr <- dplyr::filter(dplyr::transmute(rec, year, value = VI_POS, pos = POS, serie = "recalc"), is.finite(value))
    dt <- dplyr::filter(dplyr::transmute(tk, year, value = VI_POS, pos = POS, serie = "turnkey"), is.finite(value))
    if (nrow(dr) + nrow(dt) == 0)
      return(NULL)
    dr$yplot <- dr$value
    dt$yplot <- dt$value
    if (nrow(dr)) dr$lab <- mapply(function(v, p, y) sprintf("%.2f (%s)", v, fmt_md(p, y)), dr$value, dr$pos, dr$year)
    if (nrow(dt)) dt$lab <- mapply(function(v, p, y) sprintf("%.2f (%s)", v, fmt_md(p, y)), dt$value, dt$pos, dt$year)
    df <- dplyr::bind_rows(dr, dt)
    sr <- if (nrow(dr) >= 2) stat_serie(dr, "/an")
    else list(seg = NULL, txt = sprintf("n=%d : pente non estimable", nrow(dr)))
    st <- if (nrow(dt) >= 2) stat_serie(dt, "/an")
    else list(seg = NULL, txt = sprintf("n=%d : pente non estimable", nrow(dt)))
    seg_df <- dplyr::bind_rows(if (!is.null(sr$seg)) dplyr::mutate(sr$seg, serie = "recalc"), if (!is.null(st$seg)) dplyr::mutate(st$seg, serie = "turnkey"))
    g <- ggplot2::ggplot(df, ggplot2::aes(year, yplot, color = serie)) +
      ggplot2::geom_point(size = 2.6) +
      ggrepel::geom_text_repel(
        ggplot2::aes(label = lab),
        size = 2.0,
        show.legend = FALSE,
        max.overlaps = Inf,
        min.segment.length = Inf,
        seed = 1,
        family = FONT,
        box.padding = 0.3,
        point.padding = 0.4,
        force = 1,
        force_pull = 1) +
      ggplot2::scale_color_manual(
        values = c(recalc = COL_REC, turnkey = COL_TK),
        labels = c(recalc = lab_rec, turnkey = lab_tk)) +
      ggplot2::scale_x_continuous(breaks = sort(unique(df$year))) +
      ggplot2::scale_y_continuous(name = "VI au pic (EVI2)") +
      ggplot2::labs(
        title = sprintf("%s, %s%s", MET_LAB[[met]], loc_label(sid), if (cycle == 2L) " (cycle 2)" else " (cycle 1)"),
        subtitle = sprintf("Valeur de l'EVI2 au POS.\nPour %s, elle est lue sur l'EVI2 lissé %s au jour du pic (arrondi au jour inférieur).", tk_name, if (identical(tk_name, "VNP22Q2")) "VNP43IA4" else "MCD43A4"),
        x = "Année",
        color = NULL) +
      theme_pheno(10, FONT) +
      ggplot2::theme(
        legend.position = "bottom",
        legend.box = "horizontal",
        panel.grid.minor = ggplot2::element_blank(),
        panel.grid.major.x = ggplot2::element_line(color = "grey88", linewidth = 0.3),
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
        plot.title = ggplot2::element_text(face = "bold"))
    if (nrow(seg_df)) g <- g +
      ggplot2::geom_segment(
        data = seg_df,
        ggplot2::aes(x = x1, xend = x2, y = y1, yend = y2, color = serie, linetype = "tendance (Theil-Sen)"),
        linewidth = 0.7,
        inherit.aes = FALSE) +
      ggplot2::scale_linetype_manual(name = NULL, values = c("tendance (Theil-Sen)" = "dashed")) +
      ggplot2::guides(
        color = ggplot2::guide_legend(order = 1, override.aes = list(linetype = 0, shape = 16, size = 2.6)),
        linetype = ggplot2::guide_legend(order = 2, override.aes = list(color = "grey30")))
    g <- g +
      ggplot2::labs(caption = cap_stat(sr$txt, st$txt)) +
      THEME_CAP()
    f_out <- file.path(dir_out, sprintf("comp_geom-%s_%s%s.png", tk_name, met, if (cycle == 2L) "_c2" else ""))
    ggplot2::ggsave(f_out, g, width = FIG_W, height = FIG_H, dpi = FIG_DPI)
    return(f_out)
  }

  # SOS / POS / EOS : un point par année (DOY) + droite Theil-Sen
  dr <- dplyr::filter(dplyr::transmute(rec, year, value = .data[[met]], serie = "recalc"), is.finite(value))
  dt <- dplyr::filter(dplyr::transmute(tk, year, value = .data[[met]], serie = "turnkey"), is.finite(value))
  if (nrow(dr) + nrow(dt) == 0)
    return(NULL)
  dr$yplot <- dr$value
  dt$yplot <- dt$value
  if (nrow(dr)) dr$lab <- mapply(fmt_date, dr$value, dr$year)
  if (nrow(dt)) dt$lab <- mapply(fmt_date, dt$value, dt$year)
  df <- dplyr::bind_rows(dr, dt)
  sr <- if (nrow(dr) >= 2) stat_serie(dr, "j/an")
  else list(seg = NULL, txt = sprintf("n=%d : pente non estimable", nrow(dr)))
  st <- if (nrow(dt) >= 2) stat_serie(dt, "j/an")
  else list(seg = NULL, txt = sprintf("n=%d : pente non estimable", nrow(dt)))
  seg_df <- dplyr::bind_rows(
    if (!is.null(sr$seg)) dplyr::mutate(sr$seg, serie = "recalc"),
    if (!is.null(st$seg)) dplyr::mutate(st$seg, serie = "turnkey"))
  g <- ggplot2::ggplot(df, ggplot2::aes(year, yplot, color = serie)) +
    ggplot2::geom_point(size = 2.6) +
    ggrepel::geom_text_repel(
      ggplot2::aes(label = lab),
      size = 2.0,
      show.legend = FALSE,
      max.overlaps = Inf,
      min.segment.length = Inf,
      seed = 1,
      family = FONT,
      box.padding = 0.3,
      point.padding = 0.4,
      force = 1,
      force_pull = 1) +
    ggplot2::scale_color_manual(values = c(recalc = COL_REC, turnkey = COL_TK), labels = c(recalc = lab_rec, turnkey = lab_tk)) +
    ggplot2::scale_x_continuous(breaks = sort(unique(df$year))) +
    ggplot2::labs(title = sprintf(
      "%s, %s%s",
      MET_LAB[[met]],
      loc_label(sid),
      if (cycle == 2L) " (cycle 2)"
      else " (cycle 1)"),
      x = "Année",
      color = NULL) +
    theme_pheno(10, FONT) +
    ggplot2::theme(
      legend.position = "bottom",
      legend.box = "horizontal",
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_line(color = "grey88", linewidth = 0.3),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      plot.title = ggplot2::element_text(face = "bold"))
  if (nrow(seg_df)) {
    g <- g +
      ggplot2::geom_segment(
        data = seg_df,
        ggplot2::aes(x = x1, xend = x2, y = y1, yend = y2, color = serie, linetype = "tendance (Theil-Sen)"),
        linewidth = 0.7,
        inherit.aes = FALSE) +
      ggplot2::scale_linetype_manual(name = NULL, values = c("tendance (Theil-Sen)" = "dashed")) +
      ggplot2::guides(
        color = ggplot2::guide_legend(order = 1, override.aes = list(linetype = 0, shape = 16, size = 2.6)),
        linetype = ggplot2::guide_legend(order = 2, override.aes = list(color = "grey30")))
  } else {
    g <- g +
      ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(shape = 16, size = 2.6)))
  }
  g <- g +
    ggplot2::scale_y_continuous(name = MET_LAB[[met]], breaks = MOIS_BRK, labels = MOIS_LAB) +
    ggplot2::labs(caption = cap_stat(sr$txt, st$txt)) +
    THEME_CAP()
  f_out <- file.path(dir_out, sprintf("comp_geom-%s_%s%s.png", tk_name, met, if (cycle == 2L) "_c2" else ""))
  ggplot2::ggsave(f_out, g, width = FIG_W, height = FIG_H, dpi = FIG_DPI)
  f_out
}

# Raster :
  # Chaîne pixel par pixel
  # Détection des phénométriques sur chaque pixel de l'emprise du site pour produire des cartes

# Construction de l'inventaire des stacks annuels
inventaire_rasters <- function() {
  rows <- list()
  for (cap in names(PATTERNS_RASTERS)) {
    cfg <- PATTERNS_RASTERS[[cap]]
    if (!dir.exists(cfg$dir)) next
    fichiers <- list.files(cfg$dir, pattern = cfg$pat, full.names = TRUE, ignore.case = TRUE, recursive = TRUE)
    if (length(fichiers) == 0L) next
    for (f in fichiers) {
      m <- regmatches(basename(f), regexec(cfg$pat, basename(f)))[[1]]
      if (length(m) < 3L) next
      # Capture le token de site et l'année
      # normalisation du token vers les identifiants
      sid_tok <- m[2]
      sid_c <- if (grepl("merle", sid_tok, ignore.case = TRUE)) "MERLE"
      else if (grepl("fage", sid_tok, ignore.case = TRUE)) "LAFAGE"
      else toupper(sid_tok)
      rows[[length(rows) + 1L]] <- tibble::tibble(capteur = cap, site_id = sid_c, year = as.integer(m[3]), path = f)
    }
  }
  if (length(rows) == 0L)
    return(tibble::tibble(capteur = character(), site_id = character(), year = integer(), path = character()))
  out <- dplyr::bind_rows(rows) |> dplyr::arrange(capteur, site_id, year)
  # Coupe les années antérieures à la première année disponible du produit
  if (exists("ANNEE_MIN_PRODUIT") &&
      nrow(out) > 0L) {
    amin <- vapply(out$capteur, function(cc) ANNEE_MIN_PRODUIT[[cc]] %||% -Inf, numeric(1))
    out <- out[out$year >= amin, , drop = FALSE]
  }
  out
}

# Localise le vecteur et le délimite
trouver_polygone_site <- function(sid, dir_vect = DIR_VECT) {
  if (!dir.exists(dir_vect))
    return(NULL)
  candidats <- c(
    file.path(dir_vect, paste0(sid, ".shp")),
    file.path(dir_vect, paste0(tolower(sid), ".shp")),
    file.path(dir_vect, paste0(sid, ".gpkg")),
    file.path(dir_vect, paste0(tolower(sid), ".gpkg")))
  for (cand in candidats)
    if (file.exists(cand))
      return(cand)
  alls <- list.files(dir_vect, pattern = "\\.(shp|gpkg)$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  hit <- grep(sid, basename(alls), ignore.case = TRUE, value = TRUE)
  if (length(hit) > 0)
    return(file.path(dir_vect, hit[1]))
  NULL
}

# Renvoie les indices des cellules du raster que le polygone du site recouvre
# Polygone d'abord projeté dans le CRS du raster
intersecter_pixels_polygone <- function(r_template, poly_path) {
  if (!requireNamespace("terra", quietly = TRUE) ||
      !requireNamespace("sf", quietly = TRUE)) {
    return(integer())
  }
  poly_sf <- sf::st_read(poly_path, quiet = TRUE)
  if (is.null(poly_sf))
    return(integer())
  poly_terra <- terra::vect(sf::st_transform(poly_sf, terra::crs(r_template)))
  cells <- terra::cells(r_template, poly_terra, touches = TRUE)
  if (is.data.frame(cells) || is.matrix(cells)) cells <- as.integer(cells[, "cell"])
  else cells <- as.integer(cells)
  cells[!is.na(cells)]
}

# Reconstruction de la série temporelle d'un pixel, pour un indice et une année donnée.
extraire_serie_pixel_indice <- function(stack_path, cell, indice, annee) {
  if (!requireNamespace("terra", quietly = TRUE))
    return(NULL)
  r <- terra::rast(stack_path)
  if (is.null(r))
    return(NULL)
  nm <- names(r)
  m <- regmatches(nm, regexec("^(.+)_p(\\d{2})$", nm))
  idx_ok <- vapply(m, length, integer(1)) == 3L
  if (!any(idx_ok))
    return(NULL)
  noms_indice <- vapply(m[idx_ok], `[`, character(1), 2)
  bandes_doy_idx <- which(idx_ok)[noms_indice == "doy"]
  bandes_vi_idx <- which(idx_ok)[noms_indice == indice]
  if (length(bandes_doy_idx) == 0 || length(bandes_vi_idx) == 0)
    return(NULL)
  vals_doy <- as.numeric(terra::values(r[[bandes_doy_idx]])[cell, ])
  vals_vi <- as.numeric(terra::values(r[[bandes_vi_idx]])[cell, ])
  fenetres <- as.integer(vapply(m[idx_ok], `[`, character(1), 3))[noms_indice == "doy"]
  # La 46e fenêtre déborde sur l'année suivante : un DOY de 1 à 8 y désigne janvier de l'année suivante
  vals_doy[fenetres == 46L & vals_doy <= 8] <- vals_doy[fenetres == 46L & vals_doy <= 8] + as.numeric(as.Date(sprintf("%d-12-31", annee)) - as.Date(sprintf("%d-01-01", annee)) + 1)
  dates <- as.Date(sprintf("%d-01-01", annee)) + round(vals_doy) - 1
  ok_idx <- !is.na(dates) & !is.na(vals_vi)
  # En dessous de 5 observations valides, la série annuelle est trop pauvre pour une détection géométrique fiable -> abandon
  if (sum(ok_idx) < 5L)
    return(NULL)
  df <- tibble::tibble(date = dates[ok_idx], year = annee)
  df[[indice]] <- vals_vi[ok_idx]
  df
}

# Concatène les séries de pixel de toutes les années fournies, triées par date, une valeur par date
extraire_serie_pixel_multiannee <- function(paths_capteur, annees_capteur, cell, indice) {
  dfs <- list()
  for (i in seq_along(paths_capteur)) {
    annee <- annees_capteur[i]
    if (is.na(annee)) next
    df_an <- extraire_serie_pixel_indice(paths_capteur[i], cell, indice, annee)
    if (!is.null(df_an)) dfs[[length(dfs) + 1L]] <- df_an
  }
  if (length(dfs) == 0L)
    return(NULL)
  dplyr::bind_rows(dfs) |>
    dplyr::arrange(date) |>
    dplyr::distinct(date, .keep_all = TRUE)
}

# Fabrique un raster rempli de NA, calé sur la géométrie du stack, avec une bande par phénométrique
creer_raster_pheno_vide <- function(stack_source, noms_bandes) {
  if (!requireNamespace("terra", quietly = TRUE))
    return(NULL)
  r <- terra::rast(stack_source)
  if (is.null(r))
    return(NULL)
  templ <- r[[1]]; templ[] <- NA_real_
  out <- terra::rast(replicate(length(noms_bandes), templ, simplify = FALSE))
  names(out) <- noms_bandes
  out
}

# Carte d'une phénométrique
carte_pheno <- function(
    r,
    bande,
    titre,
    sous_titre = NULL,
    nom_legende = "DOY",
    limites = NULL,
    poly = NULL) {
  if (!requireNamespace("terra", quietly = TRUE) || !requireNamespace("tidyterra", quietly = TRUE))
    return(NULL)
  if (!bande %in% names(r))
    return(NULL)
  layer <- r[[bande]]
  if (all(is.na(terra::values(layer))))
    return(NULL)
  g <- ggplot2::ggplot() +
    tidyterra::geom_spatraster(data = layer) +
    ggplot2::scale_fill_viridis_c(name = nom_legende, option = "D", na.value = "transparent", limits = limites)
  if (!is.null(poly) &&
      requireNamespace("sf", quietly = TRUE)) {
    poly2 <- sf::st_transform(poly, terra::crs(layer))
    g <- g + ggplot2::geom_sf(data = poly2, fill = NA, color = "red", linewidth = 0.6)
  }
  if (requireNamespace("ggspatial", quietly = TRUE)) {
    g <- g +
      ggspatial::annotation_scale(location = "bl", width_hint = 0.3, text_cex = 0.6) +
      ggspatial::annotation_north_arrow(
        location = "tr",
        which_north = "true",
        height = grid::unit(0.8, "cm"),
        width = grid::unit(0.8, "cm"),
        style = ggspatial::north_arrow_fancy_orienteering())
  }
  g +
    ggplot2::coord_sf(expand = FALSE) +
    ggplot2::labs(title = titre, subtitle = sous_titre, x = NULL, y = NULL) +
    theme_pheno(9) +
    ggplot2::theme(
      legend.position = "right",
      axis.text = ggplot2::element_text(size = 7),
      panel.grid.minor = ggplot2::element_blank())
}

# Détection et lissage par pixel :
  # z = valeur de la spline pénalisée journalière, découpée par année civile
  # Phénologie d'un pixel, année par année
pheno_pixel_geom <- function(
    df_pix,
    annees,
    indice = "EVI2",
    mois_base = c(1L, 2L)) {
  if (is.null(df_pix) || !indice %in% names(df_pix))
    return(NULL)
  d <- df_pix[!is.na(df_pix$date) & !is.na(df_pix[[indice]]), , drop = FALSE]
  d <- d[order(d$date), , drop = FALSE]
  if (nrow(d) < 20L)
    return(NULL) # <20 observations toutes années confondues -> pixel écarté
  w <- if ("qa" %in% names(d)) normaliser_qa(d$qa)
  else rep(1, nrow(d)) # Poids QA MCD43A4 si présents, sinon poids uniformes
  sm <- lisser_spline_journalier(as.Date(d$date), d[[indice]], w, annees) # même lissage spline que les séries du site
  if (is.null(sm) || nrow(sm) < 10L)
    return(NULL)
  rows <- list()
  for (yr in annees) {
    dz <- sm[sm$year == yr, , drop = FALSE]; dz <- dz[order(dz$date), , drop = FALSE] # tranche annuelle de la spline
    if (nrow(dz) < 5L) next
    res <- detection_geometrique(dz, mois_base = mois_base)
    if (is.null(res) || !is.finite(res$POS1)) next # sans POS1, pas de cycle 1 -> année sautée
    z_eos <- if (is.finite(res$EOS1))
      dz$z[match(res$date_EOS1, dz$date)] # VI lissé au point EOS
    else NA_real_
    gd <- if (is.finite(res$EOS1) && is.finite(z_eos) && (res$EOS1 - res$POS1) != 0)
      (z_eos - res$VI_POS1) / (res$EOS1 - res$POS1) # pente POS -> EOS
    else NA_real_
    rows[[length(rows) + 1L]] <- data.frame(
      year = as.integer(yr),
      SOS1 = res$SOS1,
      EOS1 = res$EOS1,
      LOS1 = res$LOS1,
      POS1 = res$POS1,
      PB1 = res$PB1,
      GD_SLOPE = gd,
      SOS2 = res$SOS2,
      POS2 = res$POS2,
      PB2 = res$PB2,
      DLOS2 = res$DLOS2,
      CB2 = res$CB2)
  }
  if (length(rows) == 0L)
    return(NULL)
  dplyr::bind_rows(rows)
}


# Lecture raster MCD12Q2 + carte de différence
lire_mcd12q2_raster_doy <- function(
    sid,
    map,
    r_ref,
    dir_in = DIR_IN_MCD12Q2_RASTERS) {
  if (!requireNamespace("terra", quietly = TRUE) || !dir.exists(dir_in))
    return(NULL)
  fs_all <- list.files(dir_in, pattern = "^MCD12Q2_.+_\\d{4}\\.tif$", full.names = TRUE, ignore.case = TRUE)
  if (length(fs_all) == 0L)
    return(NULL)
  site_du_fichier <- function(bn) {
    m <- regmatches(bn, regexec("^MCD12Q2_(.+)_(\\d{4})\\.tif$", bn, ignore.case = TRUE))[[1]]
    if (length(m) < 3L)
      return(NA_character_)
    tok <- m[2]
    if (grepl("merle", tok, ignore.case = TRUE)) "MERLE"
    else if (grepl("fage", tok, ignore.case = TRUE)) "LAFAGE"
    else toupper(tok)
  }
  fs <- fs_all[vapply(basename(fs_all), site_du_fichier, character(1)) == sid]
  if (length(fs) == 0L)
    return(NULL)
  to_doy <- function(v) {
    v <- as.numeric(v)
    g <- which(is.finite(v) & v > 366)
    if (length(g)) v[g] <- lubridate::yday(as.Date(v[g], origin = "1970-01-01"))
    v } # jours depuis 1970 -> DOY
  out <- list()
  for (met in names(map)) {
    cle <- map[[met]]
    couches <- list()
    for (f in fs) {
      r <- terra::rast(f)
      if (is.null(r)) next
      ib <- which(names(r) == cle)
      if (length(ib) == 0L) next
      rb <- r[[ib[1]]]
      terra::values(rb) <- to_doy(terra::values(rb))
      couches[[length(couches) + 1L]] <- rb
    }
    if (length(couches) == 0L) next
    st <- terra::rast(couches)
    if (is.null(st)) next # empile les couches annuelles du site
    rmed <- terra::app(
      st,
      fun = function(x)
        if (all(is.na(x))) NA_real_
      else median(x, na.rm = TRUE)) # mediane inter-annuelle, pixel par pixel
    names(rmed) <- met
    out[[met]] <- rmed
  }
  if (length(out) == 0L)
    return(NULL)
  terra::rast(out)
}

# Carte de différence : palette divergente centrée sur 0
carte_diff <- function(r, titre, poly = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("tidyterra", quietly = TRUE))
    return(NULL)
  v <- terra::values(r[[1]])
  v <- v[is.finite(v)]
  if (!length(v))
    return(NULL)
  lim <- max(abs(stats::quantile(v, c(0.02, 0.98), na.rm = TRUE)))
  if (!is.finite(lim) || lim == 0) lim <- max(abs(v))
  g <- ggplot2::ggplot() +
    tidyterra::geom_spatraster(data = r[[1]]) +
    ggplot2::scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      limits = c(-lim, lim),
      oob = scales::squish,
      na.value = "transparent",
      name = "jours") +
    ggplot2::labs(title = titre) +
    theme_pheno(10) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 9))
  if (!is.null(poly) && requireNamespace("sf", quietly = TRUE)) {
    poly2 <- sf::st_transform(poly, terra::crs(r))
    g <- g +
      ggplot2::geom_sf(data = poly2, fill = NA, color = "red", linewidth = 0.6) +
      ggplot2::coord_sf(expand = FALSE)
  }
  if (requireNamespace(
    "ggspatial",
    quietly = TRUE)) {
    g <- g +
      ggspatial::annotation_scale(location = "bl", width_hint = 0.3, text_cex = 0.6) +
      ggspatial::annotation_north_arrow(
        location = "tr",
        which_north = "true",
        height = grid::unit(0.8, "cm"),
        width = grid::unit(0.8, "cm"),
        style = ggspatial::north_arrow_fancy_orienteering())
  }
  g
}

# ============================================================
# PARTIE B : COMPARAISON INTER-PRODUITS & RASTERS
# ============================================================

# 5. Chargement :
# 5.1 MCD12Q2 (chargé une fois, commun à tous les capteurs)
lire_mcd12q2 <- function(sid) {
  f <- file.path(DIR_IN_MCD12Q2, sprintf("MCD12Q2_%s_annual_2001_2024.csv", sid)) # à adapter : motif du fichier annuel de comparaison
  if (!file.exists(f)) return(NULL)
  readr::read_csv(f, show_col_types = FALSE)
}
# Un tableau par site, indexé par site_id
turnkey_mcd12q2 <- setNames(lapply(SITES_ID, lire_mcd12q2), SITES_ID)

# 6. Harmonisation :
# Reformate la sortie de détection au format commun
harmoniser_geom <- function(g, sid, label, indice) {
  src <- sprintf("geom-%s-%s", label, indice)
  c1 <- g |>
    dplyr::filter(!is.na(SOS1), !is.na(POS1)) |>
    dplyr::transmute(
      year = as.integer(annee),
      site_id = sid,
      cycle = 1L,
      source_label = src,
      VI = indice,
      methode = "geometrique",
      seuil = "-",
      methode_extract = "geom",
      SOS = SOS1,
      POS = POS1,
      EOS = EOS1,
      LOS = LOS1,
      VI_POS = VI_POS1)
  c2 <- g |>
    dplyr::filter(pic2 %in% TRUE, !is.na(SOS2), !is.na(POS2)) |>
    dplyr::transmute(
      year = as.integer(annee),
      site_id = sid,
      cycle = 2L,
      source_label = src,
      VI = indice,
      methode = "geometrique",
      seuil = "-",
      methode_extract = "geom",
      SOS = SOS2,
      POS = POS2,
      EOS = NA_real_,
      LOS = NA_real_,
     VI_POS = VI_POS2)
  dplyr::bind_rows(c1, c2)
}

# 6.2 MCD12Q2 (dates = jours depuis 1970-01-01, v6.1)
harmoniser_mcd12q2 <- function() {
  dplyr::bind_rows(lapply(SITES_ID, function(sid) {
    d <- turnkey_mcd12q2[[sid]]
    if (is.null(d)) return(NULL)
    cols_ok <- c("year", "cycle", "Greenup", "Dormancy")
    if (!all(cols_ok %in% names(d))) {
      return(NULL)
    }
    d |>
      dplyr::filter(!is.na(Greenup), !is.na(Dormancy)) |>
      dplyr::transmute(
        year = as.integer(year),
        site_id = sid,
        cycle = as.integer(cycle),
        source_label = "turnkey-MCD12Q2",
        VI = "EVI2",
        methode = "MS_LSP",
        seuil = "15/15",
        methode_extract = "TRS",
        SOS = doy_epoch(Greenup, "1970-01-01"),
        EOS = doy_epoch(Dormancy, "1970-01-01"),
        LOS = Dormancy - Greenup,
        POS = if ("Peak" %in% names(d)) doy_epoch(Peak, "1970-01-01")
        else NA_real_)
  }))
}
mcd_h <- harmoniser_mcd12q2()

# VI au pic MCD12Q2
mcd_h$VI_POS <- NA_real_
sg_vi <- dplyr::bind_rows(lapply(unique(mcd_h$site_id), function(sid) {
  f <- file.path(DIR_SORTIE, sprintf("saisons_geom_MCD43A4_EVI2_%s.csv", sid))
  if (!file.exists(f))
    return(NULL)
  d <- readr::read_csv(f, show_col_types = FALSE)
  if (is.null(d) || !all(c("annee", "VI_pic_MCD12Q2") %in% names(d)))
    return(NULL)
  vi2 <- if ("VI_pic_MCD12Q2_c2" %in% names(d)) as.numeric(d$VI_pic_MCD12Q2_c2)
  else NA_real_
  dplyr::transmute(d, site_id = sid, year = as.integer(annee), vi_pic = as.numeric(VI_pic_MCD12Q2), vi_pic_c2 = vi2)
}))
if (!is.null(sg_vi) && nrow(sg_vi) > 0L) {
  ix <- match(paste(mcd_h$site_id, mcd_h$year), paste(sg_vi$site_id, sg_vi$year))
  mcd_h$VI_POS <- ifelse(mcd_h$cycle == 1L, sg_vi$vi_pic[ix], sg_vi$vi_pic_c2[ix])
}

readr::write_csv(mcd_h, file.path(DIR_OUT_STATS, "harmonise_turnkey_MCD12Q2.csv"), na = "")

# 6.3 VNP22Q2 (VIIRS ; dates = jours depuis 1970-01-01)
lire_vnp22q2 <- function(sid) {
  f <- file.path(DIR_IN_VNP22Q2, sprintf("VNP22Q2_%s_annual_2013_2024.csv", sid))
  if (!file.exists(f))
    return(NULL)
  readr::read_csv(f, show_col_types = FALSE)
}
turnkey_vnp22q2 <- setNames(lapply(SITES_ID, lire_vnp22q2), SITES_ID)

harmoniser_vnp22q2 <- function() {
  dplyr::bind_rows(lapply(SITES_ID, function(sid) {
    d <- turnkey_vnp22q2[[sid]]
    if (is.null(d))
      return(NULL)
    cols_ok <- c("year", "cycle", "Onset_Greenness_Increase", "Onset_Greenness_Minimum") # à adapter aux noms réels du CSV
    if (!all(cols_ok %in% names(d)))
      return(NULL)
    d |>
      dplyr::filter(!is.na(Onset_Greenness_Increase), !is.na(Onset_Greenness_Minimum)) |>
      dplyr::transmute(
        year = as.integer(year),
        site_id = sid,
        cycle = as.integer(cycle),
        source_label = "turnkey-VNP22Q2",
        VI = "EVI2",
        methode = "MS_LSP",
        seuil = "15/15",
        methode_extract = "TRS",
        SOS = doy_epoch(Onset_Greenness_Increase, "1970-01-01"),
        EOS = doy_epoch(Onset_Greenness_Minimum, "1970-01-01"),
        LOS = Onset_Greenness_Minimum - Onset_Greenness_Increase,
        POS = if ("Onset_Greenness_Maximum" %in% names(d)) doy_epoch(Onset_Greenness_Maximum, "1970-01-01")
        else NA_real_)
  }))
}
vnp_h <- harmoniser_vnp22q2()

# VI au pic VNP22Q2 : lu sur la spline VIIRS (saisons_geom_VNP43IA4), colonne VI_pic_VNP22Q2
if (!is.null(vnp_h) && nrow(vnp_h) > 0L) {
  vnp_h$VI_POS <- NA_real_
  sg_vi_v <- dplyr::bind_rows(lapply(unique(vnp_h$site_id), function(sid) {
    f <- file.path(DIR_SORTIE, sprintf("saisons_geom_VNP43IA4_EVI2_%s.csv", sid))
    if (!file.exists(f))
      return(NULL)
    d <- readr::read_csv(f, show_col_types = FALSE)
    if (is.null(d) || !all(c("annee", "VI_pic_VNP22Q2") %in% names(d)))
      return(NULL)
    vi2 <- if ("VI_pic_VNP22Q2_c2" %in% names(d)) as.numeric(d$VI_pic_VNP22Q2_c2) else NA_real_
    dplyr::transmute(d, site_id = sid, year = as.integer(annee), vi_pic = as.numeric(VI_pic_VNP22Q2), vi_pic_c2 = vi2)
  }))
  if (!is.null(sg_vi_v) && nrow(sg_vi_v) > 0L) {
    ixv <- match(paste(vnp_h$site_id, vnp_h$year), paste(sg_vi_v$site_id, sg_vi_v$year))
    vnp_h$VI_POS <- ifelse(vnp_h$cycle == 1L, sg_vi_v$vi_pic[ixv], sg_vi_v$vi_pic_c2[ixv])
  }
  readr::write_csv(vnp_h, file.path(DIR_OUT_STATS, "harmonise_turnkey_VNP22Q2.csv"), na = "")
}

turnkeys_h <- list(MCD12Q2 = mcd_h, VNP22Q2 = vnp_h)

# 7. Comparaison
acc_harm <- list()
acc_app <- list()
acc_cmp <- list()
for (g in GEOM_CAPTEURS) {
  for (site in SITES_ID) {
    tk_h <- reclasser_saison(turnkeys_h[[g$turnkey]])
    if (is.null(tk_h) || nrow(tk_h) == 0) next
    mets_cap <- METRICS_COMPARE
    geom_csv_site <- file.path(DIR_SORTIE, sprintf("saisons_geom_%s_%s_%s.csv", g$label, g$indice, site))
    if (!file.exists(geom_csv_site)) next
    geom_raw <- readr::read_csv(geom_csv_site, show_col_types = FALSE)
    geom_h <- harmoniser_geom(geom_raw, site, g$label, g$indice)
    geom_h <- reclasser_saison(geom_h)
    src <- sprintf("geom-%s-%s", g$label, g$indice)

    appariement <- dplyr::inner_join(
      geom_h |> dplyr::select(year, site_id, cycle, SOS, POS, EOS, LOS, VI_POS),
      tk_h |> dplyr::select(year, site_id, cycle, SOS, POS, EOS, LOS, VI_POS),
      by = c("year", "site_id", "cycle"), suffix = c("_geom", "_tk")
    ) |>
      dplyr::mutate(
        dSOS = SOS_geom - SOS_tk,
        dPOS = POS_geom - POS_tk,
        dEOS = EOS_geom - EOS_tk,
        dLOS = LOS_geom - LOS_tk,
        dVI_POS = VI_POS_geom - VI_POS_tk) |>
      dplyr::arrange(site_id, cycle, year)

    stats_all <- dplyr::bind_rows(lapply(c(1L, 2L), function(cy) {
      a <- apparier_cycle(geom_h, site, cy)
      b <- apparier_cycle(tk_h, site, cy)
      st <- stats_comparaison(a, b, src, sprintf("turnkey-%s", g$turnkey), site)
      if (nrow(st) == 0) return(NULL)
      dplyr::mutate(st, cycle = cy, .after = "site_id")
    }))

    acc_harm[[length(acc_harm) + 1L]] <- dplyr::mutate(geom_h, label = g$label, indice = g$indice)
    acc_app[[length(acc_app) + 1L]] <- dplyr::mutate(appariement, label = g$label, indice = g$indice, turnkey = g$turnkey)
    acc_cmp[[length(acc_cmp) + 1L]] <- dplyr::mutate(stats_all, label = g$label, indice = g$indice, turnkey = g$turnkey)
    if (nrow(stats_all) > 0) {
      for (i in seq_len(nrow(stats_all))) {
        r <- stats_all[i, ]
        cat(sprintf(" c%s %-3s : n=%-2s  biais=%+6.1f  IC95=[%s ; %s]  RMSE=%5.1f\n", r$cycle, r$metric, r$n, r$biais_median, ifelse(is.na(r$ci95_low),"NA", sprintf("%+.1f", r$ci95_low)), ifelse(is.na(r$ci95_high), "NA", sprintf("%+.1f", r$ci95_high)), r$RMSE))
      }
    }

    # 3.4 figures comparatives par capteur et site
    if (requireNamespace("ggrepel", quietly = TRUE) &&
        requireNamespace("Kendall", quietly = TRUE)) {
      dir_fig_cap <- file.path(DIR_OUT_FIG, g$label, site)
      dir.create(dir_fig_cap, recursive = TRUE, showWarnings = FALSE)
      rec_fig <- apparier_cycle(geom_h, site, 1L) |> dplyr::select(year, SOS, POS, EOS, LOS, VI_POS)
      tk_fig <- apparier_cycle(tk_h, site, 1L) |> dplyr::select(year, SOS, POS, EOS, LOS, VI_POS)
      rec_fig2 <- apparier_cycle(geom_h, site, 2L) |> dplyr::select(year, SOS, POS, EOS, LOS, VI_POS)
      tk_fig2 <- apparier_cycle(tk_h, site, 2L) |> dplyr::select(year, SOS, POS, EOS, LOS, VI_POS)
      lab_rec <- sprintf("%s %s (Produit recalculé)", g$label, g$indice)
      lab_tk <- sprintf("%s (produit prêt à l'emploi)", g$turnkey)
      for (met in mets_cap) {
        figure_serie_comparee(
          rec_fig,
          tk_fig,
          met,
          lab_rec,
          lab_tk,
          g$turnkey,
          dir_fig_cap,
          sid = site,
          rec2 = rec_fig2,
          tk2 = tk_fig2)
      }
      for (met in intersect(c("SOS", "POS", "VI_POS"), mets_cap)) { # cycle 2 (automne) : SOS2, POS2, VI au pic c2 vs MCD12Q2 c2
        figure_serie_comparee(rec_fig2, tk_fig2, met, lab_rec, lab_tk, g$turnkey, dir_fig_cap, sid = site, cycle = 2L)
      }
    }
  }
}

# Tables longues : une table par famille (harmonisé, appariement, comparaison) :
if (length(acc_cmp)) {
  h <- dplyr::bind_rows(acc_harm)
  ap <- dplyr::bind_rows(acc_app)
  cp <- dplyr::bind_rows(acc_cmp)
  readr::write_csv(h, file.path(DIR_OUT_STATS, "harmonise_geom_TOUS.csv"), na = "")
  readr::write_csv(ap, file.path(DIR_OUT_STATS, "appariement_geom_TOUS.csv"), na = "")
  readr::write_csv(cp, file.path(DIR_OUT_STATS, "comparaison_geom_TOUS.csv"), na = "")
}

# Comparaisons supplémentaires sur les annees VIIRS, à partir des CSV harmonisés :
  # MCD12Q2 vs VNP22Q2 (produit vs produit) et MCD43A4 vs VNP43IA4 (detection vs detection).
  # La paire VNP43IA4 vs VNP22Q2 est deja faite par la boucle principale.
if (isTRUE(ACTIVER_VNP43IA4) && length(acc_harm)) {
  ANNEES_VIIRS <- intersect(ANNEES_VNP43IA4, ANNEES_VNP22Q2)
  Hg <- dplyr::bind_rows(acc_harm)
  geom_mcd <- reclasser_saison(dplyr::filter(Hg, label == "MCD43A4"))
  geom_vnp <- reclasser_saison(dplyr::filter(Hg, label == "VNP43IA4"))
  tk_mcd <- reclasser_saison(mcd_h)
  tk_vnp <- reclasser_saison(vnp_h)

  comparer_paire <- function(A, B, labA, labB, tag) {
    if (is.null(A) || is.null(B) || !nrow(A) || !nrow(B))
      return(NULL)
    dplyr::bind_rows(lapply(SITES_ID, function(site)
      dplyr::bind_rows(lapply(c(1L, 2L), function(cy) {
        a <- apparier_cycle(A, site, cy)
        b <- apparier_cycle(B, site, cy)
        st <- stats_comparaison(a, b, labA, labB, site, annees_chevauchement = ANNEES_VIIRS)
        if (nrow(st) == 0)
          return(NULL)
        dplyr::mutate(st, cycle = cy, paire = tag, .after = "site_id")
      }))))
  }
  cmp_extra <- dplyr::bind_rows(
    comparer_paire(tk_mcd, tk_vnp, "turnkey-MCD12Q2", "turnkey-VNP22Q2", "MCD12Q2_vs_VNP22Q2"),
    comparer_paire(geom_mcd, geom_vnp, "geom-MCD43A4", "geom-VNP43IA4", "MCD43A4_vs_VNP43IA4"))
  if (!is.null(cmp_extra) && nrow(cmp_extra))
    readr::write_csv(cmp_extra, file.path(DIR_OUT_STATS, "comparaison_VIIRS_supplementaire.csv"), na = "")

  if (requireNamespace("ggrepel", quietly = TRUE)) {
    figurer_paire <- function(A, B, labA, labB, nomtk, sous_dossier) {
      if (is.null(A) || is.null(B))
        return(invisible())
      A <- A[A$year %in% ANNEES_VIIRS, ]
      B <- B[B$year %in% ANNEES_VIIRS, ]
      for (site in SITES_ID) {
        dir_p <- file.path(DIR_OUT_FIG, sous_dossier, site)
        dir.create(dir_p, recursive = TRUE, showWarnings = FALSE)
        a1 <- apparier_cycle(A, site, 1L)
        b1 <- apparier_cycle(B, site, 1L)
        a2 <- apparier_cycle(A, site, 2L)
        b2 <- apparier_cycle(B, site, 2L)
        for (met in METRICS_COMPARE)
          figure_serie_comparee(a1, b1, met, labA, labB, nomtk, dir_p, sid = site, rec2 = a2, tk2 = b2)
      }
    }
    figurer_paire(tk_mcd, tk_vnp, "MCD12Q2", "VNP22Q2", "VNP22Q2", "cmp_MCD12Q2_vs_VNP22Q2")
    figurer_paire(geom_mcd, geom_vnp, "MCD43A4 (seuils)", "VNP43IA4 (seuils)", "VNP43IA4", "cmp_MCD43A4_vs_VNP43IA4")
  }
}

# 8. Rasters pixel par pixel :
if (isTRUE(RUN_RASTERS) && requireNamespace("terra", quietly = TRUE)) {
  for (g in GEOM_CAPTEURS) {
    cap <- g$label
    vi <- g$indice
    r_med_sites <- list()
    poly_sites <- list()
    for (sid in SITES_ID) {
      inv <- inventaire_rasters() |>
        dplyr::filter(capteur == cap, site_id == sid) |>
        dplyr::arrange(year)
      if (nrow(inv) > 0L) {
        paths <- inv$path; annees_r <- inv$year
          r_template <- terra::rast(paths[1])
          ncell_t <- terra::ncell(r_template)
          npt_pix <- sum(startsWith(names(r_template), paste0(vi, "_p")))
          if (npt_pix < 5L) npt_pix <- g$npt
          poly_path <- trouver_polygone_site(sid)
          poly_site <- if (!is.null(poly_path) && requireNamespace("sf", quietly = TRUE))
            sf::st_read(poly_path, quiet = TRUE)
          else NULL
          cells_site <- if (!is.null(poly_path)) intersecter_pixels_polygone(r_template, poly_path)
          else integer()
          if (length(cells_site) == 0L) {
            cells_site <- seq_len(ncell_t)
          }
          if (isTRUE(RASTER_MODE_DEBUG) && length(cells_site) > RASTER_N_PIXELS_DEBUG) {
            cells_site <- cells_site[seq_len(RASTER_N_PIXELS_DEBUG)]
          }

          # Phénologie de chaque pixel du site, toutes les années d'un coup
          ph_by_cell <- list()
          for (cell in cells_site) {
            df_pix <- extraire_serie_pixel_multiannee(paths, annees_r, cell, vi)
            if (is.null(df_pix)) next
            ph <- pheno_pixel_geom(df_pix, annees_r, vi, mois_base = mois_base_site(sid))
            if (!is.null(ph)) ph_by_cell[[as.character(cell)]] <- ph
          }

          if (length(ph_by_cell) > 0L) {
            bandes_c1 <- PHENOMETRIQUES_RASTER
            bandes_c2 <- PHENOMETRIQUES_RASTER_C2
            bandes <- c(bandes_c1, bandes_c2)
            leg <- c(
              SOS1 = "DOY",
              EOS1 = "DOY",
              LOS1 = "jours",
              POS1 = "DOY",
              PB1 = "VI",
              GD_SLOPE = "VI/j",
              SOS2 = "DOY",
              POS2 = "DOY",
              PB2 = "VI",
              DLOS2 = "jours",
              CB2 = "VI x j")
            # matrice de pixel et bande par année, empilée pour la médiane inter-annuelle
            vmat_years <- list()
            for (yr in annees_r) {
              vmat <- matrix(NA_real_, nrow = ncell_t, ncol = length(bandes))
              for (cc in names(ph_by_cell)) {
                row <- ph_by_cell[[cc]]
                row <- row[row$year == yr, , drop = FALSE]
                if (nrow(row) == 1L) vmat[as.integer(cc), ] <- as.numeric(unlist(row[1, bandes]))
              }
              vmat_years[[as.character(yr)]] <- vmat
              if (all(is.na(vmat))) next
              r_out <- creer_raster_pheno_vide(paths[1], bandes)
              terra::values(r_out) <- vmat
              f_c1 <- file.path(DIR_OUT_RASTERS, sprintf("pheno_geom_%s_%s_%s_%d_c1.tif", sid, cap, vi, yr))
              terra::writeRaster(r_out[[bandes_c1]], f_c1, overwrite = TRUE)
              if (any(is.finite(terra::values(r_out[[bandes_c2]])))) { # un cycle 2 detecte quelque part
                f_c2 <- file.path(DIR_OUT_RASTERS, sprintf("pheno_geom_%s_%s_%s_%d_c2.tif", sid, cap, vi, yr))
                terra::writeRaster(r_out[[bandes_c2]], f_c2, overwrite = TRUE)
              }

            # Médiane inter-annuelle par pixel et bande, calculée une fois et réutilisée par les cartes médianes et de différence
            arr <- array(unlist(vmat_years), dim = c(ncell_t, length(bandes), length(vmat_years)))
            med <- apply(arr, c(1L, 2L), function(v) if (all(is.na(v))) NA_real_ else median(v, na.rm = TRUE))
            r_med <- creer_raster_pheno_vide(paths[1], bandes)
            terra::values(r_med) <- med
            r_med_sites[[sid]] <- r_med # stocke pour l'echelle couleur commune
            poly_sites[[sid]] <- poly_site

            # Cartes de différence : MCD43A4/MCD12Q2 par pixel
            if (requireNamespace("terra", quietly = TRUE) &&
                dir.exists(DIR_IN_MCD12Q2_RASTERS)) {
              r_geom_med <- r_med
              map_diff <- list(SOS1 = "Greenup_1", POS1 = "Peak_1", EOS1 = "Dormancy_1")
              r_mcd <- lire_mcd12q2_raster_doy(sid, map_diff, r_geom_med)
              if (!is.null(r_mcd) &&
                  requireNamespace("ggplot2", quietly = TRUE) &&
                  requireNamespace("tidyterra", quietly = TRUE)) {
                for (b in names(map_diff)) {
                  if (!b %in% names(r_mcd) || !b %in% names(r_geom_med)) next
                  r_d <- r_geom_med[[b]] - r_mcd[[b]]
                  names(r_d) <- b
                  f_dt <- file.path(DIR_OUT_RASTERS, sprintf("diff_prodrecalc_MCD12Q2_%s_%s_%s_%s_mediane.tif", sid, cap, vi, b))
                  terra::writeRaster(r_d, f_dt, overwrite = TRUE)
                  gg <- carte_diff(
                    r_d,
                    titre = sprintf("%s | %s | %s | %s : produit recalculé - MCD12Q2 (médiane, en DOY)", sid, cap, vi, b),
                    poly = poly_site)
                  if (!is.null(gg)) {
                    f_dp <- file.path(DIR_OUT_RASTERS_PNG, sprintf("diff_geom_MCD12Q2_%s_%s_%s_%s_mediane.png", sid, cap, vi, b))
                    ggplot2::ggsave(f_dp, gg, width = 6, height = 5, dpi = 150)
                  }
                }
              }
            }
          }
        }
      }
    }
    if (length(r_med_sites) &&
        requireNamespace("ggplot2", quietly = TRUE) &&
        requireNamespace("tidyterra", quietly = TRUE)) {
      lim_bande <- setNames(lapply(bandes, function(b) {
        v <- unlist(lapply(r_med_sites, function(rm) if (b %in% names(rm)) terra::values(rm[[b]]) else NULL))
        v <- v[is.finite(v)]
        if (length(v)) range(v)
        else NULL
      }), bandes)
      for (s in names(r_med_sites)) for (b in bandes) {
        gg <- carte_pheno(
          r_med_sites[[s]], b,
          titre = sprintf("%s | %s | %s | %s médiane inter-annuelle (produit recalculé)", s, cap, vi, b),
          nom_legende = leg[[b]],
          limites = lim_bande[[b]],
          poly = poly_sites[[s]])
        if (!is.null(gg)) {
          f_png <- file.path(DIR_OUT_RASTERS_PNG, sprintf("carte_geom_%s_%s_%s_%s_mediane.png", s, cap, vi, b))
          ggplot2::ggsave(f_png, gg, width = 6, height = 5, dpi = 150)
        }
      }
    }
  }
}

# Tendances interannuelles des phénométriques (export CSV)
  # Theil-Sen + Mann-Kendall par site et par phénométrique (fonctions theil_sen / mk_stats).
{
  map_ph <- c(
    SOS1 = "SOS1",
    POS1 = "POS1",
    EOS1 = "EOS1",
    LOS1 = "LOS1",
    PB1 = "PB1",
    CB1 = "CB1",
    SOS2 = "SOS2",
    POS2 = "POS2",
    PB2 = "PB2",
    DLOS2 = "DLOS2",
    CB2 = "CB2",
    CBan = "CBan")
  cols_c2 <- c("SOS2", "POS2", "PB2", "DLOS2", "CB2")
  fichiers <- list.files(DIR_SORTIE, pattern = "^saisons_geom_MCD43A4_EVI2_.*\\.csv$", full.names = TRUE)
  lignes <- list()
  for (f in fichiers) {
    sid <- sub("^saisons_geom_MCD43A4_EVI2_(.*)\\.csv$", "\\1", basename(f))
    d <- readr::read_csv(f, show_col_types = FALSE)
    pic2 <- if ("pic2" %in% names(d))
      toupper(as.character(d$pic2)) %in% c("TRUE", "VRAI", "1")
    else rep(FALSE, nrow(d))
    x <- suppressWarnings(as.numeric(d$annee))
    for (nm in names(map_ph)) {
      src <- map_ph[[nm]]
      if (!src %in% names(d)) next
      y <- suppressWarnings(as.numeric(d[[src]]))
      if (nm %in% cols_c2) y[!pic2] <- NA_real_
      ts <- theil_sen(x, y)
      mk <- mk_stats(x, y)
      pp <- mk$p
      lignes[[length(lignes) + 1L]] <- data.frame(
        site = sid, phenometrique = nm,
        n = sum(is.finite(x) & is.finite(y)),
        moyenne = mean(y, na.rm = TRUE),
        pente_an = ts$slope, pente_decennie = ts$slope * 10,
        tau = mk$tau, p = pp,
        signif = ifelse(is.na(pp), "NA", ifelse(pp < 0.001, "***", ifelse(pp < 0.01, "**", ifelse(pp < 0.05, "*", "NS")))),
        stringsAsFactors = FALSE)
    }
  }
  tend_ph <- dplyr::bind_rows(lignes)
  readr::write_csv(tend_ph, file.path(DIR_SORTIE, "tendances_phenometriques_MCD43A4.csv"), na = "")
}