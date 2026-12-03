# Armand Lecoq, 2026
# Script 3 : déterminants

# ============================================================
# SOMMAIRE
# ------------------------------------------------------------
# 1. Configuration
# 2. Traitement d'un site
# 2.1 Corrélations Spearman + BH
# 3. Comparaison inter-sites + ensemble
# 3.1 Convergence inter-sites
# 3.2 Ensemble (z-score intra-site)
# 3.3 Tableau de synthèse
# 3.4 Dataset global
# 3.5 Corrélation pheno x pheno
# 3.6 CSV des 4 familles significatives
# 3.7 Matrices pheno x pheno
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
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

# 1. Configuration :
resoudre_dir_fichiers <- function() {
  v_env <- Sys.getenv("CAMIN_DIR", unset = "")
  if (v_env != "" && dir.exists(v_env))
    return(v_env)
  args <- commandArgs(trailingOnly = TRUE)
  arg_dir <- grep("^--dir=", args, value = TRUE)
  if (length(arg_dir) > 0) {
    v_cli <- sub("^--dir=", "", arg_dir[1])
    if (dir.exists(v_cli))
      return(v_cli)
  }
  if (requireNamespace("here", quietly = TRUE)) {
    v_here <- file.path(here::here(), "fichiers")
    if (dir.exists(v_here))
      return(v_here)
  }
  stop("Dossier fichiers/ introuvable : ouvrir le projet .Rproj, ou définir CAMIN_DIR, ou passer --dir=")
}

DIR_FICHIERS <- resoudre_dir_fichiers()
DIR_PHENOFIT <- file.path(DIR_FICHIERS, "01_phenologie") # à adapter : dossier des sorties du script 1
# Continuité VIIRS après MODIS (Terra/Aqua fin de vie ~2027).
# "MCD43A4" = MODIS (defaut).
# Passer à "VNP43IA4" pour correler la phenologie VIIRS, une fois que 01 a produit saisons_geom_VNP43IA4_EVI2_<SITE>.csv
CAPTEUR_PHENO <- "MCD43A4" # à adapter : MCD43A4 (défaut) ou VNP43IA4 pour VIIRS
DIR_BIOCLIM <- file.path(DIR_FICHIERS, "02_bioclimat") # à adapter : dossier des sorties du script 2
DIR_SORTIE <- file.path(DIR_FICHIERS, "03_determinants")
dir.create(DIR_SORTIE, recursive = TRUE, showWarnings = FALSE)

SITES <- c("LAFAGE", "MERLE") # à adapter : sites (doivent matcher les noms de fichiers)

N_MIN <- 5L # n minimal de paires pour un test Spearman
BASE_ETOILES <- "p_adj_BH" # base des etoiles du tableau 2 : "p_adj_BH" (FDR) ou "p_value" (p brut)


# 2. traitement d'un site :
# Helpers : meilleur corrélé/phénométrique
faire_champions <- function(cl, phenos) { # 1 ligne / phénométrique : le corrélé significatif au plus fort |rho|
  etoile <- function(p)
    ifelse(is.na(p), NA_character_, ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "NS"))))
  out <- lapply(phenos, function(ph) {
    sb <- cl[cl$pheno == ph & is.finite(cl$rho) & !is.na(cl$p_adj_BH) & cl$p_adj_BH < 0.05, , drop = FALSE]
    if (nrow(sb) == 0L)
      return(data.frame(
        pheno = ph,
        bioclim = NA_character_,
        variable = NA_character_,
        fenetre = NA_character_,
        rho = NA_real_,
        p_adj_BH = NA_real_,
        signif = "NS",
        n = NA_integer_,
        stringsAsFactors = FALSE))
    i <- which.max(abs(sb$rho))
    parts <- strsplit(sb$bioclim[i], "_", fixed = TRUE)[[1]]
    data.frame(
      pheno = ph,
      bioclim = sb$bioclim[i],
      variable = parts[1],
      fenetre = if (length(parts) >= 2L) parts[2]
      else NA_character_,
      rho = round(sb$rho[i], 3),
      p_adj_BH = signif(sb$p_adj_BH[i], 3),
      signif = etoile(sb$p_adj_BH[i]),
      n = sb$n[i],
      stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

faire_significatifs <- function(cl) { # Toutes les corrélations BH-significatives (*, **, ***), pas seulement la meilleure
  etoile <- function(p)
    ifelse(is.na(p), NA_character_, ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "NS"))))
  sb <- cl[is.finite(cl$rho) & !is.na(cl$p_adj_BH) & cl$p_adj_BH < 0.05, , drop = FALSE]
  if (nrow(sb) == 0L) return(sb)
  parts <- strsplit(sb$bioclim, "_", fixed = TRUE)
  sb$variable <- vapply(parts, function(z) z[1], character(1))
  sb$fenetre <- vapply(parts, function(z) if (length(z) >= 2L) z[2] else NA_character_, character(1))
  sb$signif <- etoile(sb$p_adj_BH)
  sb$rho <- round(sb$rho, 3)
  sb$p_adj_BH <- signif(sb$p_adj_BH, 3)
  sb <- sb[order(sb$pheno, -abs(sb$rho)), c("pheno", "variable", "fenetre", "bioclim", "rho", "p_adj_BH", "signif", "n")]
  sb
}

# Police des figures
FONT_FIG <- if (requireNamespace("systemfonts", quietly = TRUE) && "Arial" %in% systemfonts::system_fonts()$family) "Arial" else "sans"
HAS_GGTEXT <- requireNamespace("ggtext", quietly = TRUE)
elem_sous_titre <- function(size = 8, color = "grey30")
  if (HAS_GGTEXT) ggtext::element_textbox_simple(
    size = size,
    color = color,
    family = FONT_FIG,
    lineheight = 1.05,
    margin = ggplot2::margin(b = 4)) else ggplot2::element_text(size = size, color = color)

# Libellés lisibles partagés
LIB_FEN <- c(
  annuel = "année entière",
  S1 = "janv-juin",
  S2 = "juil-déc",
  T1 = "janv-févr-mars",
  T2 = "avr-mai-juin",
  T3 = "juil-août-sept",
  T4 = "oct-nov-déc",
  B1 = "janv-févr",
  B2 = "mars-avr",
  B3 = "mai-juin",
  B4 = "juil-août",
  B5 = "sept-oct",
  B6 = "nov-déc",
  M1 = "janvier",
  M2 = "février",
  M3 = "mars",
  M4 = "avril",
  M5 = "mai",
  M6 = "juin",
  M7 = "juillet",
  M8 = "août",
  M9 = "septembre",
  M10 = "octobre",
  M11 = "novembre",
  M12 = "décembre")
LIB_VAR <- c(
  T = "Température moyenne",
  P = "Précipitations",
  PET = "ETP",
  SWI = "Humidité du sol",
  SWE = "Équivalent en eau de la neige",
  aridite = "AI",
  ariditeHeritage = "AI année n-1")
LIB_PHENO <- c(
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
LIB_SITE <- c(LAFAGE = "Fage", MERLE = "Merle") # à adapter : libellés de site
lib_fen1 <- function(f) {
  v <- LIB_FEN[f]
  if (length(v) == 0L || is.na(v)) f
  else unname(v) }
lib_var1 <- function(v) {
  x <- LIB_VAR[v]
  if (length(x) == 0L || is.na(x)) v
  else unname(x) }
lib_pheno1 <- function(p) {
  x <- LIB_PHENO[p]
  if (length(x) == 0L || is.na(x)) p
  else unname(x) }
# noms longs de fenêtre (mois en toutes lettres) pour les colonnes detaillées
LIB_FEN_LONG <- c(
  annuel = "année entière",
  S1 = "janvier à juin",
  S2 = "juillet à décembre",
  T1 = "janvier, février, mars",
  T2 = "avril, mai, juin",
  T3 = "juillet, août, septembre",
  T4 = "octobre, novembre, décembre",
  B1 = "janvier, février",
  B2 = "mars, avril",
  B3 = "mai, juin",
  B4 = "juillet, août",
  B5 = "septembre, octobre",
  B6 = "novembre, décembre",
  M1 = "janvier",
  M2 = "février",
  M3 = "mars",
  M4 = "avril",
  M5 = "mai",
  M6 = "juin",
  M7 = "juillet",
  M8 = "août",
  M9 = "septembre",
  M10 = "octobre",
  M11 = "novembre",
  M12 = "décembre")
# code court d affichage par variable + formule (fenêtre = moyenne journaliere, sauf aridité = somme/somme)
VAR_CODE <- c(T = "T", P = "P", PET = "ETP", SWI = "SWI", SWE = "SWE", aridite = "IA", ariditeHeritage = "IAh")
VAR_FORMULE <- c(
  T = "moyenne des Tmean journalières sur la fenêtre",
  P = "moyenne des précipitations journalières (mm/j)",
  PET = "moyenne de l'ETP journalière (mm/j)",
  SWI = "moyenne de l'humidité du sol sur la fenêtre",
  SWE = "moyenne de l'équivalent en eau de la neige sur la fenêtre",
  aridite = "AI sur la fenêtre",
  ariditeHeritage = "AI sur la fenêtre, année précédente")
# formule par phénométrique (EVI2 lissé par spline pénalisée ; base = moyenne EVI2 hivernale)
PHENO_FORMULE <- c(
  SOS1 = "dernier franchissement montant du seuil base + 0,15 x PB1 avant le pic (interpolé)",
  POS1 = "max EVI2 sur DOY 74-243 (mi-mars à fin août) ; un pic plus précoce le remplace s'il est proéminent (chute >= 0,15 x amplitude de la fenêtre) et substantiel (>= 0,50 x amplitude de la fenêtre)",
  EOS1 = "1er décrochage de pente (minimum local de la dérivée) dans les 60 j après POS1",
  LOS1 = "EOS1 - SOS1",
  PB1 = "valeur EVI2 au pic POS1 - base (base = moyenne EVI2 hivernale : janvier au Merle, janv-fév à La Fage)",
  CB1 = "(POS1 - SOS1) x PB1 / 2 (triangle du flanc montant)",
  SOS2 = "1er franchissement du seuil ref + 0,15 x (valeur du pic 2 - ref), ref = max(creux inter-cycle, base) ; sinon = creux",
  POS2 = "pic local le plus proéminent après EOS1, à partir de mi-juillet (DOY 196), retenu si la valeur du pic 2 > base",
  PB2 = "valeur EVI2 au pic POS2 - base hivernale",
  DLOS2 = "POS2 - SOS2 (montée du 2e cycle ; pas d'EOS2 fiable, donc pas de durée complète)",
  CB2 = "PB2 x (POS2 - SOS2) / 2 (triangle du regain automnal)",
  CBan = "CB1 + CB2 (aire totale annuelle)")
pheno_nom <- function(p) sub(" \\(.*\\)$", "", lib_pheno1(p))
# code court + libelle long + formule d'un corrélé (phénométrique OU colonne climat <var>_<fen>_mean)
desc_correle <- function(vr) {
  if (vr %in% names(LIB_PHENO)) {
    fo <- PHENO_FORMULE[vr]
    det <- if (is.na(fo)) pheno_nom(vr)
    else sprintf("%s = %s", pheno_nom(vr), unname(fo))
    return(c(court = vr, long = det))
  }
  b <- sub("_mean$", "", vr)
  v <- sub("_.*$", "", b)
  f <- sub("^[^_]*_", "", b)
  vc <- if (is.na(VAR_CODE[v])) v
  else unname(VAR_CODE[v])
  fl <- if (is.na(LIB_FEN_LONG[f])) f
  else unname(LIB_FEN_LONG[f])
  fo <- VAR_FORMULE[v]
  det <- if (is.na(fo)) sprintf("%s, %s", lib_var1(v), fl)
  else sprintf("%s, %s = %s", lib_var1(v), fl, unname(fo))
  c(court = sprintf("%s-%s", vc, f), long = det)
}
# libellé d'axe : nom lisible sans code, fenêtre en toutes lettres
lib_axe <- function(vr) {
  if (vr %in% names(LIB_PHENO))
    return(pheno_nom(vr))
  b <- sub("_mean$", "", vr)
  v <- sub("_.*$", "", b)
  f <- sub("^[^_]*_", "", b)
  sprintf("%s, %s", lib_var1(v), if (is.na(LIB_FEN_LONG[f])) f else unname(LIB_FEN_LONG[f]))
}
# code colonne climat -> "Variable - fenêtre" (ex SWI_B4_mean -> "Humidité du sol - juilaoût")
lib_clim_full <- function(col) {
  b <- sub("_mean$", "", col)
  v <- sub("_.*$", "", b)
  f <- sub("^[^_]*_", "", b)
  sprintf("%s, %s", lib_var1(v), lib_fen1(f))
}
# ASCII pour noms de fichiers (minuscules, sans accents, tirets)
slugify <- function(s) {
  s <- tolower(s)
  s <- chartr("àâäáéèêëïîôöùûüçñ’'", "aaaaeeeeiioouuucn  ", s)
  s <- gsub("[^a-z0-9]+", "-", s); s <- gsub("(^-+|-+$)", "", s); s
}
traiter_site <- function(SITE) {
  PHENO_CSV <- file.path(
    DIR_PHENOFIT,
    sprintf("saisons_geom_%s_EVI2_%s.csv", CAPTEUR_PHENO, SITE)) # à adapter : indice (EVI2) si l'indice change
  DAILY_CSV <- file.path(DIR_BIOCLIM, sprintf("bioclim_%s_daily_long.csv", SITE))
  
  # fenêtres calendaires + statistiques
  # à adapter : fenêtres mensuelles de corrélation (choix méthodologique)
  FENETRES <- list(
    annuel = 1:12,
    S1 = 1:6,
    S2 = 7:12,
    T1 = 1:3,
    T2 = 4:6,
    T3 = 7:9,
    T4 = 10:12,
    B1 = 1:2,
    B2 = 3:4,
    B3 = 5:6,
    B4 = 7:8,
    B5 = 9:10,
    B6 = 11:12,
    M1 = 1,
    M2 = 2,
    M3 = 3,
    M4 = 4,
    M5 = 5,
    M6 = 6,
    M7 = 7,
    M8 = 8,
    M9 = 9,
    M10 = 10,
    M11 = 11,
    M12 = 12
  )
  STATS <- list(mean = function(v) mean(v, na.rm = TRUE) )
  
  # variables climatiques : label, colonne journaliere, source
  VARS_CLIM <- list(
    list(label = "T", col = "Tmean_C", src = "SAFRAN"),
    list(label = "P", col = "P_mm", src = "SAFRAN"),
    list(label = "PET", col = "PET_mm", src = "SAFRAN"),
    list(label = "SWI", col = "SWI", src = "SAFRAN"),
    list(label = "SWE", col = "SWE_mm", src = "SAFRAN")
  )
  SRC_ARIDITE <- "SAFRAN" # à adapter : source climat pour P/PET (doit matcher la colonne source du daily_long)
  
  # Agregation d'une variable journaliere sur toutes les fenêtres
  # sub : data.frame(year, month, value) déjà filtre source + fini.
  agreger_fenetres <- function(sub, label, annees) {
    out <- data.frame(year = annees)
    for (fn in names(FENETRES)) {
      sb <- sub[sub$month %in% FENETRES[[fn]], , drop = FALSE]
      for (st in names(STATS)) {
        agg <- tapply(sb$value, sb$year, STATS[[st]])
        out[[sprintf("%s_%s_%s", label, fn, st)]] <- as.numeric(agg[as.character(out$year)])
      }
    }
    out
  }
  
  # aridité : somme(P) / somme(PET) par fenêtre (une valeur par année)
  aridite_fenetres <- function(daily, src, annees) {
    m <- daily[daily$source == src, c("year", "month", "P_mm", "PET_mm")]
    m <- m[is.finite(m$P_mm) & is.finite(m$PET_mm), , drop = FALSE]
    out <- data.frame(year = annees)
    for (fn in names(FENETRES)) {
      sb <- m[m$month %in% FENETRES[[fn]], , drop = FALSE]
      sP <- tapply(sb$P_mm, sb$year, function(v) sum(v, na.rm = TRUE))
      sE <- tapply(sb$PET_mm, sb$year, function(v) sum(v, na.rm = TRUE))
      r <- as.numeric(sP[as.character(out$year)]) / as.numeric(sE[as.character(out$year)])
      r[!is.finite(r)] <- NA_real_
      out[[sprintf("aridite_%s", fn)]] <- r
    }
    out
  }
  
  etoiles <- function(p) ifelse(
    is.na(p),
    NA_character_,
    ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "NS"))))

  # 1. Phénométriques MCD43A4
  if (!file.exists(PHENO_CSV))
    stop(sprintf("phenometriques absentes : %s", PHENO_CSV))
  PH <- readr::read_csv(PHENO_CSV, show_col_types = FALSE)
  
  PHENO_COLS <- c(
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
  pheno <- data.frame(year = as.integer(PH$annee))
  for (nm in names(PHENO_COLS)) {
    src <- PHENO_COLS[[nm]]
    pheno[[nm]] <- if (src %in% names(PH)) suppressWarnings(as.numeric(PH[[src]]))
    else NA_real_
  }
  # cycle 2 : restreindre aux années au 2e pic reel (pic2 == TRUE)
  # SOS2 est rempli même sans 2e pic : masquage
  pic2_ok <- if ("pic2" %in% names(PH)) toupper(as.character(PH$pic2)) %in% c("TRUE", "VRAI", "1")
  else rep(FALSE, nrow(PH))
  COLS_C2 <- c("SOS2", "POS2", "PB2", "DLOS2", "CB2")
  for (nm in COLS_C2)
    if (nm %in% names(pheno)) pheno[[nm]][!pic2_ok] <- NA_real_
  
  PHENO_NAMES <- names(PHENO_COLS)
  COLS_ZERO <- c("LOS1", "PB1", "CB1", "PB2", "DLOS2", "CB2")
  for (nm in COLS_ZERO)
    if (nm %in% names(pheno)) pheno[[nm]][!is.finite(pheno[[nm]])] <- 0
  
  # 2. Climat : fenêtres calendaires
  if (!file.exists(DAILY_CSV))
    stop(sprintf("journalier climat absent : %s", DAILY_CSV))
  DAILY <- readr::read_csv(DAILY_CSV, show_col_types = FALSE)
  DAILY$year <- as.integer(DAILY$year)
  DAILY$month <- as.integer(DAILY$month)
  ANNEES <- sort(unique(pheno$year))
  
  climat <- data.frame(year = ANNEES)
  for (v in VARS_CLIM) {
    if (!v$col %in% names(DAILY)) { next }
    sub <- DAILY[DAILY$source == v$src, c("year", "month", v$col)]
    names(sub)[3] <- "value"
    sub <- sub[is.finite(sub$value), , drop = FALSE]
    if (nrow(sub) == 0) { next }
    climat <- merge(climat, agreger_fenetres(sub, v$label, ANNEES), by = "year", all.x = TRUE)
  }
  if (all(c("P_mm", "PET_mm") %in% names(DAILY))) {
    ari <- aridite_fenetres(DAILY, SRC_ARIDITE, ANNEES)
    climat <- merge(climat, ari, by = "year", all.x = TRUE)
    ari_her <- aridite_fenetres(DAILY, SRC_ARIDITE, ANNEES) # variante héritage : aridité de l'année n-1
    ari_her$year <- ari_her$year + 1L
    nm_her <- setdiff(names(ari_her), "year")
    names(ari_her)[match(nm_her, names(ari_her))] <- sub("^aridite_", "ariditeHeritage_", nm_her)
    climat <- merge(climat, ari_her, by = "year", all.x = TRUE)
  }
  CLIM_NAMES <- setdiff(names(climat), "year")
  
  # tableau 1 : phénométriques + climat
  tab1 <- merge(pheno, climat, by = "year", all.x = TRUE)
  tab1 <- tab1[order(tab1$year), ]
  # readr::write_csv(tab1, file.path(DIR_SORTIE, sprintf("tableau1_donnees_MCD43A4_%s.csv", SITE)), na = "")
  # ok("tableau 1 : %d années x %d colonnes -> tableau1_donnees_MCD43A4_%s.csv",
  # nrow(tab1), ncol(tab1) - 1L, SITE)
  
  # 2.1 Corrélations Spearman + BH (tableau 2)
  res <- list()
  for (ph in PHENO_NAMES) {
    y <- tab1[[ph]]
    if (sum(is.finite(y)) < N_MIN) next
    for (cl in CLIM_NAMES) {
      if (ph == "CBan" && sub("^[^_]*_", "", sub("_mean$", "", cl)) != "annuel") next # CBan : climat en fenêtre annuelle uniquement (Florence)
      x <- tab1[[cl]]
      keep <- is.finite(x) & is.finite(y)
      if (sum(keep) < N_MIN) next
      if (stats::sd(x[keep]) == 0 || stats::sd(y[keep]) == 0) next
      ct <- suppressWarnings(cor.test(x[keep], y[keep], method = "spearman", exact = FALSE))
      if (is.null(ct)) next
      res[[length(res) + 1L]] <- data.frame(
        pheno = ph,
        bioclim = cl,
        n = sum(keep),
        rho = unname(ct$estimate),
        p_value = ct$p.value,
        stringsAsFactors = FALSE)
    }
  }
  if (length(res) == 0) stop("aucune correlation calculable (verifier les entrees)")
  
  cor_long <- dplyr::bind_rows(res) |>
    dplyr::group_by(pheno) |>
    dplyr::mutate(p_adj_BH = p.adjust(p_value, method = "BH")) |>
    dplyr::ungroup()
  cor_long$signif <- etoiles(cor_long[[BASE_ETOILES]])
  cor_long <- dplyr::arrange(cor_long, pheno, p_adj_BH)
  # readr::write_csv(cor_long, file.path(DIR_SORTIE, sprintf("correlations_MCD43A4_%s.csv", SITE)), na = "")
  # ok("corrélations : %d couples (phénométrique x climat) -> correlations_MCD43A4_%s.csv", nrow(cor_long), SITE)
  
  # tableau 2 : matrice de significativité (phénométrique x variable climatique)
  tab2 <- cor_long |>
    dplyr::select(pheno, bioclim, signif) |>
    tidyr::pivot_wider(names_from = bioclim, values_from = signif)
  tab2 <- tab2[match(PHENO_NAMES, tab2$pheno), , drop = FALSE]
  tab2 <- tab2[!is.na(tab2$pheno), , drop = FALSE]
  # readr::write_csv(tab2, file.path(DIR_SORTIE, sprintf("tableau2_significativite_MCD43A4_%s.csv", SITE)), na = "")
  # ok("tableau 2 : %d phénométriques x %d variables climatiques -> tableau2_significativite_MCD43A4_%s.csv",
  # nrow(tab2), ncol(tab2) - 1L, SITE)
  
  n_lvl <- table(factor(cor_long$signif, levels = c("***", "**", "*", "NS")))
  
  FEN_LIB <- LIB_FEN
  VAR_LIB <- LIB_VAR
  PHENO_LIB <- LIB_PHENO
  lib_pheno <- function(ph) lib_pheno1(ph)
  lib_clim <- function(cl) lib_clim_full(cl)

  PHENO_HDR <- c(
    SOS1 = "SOS c1 (j)",
    POS1 = "POS c1 (j)",
    EOS1 = "EOS c1 (j)",
    LOS1 = "LOS c1 (j)",
    PB1 = "Pic bio. 1",
    CB1 = "CB1 (print.)",
    SOS2 = "SOS c2 (j)",
    POS2 = "POS c2 (j)",
    PB2 = "Pic bio. 2",
    DLOS2 = "DLOS2 (j)",
    CB2 = "CB2 (aut.)",
    CBan = "CBan (an)")
  .hdr <- function(nm) {
    h <- PHENO_HDR[nm]
    if (is.na(h)) nm
    else unname(h) }
  .fmt_pheno <- function(nm, x) {
    d <- if (nm %in% c("PB1", "PB2")) 3L
    else if (nm %in% c("CB1", "CB2")) 2L
    else 0L
    ifelse(is.na(x), "", formatC(round(as.numeric(x), d), format = "f", digits = d))
  }
  
  # Rend un data.frame en image PNG
  rendre_table_png <- function(df, path, titre = NULL, base_size = 9) {
    if (!requireNamespace("gridExtra", quietly = TRUE) ||
        !requireNamespace("grid", quietly = TRUE)) {
      return(invisible(NULL))
    }
    th <- gridExtra::ttheme_minimal(
      base_size = base_size,
      core = list(fg_params = list(hjust = 0, x = 0.05), bg_params = list(fill = "white", col = NA)),
      colhead = list(fg_params = list(fontface = "bold", hjust = 0, x = 0.05), bg_params = list(fill = "white", col = NA)))
    tg <- gridExtra::tableGrob(df, rows = NULL, theme = th)
    grob <- if (!is.null(titre))
      gridExtra::arrangeGrob(
        tg,
        top = grid::textGrob(titre, x = 0.01, hjust = 0, gp = grid::gpar(fontface = "bold", fontsize = base_size + 1)))
    else tg
    ncar <- vapply(seq_len(ncol(df)), function(j) max(nchar(c(names(df)[j], as.character(df[[j]]))), na.rm = TRUE), integer(1))
    w_in <- sum(ncar) * (base_size / 72) * 0.62 + 0.30 * ncol(df) + 0.5
    h_in <- (nrow(df) + 1) * (base_size / 72) * 1.9 + (if (!is.null(titre)) 0.7 else 0.3)
    grDevices::png(path, width = w_in, height = h_in, units = "in", res = 200, bg = "white")
    grid::grid.draw(grob); grDevices::dev.off()
  }
  
  # Tableau 1 : phénométriques par année (+ moyenne / écart-type)
  t1 <- pheno[order(pheno$year), , drop = FALSE]
  corps <- cbind(as.character(t1$year), vapply(PHENO_NAMES, function(nm) .fmt_pheno(nm, t1[[nm]]), character(nrow(t1))))
  lig_moy <- c("Moyenne", vapply(PHENO_NAMES, function(nm) .fmt_pheno(nm, mean(t1[[nm]], na.rm = TRUE)), character(1)))
  lig_et <- c("Ecart-type", vapply(PHENO_NAMES, function(nm) .fmt_pheno(nm, stats::sd(t1[[nm]], na.rm = TRUE)), character(1)))
  m1 <- rbind(corps, lig_moy, lig_et)
  colnames(m1) <- c("Annee", vapply(PHENO_NAMES, .hdr, character(1)))
  disp1 <- as.data.frame(m1, stringsAsFactors = FALSE, check.names = FALSE)
  rendre_table_png(
    disp1,
    file.path(DIR_SORTIE, sprintf("tableau1_phenometriques_%s.png", SITE)),
    titre = sprintf("Tableau 1 - phenometriques MCD43A4 EVI2 (geometrique) par annee, %s", SITE))
  
  champ <- faire_champions(cor_long, PHENO_NAMES) # meilleur corrélé par phénométrique
  # readr::write_csv(champ, file.path(DIR_SORTIE, sprintf("champions_MCD43A4_%s.csv", SITE)), na = "")
  # ok("champions (meilleur corrélé / phénométrique) -> champions_MCD43A4_%s.csv", SITE)
  invisible(list(
    site = SITE,
    cor_long = cor_long,
    tab1 = tab1,
    champions = champ,
    pheno_names = PHENO_NAMES,
    clim_names = CLIM_NAMES))
}

resultats <- list()
for (SITE in SITES) {
  resultats[[SITE]] <- traiter_site(SITE)
}
resultats <- resultats[!vapply(resultats, is.null, logical(1))]

# 3. Comparaison inter-sites + ensemble
if (length(resultats) >= 2L) {
  s1 <- names(resultats)[1] # pour les noms pheno/clim ; comparaison/figure bouclent sur tous les sites
  
  # 3.1 convergence inter-sites : combien de sites partagent la variable motrice ?
  keepc <- c("pheno", "variable", "fenetre", "rho", "p_adj_BH", "signif")
  sites_c <- names(resultats)
  phen_o <- resultats[[ sites_c[1] ]]$pheno_names
  cmp <- data.frame(pheno = phen_o, stringsAsFactors = FALSE)
  for (s in sites_c) {
    ch <- resultats[[s]]$champions[, keepc]
    idx <- match(cmp$pheno, ch$pheno)
    cmp[[paste0("variable_", s)]] <- ch$variable[idx]
    cmp[[paste0("fenetre_", s)]] <- ch$fenetre[idx]
    cmp[[paste0("rho_", s)]] <- ch$rho[idx]
    cmp[[paste0("signif_", s)]] <- ch$signif[idx]
  }
  est_sig_v <- function(sg) !is.na(sg) &
    !(sg %in% c("NS", ""))
  conv <- t(vapply(seq_len(nrow(cmp)), function(i) {
    vars <- vapply(sites_c, function(s) cmp[[paste0("variable_", s)]][i], character(1))
    sigs <- vapply(sites_c, function(s) cmp[[paste0("signif_", s)]][i], character(1))
    fens <- vapply(sites_c, function(s) cmp[[paste0("fenetre_", s)]][i], character(1))
    ok_s <- est_sig_v(sigs) &
      !is.na(vars)
    vars_s <- vars[ok_s]; fens_s <- fens[ok_s]
    n_sig <- length(vars_s)
    if (n_sig == 0L)
      return(c(var_conv = NA_character_, n_signif = "0", n_accord = "0", fen_commune = "FALSE", convergence = "aucun site"))
    tab <- sort(table(vars_s), decreasing = TRUE)
    var_dom <- names(tab)[1]
    n_acc <- as.integer(tab[1])
    fen_dom <- fens_s[vars_s == var_dom]
    fen_com <- n_acc >= 2L && length(unique(fen_dom)) == 1L
    lab <- if (n_sig == 1L) {
      sprintf(
        "un seul site (%s)",
        ifelse(is.na(LIB_SITE[sites_c[ok_s][1]]), sites_c[ok_s][1], unname(LIB_SITE[sites_c[ok_s][1]])))
    } else if (n_acc == n_sig) {
      sprintf("commun aux sites : %s (%d/%d sites%s)", lib_var1(var_dom), n_acc, n_sig, if (fen_com) ", même période" else "")
    } else if (n_acc >= 2L) {
      sprintf("partiel : %s (%d/%d sites)", lib_var1(var_dom), n_acc, n_sig)
    } else {
      "divergent (variables différentes)"
    }
    c(
      var_conv = var_dom,
      n_signif = as.character(n_sig),
      n_accord = as.character(n_acc),
      fen_commune = as.character(fen_com), convergence = lab)
  }, c(var_conv = "", n_signif = "", n_accord = "", fen_commune = "", convergence = "")))
  cmp$variable_convergente <- conv[, "var_conv"]
  cmp$n_sites_signif <- as.integer(conv[, "n_signif"])
  cmp$n_sites_accord <- as.integer(conv[, "n_accord"])
  cmp$fenetre_commune <- conv[, "fen_commune"] == "TRUE"
  cmp$convergence <- conv[, "convergence"]
  # readr::write_csv(cmp, file.path(DIR_SORTIE, "comparaison_inter_sites_MCD43A4.csv"), na = "")
  # ok("comparaison inter-sites (%d sites) -> comparaison_inter_sites_MCD43A4.csv", length(sites_c))
  
  # 3.2 ensemble : empilement + z-score INTRA-SITE
  phen <- resultats[[s1]]$pheno_names
  clim <- resultats[[s1]]$clim_names
  tabs <- lapply(names(resultats), function(s) {
    d <- resultats[[s]]$tab1
    d$site <- s; d })
  ensemble <- dplyr::bind_rows(tabs)
  zcols <- intersect(c(phen, clim), names(ensemble))
  ensemble_z <- ensemble |>
    dplyr::group_by(site) |>
    dplyr::mutate(
      dplyr::across(
        dplyr::all_of(zcols),
        ~ { s <- stats::sd(.x, na.rm = TRUE)
        if (is.finite(s) && s > 0) (.x - mean(.x, na.rm = TRUE)) / s
        else NA_real_ })) |>
    dplyr::ungroup()
  
  cor_ensemble <- function(df, suffixe) { # Spearman pheno x climat + BH par phénométrique
    rr <- list()
    for (ph in phen) for (cl in clim) {
      if (ph == "CBan" && sub("^[^_]*_", "", sub("_mean$", "", cl)) != "annuel") next
      x <- df[[cl]]
      y <- df[[ph]]
      kp <- is.finite(x) & is.finite(y)
      if (sum(kp) < 10L) next
      if (stats::sd(x[kp]) == 0 || stats::sd(y[kp]) == 0) next
      ct <- suppressWarnings(stats::cor.test(x[kp], y[kp], method = "spearman", exact = FALSE))
      if (is.null(ct)) next
      rr[[length(rr) + 1L]] <- data.frame(
        pheno = ph,
        bioclim = cl,
        n = sum(kp),
        rho = unname(ct$estimate),
        p_value = ct$p.value,
        stringsAsFactors = FALSE)
    }
    out <- dplyr::bind_rows(rr) |> dplyr::group_by(pheno) |>
      dplyr::mutate(p_adj_BH = stats::p.adjust(p_value, method = "BH")) |>
      dplyr::ungroup() |> dplyr::arrange(pheno, p_adj_BH)
    # readr::write_csv(out, file.path(DIR_SORTIE, sprintf("ensemble_%s_correlations_MCD43A4.csv", suffixe)), na = "")
    out
  }
  cp_z <- cor_ensemble(ensemble_z, "zscore_intra")
  
  champ_ensemble <- faire_champions(cp_z, phen) # champions sur l'ensemble z-score intra
  # readr::write_csv(champ_ensemble, file.path(DIR_SORTIE, "champions_ensemble_zscore_intra_MCD43A4.csv"), na = "")
  # ok("champions ensemble (z-score intra) -> champions_ensemble_zscore_intra_MCD43A4.csv")
  
  # 3.3 : tableau de synthèse rédactionnel : une ligne par phénométrique et site
  # Champion (variable, fenêtre, rho, signif)
    # + lecture directionnelle
    # + régression retenue (R2 ajusté)
    # + convergence inter-sites.
  # Assemblé par relecture des CSV champions/régression/comparaison déjà ecrits -> tableau_resultats_MCD43A4.csv
  {
    ord_ph <- c("SOS1", "POS1", "EOS1", "LOS1", "PB1", "CB1", "SOS2", "POS2", "PB2", "DLOS2", "CB2", "CBan")
    lab_ph <- c(
      SOS1 = "SOS1",
      POS1 = "POS2",
      EOS1 = "EOS2",
      SOS2 = "SOS2",
      POS2 = "POS2",
      LOS1 = "LOS2",
      DLOS2 = "DLOS2",
      PB1 = "PB1",
      PB2 = "PB2",
      CB1 = "CB1",
      CB2 = "CB2",
      CBan = "CBan")
    typ_ph <- c(
      SOS1 = "date",
      POS1 = "date",
      EOS1 = "date",
      SOS2 = "date",
      POS2 = "date",
      LOS1 = "duree",
      DLOS2 = "duree",
      PB1 = "niveau",
      PB2 = "niveau",
      CB1 = "niveau",
      CB2 = "niveau",
      CBan = "niveau")
    site_lib <- c(LAFAGE = "La Fage", MERLE = "Merle")
    est_sig <- function(s) !(is.na(s) || s %in% c("NS", ""))
    cmp_t <- cmp
    
    convergence <- function(ph) {
      if (is.null(cmp_t) || is.null(cmp_t$convergence))
        return(NA_character_)
      r <- cmp_t$convergence[cmp_t$pheno == ph]
      if (length(r) == 0L) return("aucun site")
      r[1]
    }
    lecture_dir <- function(ph, vr, fen, rho) {
      t <- typ_ph[[ph]]; rho <- as.numeric(rho)
      if (t == "date") {
        sens <- if (rho < 0) "avance"
        else "recule"
      } else if (t == "duree") {
        sens <- if (rho > 0) "s'allonge"
        else "se raccourcit"
      } else {
        sens <- if (rho > 0) "augmente"
        else "diminue"
      }
      sprintf("%s %s quand %s (%s) augmente", lab_ph[[ph]], sens, lib_var1(vr), lib_fen1(fen))
    }
    
    ch_by <- list()
    for (sc in SITES) {
      ch_by[[sc]] <- resultats[[sc]]$champions
    }
    
    lignes <- list()
    for (ph in ord_ph) {
      cv_ph <- convergence(ph)
      for (sc in SITES) {
        ch <- ch_by[[sc]]
        cr <- if (!is.null(ch)) ch[ch$pheno == ph, , drop = FALSE]
        else NULL
        ns <- is.null(cr) || !nrow(cr) || is.na(cr$variable[1]) || !est_sig(cr$signif[1])
        if (ns) {
          champ_s <- "NS"
          rho_s <- NA_real_
          sig_s <- "NS"
          nch <- NA_integer_
          lec <- ""
        } else {
          champ_s <- sprintf("%s, %s", lib_var1(cr$variable[1]), lib_fen1(cr$fenetre[1]))
          rho_s <- cr$rho[1]
          sig_s <- cr$signif[1]
          nch <- cr$n[1]
          lec <- lecture_dir(ph, cr$variable[1], cr$fenetre[1], cr$rho[1])
        }
        lignes[[length(lignes) + 1]] <- data.frame(
          pheno = ph,
          site = unname(site_lib[sc]),
          champion = champ_s,
          rho = rho_s,
          signif = sig_s,
          n_champ = nch,
          lecture = lec,
          convergence_inter_sites = cv_ph,
          stringsAsFactors = FALSE)
      }
    }
    tab_res <- do.call(rbind, lignes)
    tab_res$pheno <- vapply(tab_res$pheno, lib_pheno1, character(1))
    ENTETES_TAB <- c(
      pheno = "Métrique phénologique",
      site = "Site",
      champion = "Meilleur prédicteur (variable, fenêtre)",
      rho = "rho de Spearman",
      signif = "Significativité",
      n_champ = "Effectif (n)",
      lecture = "Interprétation",
      convergence_inter_sites = "Convergence inter-sites")
    names(tab_res) <- ifelse(names(tab_res) %in% names(ENTETES_TAB), unname(ENTETES_TAB[names(tab_res)]), names(tab_res))
    readr::write_excel_csv2(tab_res, file.path(DIR_SORTIE, "tableau_resultats_MCD43A4.csv"), na = "")
  }
  
  FONT_FIG <- if (requireNamespace("systemfonts", quietly = TRUE) && "Arial" %in% systemfonts::system_fonts()$family) "Arial" else "sans"
  
  # 6. Datasat global + corrélation unifiées
  FEN_MOIS <- list(
    annuel=1:12,
    S1=1:6,
    S2=7:12,
    T1=1:3,
    T2=4:6,
    T3=7:9,
    T4=10:12,
    B1=1:2,
    B2=3:4,
    B3=5:6,
    B4=7:8,
    B5=9:10,
    B6=11:12,
    M1=1,
    M2=2,
    M3=3,
    M4=4,
    M5=5,
    M6=6,
    M7=7,
    M8=8,
    M9=9,
    M10=10,
    M11=11,
    M12=12)
  FEN_LIB <- LIB_FEN
  etoi <- function(p)
    if (is.na(p)) ""
  else if (p < 0.001) "***"
  else if (p < 0.01) "**"
  else if (p < 0.05) "*"
  else ""
  doy_mois <- function(d)
    if (!is.finite(d)) NA_integer_
  else findInterval(d, c(31,59,90,120,151,181,212,243,273,304,334)) + 1L
  parse_fen <- function(col) {
    b <- sub("_mean$", "", col)
    sub("^[^_]*_", "", b) }
  parse_var <- function(col) sub("_.*$", "", col)
  periode_metrique <- function(df) {
    bornes <- function(col) {
      if (!(col %in% names(df)))
        return(c(NA_integer_, NA_integer_))
      v <- df[[col]][is.finite(df[[col]])]
      if (!length(v))
        return(c(NA_integer_, NA_integer_))
      c(doy_mois(min(v)), doy_mois(max(v)))
    }
    s1 <- bornes("SOS1")
    p1 <- bornes("POS1")
    e1 <- bornes("EOS1")
    s2 <- bornes("SOS2")
    p2 <- bornes("POS2")
    span <- function(a, b)
      if (is.na(a) || is.na(b)) integer(0)
    else if (a <= b) a:b
    else c(a:12, 1:b)
    list(
      SOS1=span(s1[1],s1[2]),
      POS1=span(p1[1],p1[2]),
      EOS1=span(e1[1],e1[2]),
      SOS2=span(s2[1],s2[2]),
      POS2=span(p2[1],p2[2]),
      LOS1=span(s1[1], e1[2]),
      PB1=span(s1[1],e1[2]),
      CB1=span(s1[1],p1[2]),
      PB2=span(s2[1],p2[2]),
      DLOS2=span(s2[1],p2[2]),
      CB2=span(s2[1],p2[2]),
      CBan=1:12)
  }
  est_fortuit <- function(metrique, fen, per) { # TRUE si la metrique ne tombe pas dans la fenêtre
    mm <- per[[metrique]]; moi <- FEN_MOIS[[fen]]
    if (is.null(mm) || length(mm) == 0L || is.null(moi))
      return(NA)
    length(intersect(mm, moi)) == 0L
  }
  
  # 3.4 dataset global : ensemble reformaté
  lib2 <- c(LAFAGE = "La Fage", MERLE = "Merle")
  dg <- ensemble
  ren <- character(0)
  VAR_FULL <- LIB_VAR
  for (cln in clim) {
    fn <- parse_fen(cln)
    vc <- parse_var(cln)
  vlab <- ifelse(is.na(VAR_FULL[vc]), vc, unname(VAR_FULL[vc]))
  ren[cln] <- sprintf("%s - %s", vlab, ifelse(is.na(FEN_LIB[fn]), fn, unname(FEN_LIB[fn]))) }
  names(dg)[match(names(ren), names(dg))] <- unname(ren)
  dg <- dg[, c("site", "year", intersect(phen, names(dg)), unname(ren)), drop = FALSE]
  names(dg)[1:2] <- c("Site", "Year")
  dg$Site <- ifelse(is.na(lib2[dg$Site]), dg$Site, unname(lib2[dg$Site]))
  ENTETES_PH <- LIB_PHENO
  names(dg) <- ifelse(names(dg) %in% names(ENTETES_PH), unname(ENTETES_PH[names(dg)]), names(dg))
  names(dg)[names(dg) == "Year"] <- "Année"
  readr::write_excel_csv2(dg, file.path(DIR_SORTIE, "dataset_global_MCD43A4.csv"), na = "")
  
  # 3.5 corrélation pheno et pheno
  PP_GARDE <- character(0)
  cor_pp <- function(df) {
    rr <- list()
    for (i in seq_along(phen))
      for (j in seq_along(phen))
        if (i < j) {
      if (!all(c(phen[i], phen[j]) %in% PP_GARDE)) next
      x <- df[[phen[i]]]
      y <- df[[phen[j]]]
      kp <- is.finite(x) &
        is.finite(y)
      if (sum(kp) < 10L || stats::sd(x[kp]) == 0 || stats::sd(y[kp]) == 0) next
      ct <- suppressWarnings(stats::cor.test(x[kp], y[kp], method = "spearman", exact = FALSE))
      if (is.null(ct)) next
      rr[[length(rr) + 1L]] <- data.frame(
        m1 = phen[i],
        m2 = phen[j],
        n = sum(kp),
        rho = unname(ct$estimate),
        p_value = ct$p.value,
        stringsAsFactors = FALSE)
    }
    if (length(rr) == 0L) return(NULL)
    out <- dplyr::bind_rows(rr); out$p_adj_BH <- stats::p.adjust(out$p_value, method = "BH")
    out
  }
  
  # 3.6 CSV unique des 4 familles, significatives seulement
  lignes <- list()
  add_pc <- function(echelle, cl_long, per) {
    cc <- cl_long[!is.na(cl_long$p_adj_BH) & cl_long$p_adj_BH < 0.05, , drop = FALSE]
    for (k in seq_len(nrow(cc))) {
      fn <- parse_fen(cc$bioclim[k])
      lignes[[length(lignes) + 1L]] <<- data.frame(
        echelle = echelle, type = "pheno_climat",
        metrique_y = cc$pheno[k],
        variable_x = parse_var(cc$bioclim[k]),
        fenetre = ifelse(is.na(FEN_LIB[fn]), fn, unname(FEN_LIB[fn])),
        rho = round(cc$rho[k], 3),
        p_adj_BH = signif(cc$p_adj_BH[k], 3),
        etoiles = etoi(cc$p_adj_BH[k]),
        fortuit = ifelse(isTRUE(est_fortuit(cc$pheno[k], fn, per)), "X", ""),
        stringsAsFactors = FALSE)
    }
  }
  add_pp <- function(echelle, pp) {
    if (is.null(pp)) return(invisible())
    cc <- pp[!is.na(pp$p_adj_BH) & pp$p_adj_BH < 0.05, , drop = FALSE]
    for (k in seq_len(nrow(cc)))
      lignes[[length(lignes) + 1L]] <<- data.frame(
        echelle = echelle, type = "pheno_pheno",
        metrique_y = cc$m1[k],
        variable_x = cc$m2[k],
        fenetre = NA_character_,
        rho = round(cc$rho[k], 3),
        p_adj_BH = signif(cc$p_adj_BH[k], 3),
        etoiles = etoi(cc$p_adj_BH[k]),
        fortuit = "", stringsAsFactors = FALSE)
  }
  for (sx in names(resultats)) {
    add_pc(sx, resultats[[sx]]$cor_long, periode_metrique(resultats[[sx]]$tab1))
    add_pp(sx, cor_pp(resultats[[sx]]$tab1))
  }
  add_pc("global", cp_z, periode_metrique(ensemble))
  add_pp("global", cor_pp(ensemble_z))
  cor_tout <- dplyr::bind_rows(lignes)
  if (nrow(cor_tout) > 0L) cor_tout <- cor_tout[order(
    cor_tout$echelle,
    cor_tout$type,
    cor_tout$metrique_y,
    -abs(cor_tout$rho)), , drop = FALSE]
  if (nrow(cor_tout) > 0L) {
    map_ech <- c(LAFAGE = "La Fage", MERLE = "Merle", global = "Ensemble des deux sites")
    cor_tout$echelle <- ifelse(cor_tout$echelle %in% names(map_ech), unname(map_ech[cor_tout$echelle]), cor_tout$echelle)
    est_pp <- cor_tout$type == "pheno_pheno"
    cor_tout$type <- ifelse(est_pp, "Phéno-phéno", "Phéno-climat")
    cor_tout$metrique_y <- vapply(cor_tout$metrique_y, lib_pheno1, character(1))
    cor_tout$variable_x <- ifelse(
      est_pp,
      vapply(cor_tout$variable_x, lib_pheno1, character(1)),
      vapply(cor_tout$variable_x, lib_var1, character(1)))
  }
  ENTETES_COR <- c(
    echelle = "Échelle (site ou ensemble)",
    type = "Type de relation",
    metrique_y = "Métrique phénologique (Y)",
    variable_x = "Variable climatique (X)",
    fenetre = "Fenêtre temporelle",
    rho = "rho de Spearman",
    p_adj_BH = "p-value ajustée (Benjamini-Hochberg)",
    etoiles = "Seuil de significativité",
    fortuit = "Hors fenêtre phénologique (fortuit)")
  names(cor_tout) <- ifelse(names(cor_tout) %in% names(ENTETES_COR), unname(ENTETES_COR[names(cor_tout)]), names(cor_tout))
  readr::write_excel_csv2(cor_tout, file.path(DIR_SORTIE, "resultats_correlations_MCD43A4.csv"), na = "")
  
  # 3.7 matrices pheno x pheno (rho) : par site + globale
  ecrire_matrice <- function(pp, echelle) {
    M <- matrix(NA_real_, length(phen), length(phen), dimnames = list(phen, phen))
    if (!is.null(pp))
      for (k in seq_len(nrow(pp))) {
        M[pp$m1[k], pp$m2[k]] <- pp$rho[k]
        M[pp$m2[k], pp$m1[k]] <- pp$rho[k] }
    diag(M) <- 1
    df <- data.frame(metrique = phen, round(M, 3), check.names = FALSE)
    # readr::write_csv(df, file.path(DIR_SORTIE, sprintf("matrice_pheno_pheno_%s_MCD43A4.csv", échelle)), na = "")
  }
  for (sx in names(resultats)) ecrire_matrice(cor_pp(resultats[[sx]]$tab1), sx)
  ecrire_matrice(cor_pp(ensemble_z), "global")
  
  # 7. Figures par corrélation significatives non fortuites
    # difference de pente Fage vs Merle :
      # test de Welch sur les pentes de deux régressions lm(y ~ x)
      # separees par site (variances résiduelles inégales autorisees).
      # t = (b_F - b_M) / sqrt(se_F^2 + se_M^2), ddl Welch-Satterthwaite.
      # Remplace l'interaction x:site (qui supposait une variance commune aux deux sites).
      # Renvoie la p brute, affichée en etoiles dans la colonne Pentes diff.
  pente_diff <- function(ph, vr) {
    if (!(ph %in% names(ensemble)) || !(vr %in% names(ensemble)))
      return(NA_real_)
    d <- ensemble[is.finite(ensemble[[ph]]) & is.finite(ensemble[[vr]]), c(ph, vr, "site"), drop = FALSE]
    names(d) <- c("y", "x", "site")
    fa <- d[d$site == "LAFAGE", ]
    me <- d[d$site == "MERLE", ]
    if (nrow(fa) < 4L || nrow(me) < 4L)
      return(NA_real_)
    ca <- stats::coef(summary(stats::lm(y ~ x, data = fa)))
    cb <- stats::coef(summary(stats::lm(y ~ x, data = me)))
    if (is.null(ca) || is.null(cb) || !("x" %in% rownames(ca)) || !("x" %in% rownames(cb)))
      return(NA_real_)
    ba <- ca["x", "Estimate"]
    sa <- ca["x", "Std. Error"]
    bb <- cb["x", "Estimate"]
    sb <- cb["x", "Std. Error"]
    den <- sqrt(sa^2 + sb^2)
    if (!is.finite(den) || den == 0)
      return(NA_real_)
    tval <- (ba - bb) / den
    dff <- (sa^2 + sb^2)^2 / (sa^4 / (nrow(fa) - 2) + sb^4 / (nrow(me) - 2))
    if (!is.finite(dff) || dff <= 0)
      return(NA_real_)
    2 * stats::pt(-abs(tval), dff)
  }
  
  if (requireNamespace("patchwork", quietly = TRUE)) {
    DIR_FIG <- file.path(DIR_SORTIE, "figures_correlations")
    dir.create(DIR_FIG, showWarnings = FALSE)
    STYLE_FIG <- "marges"
    unlink(list.files(DIR_FIG, pattern = "\\.png$", full.names = TRUE))
    COL_SITE <- c(LAFAGE = "#0072B2", MERLE = "#D55E00") # mêmes couleurs que les figures de 02_bioclimat.R
    LAB_SITE <- c(LAFAGE = "La Fage", MERLE = "Le Merle")
    # Titres qui donnent le résultat, pour les figures reprises dans le README (clé : phénométrique|variable climatique)
    TITRES_RESULTAT <- c("SOS1|T_M3_mean" = "Le printemps démarre plus tôt quand mars est plus chaud") # à adapter : libellés (doublon de LIB_SITE l. 204)
    pp_glob <- cor_pp(ensemble_z)
    # p ajustees BH par site (pheno x climat ET pheno x pheno) -> etoiles par site dans le sous-titre
    PSITE <- lapply(resultats, function(R) {
      cl <- R$cor_long
      pp <- cor_pp(R$tab1)
      k <- character(0)
      v <- numeric(0)
      if (!is.null(cl)) {
        k <- c(k, paste(cl$pheno, cl$bioclim))
        v <- c(v, cl$p_adj_BH) }
      if (!is.null(pp)) {
        k <- c(k, paste(pp$m1, pp$m2), paste(pp$m2, pp$m1))
        v <- c(v, pp$p_adj_BH, pp$p_adj_BH) }
      vv <- as.list(v)
      names(vv) <- k
      vv
    })
    etoi_site <- function(sx, a, b) {
      m <- PSITE[[sx]]
      p <- m[[paste(a, b)]]
      if (is.null(p)) p <- m[[paste(b, a)]]
      if (is.null(p) || is.na(p)) ""
      else etoi(p) }
    fig_inset <- function(xcol, ycol, xlab, ylab, rho_g, eg, fichier) {
      if (!(xcol %in% names(ensemble)) || !(ycol %in% names(ensemble)))
        return(invisible())
      d <- ensemble[is.finite(ensemble[[xcol]]) & is.finite(ensemble[[ycol]]), c(xcol, ycol, "site"), drop = FALSE]
      names(d) <- c("x", "y", "site")
      if (nrow(d) < 6L)
        return(invisible())
      ylab <- lib_axe(ycol)
      xlab <- lib_axe(xcol)
      rho_brut <- suppressWarnings(stats::cor(d$x, d$y, method = "spearman", use = "complete.obs"))
      if (identical(STYLE_FIG, "marges")) {
        lims_x <- range(d$x, na.rm = TRUE)
        lims_y <- range(d$y, na.rm = TRUE)
        ex <- 0.04 * diff(lims_x)
        ey <- 0.04 * diff(lims_y)
        lims_x <- lims_x +
          c(-ex, ex)
        lims_y <- lims_y +
          c(-ey, ey)
        rho_site <- vapply(names(COL_SITE), function(sx) {
          z <- d[d$site == sx, , drop = FALSE]
          if (nrow(z) >= 6L) suppressWarnings(stats::cor(z$x, z$y, method = "spearman", use = "complete.obs"))
          else NA_real_ }, numeric(1))
        st_site <- vapply(names(rho_site), function(sx) etoi_site(sx, xcol, ycol), character(1))
        fmt_rho <- function(r, st) trimws(sprintf("rho = %s %s", formatC(r, format = "f", digits = 2, decimal.mark = ","), st))
        welch_pertinent <- any(nzchar(st_site)) # Welch seulement si >= 1 site significatif
        pw <- if (welch_pertinent) pente_diff(ycol, xcol)
        else NA_real_
        lig_welch <- if (!welch_pertinent) ""
        else if (is.na(pw)) "Différence de pente (Welch) : indisponible."
        else trimws(sprintf("différence de pente entre sites (Welch) : p = %s %s", formatC(pw, format = "f", digits = 3, decimal.mark = ","), etoi(pw)))
        SUB_BR <- if (HAS_GGTEXT) "<br>"
        else "\n"
        sub_lignes <- c(
          sprintf("Deux sites réunis, centrés-réduits par site : %s ; %s seule : %s ; %s seul : %s", fmt_rho(rho_g, eg), LAB_SITE[["LAFAGE"]], fmt_rho(rho_site[["LAFAGE"]], st_site[["LAFAGE"]]), LAB_SITE[["MERLE"]], fmt_rho(rho_site[["MERLE"]], st_site[["MERLE"]])),
          lig_welch)
        sub_lignes <- sub_lignes[nzchar(sub_lignes)] # retiré la ligne Welch si non pertinente
        sub_txt <- paste(sub_lignes, collapse = SUB_BR) # chaque rho + le Welch sur sa propre ligne
        dyc <- desc_correle(ycol); dxc <- desc_correle(xcol)
        cap <- paste(paste(strwrap(dyc[["long"]], width = 135), collapse = "\n"), paste(strwrap(dxc[["long"]], width = 135), collapse = "\n"), "Corrélations de Spearman, p ajustées par Benjamini-Hochberg : * p < 0,05 ; ** p < 0,01 ; *** p < 0,001.", sep = "\n")
        cle_titre <- paste(ycol, xcol, sep = "|")
        titre_fig <- if (cle_titre %in% names(TITRES_RESULTAT)) TITRES_RESULTAT[[cle_titre]] else sprintf("%s selon %s", ylab, xlab)
        fit_c <- stats::lm(y ~ x + site, data = d)
        sites_sig <- names(st_site)[!is.na(st_site) & nzchar(st_site)] # sites a corrélation significative
        d_sig <- d[d$site %in% sites_sig, , drop = FALSE]
        couche_site <- if (nrow(d_sig)) ggplot2::geom_smooth(data = d_sig, ggplot2::aes(group = site), method = "lm", se = FALSE, formula = y ~ x, linewidth = 0.7)
        else NULL
        couche_commune <- if (nzchar(eg) && !is.null(fit_c) && !is.na(coef(fit_c)["x"])) ggplot2::geom_abline(intercept = mean(d$y) - coef(fit_c)[["x"]] * mean(d$x), slope = coef(fit_c)[["x"]], color = "grey15", linewidth = 1.1, alpha = 0.55)
        else NULL
        g <- ggplot2::ggplot(d, ggplot2::aes(x, y, color = site)) +
          ggplot2::geom_point(size = 1.8, alpha = 0.7) +
          couche_commune +
          couche_site +
          ggplot2::scale_color_manual(values = COL_SITE, labels = LAB_SITE) +
          ggplot2::coord_cartesian(xlim = lims_x, ylim = lims_y) +
          ggplot2::labs(title = paste(strwrap(sub("selon ([[:upper:]])", "selon \\L\\1", titre_fig, perl = TRUE), width = 80), collapse = "\n"),
            subtitle = sub_txt,
            x = xlab,
            y = ylab,
            color = NULL,
            caption = cap) +
          theme_pheno(11, FONT_FIG) +
          ggplot2::theme(
            plot.title.position = "plot",
            plot.caption.position = "plot",
            legend.position = "top",
            legend.justification = "left",
            panel.grid.minor = ggplot2::element_blank(),
            panel.grid.major = ggplot2::element_line(color = "grey90", linewidth = 0.3),
            plot.title = ggplot2::element_text(face = "bold", size = 13),
            plot.subtitle = elem_sous_titre(9, "grey35"),
            plot.caption = ggplot2::element_text(size = 7.5, color = "grey45", hjust = 0),
            plot.background = ggplot2::element_rect(fill = "white", colour = NA))
        suppressWarnings(ggplot2::ggsave(fichier, g, width = 8, height = 6.0, dpi = 300, bg = "white"))
        return(invisible())
      }
      g <- ggplot2::ggplot(d, ggplot2::aes(x, y, color = site)) +
        ggplot2::geom_point(size = 1.6, alpha = 0.45) +
        ggplot2::geom_smooth(method = "lm", se = FALSE, formula = y ~ x, color = "grey15", linewidth = 1.1) +
        ggplot2::scale_color_manual(values = COL_SITE, labels = LAB_SITE) +
        ggplot2::coord_cartesian(clip = "off") +
        ggplot2::labs(title = sprintf("%s vs %s", ylab, xlab), subtitle = sprintf("droite = ensemble brut (rho = %.2f) ; intra-site z-score rho = %.2f %s ; detail par site en encart", rho_brut, rho_g, eg), x = xlab, y = ylab, color = NULL) +
        theme_pheno(11) +
        ggplot2::theme(
          text = ggplot2::element_text(family = FONT_FIG),
          legend.position = "bottom",
          plot.title = ggplot2::element_text(face = "bold"),
          plot.subtitle = elem_sous_titre(8, "grey30"),
          panel.grid.minor = ggplot2::element_blank())
      # callout le long de la droite ensemble : chaque encart est ancre au point de la droite globale correspondant a la moyenne y du site (site au y le plus eleve -> bande haute
      # l'autre -> bande basse), relie par un trait pointille.
      sites_ok <- Filter(function(sx) sum(d$site == sx & is.finite(d$x) & is.finite(d$y)) >= 6L, names(COL_SITE))
      if (length(sites_ok)) {
        fit <- stats::lm(y ~ x, data = d)
        a0 <- unname(stats::coef(fit)[1])
        b0 <- unname(stats::coef(fit)[2])
        xr0 <- range(d$x, na.rm = TRUE)
        yr0 <- range(d$y, na.rm = TRUE)
        Rx <- diff(xr0)
        Ry <- diff(yr0)
        if (!is.finite(Rx) || Rx == 0) Rx <- 1
        if (!is.finite(Ry) || Ry == 0) Ry <- 1
        npcx <- function(xx) (xx - (xr0[1] - 0.05 * Rx)) / (1.1 * Rx)
        datx <- function(nx) (xr0[1] - 0.05 * Rx) + nx * 1.1 * Rx
        daty <- function(ny) (yr0[1] - 0.05 * Ry) + ny * 1.1 * Ry
        ymean <- vapply(sites_ok, function(sx) mean(d$y[d$site == sx], na.rm = TRUE), numeric(1))
        sites_ord <- sites_ok[order(ymean, decreasing = TRUE)]
        wenc <- 0.30
        henc <- 0.27
        placements <- list()
        for (ii in seq_along(sites_ord)) {
          sx <- sites_ord[ii]
          ds <- d[d$site == sx, , drop = FALSE]
          my <- mean(ds$y, na.rm = TRUE)
          x1 <- if (is.finite(b0) && b0 != 0) (my - a0) / b0
          else stats::median(ds$x, na.rm = TRUE)
          if (!is.finite(x1)) x1 <- stats::median(ds$x, na.rm = TRUE)
          x1 <- min(max(x1, xr0[1]), xr0[2])
          cx <- npcx(x1)
          left <- min(max(cx - wenc / 2, 0.02), 0.98 - wenc)
          upper <- (ii == 1L); bottom <- if (upper) 0.66
          else 0.05
          anchy <- if (upper) bottom
          else (bottom + henc)
          placements[[ii]] <- list(
            sx = sx,
            ds = ds,
            po = c(left, bottom, left + wenc, bottom + henc),
            seg = c(datx(left + wenc / 2), daty(anchy), x1, my))
        }
        for (pl in placements) {
          g <- g +
            ggplot2::annotate(
              "segment",
              x = pl$seg[1],
              xend = pl$seg[3],
              y = pl$seg[2],
              yend = pl$seg[4],
              color = COL_SITE[[pl$sx]],
              linewidth = 0.4,
              linetype = "dashed")
        }
        for (pl in placements) {
          ds <- pl$ds; sx <- pl$sx
          rs <- suppressWarnings(stats::cor(ds$x, ds$y, method = "spearman", use = "complete.obs"))
          pin <- ggplot2::ggplot(ds, ggplot2::aes(x, y)) +
            ggplot2::geom_point(color = COL_SITE[[sx]], size = 1.1, alpha = 0.9) +
            ggplot2::geom_smooth(method = "lm", se = FALSE, formula = y ~ x, color = COL_SITE[[sx]], linewidth = 0.6) +
            ggplot2::labs(title = sprintf("%s (rho = %.2f)", LAB_SITE[[sx]], rs)) +
            theme_pheno(7) +
            ggplot2::theme(
              plot.title = ggplot2::element_text(size = 7, face = "bold", color = COL_SITE[[sx]]),
              plot.background = ggplot2::element_rect(fill = "white", color = COL_SITE[[sx]], linewidth = 0.7),
              panel.background = ggplot2::element_rect(fill = "white", color = NA),
              panel.grid = ggplot2::element_blank(),
              axis.title = ggplot2::element_blank(),
              axis.text = ggplot2::element_text(size = 5),
              plot.margin = ggplot2::margin(2, 3, 2, 2))
          g <- g + patchwork::inset_element(pin, left = pl$po[1], bottom = pl$po[2], right = pl$po[3], top = pl$po[4])
        }
      }
      suppressWarnings(ggplot2::ggsave(fichier, g, width = 7, height = 6, dpi = 300, bg = "white"))
    }
    faits <- character(0)
    tracer_pc <- function(cl_long, per) {
      cc <- cl_long[!is.na(cl_long$p_adj_BH) & cl_long$p_adj_BH < 0.05, , drop = FALSE]
      for (k in seq_len(nrow(cc))) {
        fn <- parse_fen(cc$bioclim[k])
        if (!identical(est_fortuit(cc$pheno[k], fn, per), FALSE)) next
        key <- paste("pc", cc$pheno[k], cc$bioclim[k]); if (key %in% faits) next
        faits[[length(faits)+1L]] <<- key
        gk <- cp_z[cp_z$pheno == cc$pheno[k] & cp_z$bioclim == cc$bioclim[k], , drop = FALSE]
        rg <- if (nrow(gk)) gk$rho[1]
        else cc$rho[k]
        eg <- if (nrow(gk)) etoi(gk$p_adj_BH[1])
        else etoi(cc$p_adj_BH[k])
        xlab <- lib_clim_full(cc$bioclim[k])
        ylab <- lib_pheno1(cc$pheno[k])
        fig_inset(
          cc$bioclim[k],
          cc$pheno[k],
          xlab,
          ylab,
          rg,
          eg,
          file.path(DIR_FIG, sprintf("%s__%s.png", cc$pheno[k], sub("_mean$", "", cc$bioclim[k]))))
      }
    }
    tracer_pp <- function(pp) {
      if (is.null(pp))
        return(invisible())
      cc <- pp[!is.na(pp$p_adj_BH) & pp$p_adj_BH < 0.05, , drop = FALSE]
      for (k in seq_len(nrow(cc))) {
        key <- paste("pp", cc$m1[k], cc$m2[k])
        if (key %in% faits) next
        faits[[length(faits)+1L]] <<- key
        gk <- pp_glob[pp_glob$m1 == cc$m1[k] & pp_glob$m2 == cc$m2[k], , drop = FALSE]
        rg <- if (nrow(gk)) gk$rho[1]
        else cc$rho[k]
        eg <- if (nrow(gk)) etoi(gk$p_adj_BH[1])
        else etoi(cc$p_adj_BH[k])
        fig_inset(
          cc$m2[k],
          cc$m1[k],
          lib_pheno1(cc$m2[k]),
          lib_pheno1(cc$m1[k]),
          rg,
          eg,
          file.path(DIR_FIG, sprintf("%s__%s.png", cc$m1[k], cc$m2[k])))
      }
    }
    tracer_pc(cp_z, periode_metrique(ensemble)); tracer_pp(pp_glob)
    
    # 8. Significatif à un site mais pas à l'ensemble :
      # pour chaque site : associations significatives au site (p_adj_BH < 0.05) ET non significatives a l'ensemble z-score, non fortuites. Dossier sépare.
    faits_s <- character(0)
    liste_s <- list()
    pe_pc <- function(ph, cl) {
      g <- cp_z[cp_z$pheno == ph & cp_z$bioclim == cl, , drop = FALSE]
      if (nrow(g)) g$p_adj_BH[1]
      else NA_real_ }
    pe_pp <- function(m1, m2) {
      g <- pp_glob[pp_glob$m1 == m1 & pp_glob$m2 == m2, , drop = FALSE]
      if (nrow(g)) g$p_adj_BH[1]
      else NA_real_ }
    sig_ens <- function(p) (!is.na(p) && p < 0.05)
    tracer_pc_s <- function(cl_long, per, scope) {
      cc <- cl_long[!is.na(cl_long$p_adj_BH) & cl_long$p_adj_BH < 0.05, , drop = FALSE] # significatif au site
      for (k in seq_len(nrow(cc))) {
        pe <- pe_pc(cc$pheno[k], cc$bioclim[k])
        if (sig_ens(pe)) next # exclu si déjà significatif à l'ensemble
        fn <- parse_fen(cc$bioclim[k])
        if (!identical(est_fortuit(cc$pheno[k], fn, per), FALSE)) next
        key <- paste("pc", cc$pheno[k], cc$bioclim[k])
        if (key %in% faits_s) next
        faits_s[[length(faits_s)+1L]] <<- key
        gk <- cp_z[cp_z$pheno == cc$pheno[k] & cp_z$bioclim == cc$bioclim[k], , drop = FALSE]
        rg <- if (nrow(gk)) gk$rho[1]
        else cc$rho[k]
        eg <- if (nrow(gk)) etoi(gk$p_adj_BH[1])
        else etoi(cc$p_adj_BH[k])
        liste_s[[length(liste_s)+1L]] <<- data.frame(
          site = scope,
          type = "pheno_climat",
          metrique_y = cc$pheno[k],
          variable_x = parse_var(cc$bioclim[k]),
          fenetre = parse_fen(cc$bioclim[k]),
          rho_site = round(cc$rho[k], 3),
          p_adj_site = round(cc$p_adj_BH[k], 3),
          rho_ensemble = round(rg, 3),
          p_adj_ensemble = round(pe, 3),
          stringsAsFactors = FALSE)
        xlab <- lib_clim_full(cc$bioclim[k])
        ylab <- lib_pheno1(cc$pheno[k])
        fig_inset(
          cc$bioclim[k],
          cc$pheno[k],
          xlab,
          ylab,
          rg,
          eg,
          file.path(DIR_FIG, sprintf("%s__%s.png", cc$pheno[k], sub("_mean$", "", cc$bioclim[k]))))
      }
    }
    tracer_pp_s <- function(pp, scope) {
      if (is.null(pp)) return(invisible())
      cc <- pp[!is.na(pp$p_adj_BH) & pp$p_adj_BH < 0.05, , drop = FALSE]
      for (k in seq_len(nrow(cc))) {
        pe <- pe_pp(cc$m1[k], cc$m2[k])
        if (sig_ens(pe)) next
        key <- paste("pp", cc$m1[k], cc$m2[k])
        if (key %in% faits_s) next
        faits_s[[length(faits_s)+1L]] <<- key
        gk <- pp_glob[pp_glob$m1 == cc$m1[k] & pp_glob$m2 == cc$m2[k], , drop = FALSE]
        rg <- if (nrow(gk)) gk$rho[1]
        else cc$rho[k]; eg <- if (nrow(gk)) etoi(gk$p_adj_BH[1])
        else etoi(cc$p_adj_BH[k])
        liste_s[[length(liste_s)+1L]] <<- data.frame(
          site = scope,
          type = "pheno_pheno",
          metrique_y = cc$m1[k],
          variable_x = cc$m2[k],
          fenetre = "",
          rho_site = round(cc$rho[k], 3),
          p_adj_site = round(cc$p_adj_BH[k], 3),
          rho_ensemble = round(rg, 3),
          p_adj_ensemble = round(pe, 3),
          stringsAsFactors = FALSE)
        fig_inset(
          cc$m2[k],
          cc$m1[k],
          lib_pheno1(cc$m2[k]),
          lib_pheno1(cc$m1[k]),
          rg,
          eg,
          file.path(DIR_FIG, sprintf("%s__%s.png", cc$m1[k], cc$m2[k])))
      }
    }
    for (sx in names(resultats)) {
      tracer_pc_s(resultats[[sx]]$cor_long, periode_metrique(resultats[[sx]]$tab1), sx)
      tracer_pp_s(cor_pp(resultats[[sx]]$tab1), sx) }
    if (length(liste_s)) {
      tab_s <- dplyr::bind_rows(liste_s)
      tab_s <- tab_s[order(tab_s$metrique_y, -abs(tab_s$rho_site)), , drop = FALSE]
      # readr::write_csv(tab_s, file.path(DIR_SORTIE, "signif_site_pas_ensemble_liste.csv"), na = "")
      # ok("§8 liste -> signif_site_pas_ensemble_liste.csv (%d lignes)", nrow(tab_s))
    }
  }
  
  # 9. Tableau comparatif : phénométrique et variable corrélée
    # rho + etoiles BH par échelle (Fage+Merle / Fage / Merle). Groupe par phénométrique,
    # code affiche une fois par bloc ; une ligne par correlate significatif (>=1 échelle).
  ORD_PH9 <- c("SOS1", "POS1", "EOS1", "LOS1", "PB1", "CB1", "SOS2", "POS2", "PB2", "DLOS2", "CB2", "CBan")
  ech_tidy <- function(cl, pp) {
    L <- list()
    if (!is.null(cl) && nrow(cl)) L[[length(L) + 1L]] <- data.frame(ph = cl$pheno, var = cl$bioclim, rho = cl$rho, p = cl$p_adj_BH, stringsAsFactors = FALSE)
    if (!is.null(pp) && nrow(pp)) L[[length(L) + 1L]] <- data.frame(ph = c(pp$m1, pp$m2), var = c(pp$m2, pp$m1), rho = c(pp$rho, pp$rho), p = c(pp$p_adj_BH, pp$p_adj_BH), stringsAsFactors = FALSE)
    if (!length(L)) NULL else dplyr::bind_rows(L)
  }
  e_glob <- ech_tidy(cp_z, cor_pp(ensemble_z))
  e_laf <- ech_tidy(resultats[["LAFAGE"]]$cor_long, cor_pp(resultats[["LAFAGE"]]$tab1))
  e_mer <- ech_tidy(resultats[["MERLE"]]$cor_long, cor_pp(resultats[["MERLE"]]$tab1))
  p_of <- function(ech, ph, vr) {
    if (is.null(ech))
      return(NA_real_)
    r <- ech$p[ech$ph == ph & ech$var == vr]
    if (length(r)) r[1]
    else NA_real_ }
  cell_of <- function(ech, ph, vr) {
    if (is.null(ech))
      return("")
    i <- which(ech$ph == ph & ech$var == vr)
    if (!length(i)) ""
    else trimws(sprintf("%+.2f %s", ech$rho[i[1]], etoi(ech$p[i[1]]))) }
  GARDER_FV <- c(
    "SOS1|T-T1",
    "SOS1|T-M3",
    "POS1|P-T2",
    "POS1|IA-T2",
    "POS1|T-T2",
    "POS1|SWI-B3",
    "EOS1|IA-T2",
    "LOS1|P-M6",
    "LOS1|IA-M6",
    "PB1|SWI-T2",
    "PB1|P-B2",
    "SOS2|SWI-M9",
    "SOS2|IA-T3",
    "SOS2|P-T3",
    "POS2|IA-T3",
    "PB2|IA-T3",
    "PB2|SWI-M9",
    "CB2|SWI-M9",
    "CBan|IA-annuel")
  RETIRER_FV <- c(
    "POS1|SWI-M8",
    "POS1|SWI-annuel",
    "PB1|SWI-T3",
    "PB1|SWI-B4",
    "CB1|SWI-B4",
    "CB1|SWI-M7",
    "CB1|SWI-M8",
    "CB1|SWI-T3",
    "CB1|P-M6",
    "DLOS2|IAh-T4",
    "DLOS2|IAh-S2",
    "DLOS2|IAh-B5")
  verdict_fv <- function(ph, court) {
    k <- paste(ph, court, sep = "|")
    if (k %in% GARDER_FV) "à garder"
    else if (k %in% RETIRER_FV) "à retirer"
    else ""
  }
  fmt_pdiff <- function(ph, vr) {
    p <- pente_diff(ph, vr)
    if (is.na(p)) ""
    else trimws(sprintf("%.3f %s", p, etoi(p))) } # cellule : p de Welch + etoile
  sig_site <- function(ph, vr) {
    pa <- p_of(e_laf, ph, vr)
    pb <- p_of(e_mer, ph, vr)
    (!is.na(pa) && pa < 0.05) || (!is.na(pb) && pb < 0.05) } # >= 1 site significatif
  lignes9 <- list()
  for (ph in ORD_PH9) {
    rel_det <- {
      fo <- PHENO_FORMULE[ph]
      if (is.na(fo)) pheno_nom(ph)
      else sprintf("%s = %s", pheno_nom(ph), unname(fo)) }
    cands <- unique(c(
      if (!is.null(e_glob)) e_glob$var[e_glob$ph == ph & !is.na(e_glob$p) & e_glob$p < 0.05],
      if (!is.null(e_laf)) e_laf$var[e_laf$ph == ph & !is.na(e_laf$p) & e_laf$p < 0.05],
      if (!is.null(e_mer)) e_mer$var[e_mer$ph == ph & !is.na(e_mer$p) & e_mer$p < 0.05]))
    if (!length(cands)) {
      lignes9[[length(lignes9) + 1L]] <- data.frame(
        Relation = ph,
        `Relation détaillée` = rel_det,
        Variable = "",
        `Variable détaillée` = "",
        `Fage et Merle` = "",
        Fage = "", Merle = "",
        `Pentes diff.` = "",
        `Verdict (FV)` = "",
        check.names = FALSE,
        stringsAsFactors = FALSE)
      next
    }
    cands <- cands[order(vapply(cands, function(v) {
      pv <- p_of(e_glob, ph, v)
      if (is.na(pv)) 1
      else pv }, numeric(1)))]
    for (k in seq_along(cands)) {
      vr <- cands[k]
      dc <- desc_correle(vr)
      lignes9[[length(lignes9) + 1L]] <- data.frame(
        Relation = if (k == 1L) ph
        else "",
        `Relation détaillée` = if (k == 1L) rel_det
        else "",
        Variable = unname(dc[["court"]]),
        `Variable détaillée` = unname(dc[["long"]]),
        `Fage et Merle` = cell_of(e_glob, ph, vr),
        Fage = cell_of(e_laf, ph, vr),
        Merle = cell_of(e_mer, ph, vr),
        `Pentes diff.` = if (sig_site(ph, vr)) fmt_pdiff(ph, vr)
        else "",
        `Verdict (FV)` = verdict_fv(ph, unname(dc[["court"]])),
        check.names = FALSE, stringsAsFactors = FALSE)
    }
  }
  if (length(lignes9)) {
    tab9 <- dplyr::bind_rows(lignes9)
    readr::write_excel_csv2(tab9, file.path(DIR_SORTIE, "tableau_correlations_deux_sites.csv"), na = "")
  }

  if (requireNamespace("patchwork", quietly = TRUE) && exists("fig_inset")) {
    DIR_ROSE <- file.path(DIR_SORTIE, "figures_rose_FV")
    dir.create(DIR_ROSE, showWarnings = FALSE)
    unlink(list.files(DIR_ROSE, pattern = "\\.png$", full.names = TRUE))
    CODE2COL <- stats::setNames(clim, vapply(clim, function(cc) unname(desc_correle(cc)[["court"]]), character(1)))
    n_rose <- 0L
    for (key in GARDER_FV) {
      kk <- strsplit(key, "|", fixed = TRUE)[[1]]
      ph <- kk[1]
      court <- kk[2]
      vr <- if (court %in% names(CODE2COL)) CODE2COL[[court]]
      else NA_character_
      if (is.na(vr) || !(ph %in% names(ensemble)) || !(vr %in% names(ensemble))) {
        next
      }
      gk <- cp_z[cp_z$pheno == ph & cp_z$bioclim == vr, , drop = FALSE] # rho z-score intra (tendance commune)
      rg <- if (nrow(gk)) gk$rho[1]
      else suppressWarnings(stats::cor(ensemble[[vr]], ensemble[[ph]], method = "spearman", use = "complete.obs"))
      eg <- if (nrow(gk)) etoi(gk$p_adj_BH[1])
      else ""
      fig_inset(
        vr,
        ph,
        lib_clim_full(vr),
        lib_pheno1(ph),
        rg,
        # x=climat, y=pheno
        eg,
        file.path(DIR_ROSE, sprintf("%s__%s.png", ph, sub("_mean$", "", vr)))) # <pheno>__<variable>.png
      n_rose <- n_rose + 1L
    }
  }
  
  # 10. Evolution retrospective sur 25 ans :
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    DIR_RETRO <- file.path(DIR_SORTIE, "figures_retrospective")
    dir.create(DIR_RETRO, recursive = TRUE, showWarnings = FALSE)
    COL_CLIM <- "#6a51a3" # violet : distinct des deux couleurs de site
    COL_TEND <- "grey40"
    COL_SITE_RETRO <- c(LAFAGE = "#0072B2", MERLE = "#D55E00")
    etoile_t <- function(p)
      if (!is.finite(p)) ""
    else if (p < 0.001) "***"
    else if (p < 0.01) "**"
    else if (p < 0.05) "*"
    else ""
    UNITE_CLIM <- c(T = "°C", ETP = "mm", P = "mm", SWI = "indice 0-1", SWE = "mm", aridite = "ratio sans unité")
    unite_clim <- function(V) {
      b0 <- sub("_.*$", "", V)
      u <- unname(UNITE_CLIM[b0])
      if (is.na(u)) ""
      else u }
    unite_pheno <- function(ph)
      if (grepl("^(SOS|POS|EOS)", ph)) "jour de l'année"
    else if (grepl("^(LOS|DLOS)", ph)) "jours"
    else if (grepl("^CB", ph)) "u.a., intégrale d'EVI2"
    else "u.a. (EVI2)"
    SUB_BR <- if (HAS_GGTEXT) "<br>"
    else "\n"
    esc_et <- function(s)
      if (HAS_GGTEXT) gsub("*", "\\*", s, fixed = TRUE)
    else s
    CODE2COL <- stats::setNames(clim, vapply(clim, function(cc) unname(desc_correle(cc)[["court"]]), character(1)))
    ROSES_PAR_PH <- list()
    for (key in GARDER_FV) {
      kk <- strsplit(key, "|", fixed = TRUE)[[1]]
      col <- if (kk[2] %in% names(CODE2COL)) CODE2COL[[kk[2]]]
      else NA_character_
      if (!is.na(col)) ROSES_PAR_PH[[kk[1]]] <- unique(c(ROSES_PAR_PH[[kk[1]]], col))
    }
    rows_tr <- list()
    n_retro <- 0L
    ligne_tr <- function(ph, site_label, V, r)
      data.frame(
        metrique = pheno_nom(ph),
        site = site_label,
        variable = lib_clim_full(V),
        n = r$n,
        pente_obs_dec = round(r$po[1] * 10, 3),
        sig_obs = etoile_t(r$po[2]),
        pente_climat_dec = round(r$pc[1] * 10, 3),
        sig_climat = etoile_t(r$pc[2]),
        pente_modele_dec = round(r$b_biv * r$pc[1] * 10, 3),
        R2 = round(r$R2, 3),
        stringsAsFactors = FALSE)
    sig_p <- function(ech, ph, V) {
      p <- p_of(ech, ph, V)
      !is.na(p) && p < 0.05 }
    fig_retro <- function(dd, ph, V, titre, fichier, par_site, col_obs) {
      dd <- dd[is.finite(dd$y) & is.finite(dd$x), , drop = FALSE]
      if (nrow(dd) < 8L)
        return(NULL)
      dd <- dd[order(dd$year), , drop = FALSE]
      rp <- range(dd$y)
      rv <- range(dd$x)
      if (diff(rp) == 0 || diff(rv) == 0)
        return(NULL)
      m <- diff(rv) / diff(rp)
      b <- rv[1] - m * rp[1]
      dd$x_sc <- (dd$x - b) / m
      fit <- stats::lm(y ~ x, data = dd); b_biv <- unname(stats::coef(fit)[2])
      fo <- stats::lm(y ~ year, data = dd)
      fc <- stats::lm(x ~ year, data = dd)
      co_o <- summary(fo)$coefficients; co_c <- summary(fc)$coefficients
      po <- if (nrow(co_o) < 2L) c(NA_real_, NA_real_)
      else c(co_o[2, 1], co_o[2, 4])
      pc <- if (nrow(co_c) < 2L) c(NA_real_, NA_real_)
      else c(co_c[2, 1], co_c[2, 4])
      cfo <- stats::coef(fo)
      cfc <- stats::coef(fc)
      lib_y <- lib_axe(ph)
      lib_x <- lib_clim_full(V)
      u_obs <- unite_pheno(ph)
      u_cli <- unite_clim(V)
      if (par_site) { lib_y <- paste(lib_y, "(centré-réduit)")
      lib_x <- paste(lib_x, "(centré-réduit)")
      u_obs <- "écart-type"
      u_cli <- "écart-type" }
      couches_pts <- if (par_site)
        list(ggplot2::geom_line(
          ggplot2::aes(y = y, color = site, group = site),
          linetype = "dotted",
          linewidth = 0.6,
          alpha = 0.4),
          ggplot2::geom_line(
            ggplot2::aes(y = x_sc, group = site),
            color = COL_CLIM,
            linetype = "dotted",
            linewidth = 0.6,
            alpha = 0.8),
             ggplot2::scale_color_manual(values = COL_SITE_RETRO, labels = LAB_SITE, name = NULL))
      else
        list(ggplot2::geom_line(
          ggplot2::aes(y = y),
          color = col_obs,
          linetype = "dotted",
          linewidth = 0.6),
          ggplot2::geom_line(ggplot2::aes(y = x_sc), color = COL_CLIM, linetype = "dotted", linewidth = 0.6))
      g <- ggplot2::ggplot(dd, ggplot2::aes(x = year)) +
        couches_pts +
        ggplot2::geom_abline(intercept = cfo[1], slope = cfo[2], color = if (par_site) COL_TEND else col_obs, linewidth = 0.9) +
        ggplot2::geom_abline(intercept = (cfc[1] - b) / m, slope = cfc[2] / m, color = COL_CLIM, linewidth = 0.9) +
        ggplot2::scale_x_continuous(breaks = pretty(dd$year), minor_breaks = seq(min(dd$year), max(dd$year), by = 1)) +
        ggplot2::scale_y_continuous(
          name = lib_y,
          sec.axis = ggplot2::sec_axis(stats::as.formula(sprintf("~ . * %.10g + %.10g", m, b)), name = lib_x)) +
        ggplot2::labs(
          title = titre,
          subtitle = sprintf(
            "Phénologie : %s (%s)%sClimat (en violet) : %s (%s)%sTendance par décennie : phénologie %s%s, climat %s%s",
            pheno_nom(ph),
            u_obs, SUB_BR,
            lib_x,
            u_cli,
            SUB_BR,
            formatC(po[1] * 10, format = "f", digits = 2, decimal.mark = ",", flag = "+"),
            esc_et(etoile_t(po[2])),
            formatC(pc[1] * 10, format = "f", digits = 3, decimal.mark = ",", flag = "+"),
            esc_et(etoile_t(pc[2]))),
          x = "Année") +
        theme_pheno(11, FONT_FIG) +
        ggplot2::theme(
          plot.title = ggplot2::element_text(face = "bold"),
          plot.subtitle = elem_sous_titre(8, "grey30"),
          legend.position = if (par_site) "bottom"
          else "none",
          legend.title = ggplot2::element_blank(),
          axis.title.y.right = ggplot2::element_text(color = COL_CLIM),
          axis.text.y.right = ggplot2::element_text(color = COL_CLIM),
          panel.grid.minor.y = ggplot2::element_blank())
      suppressWarnings(ggplot2::ggsave(fichier, g, width = 8, height = 5.4, dpi = 200, bg = "white"))
      list(po = po, pc = pc, b_biv = b_biv, R2 = summary(fit)$r.squared, n = nrow(dd))
    }
    for (ph in ORD_PH9) {
      vars_ph <- ROSES_PAR_PH[[ph]]
      if (is.null(vars_ph)) next
      for (V in vars_ph) {
        if (sig_p(e_glob, ph, V)) {
          ez <- as.data.frame(ensemble_z)
          if (all(c("year", ph, V, "site") %in% names(ez))) {
            dd <- ez[, c("year", ph, V, "site")]
            names(dd) <- c("year", "y", "x", "site")
            dd$site <- factor(dd$site, levels = names(COL_SITE_RETRO))
            r <- fig_retro(dd, ph, V, sprintf(
              "%s, la Fage et le Merle (centré-réduit par site)",
              pheno_nom(ph)),
              file.path(DIR_RETRO, sprintf("retro_%s__%s_commun.png", ph, sub("_mean$", "", V))),
              TRUE,
              NA)
            if (!is.null(r)) {
              rows_tr[[length(rows_tr) + 1L]] <- ligne_tr(ph, "Fage et Merle (z-score)", V, r)
              n_retro <- n_retro + 1L }
          }
        }
        for (sc in SITES) {
          if (!sig_p(if (sc == "LAFAGE") e_laf else e_mer, ph, V)) next
          tb <- resultats[[sc]]$tab1
          if (is.null(tb) || !all(c("year", ph, V) %in% names(tb))) next
          dd <- tb[, c("year", ph, V)]; names(dd) <- c("year", "y", "x")
          r <- fig_retro(
            dd,
            ph,
            V,
            sprintf("%s, %s", pheno_nom(ph), LAB_SITE[[sc]]),
            file.path(DIR_RETRO, sprintf("retro_%s__%s_%s.png", ph, sub("_mean$", "", V), sc)),
            FALSE,
            unname(COL_SITE_RETRO[[sc]]))
          if (!is.null(r)) {
            rows_tr[[length(rows_tr) + 1L]] <- ligne_tr(ph, LAB_SITE[[sc]], V, r)
            n_retro <- n_retro + 1L }
        }
      }
    }
    if (length(rows_tr)) {
      tr_tab <- do.call(rbind, rows_tr)
      readr::write_excel_csv2(tr_tab, file.path(DIR_SORTIE, "tendances_retrospectives_deux_sites.csv"), na = "")
    }
  }
}