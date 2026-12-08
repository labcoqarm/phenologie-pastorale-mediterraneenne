# Phénologie des parcours méditerranéens par télédétection

Chaîne de traitement de mon stage de Master 2 Géomatique (2026) au CEFE-CNRS, équipe FORECAST, dans le cadre du projet CASDAR CAMIN. Elle reconstruit 25 ans de phénologie (2001-2025) de la végétation pastorale sur deux sites, la Fage (Causse du Larzac, 790 m) et le domaine du Merle (Crau, 25 m), puis cherche ce qui, dans le climat, explique ses variations d'une année à l'autre.

![Chaîne de traitement](figures/chaine_traitement.png)

Le schéma est décrit dans `figures/chaine_traitement.dot` et se régénère avec Graphviz : `dot -Tpng -Gdpi=200 figures/chaine_traitement.dot -o figures/chaine_traitement.png`.

## Les quatre scripts

| Script | Langage | Rôle |
|---|---|---|
| `scripts/00_GEE.js` | JavaScript (Google Earth Engine) | Télécharge MCD43A4 (calcul de l'EVI2), MCD12Q2, VNP43IA4, VNP22Q2 et ERA5-Land sur les deux sites, en CSV et en GeoTIFF |
| `scripts/01_phenologie.R` | R | Lisse l'EVI2, extrait les phénométriques des deux cycles et les compare aux produits MCD12Q2 et VIIRS |
| `scripts/02_bioclimat.R` | R | Agrège le climat SAFRAN par fenêtres, calcule l'aridité et les tendances, et compare ERA5-Land à SAFRAN |
| `scripts/03_determinants.R` | R | Corrèle les phénométriques et le climat (Spearman, correction de Benjamini-Hochberg) |

Les scripts R s'enchaînent : 02 ne dépend pas de 01, mais 03 lit leurs deux sorties.

## Méthode

### Acquisition

L'EVI2 est calculé sur les réflectances NBAR de MCD43A4, en gardant les pixels de qualité 0 ou 1. Chaque année est découpée en 46 fenêtres de 8 jours. Dans chaque fenêtre, `qualityMosaic` retient le meilleur pixel et garde sa date réelle d'observation. La valeur du site est la médiane des pixels dont le centre tombe dans l'emprise.

### Phénométriques

Une spline pénalisée (`smooth.spline`, 13 degrés de liberté par an) est ajustée année par année, avec 60 jours de marge de chaque côté pour éviter les ruptures au 1er janvier. Sur la courbe lissée :

- La base hivernale est la moyenne de janvier (et de février à la Fage).
- POS1 est le maximum entre mi-mars et fin août, sauf si un pic plus précoce est assez marqué.
- SOS1 est le dernier franchissement du seuil base + 15 % de l'amplitude avant le pic.
- EOS1 est le premier décrochage de la courbe (premier minimum local de sa dérivée) dans les 60 jours après le pic.
- Le cycle d'automne (SOS2, POS2, DLOS2) est cherché à partir de mi-juillet. Il n'est retenu que si son pic repasse au-dessus de la base.

Les aires (CB1, CB2, CBan) sont approchées par des triangles.

![Métriques d'une année à la Fage](figures/metriques_lafage_2015.png)

### Climat

SAFRAN (Météo-France, maille de 8 km) sert de référence. On en tire la température, les précipitations, l'ETP, l'humidité du sol et l'indice d'aridité P/ETP. Les tendances sont estimées par la pente de Theil-Sen, et leur significativité testée par Mann-Kendall.

### Déterminants

Chaque phénométrique est corrélée à chaque variable climatique, sur 25 fenêtres allant du mois à l'année entière. Le calcul est fait par site, puis sur les deux sites ensemble après centrage-réduction par site.

## Résultats principaux

Le cycle de printemps est plus tardif et plus long à la Fage, en altitude, qu'au Merle :

| | SOS1 (jour) | POS1 (jour) | EOS1 (jour) | LOS1 (jours) |
|---|---|---|---|---|
| La Fage | 82 ± 14 | 158 ± 16 | 186 ± 19 | 103 ± 26 |
| Merle | 56 ± 17 | 117 ± 13 | 141 ± 12 | 85 ± 20 |

Un regain d'automne apparaît presque chaque année (23 ans sur 25 à la Fage, 24 sur 25 au Merle). Au Merle, il pèse près de trois fois plus qu'à la Fage en biomasse cumulée (CB2 de 2,6 contre 1,0). MCD12Q2 l'ignore presque toujours. MCD12Q2 place aussi la fin de saison 48 à 87 jours plus tard que la détection par seuils : il suit le dessèchement résiduel jusqu'en automne, quand l'EOS1 capte la sénescence estivale.

La température annuelle monte d'environ 0,5 °C par décennie sur les deux sites, et le test de Mann-Kendall est significatif. La date de départ du printemps (SOS1) avance quand le mois de mars est plus chaud.

![Température annuelle](figures/temperature_deux_sites.png)

![SOS1 et température de mars](figures/sos1_temperature_mars.png)

## Corrections apportées après le mémoire

En reprenant les scripts, j'ai trouvé deux défauts qui touchent les résultats.

1. Dernière fenêtre de l'année mal datée. La 46e fenêtre de 8 jours déborde sur les jours 1 à 3 de l'année suivante. `00_GEE.js` calculait le jour de l'année de l'image elle-même, si bien qu'un pixel du 2 janvier 2002 était daté du 2 janvier 2001. C'était le cas 22 années sur 25. Le script GEE compte maintenant les jours depuis le 1er janvier de l'année traitée, et `01_phenologie.R` corrige les CSV déjà exportés. L'effet sur les moyennes reste faible (moins de 1 jour sur SOS1, LOS1 et POS2), mais certaines années bougent de 10 jours. Deux corrélations limites changent de statut : le PB1 de la Fage devient lié à l'humidité du sol de juin (rho = 0,64), et le PB2 du Merle n'est plus significatif.
2. Dates de pic MCD12Q2 en demi-jour. La médiane des pixels donne parfois une date en demi-jour, qui ne correspondait à aucun jour de la courbe lissée sous les versions de R antérieures à la 4.3. La valeur d'EVI2 au pic manquait alors 5 à 6 années par site. C'est pourquoi le mémoire n'en compte que 18 et 15. La date est maintenant arrondie au jour inférieur, et la comparaison porte sur 23 et 20 années.

S'y ajoutent des corrections sans effet sur les chiffres :

- Le bootstrap a une graine fixe, donc les intervalles de confiance ne changent plus d'une exécution à l'autre.
- `02_bioclimat.R` lit les extraits SAFRAN par site avant de chercher les fichiers nationaux. Avant, il sautait tout le calcul sans prévenir quand ces fichiers manquaient.
- Les `tryCatch` ont été retirés. J'ai vérifié qu'aucun ne se déclenchait sur ces données. Un fichier manquant arrête désormais le script avec un message explicite.
- Le tableau de synthèse de `03_determinants.R` affichait POS2, EOS2 et LOS2 à la place de POS1, EOS1 et LOS1.
- `02_bioclimat.R` signale quand une source n'a pas d'ETP fournie et que l'ETP de Hargreaves-Samani la remplace.
- Les figures sont en Arial, avec les mois en français.

## Reproduire

1. Ouvrir `phenologie_pastorale.Rproj` dans RStudio.
2. Installer les packages : `install.packages(c("terra", "sf", "dplyr", "tibble", "tidyr", "readr", "stringr", "lubridate", "purrr", "here", "ggplot2", "scales", "tidyterra", "ggspatial", "boot", "Kendall", "ggrepel", "data.table", "patchwork", "gridExtra", "ggtext"))`.
3. Lancer `scripts/01_phenologie.R`, puis `scripts/02_bioclimat.R`, puis `scripts/03_determinants.R`. Les sorties s'écrivent dans `fichiers/01_phenologie`, `fichiers/02_bioclimat` et `fichiers/03_determinants`.

Les données d'entrée sont dans `fichiers/` :

- `00_GEE` contient les exports de Google Earth Engine.
- `vect` contient les emprises des deux sites.
- `02_bioclimat/SIM2_*.csv` contient les extraits SAFRAN des deux mailles.

Pour retélécharger SAFRAN en entier (fichiers `QUOT_SIM2_*.csv.gz` sur meteo.data.gouv.fr, 3 Go), il faut les déposer dans `fichiers/meteoData/` et supprimer les extraits. Pour relancer l'acquisition, voir la section suivante.

## Relancer l'acquisition GEE

1. Avoir un compte Google et un projet Cloud enregistré pour Earth Engine (code.earthengine.google.com/register). L'usage non commercial est gratuit ; depuis le 26 septembre 2025, il faut remplir le questionnaire d'éligibilité pour garder l'accès.
2. Charger les emprises des sites comme assets : dans le Code Editor, onglet Assets, NEW, Table upload, Shapefile, avec les fichiers `.shp`, `.shx`, `.dbf` et `.prj` de `fichiers/vect`. Reporter les chemins des assets dans `SITES_CONFIG` et vérifier que le projet Cloud actif est celui qui les contient.
3. Coller `scripts/00_GEE.js` dans un nouveau script du Code Editor. Choisir le produit dans `RUNNER_TO_RUN`, ou `'all'` pour tous ceux cochés dans `RUNNERS_ACTIFS`, puis cliquer sur Run et lancer chaque tâche dans l'onglet Tasks.
4. Télécharger les dossiers `CAMIN_*` créés sur Google Drive et les déposer dans `fichiers/00_GEE/`, sans renommer les fichiers : ce sont les noms qu'attendent les scripts R.

Les CSV sont rapides. Les rasters (une image par année et par site) sont lourds : mieux vaut les lancer par lots. Si le quota mensuel de calcul est épuisé, les tâches continuent plus lentement.

## Données

- MODIS MCD43A4 et MCD12Q2, VIIRS VNP43IA4 et VNP22Q2 : NASA LP DAAC, via Google Earth Engine. Données de la NASA, sans restriction de réutilisation.
- ERA5-Land : Copernicus Climate Change Service, via Google Earth Engine. Licence Copernicus, réutilisation libre avec mention de la source.
- SAFRAN SIM2 quotidien : Météo-France, Licence Ouverte 2.0 (Etalab).

## Auteur

Armand Lecoq, Master Géomatique AgroParisTech, 2026.
