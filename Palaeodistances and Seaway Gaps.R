## GEOL0021 Biodiversity and Macroevolutionary Patterns A - Group Project
## Part 3: Palaegeography to set up the Dispersal Distance Matrices 

## === 
## NOTE: Here the land at each age comes from the PALEOMAP palaeo-coastlines of Kocsis &
## Scotese (2021, Earth-Science Reviews 213:103463; data: Zenodo 7828387, v7.2, CC-BY 4.0), which
## Kocsis & Scotese adjusted to MAXIMUM transgression (from Paleobiology Database marine fossils).
## ===

## Time slices (younger / older boundaries, Ma), each break tied to an event:
##  2.8   Isthmus of Panama (O'Dea et al., 2016)
##  19     Afro-Arabia - Eurasia land bridge
##  33.9   Eocene-Oligocene boundary: West Siberian sea and Turgai Strait become land
##         (Akhmetiev & Beniamovski, 2009; Akhmetiev et al., 2012; Rogl, 1999); Grande Coupure
##         (Hooker et al., 2004)
##  41.03  Lutetian/Bartonian: West Siberian sea cut off from the Arctic, northern land route
##         (Akhmetiev et al., 2012; Akhmetiev & Beniamovski, 2009)
##  48.07  Ypresian/Lutetian: end of the Tethys seaway between India and Asia (Akhmetiev et
##          al., 2012) and start of the West Siberian seaway's closure
##  56     Thulean land bridge between North America and Europe c. 57 and 56 Ma (Brikiatis,
##          2014)
##  63.8   "Middle Danian" (Danian midpoint, ICS 66.0-61.6 Ma): onset of the West Siberian seaway 
##          (Akhmetiev & Beniamovski, 2009) and end of the De Geer route c. 63 Ma (Brikiatis, 2014)

## SETTINGS
pal_args <- grep("^parts=", commandArgs(trailingOnly = TRUE), value = TRUE)
if (length(pal_args)) PALAEO_PARTS <- as.numeric(strsplit(sub("^parts=", "", pal_args[1]), ",")[[1]])
if (!exists("PALAEO_PARTS")) PALAEO_PARTS <- c(1, 4, 5, 6)
# Set 5.1 to prepare the maps but do not draw Figure 2
stopifnot(all(PALAEO_PARTS %in% c(1, 4, 5, 5.1, 6)))   

for (pkg in c("sf", "terra", "RANN", "rgplates", "maps")) 
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
library(sf)
library(terra)
library(RANN)
library(rgplates)
library(maps)

MODEL    <- "PALEOMAP"
# Must match the frame of the palaeo-coastlines
LAND_RES  <- 0.1                        
FLOOR_KM  <- 50                         
SNAP_KM   <- 75                         
ARABIA_AFRICA_BEFORE <- 19              
# Use palaeo-coastline maps
KS_AGES   <- c(0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 60, 65, 70)   
DEM_CHECK_AGES <- c(50, 55, 60)         
# Set younger boundaries
SLICE_TOPS    <- c(0, 2.8, 19, 33.9, 41.03, 48.07, 56, 63.8)     
# Set older boundaries; 300 is > any root age (maybe too extreme?)
SLICE_BOTTOMS <- c(2.8, 19, 33.9, 41.03, 48.07, 56, 63.8, 300)   
# Set one map per time slice for the figure
PLOT_AGES <- c(0, 10, 25, 35, 45, 50, 60, 65)   
EA_GAP    <- "stepping_stone_gap_km"   
EA_OVERRIDE_PANEL <- c("50" = "Ypresian", "55" = "Ypresian", "60" = "Selandian_Thanetian")   
FA_GAP_35_KM <- 530                    
SVALBARD_OUT <- c(37.71, 63.8)          
# Store outputs in a file for easy access
OUT_DIR   <- "paleodistances_run_2026-12-09"
# Oldest root among all dated trees analysed (85.0 Ma), for the label of the oldest slice.
idx_fn <- file.path("BioGeoBEARS_input", "tree_index.csv")
MAX_ROOT <- if (file.exists(idx_fn)) max(read.csv(idx_fn)$root_age) else NA
stopifnot(is.na(MAX_ROOT) || MAX_ROOT > max(SLICE_TOPS))
# Slice boundaries in the figures to be set to 1 decimal place, or 2 where the 
# boundary has 2 (e.g. 48.07, 41.03)
age_label <- function(x) ifelse(abs(x - round(x, 1)) < 1e-9, sprintf("%.1f", x), sprintf("%.2f", x))
DATA_DIR  <- "palaeogeography_data"              
dir.create(DATA_DIR, showWarnings = FALSE)

## SEAWAY GAPS
SEAWAY_FIG <- file.path(DATA_DIR, "Akhmetiev_Beniamovski_2009_Fig3.jpg")
SEAWAY_CSV <- file.path(DATA_DIR, "seaway_gaps_Akhmetiev_Beniamovski_2009.csv")
if (1 %in% PALAEO_PARTS && !file.exists(SEAWAY_FIG)) {
  if (!file.exists(SEAWAY_CSV)) stop("Neither the figure nor the measured gaps found in ", DATA_DIR)
  cat("Part 1 skipped (figure not in the folder); using the measured gaps in", SEAWAY_CSV, "\n")
}
if (1 %in% PALAEO_PARTS && file.exists(SEAWAY_FIG)) local({
  img <- rast(SEAWAY_FIG)
  # Set rows as top first
  M <- matrix(values(img)[, 1], nrow = nrow(img), byrow = TRUE)   
  # Panel interiors (rows, columns) read off the panel border lines of the image
  panels <- list(Middle_Danian       = c(60, 449, 334, 640), 
                 Selandian_Thanetian = c(60, 449, 653, 959),
                 Ypresian            = c(503, 890, 22, 324), 
                 Bartonian           = c(503, 890, 344, 645))

  res <- list()
  for (nm in names(panels)) {
    b <- panels[[nm]]; P <- M[b[1]:b[2], b[3]:b[4]]
    # Set scale bar
    bar <- 0
    for (i in seq(floor(nrow(P) * 0.8), nrow(P))) {
      r <- rle(P[i, ] < 90); if (any(r$values)) bar <- max(bar, r$lengths[r$values])
    }
    km_px <- 550 / bar
    # Classify
    cls <- ifelse(P >= 170, 1L, ifelse(P >= 90, 0L, NA_integer_))
    idx <- which(is.na(cls), arr.ind = TRUE); out <- cls
    for (n in seq_len(nrow(idx))) {
      i <- idx[n, 1]; j <- idx[n, 2]
      w <- cls[max(1, i - 3):min(nrow(P), i + 3), max(1, j - 3):min(ncol(P), j + 3)]
      out[i, j] <- as.integer(sum(w == 1L, na.rm = TRUE) >= sum(w == 0L, na.rm = TRUE))
    }
    # Land masses
    r <- rast(out == 1L); r[r == 0] <- NA
    p <- as.matrix(patches(r, directions = 8), wide = TRUE)
    rows_mid <- round(nrow(p) * 0.35):round(nrow(p) * 0.75)
    eu  <- as.integer(names(which.max(table(p[rows_mid, 1:round(ncol(p) * 0.15)]))))
    asi <- as.integer(names(which.max(table(p[rows_mid, round(ncol(p) * 0.85):ncol(p)]))))
    png(file.path(DATA_DIR, paste0("seaway_check_", nm, ".png")), width = ncol(p), height = nrow(p))
    par(mar = c(0, 0, 0, 0))
    z <- ifelse(is.na(p), 0, ifelse(p == eu, 2, ifelse(p == asi, 3, 1)))
    image(t(z[nrow(z):1, ]), col = c("grey70", "white", "red", "blue"), axes = FALSE, useRaster = TRUE)
    dev.off()
    if (eu == asi) {
      res[[nm]] <- data.frame(panel = nm, km_per_px = km_px, mainland_gap_km = 0, stepping_stone_gap_km = 0)
      next
    }
    # Gaps between land-mass boundary pixels
    ids <- sort(unique(as.vector(p[!is.na(p)])))
    xy  <- lapply(ids, function(k) which(p == k, arr.ind = TRUE)); names(xy) <- ids
    big <- ids[sapply(xy, nrow) >= 4]
    edge <- function(A) { key <- paste(A[, 1], A[, 2])
      inner <- (paste(A[, 1] + 1, A[, 2]) %in% key) & (paste(A[, 1] - 1, A[, 2]) %in% key) &
               (paste(A[, 1], A[, 2] + 1) %in% key) & (paste(A[, 1], A[, 2] - 1) %in% key)
      A[!inner, , drop = FALSE] }
    B <- lapply(xy[as.character(big)], edge)
    dmin <- function(a, c) { A <- B[[as.character(a)]]; C <- B[[as.character(c)]]
      min(sqrt(outer(A[, 1], C[, 1], "-")^2 + outer(A[, 2], C[, 2], "-")^2)) }
    mainland <- dmin(eu, asi)
    pairs <- t(combn(big, 2)); w <- apply(pairs, 1, function(z) dmin(z[1], z[2]))
    par_ <- setNames(big, big)
    find <- function(x) { while (par_[as.character(x)] != x) x <- par_[as.character(x)]; x }
    for (e in order(w)) {                      
      # Kruskal's for finding a minimum spanning tree: add shortest crossings until Europe meets Asia
      a <- find(pairs[e, 1]); c <- find(pairs[e, 2]); if (a != c) par_[as.character(a)] <- c
      if (find(eu) == find(asi)) { step <- w[e]; break }
    }
    res[[nm]] <- data.frame(panel = nm, km_per_px = km_px, mainland_gap_km = mainland * km_px,
                            stepping_stone_gap_km = step * km_px)
  }
  res <- do.call(rbind, res); rownames(res) <- NULL
  print(res, digits = 3)
  write.csv(res, SEAWAY_CSV, row.names = FALSE)
})

if (any(PALAEO_PARTS %in% c(4, 5, 5.1))) {     
  
## OUTLINE POINTS OF THE 10 AREAS
# Set grid resolution of the outline points in degrees (~28 km)
RES   <- 0.25
# Area code: N = North America, C = Central America & the Caribbean, S = South America, 
# E = Europe, F = Africa, M = Madagascar, A = Asia, I = India, U = Australia, Z = New Zealand
AREAS <- c("N", "C", "S", "E", "F", "M", "A", "I", "U", "Z")

## Code countries -> to oareas
area_of <- list(
  N = c("USA", "Canada", "Mexico", "Greenland", "Saint Pierre and Miquelon"),
  C = c("Belize", "Guatemala", "Honduras", "El Salvador", "Nicaragua", "Costa Rica", "Panama",
        "Cuba", "Jamaica", "Haiti", "Dominican Republic", "Puerto Rico", "Bahamas",
        "Cayman Islands", "Turks and Caicos Islands", "Virgin Islands, British",
        "Virgin Islands, US", "Anguilla", "Antigua", "Barbuda", "Saint Kitts", "Nevis",
        "Montserrat", "Guadeloupe", "Dominica", "Martinique", "Saint Lucia", "Saint Vincent",
        "Grenadines", "Barbados", "Grenada", "Aruba", "Curacao", "Bonaire", "Saba",
        "Sint Eustatius", "Sint Maarten", "Saint Martin", "Saint Barthelemy"),
  S = c("Colombia", "Venezuela", "Guyana", "Suriname", "French Guiana", "Ecuador", "Peru",
        "Brazil", "Bolivia", "Paraguay", "Uruguay", "Argentina", "Chile", "Falkland Islands",
        "Trinidad", "Tobago"),
  E = c("Albania", "Andorra", "Austria", "Belarus", "Belgium", "Bosnia and Herzegovina",
        "Bulgaria", "Croatia", "Czech Republic", "Denmark", "Estonia", "Faroe Islands", "Finland",
        "France", "Germany", "Greece", "Guernsey", "Hungary", "Ireland", "Isle of Man", "Italy",
        "Jersey", "Kosovo", "Latvia", "Liechtenstein", "Lithuania", "Luxembourg", "Malta",
        "Moldova", "Monaco", "Montenegro", "Netherlands", "North Macedonia", "Norway", "Poland",
        "Portugal", "Romania", "San Marino", "Serbia", "Slovakia", "Slovenia", "Spain", "Sweden",
        "Switzerland", "UK", "Ukraine", "Vatican"),           # + Russia west of 60 E
  F = c("Algeria", "Angola", "Benin", "Botswana", "Burkina Faso", "Burundi", "Cameroon",
        "Central African Republic", "Chad", "Democratic Republic of the Congo", "Djibouti",
        "Egypt", "Equatorial Guinea", "Eritrea", "Ethiopia", "Gabon", "Gambia", "Ghana", "Guinea",
        "Guinea-Bissau", "Ivory Coast", "Kenya", "Lesotho", "Liberia", "Libya", "Malawi", "Mali",
        "Mauritania", "Morocco", "Mozambique", "Namibia", "Niger", "Nigeria",
        "Republic of Congo", "Rwanda", "Sao Tome and Principe", "Senegal", "Sierra Leone",
        "Somalia", "South Africa", "South Sudan", "Sudan", "Swaziland", "Tanzania", "Togo",
        "Tunisia", "Uganda", "Western Sahara", "Zambia", "Zimbabwe"),
  M = c("Madagascar"),
  A = c("Afghanistan", "Armenia", "Azerbaijan", "Bahrain", "Brunei", "Cambodia", "China",
        "Cyprus", "Georgia", "Iran", "Iraq", "Israel", "Japan", "Jordan", "Kazakhstan", "Kuwait",
        "Kyrgyzstan", "Laos", "Lebanon", "Mongolia", "Myanmar", "North Korea", "Oman",
        "Palestine", "Qatar", "Saudi Arabia", "Singapore", "South Korea", "Syria", "Taiwan",
        "Tajikistan", "Thailand", "Turkey", "Turkmenistan", "United Arab Emirates",
        "Uzbekistan", "Vietnam", "Yemen"),                    # + Russia east of 60 E, + west of Wallace
  I = c("India", "Pakistan", "Nepal", "Bangladesh", "Sri Lanka", "Bhutan", "Siachen Glacier"),
  U = c("Australia"),                                         # + New Guinea
  Z = c("New Zealand"))
split_wallace <- c("Indonesia", "Malaysia", "Papua New Guinea")   # The Philippines, Timor-Leste left out
# Arabian Plate countries (part of Asia here, flagged for deep-time treatment)
arabia_countries <- c("Saudi Arabia", "Yemen", "Oman", "United Arab Emirates", "Qatar", "Bahrain", "Kuwait",
                      "Jordan", "Iraq", "Syria", "Lebanon", "Israel", "Palestine")

# Exclude the remote oceanic / sub-Antarctic islands inside the countries above. They would otherwise
# set the shortest gap (e.g. Macquarie Is. (Australia) to Auckland Is. (New Zealand)), and the
# Andaman-Nicobar arc (India) sits on the Burma microplate next to Myanmar.
EXCLUDE_ISLANDS <- paste(c("Hawaii", "Macquarie", "Ashmore", "Auckland Island", "Pitt Island",
  "Chatham", "Nicobar", "Andaman", "Rutland Island", "Havelock Island", "Interview Island",
  "Tarasa Dwip", "Katchall", "Trinkat", "Minicoy", "Kadmat", "Marion Island", "Easter Island",
  "Juan Fernandez", "Isla Santa Maria", "Isla San Cristobal", "Isla Santa Cruz",
  "Isla Fernandina", "Isla San Salvador", "Isla Isabela", "Isla Socorro", "Guadalupe Island",
  "Haha Jima", "Hachijo Jima", "Jan Mayen", "Suqutra"), collapse = "|")

# Polygon covering the area EAST of Wallace's Line (lon, lat), used only for split_wallace
WALLACE_EAST <- st_sfc(st_polygon(list(rbind(
  c(115.8, -15), c(115.8, -8.6), c(117.6, -4.5), c(118.6, -1), c(119.5, 2.6),
  c(127.5, 4.8), c(160, 4.8), c(160, -15), c(115.8, -15)))), crs = 4326)
# New Guinea and its shelf islands (Aru, Bismarck Archipelago); west edge east of Halmahera
SAHUL <- st_sfc(st_polygon(list(rbind(
  c(130.8, -11), c(130.8, 0.5), c(156, 0.5), c(156, -11), c(130.8, -11)))), crs = 4326)

## Outline points per area
country_points <- function(countries) {
  rx <- paste0("^(", paste(gsub("([.()])", "\\\\\\1", countries), collapse = "|"), ")(:|$)")
  m  <- maps::map("world", regions = rx, exact = FALSE, plot = FALSE, fill = TRUE)
  # Drop remote oceanic islands
  keep <- !grepl(EXCLUDE_ISLANDS, m$names)                
  xy <- cbind(m$x, m$y)
  # With fill = TRUE there is one polygon per name, separated by NA rows
  # drop the polygons whose name we exclude, then drop the NA separators
  grp <- cumsum(is.na(m$x)) + 1
  stopifnot(max(grp) == length(m$names))
  xy  <- xy[keep[grp] & !is.na(m$x) & !is.na(m$y), , drop = FALSE]
  # Maps run past 180 E, so wrap to -180 to 180
  xy[, 1] <- ((xy[, 1] + 180) %% 360) - 180                
  unique(round(xy / RES) * RES)
}
old_s2 <- sf_use_s2(TRUE)
pts <- lapply(setNames(AREAS, AREAS), function(a) country_points(area_of[[a]]))

## NOTE: Russia split at 60 E. Arctic islands are NOT cut by the line: every Russian island lying
## entirely west of 69.5 E and north of 66 N (Kolguyev, Vaygach, Novaya Zemlya, Franz Josef Land:
## the Barents Sea shelf) goes wholly to Europe. Cutting Novaya Zemlya and Franz Josef Land at 60 E
## made Europe touch Asia on the same island at every age.
m_ru <- maps::map("world", regions = "^Russia(:|$)", exact = FALSE, plot = FALSE, fill = TRUE)
g_ru <- cumsum(is.na(m_ru$x)) + 1
stopifnot(max(g_ru) == length(m_ru$names))
xy_ru <- cbind(((m_ru$x + 180) %% 360) - 180, m_ru$y)
barents_island <- sapply(seq_along(m_ru$names), function(k) {
  s <- xy_ru[g_ru == k & !is.na(m_ru$x), , drop = FALSE]
  m_ru$names[k] != "Russia" && max(s[, 1]) < 69.5 && min(s[, 1]) > 0 && min(s[, 2]) > 66 })
ok_ru <- !is.na(m_ru$x) & !grepl(EXCLUDE_ISLANDS, m_ru$names[g_ru])
snap  <- function(xy) unique(round(xy / RES) * RES)
ru_isl  <- snap(xy_ru[ok_ru & barents_island[g_ru], , drop = FALSE])
ru_rest <- snap(xy_ru[ok_ru & !barents_island[g_ru], , drop = FALSE])
west <- ru_rest[, 1] >= -20 & ru_rest[, 1] < 60
pts$E <- rbind(pts$E, ru_isl, ru_rest[west, , drop = FALSE])
pts$A <- rbind(pts$A, ru_rest[!west, , drop = FALSE])
cat("Russian Barents-shelf island polygons assigned wholly to Europe:", sum(barents_island), "\n")

## Wallace's Line split
wl <- country_points(split_wallace)
wl_sf <- st_as_sf(data.frame(wl), coords = 1:2, crs = 4326)
east  <- lengths(st_intersects(wl_sf, WALLACE_EAST)) > 0
sahul <- lengths(st_intersects(wl_sf, SAHUL)) > 0
# Assign New Guinea to the Australia area
pts$U <- rbind(pts$U, wl[east & sahul, ])
# Assign Sundaland to Asia
pts$A <- rbind(pts$A, wl[!east, ])                           
cat("SE Asian island points left out (Wallacea):", sum(east & !sahul), "\n")

## Drop points shared by two areas (their common land border, e.g. Panama-Colombia,
## Pakistan-Afghanistan). A shared point is rotated as ONE point, so the two areas would touch
## at every age even when their plates were far apart.
key <- lapply(pts, function(x) paste(x[, 1], x[, 2]))
shared <- names(which(table(unlist(lapply(key, unique))) > 1))
pts <- mapply(function(x, k) x[!(k %in% shared), , drop = FALSE], pts, key, SIMPLIFY = FALSE)
cat("shared border points removed:", length(shared), "\n")

## The web service refuses very large requests, so send the points in chunks
CHUNK <- 1500
reconstruct_chunked <- function(x, age) {
  idx <- split(seq_len(nrow(x)), ceiling(seq_len(nrow(x)) / CHUNK))
  do.call(rbind, lapply(idx, function(i)
    matrix(reconstruct(x[i, , drop = FALSE], age = age, model = MODEL), ncol = 2)))
}

## For India: keep only points that move WITH the Indian plate in the model (moved at least
## 15 degrees of latitude between 50 Ma and today). Points in Pakistan and along the Himalaya
## that the model places on Eurasian blocks would otherwise make India touch Asia at all ages.
I50  <- reconstruct_chunked(pts$I, 50)
on_indian_plate <- !is.na(I50[, 2]) & (pts$I[, 2] - I50[, 2]) >= 15
cat("India points kept on the Indian plate:", sum(on_indian_plate), "of", nrow(pts$I), "\n")
pts$I <- pts$I[on_indian_plate, , drop = FALSE]

## For Australia area: same idea. Keep only points that move with the Australian plate (at least
## 10 degrees of latitude between 50 Ma and today). This drops Wallacean islands (e.g. Sulawesi)
## that the model places next to Sundaland in the Eocene, which would otherwise make Australia
## touch Asia at 40-70 Ma.
U50 <- reconstruct_chunked(pts$U, 50)
on_australian_plate <- !is.na(U50[, 2]) & (pts$U[, 2] - U50[, 2]) >= 10
cat("Australia-area points kept on the Australian plate:", sum(on_australian_plate), "of", nrow(pts$U), "\n")
pts$U <- pts$U[on_australian_plate, , drop = FALSE]

## Flag the Arabian Plate points inside Asia (same grid, so keys match exactly)
ar_key <- unique(with(data.frame(country_points(arabia_countries)), paste(X1, X2)))
arabia <- paste(pts$A[, 1], pts$A[, 2]) %in% ar_key
cat("Asia points on the Arabian Plate (flagged):", sum(arabia), "\n")

## Flag the Faroe Islands and Svalbard points inside Europe, so the distance script can leave
## them out. Both are islands on Europe's shelf edge that the palaeo-coastlines can join to 
## Greenland while the sea still separated them from mainland Europe.
island_keys <- function(rx) {
  m  <- maps::map("world", regions = rx, exact = FALSE, plot = FALSE, fill = TRUE)
  xy <- cbind(((m$x + 180) %% 360) - 180, m$y)[!is.na(m$x), , drop = FALSE]
  unique(paste(round(xy[, 1] / RES) * RES, round(xy[, 2] / RES) * RES))
}
e_key    <- paste(pts$E[, 1], pts$E[, 2])
faroes   <- e_key %in% island_keys("^Faroe Islands(:|$)")
# Include Bjornoya (Bear Island)
svalbard <- e_key %in% island_keys("^Norway:Svalbard")       
cat("Europe points flagged: Faroe Islands", sum(faroes), "| Svalbard", sum(svalbard), "\n")
# Number of outline points per area
print(sapply(pts, nrow))                                   
sf_use_s2(old_s2)

## FUNCTIONS: LAND, LABELS, GAPS
## Download data
get_zip <- function(url, zip, subdir) {
  if (!file.exists(zip)) download.file(url, zip, mode = "wb")
  out <- file.path(DATA_DIR, subdir)
  if (!dir.exists(out)) unzip(zip, exdir = out)
  out
}
ks_dir  <- get_zip("https://zenodo.org/record/7828387/files/paleocoastlines_v7_shapefiles.zip?download=1",
                   file.path(DATA_DIR, "paleocoastlines_v7_shapefiles.zip"), "paleocoastlines_v7")
dem_dir <- get_zip("https://zenodo.org/record/5460860/files/Scotese_Wright_2018_Maps_1-88_1degX1deg_PaleoDEMS_nc.zip?download=1",
                   file.path(DATA_DIR, "Scotese_Wright_2018_PaleoDEMs_1deg.zip"), "paleodems_1deg")
cache_dir <- file.path(DATA_DIR, paste0("rotated_points_", MODEL))
dir.create(cache_dir, showWarnings = FALSE)

## Miscellaneous helpers
R_EARTH <- 6371.0088
xyz <- function(lon, lat) { a <- lat * pi / 180; b <- lon * pi / 180
  cbind(cos(a) * cos(b), cos(a) * sin(b), sin(a)) }
# Use a straight-line chord for the great circle
chord2km <- function(ch) 2 * R_EARTH * asin(pmin(ch / 2, 1))      

template <- rast(xmin = -180, xmax = 180, ymin = -90, ymax = 90, resolution = LAND_RES, crs = "EPSG:4326")

# Palaeo-coastline land at 'age', using the LAND_RES grid
land_ks <- function(age) {                    
  f <- list.files(ks_dir, pattern = sprintf("^%dMa_CS_v7[.]shp$", age), recursive = TRUE, full.names = TRUE)
  stopifnot(length(f) == 1)
  v <- makeValid(vect(f))
  rasterize(v, template, background = 0)
}
# PaleoDEM land (elevation > 0) at 'age', using 1-degree grid
land_dem <- function(age) {                    
  f <- list.files(dem_dir, pattern = sprintf("_%dMa[.]nc$", age), recursive = TRUE, full.names = TRUE)
  stopifnot(length(f) == 1)
  d <- rast(f)
  ifel(d > 0, 1, 0)
}
# Land cells, their coordinates, and land-mass ID
land_cells <- function(r) {                    
  r[r == 0] <- NA
  p <- patches(r, directions = 8)
  idx <- which(!is.na(values(p)))
  xy <- xyFromCell(p, idx)
  list(lon = xy[, 1], lat = xy[, 2], comp = values(p)[idx], X = xyz(xy[, 1], xy[, 2]),
       cell = idx, grid = rast(p))
}
# Labelled cells next to water or to another label
edge_cells <- function(L, lab) {               
  code <- match(lab, AREAS)
  r <- L$grid; values(r) <- NA
  r[L$cell[!is.na(code)]] <- code[!is.na(code)]
  b <- boundaries(r, inner = TRUE, classes = TRUE, directions = 8)
  !is.na(code) & values(b)[L$cell] %in% 1
}

pts_sig <- sprintf("%s_%.4f", paste(sapply(pts, nrow), collapse = "-"), sum(sapply(pts, sum)))
# Points rotated to 'age' (cached), list by area
rotated_points <- function(age) {              
  f <- file.path(cache_dir, sprintf("pts_%gMa_%s.rds", age, pts_sig))
  if (file.exists(f)) return(readRDS(f))
  P <- if (age == 0) pts else lapply(pts, reconstruct_chunked, age = age)
  saveRDS(P, f); P
}
apply_arabia_rule <- function(P, age) {        
  if (is.na(ARABIA_AFRICA_BEFORE) || age <= ARABIA_AFRICA_BEFORE) return(P)
  P$F <- rbind(P$F, P$A[arabia, , drop = FALSE]); P$A <- P$A[!arabia, , drop = FALSE]; P
}
apply_island_rule <- function(P, age) {        
  out <- faroes
  if (!is.null(SVALBARD_OUT) && age > SVALBARD_OUT[1] && age < SVALBARD_OUT[2]) out <- out | svalbard
  P$E <- P$E[!out, , drop = FALSE]; P
}
prepare_points <- function(age) apply_island_rule(apply_arabia_rule(rotated_points(age), age), age)

## Label land cells by area; returns per-cell labels and snapping statistics
label_land <- function(L, P, snap_km) {
  pt <- do.call(rbind, lapply(names(P), function(a) data.frame(area = a, lon = P[[a]][, 1], lat = P[[a]][, 2])))
  n_rot <- table(factor(pt$area[complete.cases(pt)], levels = AREAS))
  pt <- pt[complete.cases(pt), ]
  Y  <- xyz(pt$lon, pt$lat)
  # Nearest land cell of each point
  nn <- nn2(L$X, Y, k = 1)                                    
  d_km <- chord2km(nn$nn.dists[, 1])
  snapped <- d_km <= snap_km
  pt$comp <- L$comp[nn$nn.idx[, 1]]
  pt <- pt[snapped, ]; Y <- Y[snapped, , drop = FALSE]
  lab <- rep(NA_character_, length(L$comp))
  # Split each land mass between its areas
  for (cc in unique(pt$comp)) {                               
    cells <- which(L$comp == cc); here <- which(pt$comp == cc)
    nn_c <- nn2(Y[here, , drop = FALSE], L$X[cells, , drop = FALSE], k = 1)
    lab[cells] <- pt$area[here][nn_c$nn.idx[, 1]]
  }
  list(lab = lab, n_rotated = n_rot,
       n_snapped = table(factor(pt$area, levels = AREAS)),
       d_km = d_km)
}
## Measure shortest gaps
area_gaps <- function(L, lab) {                               
  D <- matrix(NA_real_, length(AREAS), length(AREAS), dimnames = list(AREAS, AREAS))
  # Define a shortest gap as always between edge cells
  edge <- edge_cells(L, lab)            
  for (i in seq_along(AREAS)) for (j in seq_along(AREAS)) if (i < j) {
    ci <- which(edge & lab == AREAS[i]); cj <- which(edge & lab == AREAS[j])
    if (length(ci) && length(cj)) {
      nn <- nn2(L$X[ci, , drop = FALSE], L$X[cj, , drop = FALSE], k = 1)
      D[i, j] <- D[j, i] <- chord2km(min(nn$nn.dists))
    }
  }
  diag(D) <- 0; D
}
}                                  

## DISTANCES AND THE BioGeoBEARS DISTANCES FILE
if (4 %in% PALAEO_PARTS) {
dir.create(OUT_DIR, showWarnings = FALSE)
# 0 Ma snapping diagnostic
L0  <- land_cells(land_ks(0))
P0  <- rotated_points(0)
d0  <- label_land(L0, P0, snap_km = Inf)$d_km
cat("\n[B2] Distance (km) from outline points to the nearest palaeo-coastline land cell at 0 Ma\n")
print(round(quantile(d0, c(0.5, 0.75, 0.9, 0.95, 0.99, 1)), 1))
cat("share of points within", SNAP_KM, "km:", round(mean(d0 <= SNAP_KM), 3), "\n\n")

# Distances on palaeo-coastlines
qc <- list(); dist_ks <- list()
for (a in KS_AGES) {
  L  <- land_cells(land_ks(a))
  P  <- prepare_points(a)
  lb <- label_land(L, P, SNAP_KM)
  dist_ks[[as.character(a)]] <- area_gaps(L, lb$lab)
  qc[[as.character(a)]] <- data.frame(age = a, area = AREAS, rotated = as.vector(lb$n_rotated),
                                      snapped = as.vector(lb$n_snapped),
                                      land_cells = as.vector(table(factor(lb$lab, levels = AREAS))))
  cat(a, "Ma done;", "areas with no land:", paste(AREAS[as.vector(table(factor(lb$lab, levels = AREAS))) == 0], collapse = " "), "\n")
}
qc <- do.call(rbind, qc)
write.csv(qc, file.path(OUT_DIR, "coastline_distances_QC.csv"), row.names = FALSE)

# For 55 Ma, estimate as = mean of 50 and 60 Ma because we have no 55 Ma map
dist_ks[["55"]] <- (dist_ks[["50"]] + dist_ks[["60"]]) / 2
dist_ks <- dist_ks[order(as.numeric(names(dist_ks)))]

# Europe-Asia across the West Siberian seaway (gaps measured on Akhmetiev & Beniamovski, 2009)
sea <- read.csv(SEAWAY_CSV)
for (a in names(EA_OVERRIDE_PANEL)) {
  km <- sea[sea$panel == EA_OVERRIDE_PANEL[[a]], EA_GAP]
  stopifnot(length(km) == 1, km > 0)
  cat(sprintf("[B6] E-A at %s Ma: coastlines %.1f km -> %s map %.0f km (%s)\n", a, dist_ks[[a]]["E", "A"],
              EA_OVERRIDE_PANEL[[a]], km, EA_GAP))
  dist_ks[[a]]["E", "A"] <- dist_ks[[a]]["A", "E"] <- km
}
# Africa-Asia across the Tethyan seaway before the ~19 Ma land bridge
if (!is.na(ARABIA_AFRICA_BEFORE)) for (a in names(dist_ks)[as.numeric(names(dist_ks)) > ARABIA_AFRICA_BEFORE]) {
  km <- FA_GAP_35_KM * (as.numeric(a) - ARABIA_AFRICA_BEFORE) / (35 - ARABIA_AFRICA_BEFORE)
  cat(sprintf("[B7] F-A at %s Ma: coastlines %.1f km -> %.0f km\n", a, dist_ks[[a]]["F", "A"], km))
  dist_ks[[a]]["F", "A"] <- dist_ks[[a]]["A", "F"] <- km
}
saveRDS(dist_ks, file.path(OUT_DIR, "coastline_distances_km_by_age.rds"))

to_long <- function(dl, source) do.call(rbind, lapply(names(dl), function(a) {
  d <- dl[[a]]; ij <- which(upper.tri(d), arr.ind = TRUE)
  data.frame(source = source, age = as.numeric(a), from = rownames(d)[ij[, 1]],
             to = colnames(d)[ij[, 2]], km = round(d[ij], 1))
}))
long <- to_long(dist_ks, "Kocsis_Scotese_2021")
long$note <- ifelse(long$age == 55, "interpolated (mean of 50 and 60 Ma)", "")
ea <- long$from == "E" & long$to == "A" & as.character(long$age) %in% names(EA_OVERRIDE_PANEL)
long$note[ea] <- paste0("override [B6]: Akhmetiev & Beniamovski 2009 ", EA_OVERRIDE_PANEL[as.character(long$age[ea])], " map")
fa <- long$from == "F" & long$to == "A" & long$age > ARABIA_AFRICA_BEFORE
long$note[fa] <- sprintf("override [B7]: %g km at 35 Ma, constant closing rate to 0 at %g Ma", FA_GAP_35_KM, ARABIA_AFRICA_BEFORE)
write.csv(long, file.path(OUT_DIR, "coastline_distances_km_long.csv"), row.names = FALSE)
print(reshape(long[, c("from", "to", "age", "km")], idvar = c("from", "to"), timevar = "age",
              direction = "wide"), row.names = FALSE)

# Check with the 1-degree PaleoDEMs (which include 55 Ma)
dist_dem <- list()
for (a in DEM_CHECK_AGES) {
  L  <- land_cells(land_dem(a))
  P  <- prepare_points(a)
  dist_dem[[as.character(a)]] <- area_gaps(L, label_land(L, P, max(SNAP_KM, 111))$lab)
}
dem_long <- to_long(dist_dem, "PaleoDEM_1deg")
write.csv(dem_long, file.path(OUT_DIR, "coastline_distances_DEM_check.csv"), row.names = FALSE)
cat("\n[B3] PaleoDEM (1 degree) check: km at 50, 55, 60 Ma (cell size ~111 km, so gaps under ~160 km = contact)\n")
print(reshape(dem_long[, c("from", "to", "age", "km")], idvar = c("from", "to"), timevar = "age",
              direction = "wide"), row.names = FALSE)

## BioGeoBEARS distances file
stopifnot(length(SLICE_TOPS) == length(SLICE_BOTTOMS))
ages_num <- as.numeric(names(dist_ks))
slice_mats <- lapply(seq_along(SLICE_TOPS), function(s) {
  use <- ages_num >= SLICE_TOPS[s] & (ages_num < SLICE_BOTTOMS[s] | s == length(SLICE_TOPS))
  stopifnot(any(use))
  d <- Reduce(`+`, dist_ks[as.character(ages_num[use])]) / sum(use)
  if (anyNA(d)) stop("Slice ", s, ": some area has no labelled land at an age in this slice (see QC file)")
  # Contact = 1, others > 1
  d <- pmax(d, FLOOR_KM) / FLOOR_KM                         
  diag(d) <- 1
  d
})
con <- file(file.path(OUT_DIR, "distances_matrix_coastlines.txt"), "w")
for (s in seq_along(slice_mats)) {
  writeLines(paste(AREAS, collapse = "\t"), con)
  write.table(format(round(slice_mats[[s]][AREAS, AREAS], 3), nsmall = 3), con, sep = "\t",
              quote = FALSE, row.names = FALSE, col.names = FALSE)
  writeLines("", con)
}
writeLines("END", con); close(con)
writeLines(format(SLICE_BOTTOMS), file.path(OUT_DIR, "timeperiods.txt"))
cat("Wrote distances_matrix_coastlines.txt and timeperiods.txt\n")
}

## FIGURE 2. The 10 areas on the palaeo-coastlines (one map per distance time slice)
if (any(PALAEO_PARTS %in% c(5, 5.1))) {
saved <- readRDS(file.path(OUT_DIR, "coastline_distances_km_by_age.rds"))
FIG_DIR <- "report_figures"
dir.create(FIG_DIR, showWarnings = FALSE)

## Map age -> mapped to the distance time slice it belongs to (SLICE_TOPS / SLICE_BOTTOMS)
slice_of <- function(a) {
  s <- which(a >= SLICE_TOPS & (a < SLICE_BOTTOMS | seq_along(SLICE_TOPS) == length(SLICE_TOPS)))
  stopifnot(length(s) == 1); s
}
slice_text <- function(a) {                     
  # Run the older boundary first, as the panels run old -> young
  s <- slice_of(a)
  if (s == length(SLICE_TOPS)) sprintf("%s\u2013%s Ma", if (is.na(MAX_ROOT)) "root" else sprintf("%.1f", MAX_ROOT), age_label(SLICE_TOPS[s]))
  else sprintf("%s\u2013%s Ma", age_label(SLICE_BOTTOMS[s]), age_label(SLICE_TOPS[s]))
}
# Set one map per time slice
stopifnot(length(unique(sapply(PLOT_AGES, slice_of))) == length(PLOT_AGES))   

## Label the land at each map age
labs <- list()
for (a in PLOT_AGES) {
  L  <- land_cells(land_ks(a))
  P  <- prepare_points(a)
  lb <- label_land(L, P, SNAP_KM)
  # Check against the saved distances (pairs without an override at this age)
  D <- area_gaps(L, lb$lab)
  S <- saved[[as.character(a)]]
  skip <- matrix(FALSE, length(AREAS), length(AREAS), dimnames = list(AREAS, AREAS))
  if (as.character(a) %in% names(EA_OVERRIDE_PANEL)) skip["E", "A"] <- skip["A", "E"] <- TRUE   
  if (!is.na(ARABIA_AFRICA_BEFORE) && a > ARABIA_AFRICA_BEFORE) skip["F", "A"] <- skip["A", "F"] <- TRUE   
  dmax <- max(abs(D[!skip] - S[AREAS, AREAS][!skip]))
  cat(sprintf("%2g Ma (%s): labelled cells %d | max difference from saved gaps %.3g km\n",
              a, slice_text(a), sum(!is.na(lb$lab)), dmax))
  stopifnot(dmax < 1e-6)
  labs[[as.character(a)]] <- data.frame(cell = L$cell, area = lb$lab)
}

## Colours: using Paul Tol "muted" to be colour-blind friendly
cols <- c(N = "#117733", C = "#44AA99", S = "#DDCC77", E = "#332288", F = "#CC6677",
          M = "#999933", A = "#88CCEE", I = "#AA4499", U = "#882255", Z = "#000000")
# Set this for land in no defined area
UNASSIGNED <- "#BBBBBB"     

area_names <- c(N = "North America", C = "Central America & Caribbean", S = "South America",
                E = "Europe", F = "Africa", M = "Madagascar", A = "Asia", I = "India",
                U = "Australia (incl. New Guinea)", Z = "New Zealand")

# One raster per map: cell colour by area
nr <- nrow(template); nc <- ncol(template)
to_raster <- function(x) {
  v <- rep(NA_character_, nr * nc)
  v[x$cell] <- ifelse(is.na(x$area), UNASSIGNED, cols[x$area])
  m <- matrix(v, nr, nc, byrow = TRUE)          
  m[is.na(m)] <- "#FFFFFF"                      
  as.raster(m)
}
# Latitude window: from 60 S unless labelled land lies further south...?
min_lat <- min(sapply(labs, function(x) min(yFromCell(template, x$cell[!is.na(x$area)]))))
YLIM <- c(if (min_lat < -60) -90 else -60, 90)
cat("southernmost labelled land:", round(min_lat, 1), "-> latitude window", YLIM, "\n")

## Panels run from the oldest slice (A) to the present (H), to align with the direction 
## of time in the chronograms
PANEL_AGES <- sort(PLOT_AGES, decreasing = TRUE)

lon_at <- seq(-180, 180, 60); lat_at <- seq(YLIM[1], 90, 30)
lon_lab <- ifelse(lon_at == 0 | abs(lon_at) == 180, paste0(abs(lon_at), "°"),
                  paste0(abs(lon_at), "°", ifelse(lon_at < 0, "W", "E")))
lat_lab <- ifelse(lat_at == 0, "0°", paste0(abs(lat_at), "°", ifelse(lat_at < 0, "S", "N")))

## Imposed seaways: the palaeo-coastlines join these land masses, but the distances use a 
## sea gap instead. They are drawn as a white channel with a blue centre line. 
SEA_COL <- "#0077BB"                                  
seaway_pairs <- function(a) c(if (as.character(a) %in% names(EA_OVERRIDE_PANEL)) "EA",
                              if (!is.na(ARABIA_AFRICA_BEFORE) && a > ARABIA_AFRICA_BEFORE) "FA")
# For cells of either area that touch the other (8 neighbours)
seaway_cells <- function(a, p) {                       
  x <- labs[[as.character(a)]]; ab <- strsplit(p, "")[[1]]
  c1 <- x$cell[!is.na(x$area) & x$area == ab[1]]; c2 <- x$cell[!is.na(x$area) & x$area == ab[2]]
  adj <- terra::adjacent(template, c1, directions = 8, pairs = TRUE)
  adj <- adj[adj[, 2] %in% c2, , drop = FALSE]
  xyFromCell(template, unique(c(adj[, 1], adj[, 2])))
}
SEAWAY_XY <- lapply(setNames(PLOT_AGES, PLOT_AGES), function(a)
  lapply(setNames(seaway_pairs(a), seaway_pairs(a)), function(p) seaway_cells(a, p)))
for (a in PLOT_AGES) for (p in seaway_pairs(a)) {
  # Every imposed seaway has a border to draw
  stopifnot(nrow(SEAWAY_XY[[as.character(a)]][[p]]) > 0)   
  cat(sprintf("%2g Ma: %s seaway drawn along %d border cells\n", a, p, nrow(SEAWAY_XY[[as.character(a)]][[p]])))
}

# Band widths in degrees
draw_seaways <- function(a, w_white = 3.6, w_blue = 1.6) {   
  for (xy in SEAWAY_XY[[as.character(a)]]) {
    rect(xy[, 1] - w_white / 2, xy[, 2] - w_white / 2, xy[, 1] + w_white / 2, xy[, 2] + w_white / 2,
         col = "#FFFFFF", border = NA)
    rect(xy[, 1] - w_blue / 2, xy[, 2] - w_blue / 2, xy[, 1] + w_blue / 2, xy[, 2] + w_blue / 2,
         col = SEA_COL, border = NA)
  }
}
}

if (5 %in% PALAEO_PARTS) {
## Page layout: use 2 columns x 4 rows to maximise fit on an A4 page (for our Google Document). 
## The panels share axes; latitude labels on the left column, longitude labels on the bottom row 
## (ticks on every panel).
FIG_W  <- 6.27                                           
LEFT   <- 0.55
GAP <- 0.12
RIGHT <- 0.14               
HEAD   <- 0.20
FOOT <- 0.07                             
XLAB   <- 0.40
LEGEND <- 0.66                          
MAP_W  <- (FIG_W - LEFT - GAP - RIGHT) / 2
MAP_H  <- MAP_W * diff(YLIM) / 360                       
N_ROW  <- ceiling(length(PANEL_AGES) / 2)
FIG_H  <- N_ROW * (HEAD + MAP_H + FOOT) + XLAB + LEGEND 

draw <- function() {
  par(mgp = c(2, 0.3, 0), tcl = -0.2, cex = 1)
  for (k in seq_along(PANEL_AGES)) {
    a <- PANEL_AGES[k]
    row <- (k - 1) %/% 2; left <- k %% 2 == 1; bottom <- k > length(PANEL_AGES) - 2
    x0 <- if (left) LEFT else LEFT + MAP_W + GAP
    y1 <- FIG_H - row * (HEAD + MAP_H + FOOT) - HEAD     
    par(plt = c(x0 / FIG_W, (x0 + MAP_W) / FIG_W, (y1 - MAP_H) / FIG_H, y1 / FIG_H), new = k > 1)
    plot(NA, xlim = c(-180, 180), ylim = YLIM, xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
    rasterImage(to_raster(labs[[as.character(a)]]), -180, -90, 180, 90, interpolate = FALSE)
    draw_seaways(a)
    # The outermost labels of the two columns are dropped where they would meet (180 at the gap)
    lab <- lon_lab; if (left) lab[length(lab)] <- ""
    axis(1, at = lon_at, labels = if (bottom) lab else FALSE, cex.axis = 7 / 8, gap.axis = 0)
    axis(2, at = lat_at, labels = if (left) lat_lab else FALSE, las = 1, cex.axis = 7 / 8)
    box(col = "grey40")
    mtext(sprintf("%s  %s", LETTERS[k], slice_text(a)), side = 3, line = 0.25, adj = 0, font = 2, cex = 1)
    mtext(sprintf("map: %g Ma", a), side = 3, line = 0.25, adj = 1, cex = 7 / 8, col = "grey30")
  }
  # Axis titles and legend
  par(plt = c(0, 1, 0, 1), new = TRUE)
  plot(NA, xlim = c(0, FIG_W), ylim = c(0, FIG_H), xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
  maps_x <- LEFT + MAP_W + GAP / 2; maps_y <- (FIG_H - HEAD + XLAB + LEGEND + FOOT) / 2
  text(0.10, maps_y, "Palaeolatitude", srt = 90)
  text(maps_x, LEGEND + 0.10, "Palaeolongitude")
  leg <- c(area_names[names(cols)], "Land not in any area (e.g. Antarctica, Wallacea)", "Seaway imposed on the distances")
  # One width per legend column
  w <- sapply(split(leg, rep(1:3, each = 4)), function(x) max(strwidth(x, cex = 7 / 8)))   
  legend(x = maps_x, y = LEGEND - 0.02, xjust = 0.5, yjust = 1, legend = leg, fill = c(cols, UNASSIGNED, SEA_COL),
         border = c(rep("grey40", 11), "#FFFFFF"), ncol = 3, text.width = w, cex = 7 / 8, bty = "n")
}

png(file.path(FIG_DIR, "figure_2_palaeocoastline_maps.png"), width = FIG_W, height = FIG_H, units = "in", res = 600,
    pointsize = 8, type = if (capabilities("aqua")) "quartz" else "cairo")
draw(); dev.off()
pdf(file.path(FIG_DIR, "figure_2_palaeocoastline_maps.pdf"), width = FIG_W, height = FIG_H, pointsize = 8,
    encoding = "WinAnsi.enc")   # Use WinAnsi because it has the en dash and the degree sign
draw(); dev.off()
cat("Wrote", file.path(FIG_DIR, "figure_2_palaeocoastline_maps.png"), "and .pdf\n")
}

## FIGURE S1. The distances given to BioGeoBEARS, one 10 x 10 matrix per time slice
if (6 %in% PALAEO_PARTS) local({
  AREAS <- c("N", "C", "S", "E", "F", "M", "A", "I", "U", "Z")
  L <- readLines(file.path(OUT_DIR, "distances_matrix_coastlines.txt")); st <- which(L == paste(AREAS, collapse = "\t")); ns <- length(SLICE_TOPS)
  D <- lapply(st, function(s) { m <- do.call(rbind, lapply(strsplit(trimws(L[s + 1:10]), "\\s+"), as.numeric)); dimnames(m) <- list(AREAS, AREAS); m })
  stopifnot(length(D) == ns, all(sapply(D, isSymmetric)), all(sapply(D, function(m) all(diag(m) == 1))))
  ages <- sort(c(KS_AGES, 55)); in_slice <- function(s) ages[ages >= SLICE_TOPS[s] & (ages < SLICE_BOTTOMS[s] | s == ns)]
  imposed <- function(s) { a <- in_slice(s); c(EA = any(as.character(a) %in% names(EA_OVERRIDE_PANEL)), FA = any(a > ARABIA_AFRICA_BEFORE)) }
  # Colour by distance on a log scale: contact darkest; white text on dark cells
  ramp <- colorRampPalette(c("#1c5cab", "#86b6ef", "#EAF2FB", "#FFFFFF"))(100); top <- log(max(unlist(D)))
  col_of <- function(v) if (v == 1) "#0d366b" else ramp[1 + round(99 * log(v) / top)]
  draw <- function() {
    par(mfrow = c(4, 2), mar = c(0.3, 1.2, 2.6, 0.4), family = "Helvetica")
    for (k in seq_len(ns)) { s <- ns + 1 - k; m <- D[[s]]; im <- imposed(s)                 
      plot(NA, xlim = c(0.4, 9.5), ylim = c(9.5, 0.5), xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
      for (i in 1:9) for (j in (i + 1):10) { v <- m[i, j]; rect(j - 1.5, i - 0.5, j - 0.5, i + 0.5, col = col_of(v), border = "white", lwd = 0.6)
        text(j - 1, i, if (v == 1) "<50" else formatC(round(v * FLOOR_KM), format = "d", big.mark = ","), cex = 0.68, col = if (v == 1 || log(v) / top < 0.22) "white" else "black") }
      for (q in names(im)[im]) { z <- sort(match(strsplit(q, "")[[1]], AREAS)); rect(z[2] - 1.5 + 0.04, z[1] - 0.46, z[2] - 0.54, z[1] + 0.46, border = "#CC3311", lwd = 1.5) }
      text(1:9, 0.28, AREAS[2:10], cex = 0.75, font = 2, xpd = NA); text(0.28, 1:9, AREAS[1:9], cex = 0.75, font = 2, xpd = NA)
      lab <- if (s == ns) sprintf("%s\u2013%s Ma", if (is.na(MAX_ROOT)) "root" else sprintf("%.1f", MAX_ROOT), age_label(SLICE_TOPS[s])) 
      else sprintf("%s\u2013%s Ma", age_label(SLICE_BOTTOMS[s]), age_label(SLICE_TOPS[s]))
      mtext(sprintf("%s  %s", LETTERS[k], lab), side = 3, line = 1.2, adj = 0, font = 2, cex = 0.72) }
  }
  dir.create("report_figures", showWarnings = FALSE); f <- "report_figures/figure_S1_distance_matrices"
  pdf(paste0(f, ".pdf"), width = 7.5, height = 9.2, encoding = "WinAnsi.enc", family = "Helvetica"); draw(); dev.off()
  png(paste0(f, ".png"), width = 7.5, height = 9.2, units = "in", res = 300, type = if (capabilities("aqua")) "quartz" else "cairo"); draw(); dev.off()
  cat("Wrote", paste0(f, ".pdf / .png"), "\n")
})
cat("Finished.\n")