# NOAA measurement stations density around the world through spherical caps
# www.overfitting.net
# https://www.overfitting.net/2026/12/visualizando-densidades-superficiales.html

library(ggmap)
library(Rcpp)
library(RcppArmadillo)
library(Cairo)  # high quality antialiasing


# Plots resolution
WIDTH=1920
HEIGHT=1200


#################################
# 1. READ WORLD COORDINATES
world=map_data("world")  # (long, lat) pairs for all countries



#################################
# 2. SHAPE OF SPHERICAL CAPS IN LONG/LAT COORDINATES

poligono_casquete_esferico <- function(long,
                                       lat,
                                       alpha = NA_real_,
                                       s = NA_real_,
                                       R = 6371.0,  # Earth average radius in km
                                       n_pts = 180L) {
    tiene_alpha <- !is.na(alpha)
    tiene_s     <- !is.na(s)
    
    if (tiene_alpha && tiene_s) {
        stop("Especifica solo uno de los dos parámetros: 'alpha' o 's', no ambos.")
    }
    if (!tiene_alpha && !tiene_s) {
        stop("Debes especificar 'alpha' (en grados) o 's' (radio geodésico en km).")
    }
    if (is.na(R) || R <= 0) {
        stop("'R' (en km) debe ser positivo.")
    }
    if (is.na(long) || is.na(lat) || abs(lat) > 90) {
        stop("Coordenadas 'long' o 'lat' inválidas.")
    }
    
    deg2rad <- pi / 180
    rad2deg <- 180 / pi
    
    if (tiene_alpha) {
        if (alpha <= 0 || alpha >= 180) {
            stop("'alpha' debe estar estrictamente entre 0 y 180 grados.")
        }
        alpha_rad <- alpha * deg2rad
    } else {
        if (s <= 0 || s >= pi * R) {
            stop("'s' (en km) debe estar entre 0 y pi * R.")
        }
        alpha_rad <- s / R
    }
    
    lon0 <- long * deg2rad
    lat0 <- lat * deg2rad
    
    # Vector unitario del centro del casquete
    cx <- cos(lat0) * cos(lon0)
    cy <- cos(lat0) * sin(lon0)
    cz <- sin(lat0)
    c_vec <- c(cx, cy, cz)
    
    # Vector auxiliar no paralelo a c_vec para generar base ortonormal en el plano tangente
    ref <- if (abs(cz) > 0.999) c(1, 0, 0) else c(0, 0, 1)
    
    cross_prod <- function(a, b) {
        c(
            a[2] * b[3] - a[3] * b[2],
            a[3] * b[1] - a[1] * b[3],
            a[1] * b[2] - a[2] * b[1]
        )
    }
    norm_vec <- function(v) sqrt(sum(v * v))
    
    u <- cross_prod(ref, c_vec)
    u <- u / norm_vec(u)
    v <- cross_prod(c_vec, u)
    
    # Cerrar el polígono repitiendo el primer vértice al final
    beta <- seq(0, 2 * pi, length.out = n_pts + 1L)
    
    cos_a <- cos(alpha_rad)
    sin_a <- sin(alpha_rad)
    
    px <- cos_a * cx + sin_a * (cos(beta) * u[1] + sin(beta) * v[1])
    py <- cos_a * cy + sin_a * (cos(beta) * u[2] + sin(beta) * v[2])
    pz <- cos_a * cz + sin_a * (cos(beta) * u[3] + sin(beta) * v[3])
    
    # Evitar ligeros desbordamientos numéricos fuera de [-1, 1] en asin()
    pz_clamped <- pmax(-1, pmin(1, pz))
    
    out_lat <- asin(pz_clamped) * rad2deg
    out_lon <- atan2(py, px) * rad2deg
    
    data.frame(long = out_lon, lat = out_lat)
}


# Plot families of spherical caps for different longitudes and latitudes
s_radius=1000  # 1000km geodesic radius spherical caps
lats <- seq(-70, 70, length.out = 7)
lons <- seq(-150, 150, length.out = 5)

CairoPNG("spherical_caps_families512.png", width=WIDTH, height=HEIGHT)
    plot(
        NA, xlim = c(-180, 180), ylim = c(-90, 90), asp = 1.2,
        main = paste0("Spherical caps families (", s_radius, "km geodesic radius)"),
        xlab = "longitude", ylab = "latitude",
        xaxt = "n", yaxt = "n"
    )
    
    # World map including country borders
    for (g in unique(world$group)) {
        p <- world[world$group == g, ]
        polygon(p$long, p$lat, col="lightgray", border="white")
    }
    
    for (lon in lons) {
        for (lat in lats) {
            poly_cap <- poligono_casquete_esferico(long = lon, lat = lat, s = s_radius)

            # Evitar líneas horizontales si algún casquete polar cruza el antimeridiano (±180°)
            saltos <- which(abs(diff(poly_cap$long)) > 180)
            px <- poly_cap$long
            py <- poly_cap$lat
            if (length(saltos) > 0L) {
                for (idx in rev(saltos)) {
                    px <- append(px, NA_real_, after = idx)
                    py <- append(py, NA_real_, after = idx)
                }
            }
            
            polygon(
                px,
                py,
                col = adjustcolor("red", alpha.f = 0.12),
                border = "red",
                lwd = 1.1
            )
            points(lon, lat, pch = 16, cex = 0.7, col = "darkred")
        }
    }
    
    axis(1, at = seq(-180, 180, 30))
    axis(2, at = seq(-90, 90, 30))
    abline(h = c(-90, 90), v = c(-180, 180), col = "grey60")
    abline(h = 0, v = 0, lty = 3, col = "grey60")
dev.off()



#################################
# 3. READ NOAA STATIONS DATASET

# NOAA: National Oceanic and Atmospheric Administration (the U.S. federal agency responsible for weather,
#       climate, and oceanic monitoring).
# GHCND: Global Historical Climatology Network – Daily (a daily climate database maintained by NOAA's
#        National Centers for Environmental Information, NCEI).

# Source:
# Info: https://www.ncei.noaa.gov/products/land-based-station/global-historical-climatology-network-daily
#       https://www.ncei.noaa.gov/pub/data/ghcn/daily/readme.txt
# Data: https://www.ncei.noaa.gov/pub/data/ghcn/daily/ghcnd-stations.txt
#       https://www.ncei.noaa.gov/pub/data/ghcn/daily/ghcnd-inventory.txt

# We'll use ghcnd-inventory.txt because it explains to which type each station belongs
# Stations measure combinations of Temperature, Precipitation,...not measuring all the same variables

# stations=read.csv2("ghcnd-stations.csv", dec='.')
stations=read.csv2("ghcnd-inventory.csv", dec='.')

# Quick count of station types
NSTATIONTYPES=length(unique(stations$ElementType))
print(paste0("There are ", NSTATIONTYPES, " station types"))
sort(table(stations$ElementType), decreasing = TRUE)


# Types of stations (NSTATIONTYPES=144 distinct codes)

# 1. Temperature
Temperature <- c(
    "TMAX", "TMIN", "TAVG", "TOBS",
    "DATX", "MDTX", "DATN", "MDTN"
)

# 2. Precipitation
Precipitation <- c(
    "PRCP", "DAPR", "MDPR", "DWPR"
)

# 3. Snow and ice (sin SN01-SN03 ni SX01-SX03)
Snow_Ice <- c(
    "SNOW", "SNWD", "WESD", "WESF", "MDSF", "DASF",
    "THIC", "FRGB", "FRGT", "FRTH"
)

# 4. Wind
Wind <- c(
    "AWND", "AWDR", "WDF1", "WDF2", "WDF5", "WDFG",
    "WDFI", "WDFM", "WSF1", "WSF2", "WSF5", "WSFG",
    "WSFI", "WSFM", "WDMV", "MDWM", "DAWM", "PGTM", "FMTM"
)

# 5. Pressure, humidity and cloudiness
Atmospheric <- c(
    "ASLP", "ASTP", "RHAV", "RHMN", "RHMX",
    "ACMH", "ACMC", "ACSH", "ACSC", "GAHT"
)

# 6. Other atmospheric measurements
Other_Atmospheric <- c(
    "ADPT", "AWBT", "EVAP", "MDEV", "DAEV",
    "MNPN", "MXPN", "PSUN", "TSUN"
)

# 7. Weather phenomena
Weather <- c(
    "WT01", "WT02", "WT03", "WT04", "WT05", "WT06",
    "WT07", "WT08", "WT09", "WT10", "WT11", "WT12",
    "WT13", "WT14", "WT15", "WT16", "WT17", "WT18",
    "WT19", "WT21", "WT22"
)

# 8. Weather in vicinity
Vicinity <- c(
    "WV01", "WV03", "WV07", "WV18", "WV20"
)

# 9. Soil temperature
Soil_Temperature <- c(
    "SN01", "SN02", "SN03", "SX01", "SX02", "SX03",
    "SN32", "SX32", "SX22", "SN52", "SX52",
    "SN11", "SN12", "SN13", "SN51",
    "SX11", "SX12", "SX13", "SX51",
    "SN31", "SX31", "SN33", "SN35", "SX33", "SX35",
    "SN53", "SN55", "SX53", "SX55",
    "SN54", "SX54", "SN34", "SN36", "SX34", "SX36",
    "SN22",
    "SN72", "SN81", "SN82", "SN83",
    "SX72", "SX81", "SX82", "SX83",
    "SN56", "SX56", "SN14", "SX14", "SX21",
    "SN61", "SX61", "SN21", "SN23", "SX23",
    "SN57", "SX57", "SX15", "SX17"
)


# Group definitions in a list
groups <- list(
    Temperature       = Temperature,
    Precipitation     = Precipitation,
    Snow_Ice          = Snow_Ice,
    Wind              = Wind,
    Atmospheric       = Atmospheric,
    Other_Atmospheric = Other_Atmospheric,
    Weather           = Weather,
    Vicinity          = Vicinity,
    Soil_Temperature  = Soil_Temperature
)

# Verification all NSTATIONTYPES=144 codes are taken into account without duplicates -> OK
all_codes <- unlist(groups)

stopifnot(
    length(all_codes) == NSTATIONTYPES,
    length(unique(all_codes)) == NSTATIONTYPES,
    setequal(all_codes, unique(stations$ElementType))
)



#################################
# 4. GENERATE PREVIEW MAPS WITH STATION LOCATIONS

# Generate maps
for (name in names(groups)) {
    
    # Subset and deduplicate coordinates
    substations <- subset(stations, ElementType %in% groups[[name]])
    substations <- unique(substations[c("longitude", "latitude")])  # deduplicate stations with the same location
    
    # Output filename
    filename <- paste0("map_stations512_", name, ".png")
    
    # Plot
    CairoPNG(filename, width=WIDTH, height=HEIGHT)
        plot(
            NA, xlim = c(-180, 180), ylim = c(-90, 90), asp = 1.2,
            main = paste0("Distribution of '", name, "' stations (", nrow(substations), " stations)"),
            xlab = "longitude", ylab = "latitude",
            xaxt = "n", yaxt = "n"
        )
        
        # World map including country borders
        for (g in unique(world$group)) {
            p <- world[world$group == g, ]
            polygon(p$long, p$lat, col="lightgray", border="white")
        }
        
        # Weather stations
        points(substations$longitude, substations$latitude,
               pch=16, cex=0.1, col=adjustcolor("red", alpha.f=0.2))
        
        axis(1, at=seq(-180, 180, 30))
        axis(2, at=seq(-90, 90, 30))
        abline(h=c(-90,90), v=c(-180,180), col="gray")
        abline(h=0, v=0, lty=3)
    dev.off()
}

# The most interesting station distributions are Temperature and specially Precipitation



#################################
# 5. WORLD STATION DENSITY CALCULATIONS

# Compilamos el código C++ (habilitando optimización agresiva si el compilador lo permite)
Sys.setenv("PKG_CXXFLAGS" = "-O3 -march=native")
sourceCpp("conteo_cono.cpp")


# Calcula el número de estaciones dentro de un cono esférico alrededor de cada celda

# Resumen de parametros de densidad_estaciones_esfera() y contar_estaciones_cono_cpp():
# - stations: data.frame de entrada con las estaciones (solo en R).
# - n_lon: numero de columnas de la rejilla en longitud [-180, 180] deg (por defecto 360).
# - n_lat: numero de filas de la rejilla en latitud [90, -90] deg, norte a sur (por defecto 180).
# - alpha: semiangulo del cono esferico en grados (0 < alpha < 180); excluyente con 's'.
# - s: radio geodésico del casquete esferico en km (s = R * alpha_rad); excluyente con 'alpha'.
# - R: radio de la esfera en km (por defecto 6371.0 km); convierte s a radianes via s / R.
# - col_lon: nombre de la columna de longitud en grados dentro de 'stations' (por defecto "lon").
# - col_lat: nombre de la columna de latitud en grados dentro de 'stations' (por defecto "lat").
#
# Reglas clave:
# - Indicar solo uno entre 'alpha' (grados) y 's' (km); ambos o ninguno lanza error.
# - 's' y 'R' van en km; se filtran NAs en R antes de llamar a C++ y se devuelve matriz n_lat x n_lon.

# Wrapper en R para la funciçon en C++
densidad_estaciones_esfera <- function(stations,
                                       n_lon = 360,
                                       n_lat = 180,
                                       alpha = NA_real_,
                                       s = NA_real_,
                                       R = 6371.0,  # Earth average radius in km
                                       units = c("num_stations", "density_stations"),
                                       col_lon = "lon",
                                       col_lat = "lat") {
    
    units <- match.arg(units)
    
    tiene_alpha <- !is.na(alpha)
    tiene_s     <- !is.na(s)
    
    if (tiene_alpha && tiene_s) {
        stop("Especifica solo uno de los dos parámetros: 'alpha' o 's', no ambos.")
    }
    if (!tiene_alpha && !tiene_s) {
        stop("Debes especificar 'alpha' (en grados) o 's' (radio geodésico en km).")
    }
    if (is.na(R) || R <= 0) {
        stop("'R' (en km) debe ser un número positivo.")
    }
    
    if (tiene_alpha) {
        if (alpha <= 0 || alpha >= 180) {
            stop("'alpha' debe estar estrictamente entre 0 y 180 grados.")
        }
        alpha_rad <- alpha * pi / 180
    } else {
        if (s <= 0 || s >= pi * R) {
            stop("'s' (en km) debe ser mayor que 0 y menor que pi * R (semicircunferencia).")
        }
        alpha_rad <- s / R
    }
    
    lon <- as.numeric(stations[[col_lon]])
    lat <- as.numeric(stations[[col_lat]])
    
    # Filtrar posibles NAs para no contaminar el producto escalar en C++
    validos <- !is.na(lon) & !is.na(lat)
    if (any(!validos)) {
        warning(sprintf("Se han descartado %d estaciones con coordenadas NA.", sum(!validos)))
        lon <- lon[validos]
        lat <- lat[validos]
    }
    
    # Llamada al núcleo C++ (Rcpp + OpenMP)
    mat <- contar_estaciones_cono_cpp(
        lon_est = lon,
        lat_est = lat,
        n_lon   = as.integer(n_lon),
        n_lat   = as.integer(n_lat),
        alpha   = if (tiene_alpha) as.numeric(alpha) else NA_real_,
        s       = if (tiene_s) as.numeric(s) else NA_real_,
        R       = as.numeric(R)
    )
    
    # Escalado opcional a densidad de estaciones/km2: Density = n / A
    if (units == "density_stations") {
        area_casquete <- 2 * pi * (R^2) * (1 - cos(alpha_rad))
        mat <- mat / area_casquete
    }
    
    # Nombres de fila/columna con las coordenadas del centro de cada celda
    d_lon <- 360 / n_lon
    d_lat <- 180 / n_lat
    colnames(mat) <- round(-180 + (seq_len(n_lon) - 0.5) * d_lon, 4)
    rownames(mat) <- round( 90 - (seq_len(n_lat) - 0.5) * d_lat, 4)
    
    return(mat)
}



#################################
# 6. PLOT HEATMAPS

s_radius=200  # 200km geodesic radius spherical caps
RESOLGRID=1  # grid resolution

# Version withou
for (name in names(groups)) {
    
    substations <- subset(stations, ElementType %in% groups[[name]])
    substations <- unique(substations[c("longitude", "latitude")])  # deduplicate stations with the same location
    
    # Output filename
    filename <- paste0("heatmap512_", name, ".png")
    
    # Stations density (number of stations actually)
    density <- densidad_estaciones_esfera(substations, n_lon = 360*RESOLGRID, n_lat = 180*RESOLGRID, s = s_radius,
                                          col_lon = "longitude", col_lat = "latitude")
    n_lat <- nrow(density)
    n_lon <- ncol(density)
    d_lon <- 360 / n_lon
    d_lat <- 180 / n_lat

    # Reordenar: filas -> longitud (-180 a 180), columnas -> latitud (-90 a 90)
    z <- t(density[n_lat:1, , drop = FALSE])
    z[z == 0] <- NA  # opcional: deja las celdas con 0 sin color o asigna un color a 0

    x_centers <- -180 + (seq_len(n_lon) - 0.5) * d_lon
    y_centers <-  -90 + (seq_len(n_lat) - 0.5) * d_lat

    pal <- hcl.colors(100, "YlOrRd", rev = TRUE)

    z_rng <- range(z, na.rm = TRUE, finite = TRUE)
    if (!all(is.finite(z_rng))) z_rng <- c(0, 1)
    if (z_rng[1] == z_rng[2]) z_rng <- z_rng[1] + c(0, 1)
    
    CairoPNG(filename, width=WIDTH, height=HEIGHT)
        plot(
            NA, xlim = c(-180, 180), ylim = c(-90, 90), asp = 1.2,
            main = paste0("Number of '", name, "' stations per ", s_radius, "km geodesic radius cap"),
            xlab = "longitude", ylab = "latitude",
            xaxt = "n", yaxt = "n"
        )
        
        image(x = x_centers, y = y_centers, z = z, zlim = z_rng, col = pal, add = TRUE)
        
        # Overlap world map (avoid Antartica)
        for (g in unique(world$group)) {
            p <- world[world$group == g, ]
            if (nrow(p) < 2L) next
            
            if (any(p$region == "Antarctica", na.rm = TRUE)) {  # avoid ugly Antarctica polygon
                x0 <- p$long[-nrow(p)]
                y0 <- p$lat[-nrow(p)]
                x1 <- p$long[-1L]
                y1 <- p$lat[-1L]
                ok <- abs(x1 - x0) <= 180
                segments(x0[ok], y0[ok], x1[ok], y1[ok], col = "darkgrey", lwd = 0.6)
            } else {
                polygon(p$long, p$lat, col = NA, border = "darkgrey", lwd = 0.6)
            }
        }
        
        axis(1, at = seq(-180, 180, 30))
        axis(2, at = seq(-90, 90, 30))
        abline(h = c(-90, 90), v = c(-180, 180), col = "gray")
        abline(h = 0, v = 0, lty = 3)
        
        
        # Leyenda: barra de color superpuesta en el margen derecho (coordenadas en grados)
        n_col <- length(pal)
        x_bar <- c(185, 185+6)
        y_bar <- seq(-80, 80, length.out = n_col + 1L)
        z_bar <- matrix(seq(z_rng[1], z_rng[2], length.out = n_col), nrow = 1L)
        
        image(x = x_bar, y = y_bar, z = z_bar, zlim = z_rng, col = pal, add = TRUE)
        rect(x_bar[1], -80, x_bar[2], 80, border = "black", lwd = 0.8)
        
        ticks <- pretty(z_rng, n = 5L)
        ticks <- ticks[ticks >= z_rng[1] & ticks <= z_rng[2]]
        y_ticks <- -80 + ((ticks - z_rng[1]) / (z_rng[2] - z_rng[1])) * 160
        
        segments(x_bar[2], y_ticks, x_bar[2] + 1.8, y_ticks, col = "black", lwd = 0.8)
        text(
            x = x_bar[2] + 3.2, y = y_ticks,
            labels = format(ticks, trim = TRUE),
            adj = c(0, 0.5), cex = 0.78
        )
    dev.off()
}
