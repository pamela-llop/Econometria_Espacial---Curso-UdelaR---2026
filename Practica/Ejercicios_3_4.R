# =====================================================================
#  Práctica de Econometría Espacial - Resolución
# =====================================================================

library(rstudioapi)
library(spdep)
library(spatialreg)
library(sp)

# Seteamos el directorio de trabajo
setwd(dirname(getActiveDocumentContext()$path))

# funciones generales
comparar_residuos <- function(residuos, datos, 
                              cols = c("longitud", "latitud"),
                              pch = 15, cex_mapa = 3.2, asp = NA,
                              xlab = "Longitud", ylab = "Latitud") {
  k <- length(residuos)
  lim <- max(abs(unlist(residuos)))
  color_de <- function(e) hcl.colors(100, "Blue-Red 3")[cut(e, breaks = seq(-lim, lim, length.out = 101), labels = FALSE)]
  par(mfrow = c(2, k))
  for (nm in names(residuos))
    plot(datos[[cols[1]]], datos[[cols[2]]], pch = pch, cex = cex_mapa, 
         col = color_de(as.numeric(residuos[[nm]])), asp = asp,
         xlab = xlab, ylab = ylab, main = paste("Residuos de", nm))
  for (nm in names(residuos)) {
    e <- as.numeric(residuos[[nm]])
    rezago <- lag.listw(lw, e)
    plot(e, rezago, pch = 16, cex = 0.6, xlab = "Residuo", ylab = "Promedio de los residuos vecinos",
         main = paste("Residuos de", nm), xlim = c(-lim, lim), ylim = c(-lim, lim))
    abline(h = 0, v = 0, lty = 3)
    abline(lm(rezago ~ e), col = "red", lwd = 2)
  }
  par(mfrow = c(1, 1))
  sapply(residuos, function(e) round(unname(coef(lm(lag.listw(lw, as.numeric(e)) ~ as.numeric(e)))[2]), 3))
}


# Grilla de valores del parámetro espacial (lambda en SEM, rho en SAR/SDM) para
# la verosimilitud concentrada
grilla_cv <- seq(-0.95, 0.95, by = 0.05)

# Para cada valor de la grilla, V(theta) = (A'A)^{-1}, con A = I - theta W.
# Depende solo de la W del ejercicio.
calcular_V_theta <- function(W) {
  n <- nrow(W)
  lapply(grilla_cv, function(th) solve(crossprod(diag(n) - th * W)))
}

# Ajuste SEM por máxima verosimilitud concentrada: beta y sigma^2 por mínimos
# cuadrados generalizados. Devuelve beta, lambda y el índice k del valor óptimo
# de la grilla. Necesita y, X y V_theta en el entorno llamador.
ajustar_sem <- function(tr, y, X, V_theta) {
  mejor <- list(ll = -Inf)
  for (k in seq_along(grilla_cv)) {
    R <- chol(V_theta[[k]][tr, tr])                                # V_tr,tr = R'R
    Z <- backsolve(R, X[tr, , drop = FALSE], transpose = TRUE)
    z <- backsolve(R, y[tr], transpose = TRUE)
    b <- solve(crossprod(Z), crossprod(Z, z))
    s2 <- sum((z - Z %*% b)^2) / length(tr)
    ll <- -(length(tr) / 2) * log(s2) - sum(log(diag(R)))
    if (ll > mejor$ll) mejor <- list(ll = ll, k = k, b = as.numeric(b), lambda = grilla_cv[k])
  }
  mejor
}

# Esperanza condicional de la normal: m_te + V_te,tr V_tr,tr^{-1} (y_tr - m_tr)
predecir_sem <- function(ajuste, tr, te, y, X, V_theta) {
  V <- V_theta[[ajuste$k]]
  m <- as.numeric(X %*% ajuste$b)
  as.numeric(m[te] + V[te, tr] %*% solve(V[tr, tr], y[tr] - m[tr]))
}

# Una réplica de validación cruzada: sortea un conjunto de prueba, ajusta cada
# modelo con el entrenamiento y calcula el RMSE de prueba. Para unificar los
# ejercicios, recibe como argumentos la forma de sortear la prueba, los
# modelos a comparar, la función que los ajusta y la que predice, más la
# semilla. En MCO las predicciones son X %*% b por mínimos cuadrados.
una_replica <- function(disenio, b, modelos, sortear_prueba, ajustar, predecir, semilla) {
  set.seed(semilla(disenio, b))
  prueba <- sortear_prueba(disenio)
  te <- which(prueba)
  tr <- which(!prueba)
  rmse <- function(p) sqrt(mean((y[te] - p)^2))
  
  resultados <- data.frame(disenio = disenio, rep = b, n_prueba = length(te))
  for (m in modelos) {
    if (m == "MCO") {
      b_mco <- solve(crossprod(X1[tr, ]), crossprod(X1[tr, ], y[tr]))
      resultados[[m]] <- rmse(X1[te, ] %*% b_mco)
    } else {
      resultados[[m]] <- rmse(predecir(ajustar(m, tr), tr, te))
    }
  }
  resultados
}



# Problema 3 - Zinc en la llanura del río Mosa (datos meuse) -------------------

data(meuse)

meuse$lzinc <- log(meuse$zinc)
meuse$raiz_dist <- sqrt(meuse$dist)
lon = meuse$x
lat = meuse$y
X <- cbind(1, meuse$raiz_dist)                       
coordenadas <- cbind(lon, lat)
n <- nrow(meuse)
Y <- meuse$lzinc

# a) ---

colores <- hcl.colors(100, "YlOrRd", rev = TRUE)[as.integer(cut(Y, 100))]
plot(lon, lat, pch = 16, cex = 1.5, col = colores, asp = 1,
     xlab = "x (m)", ylab = "y (m)", main = "log(zinc)")

# Los valores altos están cerca del río, no están repartidos al azar.


# b) ---

coordenadas[1:10,]
# Las coordenadas están en metros, no en grados.
# Porque meuse es un conjunto de datos holandés (del río Meuse / Maas), 
# publicado por el gobierno. 

# El sistema RD (Rijksdriehoek, "triangulación del reino") es el de Holanda. 
# Allí todos los datos oficiales vienen en el sistema RD, no en latitud/longitud. 
# Es su sistema "nacional" de coordenadas.
# Su origen es la torre de la iglesia Onze Lieve Vrouwetoren en la ciudad de Amersfoort, 
# en el centro de Holanda. No es (0, 0) como podría esperarse. 
# Los holandeses eligieron asignarle (x = 155000, y = 463000) metros para que
# los puntos al sur o al oeste de Amersfoort no tengan coordenadas negativas. 
# Para evitarlo, le "sumaron" un offset grande al origen, 
# de forma que todos los puntos de Holanda tengan coordenadas positivas.


# cada celda está separada de la siguiente por 0.01 grados.
plot(coordenadas, pch = 21, bg = "white", cex = 2, col = "gray70",
     xlab = "Longitud", ylab = "Latitud", asp = 1)
text(coordenadas[1:10, ], labels = 1:10, cex = 0.5)

vecinos <- knn2nb(knearneigh(coordenadas, k = 5)) # observar que no usamos longlat = TRUE
lw <- nb2listw(vecinos, style = "W")

table(card(vecinos))                     # cada punto tiene exactamente 5 vecinos
is.symmetric.nb(vecinos)                 # FALSE: que j sea de los 5 más cercanos de i no implica lo contrario

# Cada punto tiene 5 vecinos porque se fija k, no la distancia. Las distancias
# al quinto vecino van de 118 m a 871 m (mediana 215 m): en zonas densas son
# chicas y en zonas ralas son grandes.

# Grafo de vecindad sobre el mapa
plot(lon, lat, pch = 20, cex = 0.5, col = "gray40",
     xlab = "Longitud", ylab = "Latitud", main = "Grafo de vecindad", asp = 1)
plot(vecinos, cbind(lon, lat), add = TRUE, col = "steelblue", lwd = 0.4, points = FALSE)


# c) ---

moran.test(Y, lw)

# I de Moran positivo y muy significativo: el log(zinc) tiene autocorrelación
# espacial positiva.


# d) ---

mco3 <- lm(lzinc ~ raiz_dist, data = meuse)
summary(mco3)

lm.morantest(mco3, lw)

# Los residuos de modelo_lineal todavía tienen autocorrelación (I = 0.27): la
# distancia al río explica parte de la estructura espacial, pero no toda.

res_mco3 <- residuals(mco3)
colores_r <- hcl.colors(100, "Blue-Red 3")[cut(res_mco3, breaks = seq(-max(abs(res_mco3)), max(abs(res_mco3)), length.out = 101), labels = FALSE)]
plot(lon, lat, pch = 16, cex = 1.5, col = colores_r, asp = 1,
     xlab = "x (m)", ylab = "y (m)", main = "Residuos de modelo_lineal")


# e) ---

# Modelos candidatos: los que tienen alguna forma de dependencia espacial
sar3  <- lagsarlm(lzinc ~ raiz_dist, data = meuse, listw = lw)
sdm3   <- lagsarlm(lzinc ~ raiz_dist, data = meuse, listw = lw, Durbin = TRUE)
sem3  <- errorsarlm(lzinc ~ raiz_dist, data = meuse, listw = lw)
sac3  <- sacsarlm(lzinc ~ raiz_dist, data = meuse, listw = lw)

# AIC de todos los modelos 
modelos <- list(MCO = mco3, SAR = sar3, SEM = sem3, SDM = sdm3, SAC = sac3)
tabla <- data.frame(parametros = sapply(modelos, function(m) attr(logLik(m), "df")),
                    AIC = sapply(modelos, AIC))
tabla$dif_AIC <- tabla$AIC - min(tabla$AIC)
round(tabla[order(tabla$AIC), ], 1)

# El modelo sugerido es el de error espacial (SEM).
#
#   log(zinc) = beta0 + beta1 sqrt(dist) + u,   u = lambda W u + epsilon,
#   epsilon ~ N(0, sigma^2 I_n)
#
#   u        : parte del log(zinc) que la distancia al río no explica (por
#              ejemplo, el aporte de las crecidas o del tipo de suelo, que no
#              se midieron)
#   lambda   : intensidad de la dependencia espacial de esa parte no explicada
#   beta1    : cambio esperado del log(zinc) por cada unidad de sqrt(dist)
#   sigma^2  : varianza del error independiente epsilon

# f) ---

LR.Sarlm(sem3, mco3)                      # H0: lambda = 0

moran.test(as.numeric(residuals(sem3)), lw)

# residuos SEM

res_sem3 <- as.numeric(residuals(sem3))

comparar_residuos(list(MCO = res_mco3, SEM = res_sem3), meuse,
                  cols = c("x", "y"),
                  pch = 16, cex_mapa = 1.3, asp = 1,
                  xlab = "x (m)", ylab = "y (m)")

# lambda mide la intensidad con que la parte del log(zinc) que la distancia al
# río no explica se parece a la de los 5 puntos más cercanos. Con los residuos
# del SEM, el I de Moran ya no es significativo.


# g) ---

# Sensibilidad a la matriz de pesos: k vecinos más cercanos y banda de distancia
d_min <- max(unlist(nbdists(knn2nb(knearneigh(coordenadas, k = 1)), coordenadas)))   # mínimo radio para que todos tengan un vecino
pesos <- list(`k = 3` = knn2nb(knearneigh(coordenadas, k = 3)),
              `k = 5` = vecinos,
              `k = 8` = knn2nb(knearneigh(coordenadas, k = 8)))

sensibilidad <- t(sapply(pesos, function(nb) {
  l <- nb2listw(nb, style = "W")
  s <- errorsarlm(mco3, data = meuse, listw = l)
  c(vecinos_promedio = mean(card(nb)),
    lambda = unname(s$lambda),
    AIC_SEM = AIC(s),
    AIC_MCO = AIC(mco3),
    p_Moran_residuos_SEM = moran.test(as.numeric(residuals(s)), l)$p.value)
}))
round(sensibilidad, 3)

# El lambda estimado y el ajuste dependen de cómo se defina la vecindad: con
# más vecinos, lambda cambia porque cada punto se promedia con otros más
# lejanos. No hay una elección "correcta"; conviene probar varias.

# usar validacion cruzada para elegir el k optimo

# h) ---

# Correlograma de los residuos de modelo_lineal: índice de Moran por orden de
# vecindad (en el grafo de los 5 vecinos más cercanos)
correlograma <- sp.correlogram(vecinos, residuals(mco3), order = 10, method = "I")
I_val <- correlograma$res[, 1]
ee <- sqrt(correlograma$res[, 3])
orden <- seq_along(I_val)
plot(orden, I_val, pch = 18, cex = 1.5,
     xlab = "Orden de vecindad", ylab = "Índice de Moran",
     main = "Correlograma de los residuos de MCO",
     ylim = range(c(I_val - 2 * ee, I_val + 2 * ee, 0)),
     xaxp = c(1, max(orden), max(orden) - 1))
abline(h = 0)
arrows(orden, I_val - 2 * ee, orden, I_val + 2 * ee,
       angle = 90, code = 3, length = 0.05)

# Aqui el orden es de vecindad, no distancia, lo haremos con distancias
# Para llevarlo a metros: I de Moran por clases de distancia de 100 m
cortes <- seq(0, 1000, by = 100)
correlograma_dist <- t(sapply(1:(length(cortes) - 1), function(i) {
  nb <- dnearneigh(coordenadas, cortes[i], cortes[i + 1])
  l <- nb2listw(nb, style = "W", zero.policy = TRUE)
  m <- moran.test(residuals(mco3), l, zero.policy = TRUE, alternative = "two.sided")
  c(desde = cortes[i], hasta = cortes[i + 1], vecinos_prom = mean(card(nb)),
    I = unname(m$estimate[1]), p = m$p.value)
}))

plot((cortes[-1] + cortes[-length(cortes)]) / 2, correlograma_dist[, "I"], type = "b", pch = 16,
     xlab = "Distancia (m)", ylab = "I de Moran de los residuos")
abline(h = 0, lty = 2)

# Por orden: I positivo y significativo hasta el orden 2 (0.27 y 0.12); el 3 ya
# no lo es (0.02). Los órdenes 6 a 8 salen significativos pero con I negativo
# (-0.10, -0.07, -0.06): no es la dependencia positiva que se busca.
# Por distancia: 100-200 m (I = 0.34) y 200-300 m (I = 0.11, p = 0.034); desde
# 300 m ya no es significativo, y más allá de 700 m aparece autocorrelación
# negativa. La dependencia positiva llega a unos 300 m: es una referencia para
# el tamaño del bloque (en la validación se usan 200, 400 y 800 m). Es del
# mismo orden que el rango práctico del modelo geoestadístico (exponencial con
# alcance 170 m: 3 x 170 = 510 m).


# i) ---

# Validación cruzada espacial con bloques cuadrados de lado s metros
# (s = 0: puntos sueltos, es decir, validación aleatoria)
D <- as.matrix(dist(coordenadas))

bloque_de <- function(s) {
  if (s == 0) return(as.character(1:n))
  paste(floor((lon - min(lon)) / s), floor((lat - min(lat)) / s))
}

# Se sortean bloques enteros hasta reunir al menos el 30% de los puntos
sortear_prueba <- function(s) {
  b <- bloque_de(s)
  prueba <- rep(FALSE, n)
  for (u in sample(unique(b))) {
    prueba[b == u] <- TRUE
    if (mean(prueba) >= 0.30) break
  }
  prueba
}

tam <- c(0, 200, 400, 800)
set.seed(1)
t(sapply(tam, function(s) c(lado = s, bloques = length(unique(bloque_de(s))),
                            prop_prueba = mean(sortear_prueba(s)))))

# SEM reestimado con el entrenamiento. La distribución conjunta de Y sale de la
# W de los 155 puntos: los puntos de prueba son datos faltantes, y se estima
# con la verosimilitud de las observaciones de entrenamiento (como en la
# práctica de los cultivos). V(lambda) = (A'A)^{-1}, con A = I - lambda W.
W <- listw2mat(lw)
V_theta <- calcular_V_theta(W)

# Alias para una_replica: aquí solo hay SEM, por lo que ajustar/predecir
# ignoran el nombre del modelo y usan ajustar_sem/predecir_sem.
y <- Y
X1 <- X

una_replica(disenio = 200, b = 1,
            modelos = c("MCO", "SEM"),
            sortear_prueba = sortear_prueba,
            ajustar = function(m, tr) ajustar_sem(tr, y, X, V_theta),
            predecir = function(aj, tr, te) predecir_sem(aj, tr, te, y, X, V_theta),
            semilla = function(s, b) 1000 * s + b)

# k) ---

B <- 100
res_cv <- do.call(rbind, lapply(tam, function(s) do.call(rbind, lapply(1:B, function(b)
  una_replica(disenio = s, b = b,
              modelos = c("MCO", "SEM"),
              sortear_prueba = sortear_prueba,
              ajustar = function(m, tr) ajustar_sem(tr, y, X, V_theta),
              predecir = function(aj, tr, te) predecir_sem(aj, tr, te, y, X, V_theta),
              semilla = function(s, b) 1000 * s + b)))))

# RMSE de prueba de cada réplica, por tamaño de bloque y modelo
niveles <- sort(unique(res_cv$disenio))
pos <- seq_along(niveles)
rango_y <- range(res_cv[, c("MCO", "SEM")])

boxplot(res_cv$MCO ~ factor(res_cv$disenio), at = pos - 0.2, boxwex = 0.3, col = "#C9D7E6", 
        xaxt = "n", xlim = c(0.5, length(pos) + 0.5), ylim = rango_y,
        xlab = "Lado del bloque s (m)", ylab = "RMSE de prueba")
boxplot(res_cv$SEM ~ factor(res_cv$disenio), at = pos + 0.2, boxwex = 0.3, col = "#F4C9C9",
        xaxt = "n", add = TRUE)
axis(1, at = pos, labels = niveles)
legend("topleft", c("MCO", "SEM"), fill = c("#C9D7E6", "#F4C9C9"), bty = "n")

# Con puntos sueltos (s = 0) los modelos espaciales mejoran bastante al modelo
# lineal (SEM 9%): cada punto de prueba tiene vecinos de
# entrenamiento muy cerca. Con bloques de 200 m o más la ventaja se achica a la
# mitad (SEM 4%). La validación aleatoria exagera la
# ventaja. El modelo lineal casi no cambia, porque no
# usa a los vecinos. (Con B = 30 y 155 puntos las diferencias de décimas entre
# 200, 400 y 800 m no son concluyentes.)

# Problema 4 - Precios CABA --------------------------------------------------
# Datos: la base por barrio (barrios_caba.csv, con el mismo id que el GeoJSON) y los
# polígonos de los 48 barrios de la Ciudad. La base tiene un dato por barrio de
# diciembre de 2023 (precios en dólares). Las variables que usa este ejercicio:
#   lp_rel      : mediana, en el barrio, del log del precio menos la mediana del log del
#                 precio de la ciudad (log del precio relativo)
#   prop_entero : proporción de publicaciones de casa o departamento entero
#   ldelitos    : log de los delitos del mes por km2
#   lestab      : log de establecimientos comerciales por km2 (se calcula desde
#                 tot_establishments y area_km2, ambas columnas del CSV)
#   municipio      : municipio a la que pertenece el barrio
# El CSV incluye otras columnas que no se usan, pero quedan disponibles para variantes:
# accommodates, bathrooms, beds, tot_crimes, tot_traffic, min_dist_uni, average_tfi,
# tot_universities, number_hospitals, tot_establishments, area_km2, precio_relativo
# y n_publicaciones.
# Solo están los barrios con al menos 30 publicaciones: 35 de 48 (las medianas de
# los demás son muy ruidosas).

base <- read.csv("barrios_caba.csv")
barrios_sf <- st_read("neighborhoods_coord.geojson", quiet = TRUE)
sf_use_s2(FALSE)

barrios <- merge(barrios_sf[, c("id", "nombre")], base, by = "id")
head(barrios)
n <- nrow(barrios)
n

# Densidad de establecimientos comerciales (log), que se usará como covariable
barrios$lestab <- log(barrios$tot_establishments / barrios$area_km2)

# a) ---

colores <- hcl.colors(100, "YlOrRd", rev = TRUE)[as.integer(cut(barrios$lp_rel, 100))]
plot(st_geometry(barrios), col = colores, border = "white", main = "log del precio relativo")

# Los precios relativos altos están agrupados y no repartidos al azar.


# b) ---

# Centroides de los barrios
centros <- suppressWarnings(st_coordinates(st_centroid(barrios)))

# Mapa de barrios con números
plot(st_geometry(barrios), col = "gray90", border = "white")
text(centros, labels = 1:n, cex = 0.5)

vecinos <- suppressMessages(poly2nb(barrios, queen = TRUE))
# poly2nb (de "polygon to neighbors") recibe un objeto de polígonos 
# (como barrios) y devuelve, para cada polígono, la lista de los polígonos 
# que son sus vecinos.
# queen = FALSE es la torre

lw <- nb2listw(vecinos, style = "W")

table(card(vecinos))                              # cantidad de vecinos por barrio
is.symmetric.nb(vecinos)                          # TRUE: si i es vecino de j, j es vecino de i

W <- listw2mat(lw)
isSymmetric(W)                                    # FALSE: al normalizar por filas pierde la simetría


# c) ---

moran.test(barrios$lp_rel, lw)

# I de Moran positivo y significativo: el precio relativo tiene autocorrelación
# espacial positiva.


# d) ---

mco4 <- lm(lp_rel ~ ldelitos + prop_entero + lestab, data = barrios)
summary(mco4)

lm.morantest(mco4, lw)

res_mco <- residuals(mco4)
colores_r <- hcl.colors(100, "Blue-Red 3")[cut(res_mco, breaks = seq(-max(abs(res_mco)), max(abs(res_mco)), length.out = 101), labels = FALSE)]
plot(st_geometry(barrios), col = colores_r, border = "white", main = "Residuos de modelo_lineal")

# Más publicaciones de enteros se asocian con un mayor precio (1.37, p = 0.006) y
# mayor densidad de establecimientos comerciales con un menor precio (-0.30 por
# unidad de log, p = 0.030). El coeficiente de ldelitos ya no es significativo (0.14,
# p = 0.26): la densidad comercial absorbe parte de lo que antes capturaba el delito.
# Los residuos todavía tienen una autocorrelación fuerte (I = 0.28, p < 0.001):
# falta estructura espacial.


# e) ---

# Validación cruzada con dos diseños: puntos de prueba sueltos (barrios al azar) y
# bloques (municipios enteros). Se sortea hasta reunir al menos el 30% de los barrios.
# Se comparan el modelo lineal, el SAR, el SEM, el SDM y el SAC.
sortear_prueba <- function(diseno) {
  prueba <- rep(FALSE, n)
  if (diseno == "azar") {
    prueba[sample(n, ceiling(0.30 * n))] <- TRUE
  } else {
    for (cm in sample(unique(barrios$municipio))) {
      prueba[barrios$municipio == cm] <- TRUE
      if (mean(prueba) >= 0.30) break
    }
  }
  prueba
}

# Los modelos se reestiman con los barrios de entrenamiento. La distribución conjunta
# del precio sale de la W de los 35 barrios (los de prueba son datos faltantes).
y <- barrios$lp_rel
I <- diag(n)
X1 <- cbind(1, barrios$ldelitos, barrios$prop_entero, barrios$lestab)
X2 <- cbind(X1, W %*% X1[, -1])                                   # (1, X, W X) para el SDM
V_theta  <- calcular_V_theta(W)
Ai_theta <- lapply(grilla_cv, function(th) solve(I - th * W))

# Ajuste por máxima verosimilitud con el entrenamiento (tr): SEM (media X beta),
# SAR y SDM (media (I - rho W)^{-1} X beta), o SAC (dos parámetros: rho en el lag
# y lambda en el error, con grilla doble). beta y sigma^2 por GLS.
ajustar <- function(modelo, tr) {
  mejor <- list(ll = -Inf)
  if (modelo == "SAC") {
    # SAC: Y = rho W Y + X beta + u, u = lambda W u + epsilon.
    # m = (I - rho W)^{-1} X beta,  V(Y) = (I - rho W)^{-1} V(u) (I - rho W)^{-T},
    # con V(u) = ((I - lambda W)'(I - lambda W))^{-1}.
    for (kr in seq_along(grilla_cv)) {
      Ai <- Ai_theta[[kr]]
      Xm_sac <- Ai %*% X1
      for (kl in seq_along(grilla_cv)) {
        V_Y <- Ai %*% V_theta[[kl]] %*% t(Ai)
        R <- tryCatch(chol(V_Y[tr, tr]), error = function(e) NULL)
        if (is.null(R)) next
        Z <- backsolve(R, Xm_sac[tr, , drop = FALSE], transpose = TRUE)
        z <- backsolve(R, y[tr], transpose = TRUE)
        b <- solve(crossprod(Z), crossprod(Z, z))
        s2 <- sum((z - Z %*% b)^2) / length(tr)
        ll <- -(length(tr) / 2) * log(s2) - sum(log(diag(R)))
        if (ll > mejor$ll) mejor <- list(ll = ll, rho = grilla_cv[kr], lambda = grilla_cv[kl],
                                         b = as.numeric(b), Xm = Xm_sac, V = V_Y)
      }
    }
  } else {
    for (k in seq_along(grilla_cv)) {
      R <- chol(V_theta[[k]][tr, tr])
      Xm <- switch(modelo, SEM = X1, SAR = Ai_theta[[k]] %*% X1, SDM = Ai_theta[[k]] %*% X2)
      Z <- backsolve(R, Xm[tr, , drop = FALSE], transpose = TRUE)
      z <- backsolve(R, y[tr], transpose = TRUE)
      b <- solve(crossprod(Z), crossprod(Z, z))
      s2 <- sum((z - Z %*% b)^2) / length(tr)
      ll <- -(length(tr) / 2) * log(s2) - sum(log(diag(R)))
      if (ll > mejor$ll) mejor <- list(ll = ll, k = k, b = as.numeric(b), theta = grilla_cv[k], Xm = Xm)
    }
  }
  mejor
}

# Esperanza condicional de la normal: m_te + V_te,tr V_tr,tr^{-1} (y_tr - m_tr).
# En SAC la V ya viene en el ajuste; en el resto, se toma de V_theta[[k]].
predecir <- function(ajuste, tr, te) {
  V <- if (!is.null(ajuste$V)) ajuste$V else V_theta[[ajuste$k]]
  m <- as.numeric(ajuste$Xm %*% ajuste$b)
  as.numeric(m[te] + V[te, tr] %*% solve(V[tr, tr], y[tr] - m[tr]))
}

una_replica(disenio = "azar", b = 1,
            modelos = c("MCO", "SAR", "SEM", "SDM", "SAC"),
            sortear_prueba = sortear_prueba,
            ajustar = ajustar,
            predecir = predecir,
            semilla = function(d, b) 1000 * b + (d == "municipios"))

B <- 30
res_cv <- do.call(rbind, lapply(c("azar", "municipios"), function(dis) do.call(rbind, lapply(1:B, function(b)
  una_replica(disenio = dis, b = b,
              modelos = c("MCO", "SAR", "SEM", "SDM", "SAC"),
              sortear_prueba = sortear_prueba,
              ajustar = ajustar,
              predecir = predecir,
              semilla = function(d, b) 1000 * b + (d == "municipios"))))))

resumen_cv <- aggregate(cbind(n_prueba, MCO, SAR, SEM, SDM, SAC) ~ disenio, data = res_cv, FUN = mean)
cbind(disenio = resumen_cv$disenio, round(resumen_cv[, -1], 3))

# Boxplots del RMSE de cada modelo, un panel por diseño. Colores pasteles y leyenda
# a la derecha, fuera del área de gráfico.
modelos <- c("MCO", "SAR", "SEM", "SDM", "SAC")
colores <- c("#E5E5E5", "#C9E4CA", "#C9D7E6", "#F4C9C9", "#F0E0C9")   # gris, verde, azul, rosa, beige pasteles
titulos <- c(azar = "Barrios al azar", municipios = "Municipios enteros")
rango_y <- range(res_cv[, modelos])

par(mfrow = c(1, 2), mar = c(4, 4, 3, 1), oma = c(3, 0, 0, 0), xpd = NA)
for (dis in c("azar", "municipios"))
  boxplot(res_cv[res_cv$disenio == dis, modelos], col = colores, names = modelos,
          ylim = rango_y, main = titulos[dis], ylab = "RMSE de prueba",
          xlab = "", border = "gray30")
par(mfrow = c(1, 1), new = TRUE, mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0))
plot.new()
legend("bottom", legend = modelos, fill = colores, border = "gray30", bty = "n",
       horiz = TRUE, inset = c(0, 0))
par(mar = c(5, 4, 4, 2) + 0.1, xpd = FALSE)

# f) ---

# Los tres modelos espaciales mejoran la predicción. Con barrios al azar, el RMSE
# pasa de 0.222 (modelo_lineal) a 0.215 (SAR), 0.188 (SEM) y 0.165 (SDM); con municipios
# enteras, de 0.243 a 0.234 (SAR), 0.212 (SEM) y 0.182 (SDM).
#
# El SAR aporta poco; el SEM y el SDM aportan mucho más. Entre el SEM y el SDM, el
# SDM es claramente mejor en los dos diseños, y con municipios enteras aún más:
# predecir barrios cuyos vecinos inmediatos también son prueba se beneficia de usar
# los rezagos de las covariables (que están disponibles para todos los barrios, aun
# los de prueba).
#
# La validación por municipios es más exigente para todos (el RMSE del modelo lineal
# sube de 0.222 a 0.243), pero el orden entre los modelos no cambia.
#
# Hay réplicas en las que los modelos espaciales predicen peor que el modelo lineal:
# por ejemplo, cuando los barrios de prueba son barrios donde el modelo lineal ya
# acertaba muy bien. En la mayoría de las réplicas, de todas formas, el SEM y el
# SDM lo superan.

# g) ---

# Modelos ajustados con la muestra completa (para comparar coeficientes y AIC)
sar4  <- lagsarlm(lp_rel ~ ldelitos + prop_entero + lestab, data = barrios, listw = lw)
sdm4  <- lagsarlm(lp_rel ~ ldelitos + prop_entero + lestab, data = barrios, listw = lw, Durbin = TRUE)
sem4  <- errorsarlm(lp_rel ~ ldelitos + prop_entero + lestab, data = barrios, listw = lw)
sac4  <- sacsarlm(lp_rel ~ ldelitos + prop_entero + lestab, data = barrios, listw = lw)

# Test de Moran sobre los residuos de cada modelo
modelos_esp <- list(SAR = sar4, SDM = sdm4, SEM = sem4, SAC = sac4)
tabla_moran <- t(sapply(modelos_esp, function(mod) {
  mt <- moran.test(as.numeric(residuals(mod)), lw)
  c(I = unname(mt$estimate["Moran I statistic"]),
    p_valor = mt$p.value)
}))
round(tabla_moran, 3)

# Si ningún test rechaza, los modelos espaciales capturan la autocorrelación que
# dejaba el MCO. Si alguno todavía rechaza, su especificación no alcanza para
# absorber toda la dependencia espacial.
