# =====================================================================
#  Práctica de Econometría Espacial - Resolución
# =====================================================================

library(rstudioapi)
library(spdep)
library(spatialreg)
library(sp)

# Seteamos el directorio de trabajo
setwd(dirname(getActiveDocumentContext()$path))

# funcion general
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


# Problema 1 - Precios de viviendas -----------------------------

viviendas1 <- read.csv("viviendas1.csv")
head(viviendas1)

Y = viviendas1$precio
lon = viviendas1$longitud
lat = viviendas1$latitud

# a) ---

colores <- hcl.colors(100, "YlOrRd", rev = TRUE)[as.integer(cut(Y, 100))]
plot(lon, lat, pch = 15, cex = 3.2, col = colores,
     xlab = "Longitud", ylab = "Latitud", main = "Precio de venta (miles de USD)")

# Los precios altos y bajos se agrupan en zonas contiguas: no están
# repartidos al azar sobre el mapa.


# b) ---

# Coordenadas
coordenadas = cbind(lon, lat) 
coordenadas[1:21,]

# cada celda está separada de la siguiente por 0.01 grados.
plot(coordenadas, pch = 21, bg = "white", cex = 2, col = "gray70",
     xlab = "Longitud", ylab = "Latitud", asp = 1)
text(coordenadas[1:40, ], labels = 1:40, cex = 0.5)

# vecinos
# d2 = 1.1 (solo vecinos este-oeste, por la asimetría lon/lat)
vecinos <- dnearneigh(coordenadas, 0, 1.1, longlat = TRUE)

# dnearneigh toma coordenadas y un radio en km, y te devuelve el grafo 
# de vecindad: quién es vecino de quién según la distancia que elegiste. 
# El tipo de vecindad (solo horizontal, torre, reina, etc.) depende del 
# radio que pongas en función del paso de la grilla.
 
# longlat = TRUE le dice a dnearneigh que las coordenadas son 
# longitud y latitud (grados), y que por lo tanto tiene que calcular 
# la distancia en kilómetros usando la Tierra como esfera:
# distancia más corta entre dos puntos sobre la superficie de una esfera.

vecinos[[1]] 
vecinos

# Esquinas (4 celdas): 1 vecino (el único lateral que queda dentro de la grilla).
# Bordes norte/sur (36 celdas): 2 vecinos (los 2 laterales).
# Bordes este/oeste (36 celdas): 1 vecino (el único lateral).
# Interior (324 celdas): 2 vecinos (los 2 laterales).
# Comprobación: 4*1 + 36*2 + 36*1 + 324*2 = 4 + 72 + 36 + 648 = 760 enlaces

# Grafo de vecindad sobre el mapa
plot(lon, lat, pch = 20, cex = 0.5, col = "gray40",
     xlab = "Longitud", ylab = "Latitud", main = "Grafo de vecindad", asp = 1)
plot(vecinos, coordenadas, add = TRUE, col = "steelblue", lwd = 0.4, points = FALSE)

# d2 = 1.3 (torre: los 4 ortogonales)
vecinos <- dnearneigh(coordenadas, 0, 1.3, longlat = TRUE)
vecinos[[1]] 
vecinos

# Esquinas (4 celdas): 2 vecinos (los 2 ortogonales que quedan dentro de la grilla).
# Bordes no esquina (72 celdas): 3 vecinos (los 3 ortogonales).
# Interior (324 celdas): 4 vecinos (los 4 ortogonales).
# Comprobación: 4*2 + 72*3 + 324*4 = 8 + 216 + 1296 = 1520 enlaces

# Grafo de vecindad sobre el mapa
plot(lon, lat, pch = 20, cex = 0.5, col = "gray40",
     xlab = "Longitud", ylab = "Latitud", main = "Grafo de vecindad", asp = 1)
plot(vecinos, coordenadas, add = TRUE, col = "steelblue", lwd = 0.4, points = FALSE)


# d2 = 1.5 (reina: los 8 ortogonales + diagonales)
vecinos <- dnearneigh(coordenadas, 0, 1.5, longlat = TRUE)
vecinos[[1]] 
vecinos

# Esquinas (4 celdas): 3 vecinos (los 2 ortogonales y el 1 diagonal que queda dentro de la grilla).
# Bordes no esquina (72 celdas): 5 vecinos (los 3 ortogonales y los 2 diagonales).
# Interior (324 celdas): 8 vecinos (los 4 ortogonales y los 4 diagonales).
# Comprobación: 4*3 + 72*5 + 324*8 = 12 + 360 + 2592 = 2964 enlaces


# Grafo de vecindad sobre el mapa
plot(lon, lat, pch = 20, cex = 0.5, col = "gray40",
     xlab = "Longitud", ylab = "Latitud", main = "Grafo de vecindad", asp = 1)
plot(vecinos, coordenadas, add = TRUE, col = "steelblue", lwd = 0.4, points = FALSE)


# k vecinos 
vecinos <- knn2nb(knearneigh(coordenadas, k = 5, longlat = TRUE))
vecinos[[4]] 
vecinos

# Todas las celdas tienen exactamente 5 vecinos (por construcción).
# Comprobación: 400 * 5 = 2000 enlaces dirigidos.
# knn2nb puede dar una matriz asimétrica (i vecino de j no implica j vecino de i);
# nb2listw la simetriza antes de normalizar, por eso el promedio real baja a ~3.8.

# Grafo de vecindad sobre el mapa
plot(lon, lat, pch = 20, cex = 0.5, col = "gray40",
     xlab = "Longitud", ylab = "Latitud", main = "Grafo de vecindad", asp = 1)
plot(vecinos, coordenadas, add = TRUE, col = "steelblue", lwd = 0.4, points = FALSE)


# lw es la matriz de pesos pero en forma de lista (algunas funciones la
# necesitan asi)
lw <- nb2listw(vecinos, style = "W")            # normalizada por filas
lw

W <- listw2mat(lw)

# El total de pares con peso no nulo es 4*3+72*5+324*8 = 12+360+2592 = 2964
# El promedio de vecinos por celda es 2964 / 400 = 7.41

# c) ---

# Autocorrelación espacial en el precio 
moran.test(Y, lw) 

# Rechaza: hay autocorrelación espacial positiva (I>0) en el precio.

# Moran local
I_local <- localmoran(Y, lw)

# Mapa con los valores de I_i con el mapa de precios
par(mfrow = c(1, 2))

colores <- hcl.colors(100, "YlOrRd", rev = TRUE)[as.integer(cut(Y, 100))]
plot(lon, lat, pch = 15, cex = 3.2, col = colores,
     xlab = "Longitud", ylab = "Latitud", main = "Precio de venta (miles de USD)")

colores <- hcl.colors(100, "Blue-Red 3")[cut(I_local[, "Ii"], breaks = 100, labels = FALSE)]
plot(lon, lat, pch = 15, cex = 3.2, col = colores,
     xlab = "Longitud", ylab = "Latitud", main = "Moran local")

# Las celdas azul claro en Moran local + amarillo claro en el precio son "baratas en entorno barato" (cold spots).
# Las celdas azul claro en Moran local + rojo en el precio son "caras en entorno caro" (hot spots).
# Las celdas rojas en Moran local + rojo oscuro en el precio son outliers alto-bajo (caras entre baratas).

# d) ---

mco1 <- lm(precio ~ superficie + antiguedad, data = viviendas1)
summary(mco1)

# Autocorrelación espacial en los residuos
lm.morantest(mco1, lw) #Moran's I test for spatial autocorrelation in residuals from an estimated linear model (lm()).
# El precio tiene autocorrelación espacial y los residuos de modelo_lineal también.
# Falta algo en el modelo: puede ser el rezago de la respuesta, el de las
# covariables, o ambos.

par(mfrow = c(1, 1))
colores_r <- hcl.colors(100, "Blue-Red 3")[as.integer(cut(residuals(mco1), 100))]
plot(lon, lat, pch = 15, cex = 3.2, col = colores_r,
     xlab = "Longitud", ylab = "Latitud", main = "Residuos de modelo_lineal")

# Los residuos de modelo_lineal conservan la estructura espacial: la regresión usual
# no la capta.


# e) ---

# Modelos candidatos: los que tienen alguna forma de dependencia espacial
sar1  <- lagsarlm(precio ~ superficie + antiguedad, data = viviendas1, listw = lw)
sdm1  <- lagsarlm(precio ~ superficie + antiguedad, data = viviendas1, listw = lw, Durbin = TRUE)
sem1  <- errorsarlm(precio ~ superficie + antiguedad, data = viviendas1, listw = lw)
sac1  <- sacsarlm(precio ~ superficie + antiguedad, data = viviendas1, listw = lw)

# AIC de todos los modelos 
modelos <- list(MCO = mco1, SAR = sar1, SEM = sem1, SDM = sdm1, SAC = sac1)
tabla <- data.frame(parametros = sapply(modelos, function(m) attr(logLik(m), "df")),
                    AIC = sapply(modelos, AIC))
tabla$dif_AIC <- tabla$AIC - min(tabla$AIC)
round(tabla[order(tabla$AIC), ], 1)

# El modelo adecuado es el autorregresivo espacial (SAR), 
# que agrega el rezago espacial del precio:
#
#   precio = rho * W precio + beta0 + beta1 * superficie + beta2 * antiguedad + epsilon,
#   epsilon ~ N(0, sigma^2 I_n)
#
# o, de forma equivalente,
#
#   precio = (I - rho W)^{-1} (beta0 + beta1 * superficie + beta2 * antiguedad + epsilon)
#
#   precio     : vector de los 400 precios de venta promedio (miles de USD)
#   W          : matriz de pesos de contigüidad tipo torre, normalizada por filas, de b)
#   W precio   : rezago espacial: promedio del precio de los barrios vecinos
#   rho        : intensidad de la dependencia espacial del precio; con rho = 0 se
#                vuelve al modelo de modelo_lineal
#   beta0      : intercepto
#   beta1      : coeficiente de la superficie promedio (miles de USD por m2)
#   beta2      : coeficiente de la antigüedad promedio (miles de USD por año)
#   sigma^2    : varianza del error, que es independiente entre barrios
#
# Los coeficientes beta no son efectos marginales: el cambio en un barrio se
# propaga a los demás a través de (I - rho W)^{-1}.


# f) ---

# Test de rho = 0 (cociente de verosimilitudes contra MCO)
LR.Sarlm(sar1, mco1)

# ¿Quedó autocorrelación en los residuos?
moran.test(residuals(sar1), lw)

# Con los residuos del SAR, el I de Moran ya no
# es significativo: el rezago espacial captó la dependencia.

# Residuos de los dos modelos. 
res_mco <- residuals(mco1)
res_sar <- as.numeric(residuals(sar1))

# Mapas con la misma escala de colores y gráfico de Moran de los residuos:
# residuo de cada barrio contra el promedio de los residuos de sus vecinos
# (la pendiente de la recta es el I de Moran). Se define una función porque
# se vuelve a usar en los problemas siguientes.
comparar_residuos(list(MCO = res_mco, SAR = res_sar), viviendas1)

# El mapa de MCO tiene zonas contiguas del mismo signo; el del SAR se ve más
# desordenado (la diferencia es sutil, porque rho no es grande). En el gráfico
# de Moran la diferencia es clara: la pendiente de MCO es positiva (0.269) y
# la del SAR es casi nula (-0.021).


# Problema 2 - Precio de viviendas con variable omitida --------------------

viviendas2 <- read.csv("viviendas2.csv")
head(viviendas2)


# a) ---

mco2 <- lm(precio ~ superficie + antiguedad, data = viviendas2)
summary(mco2)

# Respuesta
Y2 = viviendas2$precio

# Autocorrelación espacial en el precio 
moran.test(Y2, lw)

# Autocorrelación espacial en los residuos
lm.morantest(mco2, lw)

# Quedó autocorrelacion espacial en los residuos del sar.
# Falta algo en el modelo: puede ser el rezago de la respuesta, el de las
# covariables, o ambos.

# b) ---

#Modelos candidatos: los que tienen alguna forma de dependencia espacial
sar2  <- lagsarlm(precio ~ superficie + antiguedad, data = viviendas2, listw = lw)
sdm2   <- lagsarlm(precio ~ superficie + antiguedad, data = viviendas2, listw = lw, Durbin = TRUE)
sem2  <- errorsarlm(precio ~ superficie + antiguedad, data = viviendas2, listw = lw)
sac2  <- sacsarlm(precio ~ superficie + antiguedad, data = viviendas2, listw = lw)

# AIC de todos los modelos 
modelos <- list(MCO = mco2, SAR = sar2, SEM = sem2, SDM = sdm2, SAC = sac2)
tabla <- data.frame(parametros = sapply(modelos, function(m) attr(logLik(m), "df")),
                    AIC = sapply(modelos, AIC))
tabla$dif_AIC <- tabla$AIC - min(tabla$AIC)
round(tabla[order(tabla$AIC), ], 1)


# Nos quedamos con un SDM.

# Se sospecha una variable omitida (la calidad escolar) con dependencia espacial
# y relacionada con la superficie. Según la derivación de la teoría, el modelo
# adecuado es el de Durbin espacial (SDM): además del rezago del precio incluye
# los rezagos espaciales de las covariables.
#
#   precio = rho W precio + beta0 + beta1 superficie + beta2 antiguedad
#            + gamma1 W superficie + gamma2 W antiguedad + epsilon,
#   epsilon ~ N(0, sigma^2 I_n)
#
#   rho      : intensidad de la dependencia espacial del precio
#   beta_j   : coeficiente de la covariable j del propio barrio
#   gamma_j  : coeficiente del promedio de la covariable j en los barrios vecinos (W X_j)
#   sigma^2  : varianza del error, independiente entre barrios
#
# Si los gamma fueran cero, quedaría el SAR. Con una variable omitida espacial
# y relacionada con X, los gamma no son libres: gamma_j = -rho * beta_j.

# c) ---

# Mapas y gráficos de Moran de los residuos de MCO y del modelo elegido (SDM)
# (la función comparar_residuos está definida en el Problema 1, ítem h)
comparar_residuos(list(MCO = residuals(mco2), SDM = residuals(sdm2)), viviendas2)

# La pendiente (el I de Moran) baja de 0.402 en MCO a casi cero en el SDM.


