# Modelado de Datos no Plano - TFG

# Instalamos librarías empregadas ó longo do traballo
library(MASS)
library(mvtnorm)
library(ggplot2)
library(ggthemes)
library(ks)
library(reshape2)
library(viridis)

# Representamos os casos e os controis de leucemia no noroeste de Inglaterra

# Lectura de datos
leucemia <- read.table("leukaemia_NW_cases.txt", header=TRUE)
dim(leucemia) #233 casos

controles=read.table("leukaemia_NW_controls.txt",header=TRUE)
dim(controles) #988 controles

poly=read.table("NW_poly.txt", header=TRUE)


# Gráfica de casos de leucemia
windows()
plot(leucemia$x, leucemia$y, main = "",
     xlab = "", ylab = "", pch = 16, col = "black",axes=FALSE)
plot(leucemia$x, leucemia$y, main = "",
     xlab = "", ylab = "", pch = 16, col = "black")

# Representamos a área empregando a libraría ggplot2
ggplot() +
  geom_polygon(data = poly, aes(x = x, y = y), fill = NA, color = "black") +
  geom_point(data = leucemia, aes(x = x, y = y), color = "black") +
  theme_minimal() +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank(),  
    panel.grid = element_blank()   
  )


# Gráfica dos controis
windows()
plot(controles$x, controles$y, main = "",
     xlab = "", ylab = "", pch = 16, col = "black")

ggplot() +
  geom_polygon(data = poly, aes(x = x, y = y), fill = NA, color = "black") +
  geom_point(data = controles, aes(x = x, y = y), color = "black") +
  theme_minimal() +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank(),  # Elimina los títulos de los ejes
    panel.grid = element_blank()   # Elimina la cuadrícula
  )


# Se asumimos que os datos proceden dunha normal, só é necesario estimar dous 
# parámetros: o vector de medias e a matriz de varianzas e covarianzas.
# A continuación, realizamos o axuste.

coords <- cbind(leucemia$x, leucemia$y)
mu <- colMeans(coords)
Sigma <- cov(coords)

# Creamos unha grella de puntos para avaliar a densidade
x_seq <- seq(min(coords[,1]), max(coords[,1]), length.out = 100)
y_seq <- seq(min(coords[,2]), max(coords[,2]), length.out = 100)
grid <- expand.grid(x = x_seq, y = y_seq)

# Calculamos a densidade en cada punto.
grid$z <- mvtnorm::dmvnorm(grid, mean = mu, sigma = Sigma)

windows()
ggplot(grid, aes(x = x, y = y, z = z)) +
  geom_contour(color = "blue") +  # Curvas de nivel sen recheo
  geom_point(data = leucemia, aes(x = x, y = y), color = "black", size = 1, alpha = 0.6, inherit.aes = FALSE) +
  labs(title = "",
       x = "", y = "", fill = "") +
  theme_minimal()

# Observamos que a estimación neste caso non capta a estrutura dos datos. Esta
# rixidez nos métodos non paramétricos motiva a busca de métodos máis flexibles,
# os métodos non paramétricos.
# Neste traballo ímonos enfocar no estimador de tipo núcleo, aínda que no script
# "histograma.R" podemos ver as representacións e limitacións do histograma.

# Imos realizar a estimación de tipo núcleo dos casos e controis de leucemia
# mediante distintos selectores de ancho de banda: selector normal, validación
# cruzada e plug-in.

# Agrupamos os datos
datos <- data.frame(leucemia$x, leucemia$y)
colnames(datos)=c("x","y")

datos2 <- data.frame(controles$x, controles$y)
colnames(datos2)=c("x","y")

# Estimacións para os casos

# Selector normal 

n_muestra <- nrow(datos);n_muestra
d_muestra <- ncol(datos);d_muestra
factor <- (4 / (n_muestra * (d_muestra + 2)))^(2 / (d_muestra + 4))
S_hat <- cov(datos);S_hat
H_ns <- factor * S_hat;H_ns

kde_ns <- kde(x = datos, H = H_ns)
plot(kde_ns)

windows()
filled.contour(kde_ns$eval.points[[1]], kde_ns$eval.points[[2]], kde_ns$estimate,
               color.palette = viridis, main = "")


# Validación cruzada insesgada 

H_ucv <- Hscv(datos)
kde_ucv <- kde(x = datos, H = H_ucv)
plot(kde_ucv)


windows()
filled.contour(kde_ucv$eval.points[[1]], kde_ucv$eval.points[[2]], kde_ucv$estimate,
               color.palette = viridis, main = "")


# Plug-in

H_pi <- Hpi(datos)
kde_pi <- kde(x = datos, H = H_pi)

windows()
filled.contour(kde_pi$eval.points[[1]], kde_pi$eval.points[[2]], kde_pi$estimate,
               color.palette = viridis, main = "")


# Estimación para os controis
recorte_superior <- 0.95

# Axustamos os límites
xlim <- range(datos2$x)
ylim <- range(datos2$y)
ylim[2] <- ylim[1] + recorte_superior * (ylim[2] - ylim[1])

# Selector normal

n_muestra <- nrow(datos2);n_muestra
d_muestra <- ncol(datos2);d_muestra
factor <- (4 / (n_muestra * (d_muestra + 2)))^(2 / (d_muestra + 4))
S_hat <- cov(datos2);S_hat
H_ns2 <- factor * S_hat;H_ns2

kde_ns2 <- kde(x = datos2, H = H_ns2, xmin = c(xlim[1], ylim[1]), xmax = c(xlim[2], ylim[2]))
plot(kde_ns2)

windows()
filled.contour(kde_ns2$eval.points[[1]], kde_ns2$eval.points[[2]], kde_ns2$estimate,
               color.palette = viridis, main = "")

# Validación cruzada

H_ucv2 <- Hscv(datos2)
kde_ucv2 <- kde(x = datos2, H = H_ucv2, xmin = c(xlim[1], ylim[1]), xmax = c(xlim[2], ylim[2]))

windows()
filled.contour(kde_ucv2$eval.points[[1]], kde_ucv2$eval.points[[2]], kde_ucv2$estimate,
               color.palette = viridis, main = "",
               ylim = ylim)

# Plug-in
recorte_superior <- 0.90
recorte_inferior <- 0.93
xlim <- range(datos2$x)
ylim <- range(datos2$y)
ylim[2] <- ylim[1] + recorte_superior * (ylim[2] - ylim[1])
ylim[1] <- ylim[2] - recorte_inferior * (ylim[2] - ylim[1])


H_pi2 <- Hpi(datos2)
kde_pi2 <- kde(x = datos2, H = H_pi2, xmin = c(xlim[1], ylim[1]), xmax = c(xlim[2], ylim[2]))

windows()
filled.contour(kde_pi2$eval.points[[1]], kde_pi2$eval.points[[2]], kde_pi2$estimate,
               color.palette = viridis, main = "")


# CONCLUSIÓN
# Os resultados das estimacións revelan diferenzas significativas entre as distribucións
# espaciais dos casos e dos controis de leucemia. Mentres que os controis mostran unha
# estrutura unimodal, os casos amosan unha distribución bimodal.
# Isto suxire a posible presenza de focos de risco nas zonas onde non cabería esperar
# unha alta concentración de casos, sobre todo na rexión noroeste, que poden estar 
# asociados a exposicións localizadas como fontes de radiación ou complexos industriais.




