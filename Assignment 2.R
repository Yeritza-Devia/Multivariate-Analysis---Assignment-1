#Libraries
library(ggplot2)
library(corrplot)
library(e1071)
library(GGally)
library(factoextra)
library(gridExtra)
library(dbrobust)
library(cluster)
library(stats)
library(pheatmap)

#-------------DATASET-----------
#setwd('/Users/danielh/Documents/UC3M/Master/Second term /multivarible analysis/automobile')
#list.files()

#Assignation of the columns names
col_names = c("symboling","normalized_losses","make","fuel_type","aspiration",
              "num_of_doors","body_style","drive_wheels","engine_location","wheel_base","length",
              "width","height","curb_weight","engine_type","num_cylinders","engine_size",
              "fuel_system","bore","stroke","compression_ratio","horsepower","peak_rpm",
              "city_mpg","highway_mpg","price")
data = read.csv('imports-85.data', header = FALSE, col.names = col_names, na.strings = '?') 
dim(data)
##Data pre-processing 
vars_15 <- c(
  "wheel_base", "length", "width", "curb_weight",     
  "engine_size", "bore", "horsepower", "price",       
  "city_mpg", "highway_mpg", "peak_rpm",              
  "fuel_type", "aspiration",                          
  "body_style", "drive_wheels"                        
)
data <- data[, vars_15]
#Clean the data base to drop incomplete observation (with NA features)
data_clean = na.omit(data)
data_clean<- droplevels(data_clean)
dim(data_clean)

#Dataset specifications
#size: 195 (between 100-1000)
nrow(data_clean)
#vars: 15 (between 10-15)
ncol(data_clean)

# Select quantitative variables 
v_quanti <- c(
  "wheel_base", "length", "width", "curb_weight",
  "engine_size", "bore", "horsepower", "price",
  "city_mpg", "highway_mpg", "peak_rpm"
)
df_quanti = data_clean[,v_quanti]
# Select categorical variables
v_cat <- c("fuel_type", "aspiration", "body_style", "drive_wheels")
#Transform to factors
data_clean[v_cat] <- lapply(data_clean[v_cat], as.factor)





#-----------SELECT DISTANCE-----------
##First select distance:

# 2A. Gower clásica y su versión euclídea con make_euclidean()
D_gower_raw <- calculate_distances(
  x = data_clean,
  method = "gower",
  output_format = "matrix",
  squared = TRUE
)
D_gower_euc <- make_euclidean(D_gower_raw)$D_euc


idx_cont <- 1:11
idx_bin  <- 12:13
idx_cat  <- 14:15

data_bin_mod <- data_clean
data_bin_mod[, idx_bin] <- lapply(data_bin_mod[, idx_bin], function(col) {
  as.numeric(col) - 1   # Como ya son factor de 2 niveles, as.numeric(col) da 1 y 2 -> restamos 1 para tener 0 y 1
})

# B) G-Gower y RelMS clásicas al cuadrado (merge_distances con squared = TRUE)
D2_cont <- calculate_distances(data_clean[, idx_cont], method = "mahalanobis", output_format = "matrix", squared = TRUE)
D2_bin  <- calculate_distances(data_bin_mod[, idx_bin],  method = "sokal_michener",     output_format = "matrix", squared = TRUE)
D2_cat  <- calculate_distances(data_clean[, idx_cat],  method = "matching_coefficient",      output_format = "matrix", squared = TRUE)

bloques_D2 <- list(D2_cont, D2_bin, D2_cat)

D_ggower_clas <- merge_distances(bloques_D2, squared = TRUE, RelMS = FALSE)
D_relms_clas  <- merge_distances(bloques_D2, squared = TRUE, RelMS = TRUE)

# 2C. Versiones robustas directamente con robust_distances() (cov_method = "mcd" o "gv")
D_rob_ggower <- robust_distances(
  data = data_clean,
  method = "ggower",
  cont_vars = c("wheel_base", "length", "width", "curb_weight",     
  "engine_size", "bore", "horsepower", "price",       
  "city_mpg", "highway_mpg", "peak_rpm"),
  bin_vars = c("fuel_type", "aspiration"),
  cat_vars = c("body_style", "drive_wheels" ),
  return_dist = FALSE
)



D_rob_relms <- robust_distances(
  data = data_clean,
  cont_vars = c("wheel_base", "length", "width", "curb_weight",     
                "engine_size", "bore", "horsepower", "price",       
                "city_mpg", "highway_mpg", "peak_rpm"),
  bin_vars = c("fuel_type", "aspiration"),
  cat_vars = c("body_style", "drive_wheels" ),
  method = "relms",
  return_dist = FALSE
)

#Our robust Gower version 
# 1. Bloque continuo: exactamente igual que la función por defecto (cov_method = "gv", alpha = 0.1)
D2_cont_rob <- robust_distances(
  data        = data_clean[, idx_cont],
  method      = "ggower",
  cont_vars   = v_quanti,
  bin_vars    = character(0),
  cat_vars    = character(0),
  return_dist = FALSE
)

# 2. Bloque binario: usando calculate_distances con Sokal-Michener (sobre data_bin_mod en 0/1)
D2_bin_sokal <- calculate_distances(
  x             = data_bin_mod[, idx_bin],
  method        = "sokal_michener",
  output_format = "matrix",
  squared       = TRUE
)

# 3. Bloque categórico multiclase: usando calculate_distances con Matching Coefficient
D2_cat_match <- calculate_distances(
  x             = data_clean[, idx_cat],
  method        = "matching_coefficient",
  output_format = "matrix",
  squared       = TRUE
)

# 4. Unión de los 3 bloques igualando su variabilidad geométrica (Robust G-Gower con Sokal)
D_ggower_rob_final <- merge_distances(
  list(D2_cont_rob, D2_bin_sokal, D2_cat_match),
  squared = TRUE,
  RelMS   = TRUE
)

# Lista unificada de matrices cuadradas
dist_list <- list(
  "Gower raw"       = as.matrix(D_gower_raw),
  "Gower"           = as.matrix(D_gower_euc),
  "G-Gower clasica" = as.matrix(D_ggower_clas),
  "RelMS clasica"   = as.matrix(D_relms_clas),
  "Robust G-Gower"  = as.matrix(D_rob_ggower),
  "Robust RelMS"    = as.matrix(D_rob_relms),
  "Robust G-Gowere Mod" = as.matrix(D_ggower_rob),
  "Robust Relms Mod" = as.matrix(D_relms_rob_sokal)
)

# 3. Evaluación y validación euclídea (Teorema de Schoenberg)


make_euclidean(D_gower_euc)
make_euclidean(D_ggower_clas)
make_euclidean(D_relms_clas)
make_euclidean(D_rob_ggower)
make_euclidean(D_ggower_rob_final)
coords_list <- list()

tabla_comparativa <- as.data.frame(t(sapply(names(dist_list), evaluar_mds)))
print(tabla_comparativa)
# 
# 4. GRÁFICAS COMPARATIVAS
#
par(mfrow = c(1, 2), mar = c(8, 4, 3, 1))
barplot(tabla_comparativa$Var_2D_pct, names.arg = rownames(tabla_comparativa),
        las = 2, col = "steelblue", main = "Variabilidad Explicada 2D (%)",
        ylab = "% Varianza", ylim = c(0, max(tabla_comparativa$Var_2D_pct) * 1.15))
barplot(tabla_comparativa$Stress_2D, names.arg = rownames(tabla_comparativa),
        las = 2, col = "tomato", main = "Stress 2D (Menor es mejor)",
        ylab = "Stress", ylim = c(0, max(tabla_comparativa$Stress_2D) * 1.15))

grupo <- as.factor(data_bin_mod$drive_wheels)
paleta <- c("#1f77b4", "#ff7f0e", "#2ca02c")
par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))
for (nombre in names(coords_list)) {
  Y <- coords_list[[nombre]]
  plot(Y[, 1], Y[, 2], col = paleta[grupo], pch = 19, cex = 1.1,
       xlab = "Dimensión 1", ylab = "Dimensión 2",
       main = paste0(nombre, "\n(Var 2D: ", tabla_comparativa[nombre, "Var_2D_pct"], "%)"))
  abline(h = 0, v = 0, lty = 2, col = "gray70")
}
legend("topright", legend = levels(grupo), col = paleta, pch = 19, bty = "n")
par(mfrow = c(1, 1))

# Heatmap nativo de dbrobust sobre la distancia elegida: Robust G-Gower
set.seed(123)
idx_50 <- sample(seq_len(nrow(data_bin_mod)), size = 50)
idx_50 <- idx_50[order(data_bin_mod$drive_wheels[idx_50])]

# 2. Extraer la submatriz de 50x50 de Robust RelMS (euclídea)
D_sub50 <- dist_list[["Robust G-Gower"]][idx_50, idx_50]

# Poner nombres descriptivos en filas y columnas (ej. índice + tracción)
etiquetas_50 <- paste0(idx_50, "_", data_bin_mod$drive_wheels[idx_50])
rownames(D_sub50) <- etiquetas_50
colnames(D_sub50) <- etiquetas_50

# 3. Graficar con visualize_distances()
visualize_distances(D_sub50, method = "heatmap", main   = "Mapa de calor de distancias (Robust G-Gower - muestra n=50)")
visualize_distances(D_sub50, method = "qgraph", main   = "Grafo de distancias (Robust G-Gower - muestra n=50)")


Manhattan <- colorRampPalette(c("steelblue4", "white"))(100)
pheatmap(as.matrix(D_sub50), cluster_rows = FALSE, cluster_cols = FALSE,
         color = Manhattan, main = "Mapa de calor de distancias (Robust G-Gower - muestra n=50)")

#####################nuevo
library(cluster) # Para PAM (k-medoids) y silhouette

# 1. Comparación de Correlación Cofenética (Clustering Jerárquico - Tema 5)
# Evaluamos qué distancia preserva mejor su estructura en un dendrograma (enlace promedio)
cofenetica <- sapply(dist_list, function(D_mat) {
  d_obj <- as.dist(sqrt(D_mat)) # Pasamos de distancia al cuadrado a distancia lineal
  hc <- hclust(d_obj, method = "average")
  cor(d_obj, cophenetic(hc))
})
print(round(cofenetica, 4))

# 2. Selección del número de clusters (k) mediante Silueta Media con PAM (k-medoids)
# Usamos la distancia elegida: Robust RelMS (en escala lineal: sqrt)
D_elegida <- as.dist(sqrt(dist_list[["Robust RelMS"]]))

sil_widths <- sapply(2:8, function(k) {
  pam_fit <- pam(D_elegida, k = k, diss = TRUE)
  pam_fit$silinfo$avg.width
})

plot(2:8, sil_widths, type = "b", pch = 19, col = "steelblue",
     xlab = "Número de clusters (k)", ylab = "Silueta Media",
     main = "Selección de k óptimo (PAM - Robust RelMS)")

# 3. Correlaciones cruzadas para interpretar los ejes MDS (Tema 4, Sección 5)
# Suponiendo que Y_relms son las coordenadas principales de Robust RelMS:
G_relms <- -0.5 * scale(dist_list[["Robust RelMS"]], scale = FALSE) # Doble centrado aproximado
# O mejor, usando cmdscale sobre sqrt(D):
mds_relms <- cmdscale(D_elegida, k = 3, eig = TRUE)
Y_relms <- mds_relms$points

# Correlación de Pearson de las variables cuantitativas con las 2 primeras coordenadas
cor_cuanti <- cor(data_clean[, idx_cont], Y_relms[, 1:2])
print(round(cor_cuanti, 3))






dbrobust:::robust_ggower




X_cont <- as.matrix(data_clean[, idx_cont])
n <- nrow(X_cont)
w <- rep(1/n, n)

rob   <- dbrobust:::robust_covariance_gv(X_cont, w, alpha = 0.1)   # ":::" por si no está exportada
S_gv  <- rob$S
rob$outlier_idx                                                     # los coches apartados

U <- chol(solve(S_gv))
D2_cont_rob <- as.matrix(dist(X_cont %*% t(U)))^2

D2_bin <- calculate_distances(data_bin_mod[, idx_bin], method = "sokal_michener",
                              output_format = "matrix", squared = TRUE)
D2_cat <- calculate_distances(data_clean[, idx_cat], method = "matching_coefficient",
                              output_format = "matrix", squared = TRUE)


gv_cont <- as.numeric(0.5 * crossprod(w, D2_cont_rob %*% w))
gv_bin  <- as.numeric(0.5 * crossprod(w, D2_bin_sokal %*% w))
gv_cat  <- as.numeric(0.5 * crossprod(w, D2_cat_match %*% w))

D_ggower_rob <- merge_distances(list(D2_cont_rob, D2_bin, D2_cat), squared = TRUE, RelMS = FALSE)


D2_bin_jac <- calculate_distances(data_bin_mod[, idx_bin], method = "jaccard",
                                  output_format = "matrix", squared = TRUE)
D_check <- merge_distances(list(D2_cont_rob, D2_bin_jac, D2_cat),matrix_weights = 1 / c(gv_cont, gv_bin, gv_cat), squared = TRUE, RelMS = FALSE)
cor(sqrt(as.matrix(D_check))[ut], sqrt(as.matrix(D_rob_ggower))[ut], method = "spearman")


#############################################
# 1. Bloque continuo
X_cont <- as.matrix(data_clean[, idx_cont])
n <- nrow(X_cont)
w <- rep(1 / n, n)

rob  <- dbrobust:::robust_covariance_gv(X_cont, w, alpha = 0.1)
U    <- chol(solve(rob$S))
D2_cont_rob <- as.matrix(dist(X_cont %*% t(U)))^2
gv_cont <- as.numeric(0.5 * crossprod(w, D2_cont_rob %*% w))

# 2. Bloque binario con Sokal-Michener (TU PROPUESTA)
D2_bin_sokal <- calculate_distances(data_bin_mod[, idx_bin], method = "sokal_michener",
                                    output_format = "matrix", squared = TRUE)
gv_bin_sokal <- as.numeric(0.5 * crossprod(w, D2_bin_sokal %*% w))

# 3. Bloque categórico con Matching Coefficient
D2_cat <- calculate_distances(data_clean[, idx_cat], method = "matching_coefficient",
                              output_format = "matrix", squared = TRUE)
gv_cat <- as.numeric(0.5 * crossprod(w, D2_cat %*% w))

# 4. TU DISTANCIA FINAL (con matrix_weights para igualar variabilidades geométricas)
D_ggower_rob <- merge_distances(
  distance_list  = list(D2_cont_rob, D2_bin_sokal, D2_cat),
  matrix_weights = 1 / c(gv_cont, gv_bin_sokal, gv_cat),
  squared        = TRUE,
  RelMS          = FALSE
)

# --- VERIFICACIÓN CON LA FÓRMULA LITERAL DE JACCARD DE robust_ggower() ---
X_bin <- as.matrix(data_bin_mod[, idx_bin])
inter <- X_bin %*% t(X_bin)
sizes <- rowSums(X_bin)
union_mat <- outer(sizes, sizes, "+") - inter
D2_bin_jac_pkg <- 2 * (1 - inter / union_mat)
D2_bin_jac_pkg[union_mat == 0] <- 2
diag(D2_bin_jac_pkg) <- 0
gv_bin_jac <- as.numeric(0.5 * crossprod(w, D2_bin_jac_pkg %*% w))

D_check <- merge_distances(
  distance_list  = list(D2_cont_rob, D2_bin_jac_pkg, D2_cat),
  matrix_weights = 1 / c(gv_cont, gv_bin_jac, gv_cat),
  squared        = TRUE,
  RelMS          = FALSE
)

# Ahora SÍ dará 1.000000 (o 0.999999+ si la codificación 0/1 de alguna binaria estaba invertida)
cor(sqrt(as.matrix(D_check))[ut], sqrt(as.matrix(D_rob_ggower))[ut], method = "spearman")





############MI METODO#######################################3
# 1. Bloque continuo (idéntico al de Robust G-Gower)
X_cont <- as.matrix(data_clean[, idx_cont])
n <- nrow(X_cont)
w <- rep(1 / n, n)

rob  <- dbrobust:::robust_covariance_gv(X_cont, w, alpha = 0.1)
U    <- chol(solve(rob$S))
D_num_mat <- as.matrix(dist(X_cont %*% t(U)))^2
gv_num    <- as.numeric(0.5 * crossprod(w, D_num_mat %*% w))

# 2. Bloque binario con Sokal-Michener: delta^2 = 2 * (1 - (a + d) / pb)
X_bin <- as.matrix(data_bin_mod[, idx_bin])
pb <- ncol(X_bin)
J  <- matrix(1, nrow = n, ncol = pb)
a  <- X_bin %*% t(X_bin)
d  <- (J - X_bin) %*% t(J - X_bin)
D_bin_mat <- 2 * (1 - (a + d) / pb)
diag(D_bin_mat) <- 0
gv_bin    <- as.numeric(0.5 * crossprod(w, D_bin_mat %*% w))

# 3. Bloque categórico con Matching Coefficient: delta^2 = 2 * (1 - matches / pq)
X_cat <- data_clean[, idx_cat]
pq <- ncol(X_cat)
matches <- matrix(0, n, n)
for (k in seq_len(pq)) {
  matches <- matches + outer(X_cat[, k], X_cat[, k], "==")
}
D_cat_mat <- 2 * (1 - matches / pq)
diag(D_cat_mat) <- 0
gv_cat    <- as.numeric(0.5 * crossprod(w, D_cat_mat %*% w))

# 4. Ensamblaje G-Gower exacto (igualando variabilidad geométrica de los 3 bloques)
D_sum <- (D_num_mat / gv_num) + (D_bin_mat / gv_bin) + (D_cat_mat / gv_cat)
gv_D  <- as.numeric(0.5 * crossprod(w, D_sum %*% w))


#########################################USAR ESTA###############################
D_ggower_rob <- D_sum / gv_D
##################################################################################

############
# 1. Reutilizamos los 3 bloques y sus variabilidades geométricas (con Sokal-Michener en binarias)
# (Si ya los tienes en memoria del paso anterior, no hace falta recalcularlos)
n <- nrow(X_cont)
w <- rep(1 / n, n)
m <- 3 # Tres bloques activos: continuo, binario y categórico

# 2. Matrices de Gram ponderadas y raíz cuadrada (Paso 4 de robust_RelMS)
sqrt_w <- sqrt(w)
Jw <- sqrt_w * diag(n) - tcrossprod(sqrt_w, w)
epsilon <- 1.0e-50
k_fixed <- 10

get_sqrtG <- function(D, gv) {
  GA <- -0.5 * tcrossprod(Jw %*% (D / gv), Jw)
  k_eff <- min(k_fixed, max(1, n - 2))
  
  EI <- tryCatch({
    RSpectra::eigs_sym(GA, k = k_eff, which = "LA")
  }, error = function(e) {
    eigen(GA, symmetric = TRUE)
  })
  
  valid_idx <- EI$values > epsilon
  if (any(valid_idx)) {
    f <- EI$values[valid_idx]
    Z <- as.matrix(EI$vectors[, valid_idx, drop = FALSE])
    sqrt_f_mat <- diag(sqrt(f), nrow = length(f), ncol = length(f))
    Z_scaled <- Z %*% sqrt_f_mat
    sqrtG <- tcrossprod(Z_scaled, Z)
  } else {
    sqrtG <- matrix(0, n, n)
  }
  return(list(G = GA, sqrtG = sqrtG))
}

resA <- get_sqrtG(D_num_mat, gv_num)
resB <- get_sqrtG(D_bin_mat, gv_bin) # Aquí entra tu bloque binario con Sokal-Michener
resC <- get_sqrtG(D_cat_mat, gv_cat)

# 3. Combinación RelMS restando las redundancias cruzadas (Paso 5 de robust_RelMS)
crossAB <- resA$sqrtG %*% resB$sqrtG; crossAB <- crossAB + t(crossAB)
crossAC <- resA$sqrtG %*% resC$sqrtG; crossAC <- crossAC + t(crossAC)
crossBC <- resB$sqrtG %*% resC$sqrtG; crossBC <- crossBC + t(crossBC)

GABC2 <- resA$G + resB$G + resC$G - (1 / m) * (crossAB + crossAC + crossBC)

# 4. Reconstrucción de la matriz de distancias al cuadrado y normalización final
inv_sqrt_w <- 1 / sqrt_w
GABC2 <- outer(inv_sqrt_w, inv_sqrt_w, "*") * GABC2

gABC2 <- diag(GABC2)
DABC2 <- outer(gABC2, gABC2, "+") - 2 * GABC2
diag(DABC2) <- 0

gv_total <- as.numeric(0.5 * crossprod(w, DABC2 %*% w))
D_relms_rob_sokal <- DABC2 / gv_total



#-----------MDS---------------
###MDS###
#Technique related to PCA and Correspondence
#description and visualization of dataset
#Distance matrix -> MDS
#Set of n individual and D matrix of distance
#Represent the n units in a Euclidean space
#Find y1,y2,...,yn st: dij^2=norm2(yi-y2)^2
#The axes are called: Principal Coordinates
#If representation exists: D satisfies Euclidean property
#Requirement: compute an appropriate distance
#Interpretation coul be more difficult than PCA and computational
#more cost, fastMDS solve the problem
#Exist eucliden representation iff G=-1/2HD^(2)H is positive semi-definite
#If G is not positive semi-definite, transform D^~
#G=UΛU'=YY'->Y=UΛ^(1/2)
#rows of Y are the coordinates of n units
#columns of Y are the principal coordinates
#The columns of Y: m latent quantitative variables
#MDS
cmdscale(D_rob_ggower, list=TRUE)
#-----------CLUSTERING-----------------