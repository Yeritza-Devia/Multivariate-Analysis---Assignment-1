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


evaluar_mds <- function(nombre) {
  D_mat <- dist_list[[nombre]]
  n <- nrow(D_mat)
  H <- diag(n) - (1 / n) * matrix(1, n, n)
  
  # Matriz de Gram sobre D^2: G = -0.5 * H * D^2 * H (coincide con make_euclidean)
  G_raw   <- -0.5 * H %*% D_mat %*% H
  eigs    <- eigen(G_raw, symmetric = TRUE)$values
  min_eig <- min(eigs)
  n_neg   <- sum(eigs < -1e-10)
  
  # Validación y corrección de Lingoes con make_euclidean()
  euc_res       <- make_euclidean(D_mat)
  necesito_corr <- euc_res$transformed
  D_valid_sq    <- if (is.list(euc_res)) euc_res$D_euc else euc_res
  
  # Pasar a distancias lineales D = sqrt(D^2) para cmdscale()
  D_lin_raw <- sqrt(pmax(D_mat, 0))
  mds_raw   <- cmdscale(D_lin_raw, k = 3, eig = TRUE)
  
  D_lin <- sqrt(pmax(D_valid_sq, 0))
  mds   <- cmdscale(D_lin, k = 3, eig = TRUE)
  
  Y2 <- mds$points[, 1:2]
  coords_list[[nombre]] <<- Y2
  
  pos_eigs <- mds$eig[mds$eig > 0]
  var_2d   <- sum(pos_eigs[1:2]) / sum(pos_eigs) * 100
  var_3d   <- sum(pos_eigs[1:3]) / sum(pos_eigs) * 100
  
  d_orig   <- as.dist(D_lin)
  d_proj   <- dist(Y2)
  stress   <- sqrt(sum((d_orig - d_proj)^2) / sum(d_orig^2))
  cor_dist <- cor(d_orig, d_proj)
  
  c(
    Min_Autovalor = round(min_eig, 6),
    Autoval_Neg   = n_neg,
    Lingoes_Corr  = as.numeric(necesito_corr),
    GOF_1_raw     = round(mds_raw$GOF[1], 4),
    GOF_2_raw     = round(mds_raw$GOF[2], 4),
    GOF_valid     = round(mds$GOF[1], 4),
    Var_2D_pct    = round(var_2d, 2),
    Var_3D_pct    = round(var_3d, 2),
    Stress_2D     = round(stress, 4),
    Cor_Dist_2D   = round(cor_dist, 4)
  )
}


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
#Validate is euclidean:
D <- sqrt(pmax(D_ggower_rob, 0))
mds <- cmdscale(D, k=n-1,eig=TRUE)

eigs_pos <- mds$eig[mds$eig > 1e-10]

var_exp  <- (eigs_pos / sum(eigs_pos)) * 100
var_acum <- cumsum(var_exp)
tabla_eigs <- data.frame(
  Dimension      = paste0("Dim ", 1:10),
  Autovalor      = round(eigs_pos[1:10], 4),
  Var_Expli_pct  = round(var_exp[1:10], 2),
  Var_Acum_pct   = round(var_acum[1:10], 2)
)

cat("--- Explained Variability by Dimention ---\n")
print(tabla_eigs, row.names = FALSE)


# 1.4. Extracción de las coordenadas principales (2D y 3D) para los pasos siguientes
Y_mds <- mds$points[, 1:3]
colnames(Y_mds) <- c("Dim1", "Dim2", "Dim3")
rownames(Y_mds) <- rownames(data_clean)

# 1.5. Scree Plot (Gráfico de sedimentación para elección de q dimensiones)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))

# Gráfico A: Porcentaje individual por dimensión
barplot(
  var_exp[1:10],
  names.arg = 1:10,
  col       = c("#2b5c8f", "#2b5c8f", "#5b8cc4", rep("gray80", 7)),
  border    = NA,
  ylim      = c(0, max(var_exp[1:10]) * 1.15),
  xlab      = "Dimensión Principal (q)",
  ylab      = "Variabilidad Explicada (%)",
  main      = "Scree Plot (Varianza Individual)"
)
text(
  x      = seq(0.7, by = 1.2, length.out = 10),
  y      = var_exp[1:10] + 1.2,
  labels = paste0(round(var_exp[1:10], 1), "%"),
  cex    = 0.75
)

# Gráfico B: Variabilidad acumulada
plot(
  1:10, var_acum[1:10],
  type = "b", pch = 19, lwd = 2, col = "#2b5c8f",
  ylim = c(0, 100),
  xlab = "Número de Dimensiones (q)",
  ylab = "Variabilidad Acumulada (%)",
  main = "Varianza Explicada Acumulada"
)
abline(h = c(40, 50), lty = 2, col = "firebrick")
text(1:10, var_acum[1:10] + 4, labels = paste0(round(var_acum[1:10], 1), "%"), cex = 0.75)

par(mfrow = c(1, 1))

##Graphic representation

# Correlaciones de Spearman de las 11 cuantitativas con Dim1, Dim2 y Dim3
cor_cont <- cor(data_clean[, idx_cont], Y_mds[, 1:3], method = "spearman")

pct_d1 <- round(var_exp[1], 2)
pct_d2 <- round(var_exp[2], 2)
pct_d3 <- round(var_exp[3], 2)

plot_plano_cuant <- function(dim_x, dim_y, pct_x, pct_y) {
  x_pts <- Y_mds[, dim_x]
  y_pts <- Y_mds[, dim_y]
  escala <- min(max(abs(x_pts)), max(abs(y_pts))) * 0.85
  
  plot(
    x_pts, y_pts,
    pch  = 16,
    col  = adjustcolor("gray45", alpha.f = 0.6),
    cex  = 0.85,
    xlab = paste0("Dimensión ", dim_x, " (", pct_x, "%)"),
    ylab = paste0("Dimensión ", dim_y, " (", pct_y, "%)"),
    main = paste0("Dim ", dim_x, " vs Dim ", dim_y)
  )
  abline(h = 0, v = 0, lty = 2, col = "gray75")
  
  arrows(
    x0 = 0, y0 = 0,
    x1 = cor_cont[, dim_x] * escala,
    y1 = cor_cont[, dim_y] * escala,
    length = 0.08, lwd = 1.6, col = "#1b4f72"
  )
  text(
    x      = cor_cont[, dim_x] * escala * 1.12,
    y      = cor_cont[, dim_y] * escala * 1.12,
    labels = rownames(cor_cont),
    col    = "#1b4f72", cex = 0.72, font = 2
  )
}

par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
plot_plano_cuant(1, 2, pct_d1, pct_d2)
plot_plano_cuant(1, 3, pct_d1, pct_d3)
plot_plano_cuant(2, 3, pct_d2, pct_d3)
par(mfrow = c(1, 1))


# ==============================================================================
# BLOQUE 2: 4 GRÁFICOS DE SEGMENTACIÓN POR VARIABLES CUALITATIVAS (Dim 1 vs Dim 2)
# ==============================================================================

vars_qual <- c(idx_bin, idx_cat) # Las 4 variables cualitativas (2 binarias + 2 categóricas)
paleta <- c("#1f78b4", "#e31a1c", "#33a02c", "#ff7f00", "#6a3d9a", "#b15928")

par(mfrow = c(2, 2), mar = c(4.2, 4.2, 3, 1))

for (v in vars_qual) {
  nombre_var <- colnames(data_clean)[v] # Extraer el nombre real de la columna
  fac <- as.factor(data_clean[[v]])
  niveles <- levels(fac)
  cols_grp <- paleta[seq_along(niveles)]
  
  plot(
    Y_mds[, 1], Y_mds[, 2],
    pch  = 16,
    col  = adjustcolor(cols_grp[fac], alpha.f = 0.65),
    cex  = 0.9,
    xlab = paste0("Dimensión 1 (", pct_d1, "%)"),
    ylab = paste0("Dimensión 2 (", pct_d2, "%)"),
    main = paste("Segmentación por:", nombre_var)
  )
  abline(h = 0, v = 0, lty = 2, col = "gray75")
  
  # Calcular y dibujar el centroide (media) de cada categoría
  cent <- aggregate(Y_mds[, 1:2], by = list(Nivel = fac), FUN = mean)
  points(cent$Dim1, cent$Dim2, pch = 18, cex = 1.8, col = "black")
  text(cent$Dim1, cent$Dim2, labels = cent$Nivel, pos = 3, cex = 0.78, font = 2, col = "black")
  
  legend(
    "topleft",
    legend = niveles,
    pch    = 16,
    col    = cols_grp,
    cex    = 0.78,
    bty    = "n"
  )
}

par(mfrow = c(1, 1))


#Coordinate interpretation
#cross correlation/Association coefficientes
#Principal coordinates and orig vars
cor_pearson  <- cor(data_clean[, idx_cont], Y_mds[, 1:3], method = "pearson")
cor_spearman <- cor(data_clean[, idx_cont], Y_mds[, 1:3], method = "spearman")

cat("--- CORRELACIÓN DE PEARSON (Variables Continuas vs Ejes MDS) ---\n")
print(round(cor_pearson, 3))

cat("\n--- CORRELACIÓN DE SPEARMAN (Robusta frente a outliers) ---\n")
print(round(cor_spearman, 3))


vars_qual <- c(idx_bin, idx_cat)

eta2_mat <- sapply(1:3, function(d) {
  sapply(vars_qual, function(v) {
    modelo <- lm(Y_mds[, d] ~ as.factor(data_clean[[v]]))
    summary(modelo)$r.squared
  })
})
colnames(eta2_mat) <- c("Dim1", "Dim2", "Dim3")
rownames(eta2_mat) <- vars_qual

cat("\n--- COEFICIENTE DE ASOCIACIÓN ETA-CUADRADO (Variables Cualitativas) ---\n")
print(round(eta2_mat, 3))


#PRINCIPAL COORDINATES HEATMAP
library(corrplot)
# 1. Función para calcular Cramér's V entre variable nominal y coordenada principal
cramers_v_coord <- function(x_nom, y_cont, n_bins = 4) {
  y_cat <- cut(
    y_cont,
    breaks = unique(quantile(y_cont, probs = seq(0, 1, length.out = n_bins + 1), na.rm = TRUE)),
    include.lowest = TRUE
  )
  tab <- table(as.factor(x_nom), y_cat)
  chi2 <- suppressWarnings(chisq.test(tab, correct = FALSE)$statistic)
  n_obs <- sum(tab)
  k_min <- min(nrow(tab) - 1, ncol(tab) - 1)
  if (k_min <= 0) return(0)
  as.numeric(sqrt(chi2 / (n_obs * k_min)))
}

# 2. Extraer los NOMBRES reales de las columnas (evitando los índices numéricos)
nombres_cuant <- colnames(data_clean)[idx_cont]
vars_nom      <- c(idx_bin, idx_cat)
nombres_cual  <- colnames(data_clean)[vars_nom]

# 3. Matriz de Cuantitativas (Pearson: 3 filas x 11 columnas)
M_cuant <- t(cor(data_clean[, idx_cont], Y_mds[, 1:3], method = "pearson"))
rownames(M_cuant) <- c("Dim 1 (PC1)", "Dim 2 (PC2)", "Dim 3 (PC3)")
colnames(M_cuant) <- nombres_cuant

# 4. Matriz de Cualitativas (Cramér's V: 3 filas x 4 columnas)
M_cual <- sapply(vars_nom, function(v) {
  sapply(1:3, function(d) cramers_v_coord(data_clean[[v]], Y_mds[, d], n_bins = 4))
})
rownames(M_cual) <- c("Dim 1 (PC1)", "Dim 2 (PC2)", "Dim 3 (PC3)")
colnames(M_cual) <- nombres_cual

# Paletas de color degradadas
col_pearson <- colorRampPalette(c("#e07a70", "#f7cac5", "#ffffff", "#c2d9ea", "#6fa3cb"))(200)
col_cramer  <- colorRampPalette(c("#ffffff", "#c2d9ea", "#6fa3cb", "#2b5c8f"))(200)

# ------------------------------------------------------------------------------
# GRÁFICO 1: VARIABLES CUANTITATIVAS (Correlación de Pearson [-1, 1])
# ------------------------------------------------------------------------------
corrplot(
  M_cuant,
  method        = "color",
  col           = col_pearson,
  is.corr       = TRUE,
  addCoef.col   = "black",
  number.cex    = 0.78,
  number.digits = 2,
  tl.col        = "black",
  tl.cex        = 0.85,
  tl.srt        = 45,
  cl.pos        = "b",
  cl.ratio      = 0.25,
  cl.cex        = 0.80,
  mar           = c(1, 0, 5.0, 0), # Margen superior ampliado para nombres largos
  title         = "Quantitative Variables: Pearson Correlation with Principal Coordinates"
)

# ------------------------------------------------------------------------------
# GRÁFICO 2: VARIABLES CUALITATIVAS (Cramér's V [0, 1])
# ------------------------------------------------------------------------------
corrplot(
  M_cual,
  method        = "color",
  col           = col_cramer,
  is.corr       = FALSE,
  col.lim       = c(0, 1),
  addCoef.col   = "black",
  number.cex    = 0.90,
  number.digits = 2,
  tl.col        = "black",
  tl.cex        = 0.95,
  tl.srt        = 35,
  cl.pos        = "b",
  cl.ratio      = 0.25,
  cl.cex        = 0.80,
  mar           = c(1, 0, 5.0, 0),
  title         = "Nominal Variables: Cramér's V Association with Principal Coordinates"
)
#Variable partial influence on the principal coordinates

# ==============================================================================
# BLOQUE A: INFLUENCIA PARCIAL DE VARIABLES (GOWER SOBRE D_ggower_rob)
# ==============================================================================

# 1. Matriz de Gram (G) y autovalores exactos desde tu D_ggower_rob original
D2_orig <- as.matrix(D_ggower_rob)
n_obs   <- nrow(D2_orig)
H       <- diag(n_obs) - matrix(1 / n_obs, nrow = n_obs, ncol = n_obs)
G       <- -0.5 * H %*% D2_orig %*% H
g_diag  <- diag(G)
g_mean  <- mean(g_diag)

eig_G      <- eigen(G, symmetric = TRUE)
eigs_pos   <- eig_G$values[eig_G$values > 1e-10]
V_ref      <- Y_mds[, 1:3]
Lambda_inv <- diag(1 / eigs_pos[1:3])

# 2. Función exacta de distancia cuadrada suplementaria d^2(x_nuevo, x_i) bajo D_ggower_rob
calc_d2_ggower_sup <- function(X_c_new, X_b_new, X_k_new) {
  n_new <- nrow(X_c_new)
  
  # 2A. Bloque continuo: || (x_new - x_i) U^T ||^2 / gv_num
  Z_orig <- X_cont %*% t(U)
  Z_new  <- X_c_new %*% t(U)
  d2_num <- matrix(0, nrow = n_new, ncol = n_obs)
  for (r in seq_len(n_new)) {
    diff_z <- sweep(Z_orig, 2, Z_new[r, ], "-")
    d2_num[r, ] <- rowSums(diff_z^2) / gv_num
  }
  
  # 2B. Bloque binario: 2 * (1 - (a + d) / pb) / gv_bin
  J_new <- matrix(1, nrow = n_new, ncol = pb)
  J_obs <- matrix(1, nrow = n_obs, ncol = pb)
  a_sup <- X_b_new %*% t(X_bin)
  d_sup <- (J_new - X_b_new) %*% t(J_obs - X_bin)
  d2_bin <- (2 * (1 - (a_sup + d_sup) / pb)) / gv_bin
  
  # 2C. Bloque categórico: 2 * (1 - matches / pq) / gv_cat
  matches_sup <- matrix(0, nrow = n_new, ncol = n_obs)
  for (k in seq_len(pq)) {
    matches_sup <- matches_sup + outer(X_k_new[, k], X_cat[, k], "==")
  }
  d2_cat <- (2 * (1 - matches_sup / pq)) / gv_cat
  
  # 2D. Ensamblaje y normalización final por gv_D
  (d2_num + d2_bin + d2_cat) / gv_D
}

# 3. Función de interpolación de Gower sobre el espacio Y_mds original
proyectar_ggower_sup <- function(X_c_new, X_b_new, X_k_new) {
  D2_new_orig <- calc_d2_ggower_sup(X_c_new, X_b_new, X_k_new)
  n_new <- nrow(D2_new_orig)
  Y_new <- matrix(0, nrow = n_new, ncol = 3)
  
  for (r in seq_len(n_new)) {
    d2_r  <- D2_new_orig[r, ]
    g_new <- -0.5 * (d2_r - mean(d2_r) - g_diag + g_mean)
    Y_new[r, ] <- as.numeric(t(g_new) %*% V_ref %*% Lambda_inv)
  }
  colnames(Y_new) <- c("Dim1", "Dim2", "Dim3")
  Y_new
}

# 4. Construir individuo base (mediana en continuas, moda en binarias y categóricas)
moda_vec <- function(x) {
  ux <- unique(x)
  ux[which.max(tabulate(match(x, ux)))]
}

base_cont <- matrix(apply(X_cont, 2, median, na.rm = TRUE), nrow = 1)
colnames(base_cont) <- colnames(X_cont)

base_bin <- matrix(apply(X_bin, 2, moda_vec), nrow = 1)
colnames(base_bin) <- colnames(X_bin)

base_cat <- X_cat[1, , drop = FALSE]
for (k in seq_len(pq)) base_cat[[k]] <- moda_vec(X_cat[[k]])

# 5. Calcular trayectorias parciales por bloque
tray_cuant <- list()
for (j in seq_len(ncol(X_cont))) {
  v_name <- colnames(X_cont)[j]
  vals   <- seq(quantile(X_cont[, j], 0.02, na.rm = TRUE),
                quantile(X_cont[, j], 0.98, na.rm = TRUE),
                length.out = 30)
  m_c <- base_cont[rep(1, length(vals)), , drop = FALSE]
  m_c[, j] <- vals
  m_b <- base_bin[rep(1, length(vals)), , drop = FALSE]
  m_k <- base_cat[rep(1, length(vals)), , drop = FALSE]
  
  tray_cuant[[v_name]] <- proyectar_ggower_sup(m_c, m_b, m_k)
}

tray_cual <- list()
# Binarias (0 vs 1)
for (j in seq_len(pb)) {
  v_name <- colnames(X_bin)[j]
  vals   <- sort(unique(X_bin[, j]))
  m_c <- base_cont[rep(1, length(vals)), , drop = FALSE]
  m_b <- base_bin[rep(1, length(vals)), , drop = FALSE]
  m_b[, j] <- vals
  m_k <- base_cat[rep(1, length(vals)), , drop = FALSE]
  
  tray_cual[[v_name]] <- list(niveles = as.character(vals), coords = proyectar_ggower_sup(m_c, m_b, m_k))
}
# Categóricas
for (j in seq_len(pq)) {
  v_name <- colnames(X_cat)[j]
  vals   <- levels(as.factor(X_cat[[j]]))
  m_c <- base_cont[rep(1, length(vals)), , drop = FALSE]
  m_b <- base_bin[rep(1, length(vals)), , drop = FALSE]
  m_k <- base_cat[rep(1, length(vals)), , drop = FALSE]
  m_k[[j]] <- vals
  
  tray_cual[[v_name]] <- list(niveles = vals, coords = proyectar_ggower_sup(m_c, m_b, m_k))
}

# 1.6 GRÁFICO 1 (SEPARADO): INFLUENCIA PARCIAL DE VARIABLES CUANTITATIVAS
layout(matrix(c(1, 2), nrow = 1), widths = c(3.8, 1.3))

all_cuant_pts <- do.call(rbind, tray_cuant)
xlim_q <- range(all_cuant_pts[, 1]) + c(-0.02, 0.02)
ylim_q <- range(all_cuant_pts[, 2]) + c(-0.02, 0.02)

cols_q <- c("#d95f02", "#333333", "#e7298a", "#1f78b4", "#7f7f7f", "#66a61e",
            "#e6ab02", "#1b9e77", "#984ea3", "#386cb0", "#a65628")
pchs_q <- c(3, 3, 3, 3, 3, 3, 1, 1, 1, 1, 6)

par(mar = c(4.5, 4.5, 3.5, 0.5))
plot(NA, xlim = xlim_q, ylim = ylim_q,
     xlab = paste0("Dimensión 1 (", round(var_exp[1], 2), "%)"),
     ylab = paste0("Dimensión 2 (", round(var_exp[2], 2), "%)"),
     main = "Influencia parcial: Variables cuantitativas (Robust G-Gower)")
grid(col = "gray90", lty = 1); box()

for (k in seq_along(tray_cuant)) {
  pts <- tray_cuant[[k]]
  lines(pts[, 1], pts[, 2], col = adjustcolor(cols_q[k], alpha.f = 0.65), lwd = 1.2)
  points(pts[, 1], pts[, 2], col = cols_q[k], pch = pchs_q[k], cex = 0.80)
  points(pts[nrow(pts), 1], pts[nrow(pts), 2], col = cols_q[k], pch = 17, cex = 1.15)
}

par(mar = c(4.5, 0.2, 3.5, 0.5))
plot.new()
legend("center", legend = names(tray_cuant), col = cols_q, pch = pchs_q,
       lty = 1, cex = 0.85, pt.cex = 0.90, bty = "o", box.col = "gray70")

layout(1)

# 1.7 GRÁFICO 2 (SEPARADO): INFLUENCIA PARCIAL DE VARIABLES CUALITATIVAS
layout(matrix(c(1, 2), nrow = 1), widths = c(3.8, 1.3))

all_cual_pts <- do.call(rbind, lapply(tray_cual, `[[`, "coords"))
xlim_c <- range(all_cual_pts[, 1]) + c(-0.03, 0.03)
ylim_c <- range(all_cual_pts[, 2]) + c(-0.03, 0.03)

cols_c <- c("#1f78b4", "#e31a1c", "#33a02c", "#984ea3")
pchs_c <- c(1, 1, 6, 6)

par(mar = c(4.5, 4.5, 3.5, 0.5))
plot(NA, xlim = xlim_c, ylim = ylim_c,
     xlab = paste0("Dimensión 1 (", round(var_exp[1], 2), "%)"),
     ylab = paste0("Dimensión 2 (", round(var_exp[2], 2), "%)"),
     main = "Influencia parcial: Variables cualitativas (Robust G-Gower)")
grid(col = "gray90", lty = 1); box()

for (k in seq_along(tray_cual)) {
  pts <- tray_cual[[k]]$coords
  niv <- tray_cual[[k]]$niveles
  lines(pts[, 1], pts[, 2], col = cols_c[k], lwd = 1.5)
  points(pts[, 1], pts[, 2], col = cols_c[k], pch = pchs_c[k], cex = 1.2, lwd = 1.5)
  text(pts[, 1], pts[, 2], labels = niv, pos = 3, col = cols_c[k], cex = 0.78, font = 2)
}

par(mar = c(4.5, 0.2, 3.5, 0.5))
plot.new()
legend("center", legend = names(tray_cual), col = cols_c, pch = pchs_c,
       lty = 1, lwd = 1.5, cex = 0.88, pt.cex = 1.05, bty = "o", box.col = "gray70")

layout(1)


#Stability of MDS

#######I#######################
library(vegan)

sensitividad_Gower <- function(p1 = 1, p2 = 2, q_dims = 3, factor_radio = 1) {
  n_obs <- nrow(X_cont)
  Y_ref <- Y_mds[, 1:q_dims, drop = FALSE]
  
  # Matriz para guardar las coordenadas alineadas de cada individuo i en las n-1 réplicas
  # Dimensión: [individuo i, réplica -j, eje]
  coords_jack <- array(NA, dim = c(n_obs, n_obs, q_dims))
  
  for (j in seq_len(n_obs)) {
    idx_sub <- setdiff(seq_len(n_obs), j)
    nb      <- length(idx_sub)
    wb      <- rep(1 / nb, nb)
    
    # 1. Recalcular D_ggower_rob sin el individuo j
    Xc <- X_cont[idx_sub, , drop = FALSE]
    Xb <- X_bin[idx_sub, , drop = FALSE]
    Xk <- X_cat[idx_sub, , drop = FALSE]
    
    rob_b <- dbrobust:::robust_covariance_gv(Xc, wb, alpha = 0.1)
    U_b   <- chol(solve(rob_b$S))
    D_num <- as.matrix(dist(Xc %*% t(U_b)))^2
    gv_n  <- as.numeric(0.5 * crossprod(wb, D_num %*% wb))
    
    Jb    <- matrix(1, nrow = nb, ncol = ncol(Xb))
    ab    <- Xb %*% t(Xb)
    db    <- (Jb - Xb) %*% t(Jb - Xb)
    D_bin <- 2 * (1 - (ab + db) / ncol(Xb))
    diag(D_bin) <- 0
    gv_b  <- as.numeric(0.5 * crossprod(wb, D_bin %*% wb))
    
    mat_b <- matrix(0, nb, nb)
    for (k in seq_len(ncol(Xk))) {
      mat_b <- mat_b + outer(Xk[, k], Xk[, k], "==")
    }
    D_cat <- 2 * (1 - mat_b / ncol(Xk))
    diag(D_cat) <- 0
    gv_c  <- as.numeric(0.5 * crossprod(wb, D_cat %*% wb))
    
    D_s    <- (D_num / gv_n) + (D_bin / gv_b) + (D_cat / gv_c)
    gv_tot <- as.numeric(0.5 * crossprod(wb, D_s %*% wb))
    D2_sub <- D_s / gv_tot
    
    # 2. MDS clásico sobre la submuestra de tamaño n - 1
    D_lin_sub <- sqrt(pmax(D2_sub, 0))
    diag(D_lin_sub) <- 0
    mds_sub <- cmdscale(as.dist(D_lin_sub), k = q_dims, eig = TRUE)
    Y_sub   <- mds_sub$points[, 1:q_dims, drop = FALSE]
    
    # 3. Alineación de Procrustes ortogonal (sin reescalar para conservar escala de Y_ref)
    Y_ref_sub <- Y_ref[idx_sub, , drop = FALSE]
    proc_j    <- procrustes(Y_ref_sub, Y_sub, scale = FALSE, symmetric = FALSE)
    
    coords_jack[idx_sub, j, ] <- proc_j$Yrot
  }
  
  # 4. Calcular radio de sensibilidad Jackknife para cada individuo i en el plano (p1, p2)
  # Error estándar / desviación radial Jackknife alrededor de su posición original Y_ref[i, c(p1, p2)]
  radios <- numeric(n_obs)
  for (i in seq_len(n_obs)) {
    pts_i <- coords_jack[i, -i, c(p1, p2), drop = FALSE]
    pts_i <- matrix(pts_i, ncol = 2)
    diffs <- sweep(pts_i, 2, Y_ref[i, c(p1, p2)], "-")
    # Desviación estándar Jackknife (Efron): sqrt(((n - 1) / n) * sum(||y_i(-j) - y_i||^2))
    radios[i] <- sqrt(((n_obs - 1) / n_obs) * sum(rowSums(diffs^2))) * factor_radio
  }
  
  # 5. Gráfico idéntico al slide (puntos azules + círculos punteados de sensibilidad)
  var_par <- round(var_exp[p1] + var_exp[p2], 4)
  
  xlim_j <- range(c(Y_ref[, p1] - radios, Y_ref[, p1] + radios)) * 1.08
  ylim_j <- range(c(Y_ref[, p2] - radios, Y_ref[, p2] + radios)) * 1.08
  
  par(mar = c(4.5, 4.5, 3.5, 1.5))
  plot(
    Y_ref[, p1], Y_ref[, p2],
    xlim = xlim_j, ylim = ylim_j,
    asp  = 1, # Relación de aspecto 1:1 para que los círculos sean geométricamente redondos
    pch  = 16, col = "blue", cex = 0.55,
    xlab = paste0("Dimensión ", p1, " (", round(var_exp[p1], 2), "%)"),
    ylab = paste0("Dimensión ", p2, " (", round(var_exp[p2], 2), "%)"),
    main = paste0("Porcentaje de variabilidad explicada ", var_par, "%")
  )
  box()
  
  # Dibujar círculo punteado alrededor de cada individuo
  theta <- seq(0, 2 * pi, length.out = 120)
  for (i in seq_len(n_obs)) {
    cx <- Y_ref[i, p1] + radios[i] * cos(theta)
    cy <- Y_ref[i, p2] + radios[i] * sin(theta)
    lines(cx, cy, lty = 3, lwd = 0.9, col = "black")
  }
  
  # Devolver tabla con los individuos más sensibles (mayor radio Jackknife)
  res_sens <- data.frame(
    Individuo = rownames(data_clean),
    Indice    = seq_len(n_obs),
    Dim_p1    = round(Y_ref[, p1], 4),
    Dim_p2    = round(Y_ref[, p2], 4),
    Radio_JK  = round(radios, 4)
  )
  res_sens[order(-res_sens$Radio_JK), ]
}

# Ejecutar para el plano principal (Dim 1 vs Dim 2)
tabla_sens <- sensitividad_Gower(p1 = 1, p2 = 2)
head(tabla_sens, 10)

#######II######################

library(car) # Para dataEllipse() / ellipse() de confianza al 90% y 95%

set.seed(123)
B <- 200 # Número de réplicas bootstrap (múltiplo recomendado para balanceado)
q_dims <- 3
n <- nrow(X_cont)

# 1. Función que calcula la matriz de Gram G y sus autovalores bajo D_ggower_rob
get_gram_eigenvalues <- function(Xc, Xb, Xk) {
  nb <- nrow(Xc)
  wb <- rep(1 / nb, nb)
  
  # Bloque continuo (Robust G-Gower)
  rob_b <- dbrobust:::robust_covariance_gv(Xc, wb, alpha = 0.1)
  U_b   <- chol(solve(rob_b$S))
  D_num <- as.matrix(dist(Xc %*% t(U_b)))^2
  gv_n  <- as.numeric(0.5 * crossprod(wb, D_num %*% wb))
  
  # Bloque binario (Sokal-Michener)
  Jb    <- matrix(1, nrow = nb, ncol = ncol(Xb))
  ab    <- Xb %*% t(Xb)
  db    <- (Jb - Xb) %*% t(Jb - Xb)
  D_bin <- 2 * (1 - (ab + db) / ncol(Xb))
  diag(D_bin) <- 0
  gv_b  <- as.numeric(0.5 * crossprod(wb, D_bin %*% wb))
  
  # Bloque categórico (Matching Coefficient)
  mat_b <- matrix(0, nb, nb)
  for (k in seq_len(ncol(Xk))) {
    mat_b <- mat_b + outer(Xk[, k], Xk[, k], "==")
  }
  D_cat <- 2 * (1 - mat_b / ncol(Xk))
  diag(D_cat) <- 0
  gv_c  <- as.numeric(0.5 * crossprod(wb, D_cat %*% wb))
  
  # Ensamblaje G-Gower
  D_s    <- (D_num / gv_n) + (D_bin / gv_b) + (D_cat / gv_c)
  gv_tot <- as.numeric(0.5 * crossprod(wb, D_s %*% wb))
  D2_mat <- D_s / gv_tot
  
  # Matriz de Gram doblemente centrada: G = -0.5 * H * D^2 * H
  Hb   <- diag(nb) - matrix(1 / nb, nrow = nb, ncol = nb)
  Gb   <- -0.5 * Hb %*% D2_mat %*% Hb
  eigs <- eigen(Gb, symmetric = TRUE, only.values = TRUE)$values
  
  # Autovalores relativos (proporción de variabilidad explicada por cada dimensión)
  eigs_pos <- eigs[eigs > 1e-10]
  eigs_pos[1:q_dims] / sum(eigs_pos)
}

# 2. Autovalores de la muestra original ("Parent sample eigenvalues")
eig_parent <- get_gram_eigenvalues(X_cont, X_bin, X_cat)

# 3. Generar índices para Nonparametric Balanced Bootstrap (Efron & Tibshirani, 1993)
# Cada observación aparece exactamente B veces en el conjunto total de B * n extracciones
pool_indices <- sample(rep(seq_len(n), times = B))
boot_matrix  <- matrix(pool_indices, nrow = n, ncol = B)

# 4. Recolectar distribución de B autovalores bootstrap
boot_eigs <- matrix(NA, nrow = B, ncol = q_dims)
colnames(boot_eigs) <- paste0("PC", 1:q_dims)

for (b in seq_len(B)) {
  idx_b <- boot_matrix[, b]
  res_b <- tryCatch({
    get_gram_eigenvalues(
      Xc = X_cont[idx_b, , drop = FALSE],
      Xb = X_bin[idx_b, , drop = FALSE],
      Xk = X_cat[idx_b, , drop = FALSE]
    )
  }, error = function(e) rep(NA, q_dims))
  
  boot_eigs[b, ] <- res_b
}

# Filtrar réplicas válidas
boot_eigs <- boot_eigs[complete.cases(boot_eigs), , drop = FALSE]
B_ok <- nrow(boot_eigs)

cat("=================================================================\n")
cat("ESTABILIDAD DE AUTOVALORES - BALANCED BOOTSTRAP (B =", B_ok, ")\n")
cat("=================================================================\n")
for (d in 1:q_dims) {
  cat(sprintf("PC%d: Parent = %.4f | Boot Mean = %.4f | SD = %.4f | IC95%% = [%.4f, %.4f]\n",
              d, eig_parent[d], mean(boot_eigs[, d]), sd(boot_eigs[, d]),
              quantile(boot_eigs[, d], 0.025), quantile(boot_eigs[, d], 0.975)))
}

# ==============================================================================
# 5. GRÁFICO DE PARES DE AUTOVALORES (1-2; 1-3; 2-3) CON ELIPSES DE CONFIANZA
# ==============================================================================
# Función auxiliar para dibujar elipse de confianza bivariada (95%) sin depender de car
dibujar_elipse <- function(x, y, level = 0.95, col = "gray35", lwd = 1.5) {
  mat <- cbind(x, y)
  mu  <- colMeans(mat)
  S   <- cov(mat)
  ang <- seq(0, 2 * pi, length.out = 200)
  rad <- sqrt(qchisq(level, df = 2))
  eig_S <- eigen(S)
  axes  <- eig_S$vectors %*% diag(sqrt(pmax(eig_S$values, 0))) %*% rbind(cos(ang), sin(ang)) * rad
  lines(mu[1] + axes[1, ], mu[2] + axes[2, ], col = col, lwd = lwd)
}

pares <- list(c(1, 2), c(1, 3), c(2, 3))

# Límites comunes para los 3 paneles (estilo slide Aurea Grané)
rango_min <- min(c(boot_eigs, eig_parent)) * 0.85
rango_max <- max(c(boot_eigs, eig_parent)) * 1.12
lims <- c(rango_min, rango_max)

layout(matrix(c(1, 2, 3, 4, 4, 4), nrow = 2, byrow = TRUE), heights = c(4.2, 0.9))
par(mar = c(4.5, 4.5, 2.5, 1.2))

for (p in pares) {
  i <- p[1]
  j <- p[2]
  
  x_vals <- boot_eigs[, i]
  y_vals <- boot_eigs[, j]
  
  # Nube de puntos bootstrap
  plot(
    x_vals, y_vals,
    xlim = lims, ylim = lims,
    pch  = 16, cex = 0.55, col = adjustcolor("gray55", alpha.f = 0.65),
    xlab = paste("principal coordinate", i),
    ylab = paste("principal coordinate", j),
    main = paste0("Pair (", i, "-", j, "): 95% Confidence Ellipse")
  )
  
  # Línea diagonal de referencia (lambda_i = lambda_j: frontera de intercambio de ejes)
  abline(a = 0, b = 1, col = "gray30", lwd = 1.1)
  
  # Elipse de confianza al 95%
  dibujar_elipse(x_vals, y_vals, level = 0.95, col = "gray25", lwd = 1.6)
  
  # Centroide de la nube bootstrap (•)
  points(mean(x_vals), mean(y_vals), pch = 16, cex = 1.4, col = "black")
  
  # Autovalores de la muestra original / parent sample (+)
  points(eig_parent[i], eig_parent[j], pch = 3, cex = 1.6, lwd = 2.2, col = "black")
}

# Leyenda inferior idéntica al slide
par(mar = c(0.2, 0.2, 0.2, 0.2))
plot.new()
legend(
  "center",
  legend = c(
    "centroid of the bootstrap cloud",
    "parent sample eigenvalues",
    "95% confidence ellipse",
    expression(lambda[i] == lambda[j] ~ "(axis swap boundary)")
  ),
  pch    = c(16, 3, NA, NA),
  lty    = c(NA, NA, 1, 1),
  lwd    = c(NA, 2.2, 1.6, 1.1),
  pt.cex = c(1.4, 1.5, NA, NA),
  col    = c("black", "black", "gray25", "gray30"),
  horiz  = TRUE,
  bty    = "n",
  cex    = 0.95
)

layout(1)


#-----------CLUSTERING-----------------

