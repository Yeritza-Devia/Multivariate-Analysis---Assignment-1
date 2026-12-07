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

#### DATASET ####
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

data_mds <- data_clean
data_mds[, idx_bin] <- lapply(data_mds[, idx_bin], function(col) {
  as.numeric(col) - 1   # Como ya son factor de 2 niveles, as.numeric(col) da 1 y 2 -> restamos 1 para tener 0 y 1
})

# B) G-Gower y RelMS clásicas al cuadrado (merge_distances con squared = TRUE)
D2_cont <- calculate_distances(data_clean[, idx_cont], method = "mahalanobis", output_format = "matrix", squared = TRUE)
D2_bin  <- calculate_distances(data_mds[, idx_bin],  method = "jaccard",     output_format = "matrix", squared = TRUE)
D2_cat  <- calculate_distances(data_clean[, idx_cat],  method = "cramer",      output_format = "matrix", squared = TRUE)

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



# Lista unificada de matrices cuadradas
dist_list <- list(
  "Gower raw"       = as.matrix(D_gower_raw),
  "Gower"           = as.matrix(D_gower_euc),
  "G-Gower clasica" = as.matrix(D_ggower_clas),
  "RelMS clasica"   = as.matrix(D_relms_clas),
  "Robust G-Gower"  = as.matrix(D_rob_ggower),
  "Robust RelMS"    = as.matrix(D_rob_relms)
)

# 3. Evaluación MDS y validación euclídea (Teorema de Schoenberg)


make_euclidean(D_gower_euc)
make_euclidean(D_ggower_clas)
make_euclidean(D_relms_clas)
make_euclidean(D_rob_ggower)
make_euclidean(D_rob_relms)
coords_list <- list()

tabla_comparativa <- as.data.frame(t(sapply(names(dist_list), evaluar_mds)))
print(tabla_comparativa)
# ==============================================================================
# 4. GRÁFICAS COMPARATIVAS
# ==============================================================================
par(mfrow = c(1, 2), mar = c(8, 4, 3, 1))
barplot(tabla_comparativa$Var_2D_pct, names.arg = rownames(tabla_comparativa),
        las = 2, col = "steelblue", main = "Variabilidad Explicada 2D (%)",
        ylab = "% Varianza", ylim = c(0, max(tabla_comparativa$Var_2D_pct) * 1.15))
barplot(tabla_comparativa$Stress_2D, names.arg = rownames(tabla_comparativa),
        las = 2, col = "tomato", main = "Stress 2D (Menor es mejor)",
        ylab = "Stress", ylim = c(0, max(tabla_comparativa$Stress_2D) * 1.15))

grupo <- as.factor(data_mds$drive_wheels)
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
idx_50 <- sample(seq_len(nrow(data_mds)), size = 50)
idx_50 <- idx_50[order(data_mds$drive_wheels[idx_50])]

# 2. Extraer la submatriz de 50x50 de Robust RelMS (euclídea)
D_sub50 <- dist_list[["Robust G-Gower"]][idx_50, idx_50]

# Poner nombres descriptivos en filas y columnas (ej. índice + tracción)
etiquetas_50 <- paste0(idx_50, "_", data_mds$drive_wheels[idx_50])
rownames(D_sub50) <- etiquetas_50
colnames(D_sub50) <- etiquetas_50

# 3. Graficar con visualize_distances()
visualize_distances(D_sub50, method = "heatmap", main   = "Mapa de calor de distancias (Robust G-Gower - muestra n=50)")
visualize_distances(D_sub50, method = "qgraph", main   = "Grafo de distancias (Robust G-Gower - muestra n=50)")


Manhattan <- colorRampPalette(c("steelblue4", "white"))(100)
pheatmap(as.matrix(D_sub50), cluster_rows = FALSE, cluster_cols = FALSE,
         color = Manhattan, main = "Mapa de calor de distancias (Robust G-Gower - muestra n=50)")

#MDS
cmdscale(D_rob_ggower, list=TRUE)
