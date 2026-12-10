#Fabian Encarnacion
#Lily Yang
#Yeritza Devia
library(corrplot)
library("tidyverse")
library(GGally)
library(car)
library(leaps)
library(splines)


##Read data-----
#Read data without stringsAsFactors
train <- read.csv("train_1.csv")
test <- read.csv("test_1.csv")
summary(train)
dim(train)
summary(test)
dim(test)

##Exploratory Data Analysis-----
#Quatitative variables
v_quant <- c(
  "rent","surface_m2","rooms",
  "bathrooms","floor","n_photos",
  "total_rooms","listing_days",
  "metro_dist_m","building_age"
)

#Quanlitative variables
v_qual <- setdiff(names(train), c(v_quant, "id"))


#Create a subsets of train
train_quant <- train[v_quant]
train_qual <- train[v_qual]
summary(train_quant)
ggpairs(train_quant)
hist(train$rent)
hist(log(train$rent))

##Verify missing values----
sum(is.na(train)) #191 missing values
#Energy Cert
#Replace "" to "Missing"
train$energy_cert[is.na(train$energy_cert) | trimws(train$energy_cert) == ""]="Missing"
#Metro distance
#Calculate medians by district
medians_distrito <- train %>%
  group_by(district) %>%
  summarise(media_metro = median(metro_dist_m, na.rm = TRUE), .groups = "drop")
#Replace the missing values by the medians of corresponding districs
train <- train %>%
  left_join(medians_distrito, by = "district") %>%
  mutate(metro_dist_m = coalesce(metro_dist_m, media_metro)) %>%
  select(-media_metro)
#Number of photos
#Replace the missing value of photos with 0
train$n_photos[is.na(train$n_photos)]=0
#We check now there are no missing values
sum(is.na(train))




##Variable Transformation----
#Transform variables to factor
#energy_cert
train$energy_cert=as.factor(train$energy_cert)
#district
train$district=as.factor(train$district)
#elevator
train$elevator=as.factor(train$elevator)
#parking
train$parking=as.factor(train$parking)
#terrace
train$terrace=as.factor(train$terrace)
#furnished
train$furnished=as.factor(train$furnished)
#ac
train$ac=as.factor(train$ac)
#Drop id
train$id=NULL

##Model fitting----
#Function to evaluate RMSE
eval_cv_lm <- function(formula_modelo, data, k = 10, seed = 123) {
  set.seed(seed)
  n <- nrow(data)
  folds <- sample(rep(1:k, length.out = n))
  rmse_folds <- numeric(k)
  
  for (i in 1:k) {
    train_cv <- data[folds != i, ]
    val_cv   <- data[folds == i, ]
    
    mod <- lm(formula_modelo, data = train_cv)
    pred <- predict(mod, newdata = val_cv)
    ##pred <- pmax(pred, log(min(train_cv$rent)))
    
    rmse_folds[i] <- sqrt(mean((log(val_cv$rent) - pred)^2))
  }
  return(mean(rmse_folds))
}


#Base model 
m1 <- lm(log(rent)~.,train)
summary(m1)
eval_cv_lm(m1, train)
r <- rstudent(m1)

#Graphs residuals of the predictors 
par(mfrow = c(3, 3))
for (v in v_quant ) {
  plot(train[[v]], r, xlab = v, ylab = "Studentized residuals",
       pch = 16, cex = 0.4, col = "grey40")
  abline(h = 0, col = "blue", lty = 2)
  lines(lowess(train[[v]], r), col = "red", lwd = 2)
}
par(mfrow = c(1, 1))

#Building age transformations
train$age_dec <- cut(train$building_age, breaks = c(-Inf,10,20,30,40,50,60,70,80,Inf))
class(train$age_dec)

x  <- train$building_age
y  <- log(train$rent)

par(mfrow = c(1, 4))

plot(x, y, pch = 16, col = rgb(0, 0, 0, 0.3),
     xlab = "building_age", ylab = "log(rent)", main = "age")
lines(lowess(x, y), col = "red", lwd = 2)

plot(x^2, y, pch = 16, col = rgb(0, 0, 0, 0.3),
     xlab = "building_age^2", ylab = "log(rent)", main = "age^2")
lines(lowess(x^2, y), col = "red", lwd = 2)
plot(log(x + 1), y, pch = 16, col = rgb(0, 0, 0, 0.3),
     xlab = "log(building_age + 1)", ylab = "log(rent)", main = "log(age + 1)")
lines(lowess(log(x + 1), y), col = "red", lwd = 2)

# Decades: one mean per decade (what age_dec fits)
brks <- c(-Inf,10,20,30,40,50,60,70,80,Inf)
age_dec_tmp <- cut(x, breaks = brks)
dec_means <- tapply(y, age_dec_tmp, mean)

plot(x, y, pch = 16, col = rgb(0, 0, 0, 0.3),
     xlab = "building_age", ylab = "log(rent)", main = "age by decade")
lines(lowess(x, y), col = "red", lwd = 2)
lo <- c(min(x), 10, 20, 30, 40, 50, 60, 70, 80)
hi <- c(10, 20, 30, 40, 50, 60, 70, 80, max(x))
segments(lo, dec_means, hi, dec_means, col = "blue", lwd = 3)

par(mfrow = c(1, 1))

#Conclusion: Turn age by decades


par(mfrow = c(1, 3))
# 1. surface_m2 vs Studentized residuals
plot(train$surface_m2, rstudent(m1),
     xlab = "surface_m2", ylab = "Studentized residuals")
abline(h = 0, col = "red", lty = 2)

# 2. metro_dist_m vs Studentized residuals
plot(train$metro_dist_m, rstudent(m1),
     xlab = "metro_dist_m", ylab = "Studentized residuals")
abline(h = 0, col = "red", lty = 2)

# 3. building_age vs Studentized residuals
plot(train$building_age, rstudent(m1),
     xlab = "building_age", ylab = "Studentized residuals")
abline(h = 0, col = "red", lty = 2)

#Candidates for transformations
cands_transformations <- list(
  base = m1,
  log_surface = update(m1, . ~ . - surface_m2 + log(surface_m2)),
  ns2_surface   = update(m1, . ~ . - surface_m2 + ns(surface_m2, 2)),
  ns3_surface   = update(m1, . ~ . - surface_m2 + ns(surface_m2, 3)),
  ns4_surface   = update(m1, . ~ . - surface_m2 + ns(surface_m2, 4)),
  ns5_surface   = update(m1, . ~ . - surface_m2 + ns(surface_m2, 5)),
  ns6_surface   = update(m1, . ~ . - surface_m2 + ns(surface_m2, 6)),
  age_decades = update(m1, . ~ . - building_age + age_dec),
  log_age = update(m1, . ~ . - building_age + log(building_age+1)),
  ns2_age = update(m1, . ~ . - building_age + ns(building_age,2)),
  ns3_age = update(m1, . ~ . - building_age + ns(building_age,3)),
  ns4_age = update(m1, . ~ . - building_age + ns(building_age,4)),
  log_metro = update(m1, . ~ . - metro_dist_m + log(metro_dist_m + 1)),
  Sqrt_metro = update(m1, . ~ . - metro_dist_m + I(metro_dist_m^0.5)),
  ns2_metro = update(m1, . ~ . - metro_dist_m + ns(metro_dist_m,2)),
  ns3_metro = update(m1, . ~ . - metro_dist_m + ns(metro_dist_m,3)),
  ns4_metro = update(m1, . ~ . - metro_dist_m + ns(metro_dist_m,4))
  
)



data.frame(
  Model     = names(cands_transformations),
  Adj_R2     = sapply(cands_transformations, function(f) round(summary(lm(f, data = train))$adj.r.squared, 4)),
  AIC        = sapply(cands_transformations, function(f) round(AIC(lm(f, data = train)), 2)),
  BIC        = sapply(cands_transformations, function(f) round(BIC(lm(f, data = train)), 2)),
  RMSE_Train = sapply(cands_transformations, function(f) round(sqrt(mean(residuals(lm(f, data = train))^2)), 5)),
  RMSE_CV    = sapply(cands_transformations, function(f) round(eval_cv_lm(f, data = train), 5))
)

#With this and the graphs we choose:
#surface: ns(surface_m2, 4)
#building_age: ns(building_age, 3)
#metro_dist: log(metro_dist_m + 1)


m2.1 <- update(m1, . ~ . - surface_m2 +ns(surface_m2, 4)-
                        building_age+ns(building_age, 3)-
                        metro_dist_m+log(metro_dist_m + 1))

m2.2 <- update(m1, . ~ . - surface_m2 +ns(surface_m2, 4)-
             building_age+age_dec-
             metro_dist_m+log(metro_dist_m + 1))


m2 <- list(m2.1=m2.1,
           m2.2=m2.2)
data.frame(
  Model     = names(m2 ),
  Adj_R2     = sapply(m2 , function(f) round(summary(lm(f, data = train))$adj.r.squared, 4)),
  AIC        = sapply(m2 , function(f) round(AIC(lm(f, data = train)), 2)),
  BIC        = sapply(m2, function(f) round(BIC(lm(f, data = train)), 2)),
  RMSE_Train = sapply(m2 , function(f) round(sqrt(mean(residuals(lm(f, data = train))^2)), 5)),
  RMSE_CV    = sapply(m2 , function(f) round(eval_cv_lm(f, data = train), 5))
)

#Multicollinearity
#quantitative variables
ggpairs(train_quant)

#total_rooms ~ rooms
#total_rooms ~ bathrooms
#vif
vif(m2.1)
#Condition Number
X_modelo <- scale(model.matrix(m2.1)[, -1])
# Calcular Condition Number
kappa(X_modelo, exact = TRUE)
#Remove: total_rooms
m2 <- update(m2.1, .~ . - total_rooms)
summary(m2)

m2_excludeVars <- update(m2, .~ . - n_photos -listing_days)

anova(m2_excludeVars,m2)
#p value>0.05 we cannot reject Ho, so B_nphotos=B_listingdays=0
m3 <- m2_excludeVars
summary(m3)

m3_excludeenergy <- update(m3, .~ . - energy_cert)

anova(m3_excludeenergy,m3)
#p value<0.05, we reject Ho, so energyCert is significant


m3_district <- update(m3, .~ . - district)

anova(m3_district,m3)
#p value<0.05, we reject Ho, so district is significant


m3_buildingage <- update(m3, .~ . - ns(building_age, 3))

anova(m3_buildingage,m3)
#p value<0.05, we reject Ho, so building_Age is significant

residualPlots(m3,layout = c(1, 1), ask = TRUE)
summary(m3)
##Interactions selection
cands_interactions <- list(
  base = m3,
  elev.floor = update(m3, . ~ . +elevator:floor),
  surf.dist   = update(m3, . ~ . +ns(surface_m2, 4):district),
  metro.dist   = update(m3, . ~ . +log(metro_dist_m + 1):district),
  parking.dist = update(m3, . ~ .+parking:district),
  surf.rooms = update(m3, . ~ .+rooms:ns(surface_m2, 4))
)

data.frame(
  Model     = names(cands_interactions),
  Adj_R2     = sapply(cands_interactions, function(f) round(summary(lm(f, data = train))$adj.r.squared, 4)),
  AIC        = sapply(cands_interactions, function(f) round(AIC(lm(f, data = train)), 2)),
  BIC        = sapply(cands_interactions, function(f) round(BIC(lm(f, data = train)), 2)),
  RMSE_Train = sapply(cands_interactions, function(f) round(sqrt(mean(residuals(lm(f, data = train))^2)), 5)),
  RMSE_CV    = sapply(cands_interactions, function(f) round(eval_cv_lm(f, data = train), 5))
)


m4 = update(m3, . ~ . +elevator:floor+
                            ns(surface_m2, 4):district+
                            rooms:ns(surface_m2, 4))

summary(m4)


m5 <- step(m4, direction = "both", k = log(nrow(train)), trace = 0)
formula(m5)
summary(m5)
anova(m5,m4)

m6 <- lm(log(rent) ~ rooms + bathrooms + floor + elevator + parking + 
           terrace + furnished + ac + energy_cert + district + 
           log(surface_m2) + log(building_age) + log(metro_dist_m + 1) + floor:elevator + 
           district:log(surface_m2), train)

####ridge
library(glmnet)

# 1. Preparar matriz de diseño de m5 y buscar lambda óptimo en CV
X_train <- model.matrix(formula(m5), data = train)[, -1]
y_train <- log(train$rent)

set.seed(123)
cv_ridge_fit <- cv.glmnet(X_train, y_train, alpha = 0, nfolds = 10, standardize = TRUE)
lambda_opt   <- cv_ridge_fit$lambda.min
mod_ridge    <- glmnet(X_train, y_train, alpha = 0, lambda = lambda_opt, standardize = TRUE)

# 2. Calcular grados de libertad efectivos (trace of hat matrix) para Adj_R2, AIC y BIC
# Estandarizamos X igual que glmnet para calcular tr(X (X'X + lambda*I)^-1 X')
X_std <- scale(X_train)
d_svd <- svd(X_std)$d
# Nota: glmnet escala la penalización por sd(y) * n, usamos la traza equivalente:
n <- nrow(X_train)
lambda_scaled <- lambda_opt * n / sd(y_train)
df_eff <- 1 + sum(d_svd^2 / (d_svd^2 + lambda_scaled)) # +1 por el intercepto

# 3. Métricas en Train para Ridge
pred_ridge_tr <- as.vector(predict(mod_ridge, newx = X_train))
res_ridge_tr  <- y_train - pred_ridge_tr
rss_ridge     <- sum(res_ridge_tr^2)
tss           <- sum((y_train - mean(y_train))^2)

r2_ridge      <- 1 - (rss_ridge / tss)
adj_r2_ridge  <- 1 - (1 - r2_ridge) * ((n - 1) / (n - df_eff))
aic_ridge     <- n * log(rss_ridge / n) + 2 * df_eff
bic_ridge     <- n * log(rss_ridge / n) + log(n) * df_eff
rmse_tr_ridge <- sqrt(mean(res_ridge_tr^2))

# 4. RMSE en CV para Ridge (misma partición de folds que eval_cv_lm)
eval_cv_ridge <- function(formula_modelo, data, k = 10, seed = 123) {
  set.seed(seed)
  folds <- sample(rep(1:k, length.out = nrow(data)))
  rmse_folds <- numeric(k)
  
  for (i in 1:k) {
    tr <- data[folds != i, ]
    va <- data[folds == i, ]
    
    X_tr <- model.matrix(formula_modelo, data = tr)[, -1]
    y_tr <- log(tr$rent)
    X_va <- model.matrix(formula_modelo, data = va)[, -1]
    y_va <- log(va$rent)
    
    cv_r <- cv.glmnet(X_tr, y_tr, alpha = 0, nfolds = 5, standardize = TRUE)
    fit_r <- glmnet(X_tr, y_tr, alpha = 0, lambda = cv_r$lambda.min, standardize = TRUE)
    pred  <- as.vector(predict(fit_r, newx = X_va))
    
    # Descomenta la siguiente línea si aplicas el clamping en eval_cv_lm:
    # pred <- pmax(pred, min(y_tr))
    
    rmse_folds[i] <- sqrt(mean((y_va - pred)^2))
  }
  return(mean(rmse_folds))
}

rmse_cv_ridge <- eval_cv_ridge(formula(m5), data = train)


m_4_5_6 <- list(m4=m4,m5=m5,m6=m6)

tabla_lm <- data.frame(
  Model     = names(m_4_5_6),
  Adj_R2     = sapply(m_4_5_6, function(f) round(summary(lm(f, data = train))$adj.r.squared, 4)),
  AIC        = sapply(m_4_5_6, function(f) round(AIC(lm(f, data = train)), 2)),
  BIC        = sapply(m_4_5_6, function(f) round(BIC(lm(f, data = train)), 2)),
  RMSE_Train = sapply(m_4_5_6, function(f) round(sqrt(mean(residuals(lm(f, data = train))^2)), 5)),
  RMSE_CV    = sapply(m_4_5_6, function(f) round(eval_cv_lm(f, data = train), 5))
)
fila_ridge <- data.frame(
  Model      = "m_ridge",
  Adj_R2     = round(adj_r2_ridge, 4),
  AIC        = round(aic_ridge, 2),
  BIC        = round(bic_ridge, 2),
  RMSE_Train = round(rmse_tr_ridge, 5),
  RMSE_CV    = round(rmse_cv_ridge, 5)
)
rownames(tabla_lm) <- NULL
rbind(tabla_lm, fila_ridge)

######BEST M5#####################
# 1. Predicciones ajustadas de m5 y aplicación del suelo mínimo de train
fitted_orig <- fitted(m5)
res_orig    <- residuals(m5)

suelo_log   <- log(min(train$rent))
fitted_corr <- pmax(fitted_orig, suelo_log)
res_corr    <- log(train$rent) - fitted_corr

# 2. Comparativa visual: Antes vs Después de la corrección del límite inferior
par(mfrow = c(1, 2))

# Gráfico original (m5 sin acotar)
plot(fitted_orig, res_orig, pch = 1, cex = 0.6,
     xlab = "Fitted values (original)", ylab = "Residuals",
     main = "m5 Original: Residuals vs Fitted")
lines(lowess(fitted_orig, res_orig), col = "red", lwd = 2)
abline(h = 0, lty = 2, col = "gray50")

# Gráfico corregido (m5 con clamping en el mínimo de train)
plot(fitted_corr, res_corr, pch = 1, cex = 0.6,
     xlab = "Fitted values (con suelo mínimo)", ylab = "Residuals corregidos",
     main = "m5 Corregido: Residuals vs Fitted")
lines(lowess(fitted_corr, res_corr), col = "red", lwd = 2)
abline(h = 0, lty = 2, col = "gray50")

par(mfrow = c(1, 1))



########GRAFICAS DE  validation of model assumptions####
plot(m5, which = 1)

residualPlots(m5,layout = c(1, 1), ask = TRUE)

plot(m5, which = 2)




### outliers
plot(m5, which = 5)
plot(m5, which = 4)
inf <- influence.measures(m5)
dim(inf$infmat)
inf$infmat[inf$is.inf[, "cook.d"], 73:74]

top_cook <- order(inf$infmat[, "cook.d"], decreasing = TRUE)[1:5]
inf$infmat[top_cook, c("cook.d", "hat")]

##### – Which variable contributes the most to explaining the variability in
#rent? What are the characteristics of the cheapest and most expensive apartments? – Any
#other question that you consider interesting about the Madrid rental market.




###PREDICTIONS##############
transform_data <- function(df, train_ref = train) {
  # 1. Calcular medianas por distrito usando el conjunto de referencia
  medians_distrito <- train_ref %>%
    group_by(district) %>%
    summarise(media_metro = median(metro_dist_m, na.rm = TRUE), .groups = "drop")
  
  # 2. Imputar metro_dist_m asignando el resultado a df
  df <- df %>%
    left_join(medians_distrito, by = "district") %>%
    mutate(metro_dist_m = coalesce(metro_dist_m, media_metro)) %>%
    select(-media_metro)
  
  # 3. Limpiar NA o vacíos en energy_cert (en ambos df y train_ref para igualar niveles)
  clean_ec <- function(x) {
    x_char <- as.character(x)
    x_char[is.na(x_char) | trimws(x_char) == ""] <- "Missing"
    return(x_char)
  }
  df$energy_cert <- factor(clean_ec(df$energy_cert), 
                           levels = levels(factor(clean_ec(train_ref$energy_cert))))
  
  df$n_photos[is.na(df$n_photos)]=0
  
  # 4. Crear décadas de antigüedad (factor con niveles fijos)
  df$age_dec <- cut(df$building_age, breaks = c(-Inf, 10, 20, 30, 40, 50, 60, 70, 80, Inf))
  
  # 5. Convertir el resto de categóricas a factor usando los niveles exactos de train_ref
  vars_factor <- c("district", "elevator", "parking", "terrace", "furnished", "ac")
  
  for (col in vars_factor) {
    df[[col]] <- factor(as.character(df[[col]]), 
                        levels = levels(factor(as.character(train_ref[[col]]))))
  }
  
  return(df)
}


test_transform <- transform_data(test)
pred_log <- predict(m4,test_transform)
pred_log_floor <- pmax(pred_log, log(min(train$rent, na.rm = TRUE)))

df_predicciones <- data.frame(
  id               = if ("id" %in% names(test_transform)) test_transform$id else seq_len(nrow(test_transform)),
  pred_log         = pred_log,
  pred_log_floor   = pred_log_floor,
  pred_rent        = exp(pred_log),
  pred_rent_floor  = exp(pred_log_floor)
)


quantile(train$rent, 0.005)
