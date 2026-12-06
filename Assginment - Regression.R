library(corrplot)
library("tidyverse")
library(GGally)
library(car)
library(leaps)


##Read train data
#Read data without stringsAsFactors
train <- read.csv("train_1.csv")

summary(train)
dim(train)

##Verify missing values
sum(is.na(train))
#Train Energy
#Replace "" to "Missing"
train$energy_cert[is.na(train$energy_cert) | trimws(train$energy_cert) == ""]="Missing"
#metro_dist_m
# 1. Calculate medians by district
medians_distrito <- train %>%
  group_by(district) %>%
  summarise(media_metro = median(metro_dist_m, na.rm = TRUE), .groups = "drop")

# 2. Replace the missing values by the medians of corresponding districs
train <- train %>%
  left_join(medians_distrito, by = "district") %>%
  mutate(metro_dist_m = coalesce(metro_dist_m, media_metro)) %>%
  select(-media_metro)
#n_photos
#Replace the missing value of photos with 0
train$n_photos[is.na(train$n_photos)]=0
#We check now there are no missing values
sum(is.na(train))

##Transform variables to factor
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

#Separate quantitative and qualitative variables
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

#EDA
summary(train_qual)
ggpairs(train_quant)

#Multicollinearity
#quantitative variables
ggpairs(train_quant)

#Correlacion
#with all variables
m1 <- lm(log(rent)~.,train)
vif(m1)
#total_rooms ~ rooms
#total_rooms ~ bathrooms
#rooms ~ surface_m2
#Condition Number
X_modelo <- scale(model.matrix(m1)[, -1])
# Calcular Condition Number
kappa(X_modelo, exact = TRUE)

#Influential Observations

inf <- influence.measures(m1)

# Solo influyentes según distancia de Cook

inf$infmat[inf$is.inf[, "cook.d"], 34:35]

# Solo influyentes según leverage (hat)
inf$infmat[inf$is.inf[, "hat"], 34:35]

which(cooks.distance(m1) >4/(2000-17) )

which(hatvalues(m1) > 2 * 17 / 2000)


which(abs(rstandard(m1)) > 3)

which(abs(rstudent(m1)) > 3)

plot(m1)

##Variable transformations
#Transformar rent to log rent 

residualPlots(m1, layout = c(1, 1), ask = TRUE)



#No lineal: surface_m2, metro_dist_m, building_age
log(surface_m2)
log(metro_dist_m+1)
log(building_age+1)
#Floor level matters much more when there is a lift than when there is not
elevator:floor
#Surface per district
surface_m2:district

###Modeling
#1.Model with all variables
summary(m1)
sqrt(mean(residuals(m1)^2))

eval_cv_lm(log(rent)~.,train)

#0.2941235




# Función estándar para evaluar cualquier fórmula lineal con 10-fold CV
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
    rmse_folds[i] <- sqrt(mean((log(val_cv$rent) - pred)^2))
  }
  return(mean(rmse_folds))
}

eval_cv_lm(log(rent)~surface_m2+metro_dist_m+elevator+district+floor+rooms+parking+building_age,train)

#FULL MODEL
summary(m1) ##MSE: 0.2964
sqrt(mean(residuals(m1)^2)) ##RMSE: 0.2941235
eval_cv_lm(log(rent)~.,train) ##RMSE_CV: 0.2982189

vif(m1)

which(abs(rstudent(m1)) > 3)

anova(m1)

#total_rooms is a lineal combinations of rooms and bathroom:
#exclude total_rooms
m1.1 <- lm(log(rent) ~ . - total_rooms, data = train)
summary(m1.1)#0.2965
sqrt(mean(residuals(m1.1)^2)) ##RMSE: 0.2942318
eval_cv_lm(log(rent)~ . - total_rooms,train) ##RMSE_CV: 0.2981165
vif(m1.1)

residualPlots(m1, layout = c(1, 1), ask = TRUE)

#transform n_photos and listing_days 
m1.2<- lm(
  log(rent) ~ surface_m2 + rooms + 
    bathrooms + floor + elevator + parking + 
    terrace + furnished + ac + log(n_photos+1) +
    log(listing_days+1) + metro_dist_m + building_age + energy_cert + district,
  train
)
residualPlots(m1.2, layout = c(1, 1), ask = TRUE)
summary(m1.2) #0.2964
sqrt(mean(residuals(m1.2)^2)) ##RMSE: 0.2941204
eval_cv_lm(log(rent) ~ surface_m2 + rooms + 
             bathrooms + floor + elevator + parking + 
             terrace + furnished + ac + log(n_photos+1) +
             log(listing_days+1) + metro_dist_m + building_age + energy_cert + district,train) 
##RMSE_CV: 0.2979609

#Delete the 3 variables:total_rooms, n_photos, listing_days 
m1.3 <- lm(log(rent) ~ . - total_rooms - n_photos - listing_days, data = train)
anova(m1.3, m1) #p value > 0.05
summary(m1.3) #0.2964
sqrt(mean(residuals(m1.3)^2)) ##RMSE: 0.2942813
eval_cv_lm(log(rent)~ . - total_rooms - n_photos - listing_days,train) ##RMSE_CV: 0.2979041


#Forward

reg_fwd <- regsubsets(log(rent) ~ . - total_rooms, data = train, nvmax = 40, method = "forward")
res_fwd <- summary(reg_fwd)

data.frame(
  n_vars = 1:length(res_fwd$adjr2),
  Adj_R2 = round(res_fwd$adjr2, 4),
  RMSE   = round(sqrt(res_fwd$rss / nrow(train)), 5),
  BIC    = round(res_fwd$bic, 2)
)

# Identificar el tamaño óptimo según cada criterio
which.max(res_fwd$adjr2) # Mejor por R2 ajustado
which.min(res_fwd$bic)   # Mejor por BIC

names(coef(reg_fwd, 21))
names(coef(reg_fwd, 25))


m_fase1_ganador <- lm(
  log(rent) ~ surface_m2 + rooms + floor + elevator + parking + 
    terrace + furnished + ac + metro_dist_m + building_age + 
    energy_cert + district,
  data = train
)

summary(m_fase1_ganador)




#Conclude delete bathrooms:
m1.4 <- lm(log(rent) ~ . - total_rooms - n_photos - listing_days - bathrooms, data = train)
summary(m1.4) #0.2963
sqrt(mean(residuals(m1.4)^2)) ##RMSE: 0.2943389
eval_cv_lm(log(rent) ~ . - total_rooms - n_photos - listing_days - bathrooms,train) 
##RMSE:0.2977754
residualPlots(m1.4, layout = c(1, 1), ask = TRUE)


#Transformations

#T1: log(surface_m2)
m_log_surf <- lm(
  log(rent) ~ log(surface_m2) + district + elevator + metro_dist_m + 
    floor + rooms + energy_cert + parking + building_age + terrace + 
    furnished + ac,
  train
)

#T2: Solo log(metro_dist_m)
m_log_metro <- lm(
  log(rent) ~ surface_m2 + district + elevator + log(metro_dist_m + 1) + 
    floor + rooms + energy_cert + parking + building_age + terrace + 
    furnished + ac,
  train
)

#T2: Solo log(building_Age)
m_log_building_age <- lm(
  log(rent) ~ surface_m2 + district + elevator + log(metro_dist_m + 1) + 
    floor + rooms + energy_cert + parking + log(building_age+1) + terrace + 
    furnished + ac,
  train
)

# T3: all logs
m_log_ambos <- lm(
  log(rent) ~ log(surface_m2) + district + elevator + log(metro_dist_m + 1) + 
    floor + rooms + energy_cert + parking + log(building_age+1) + terrace + 
    furnished + ac,
  train
)


modelos_p1_f2 <- list(
  "0_Lineal_Base_F1"  = formula(m1.4),
  "1_Log_Surface"     = formula(m_log_surf),
  "2_Log_Metro"       = formula(m_log_metro),
  "2_Log_building_Age"= formula(m_log_building_age),
  "3_Log_Surf_Metro_building"  = formula(m_log_ambos)
)

tabla_p1_f2 <- data.frame(
  Modelo     = names(modelos_p1_f2),
  Adj_R2     = sapply(modelos_p1_f2, function(f) round(summary(lm(f, data = train))$adj.r.squared, 4)),
  AIC        = sapply(modelos_p1_f2, function(f) round(AIC(lm(f, data = train)), 2)),
  RMSE_Train = sapply(modelos_p1_f2, function(f) round(sqrt(mean(residuals(lm(f, data = train))^2)), 5)),
  RMSE_CV    = sapply(modelos_p1_f2, function(f) round(eval_cv_lm(f, data = train), 5))
)

print(tabla_p1_f2)
m1.5 <- m_log_ambos
summary(m1.5) #0.254
sqrt(mean(residuals(m1.5)^2)) ##RMSE: 0.252313
eval_cv_lm(log(rent) ~ log(surface_m2) + district + elevator + log(metro_dist_m + 1) + 
             floor + rooms + energy_cert + parking + log(building_age+1) + terrace + 
             furnished + ac,train) 
#0.253111
#Verify plots
residualPlots(m1.5, layout = c(1, 1), ask = TRUE)


#Add interactions
m1.6 <- lm(
    log(rent) ~ log(surface_m2) + district + elevator + log(metro_dist_m + 1) + 
    floor + rooms + energy_cert + parking + log(building_age+1) + terrace + 
    furnished + ac+ floor * elevator  ,
    train)
summary(m1.6) #0.2413
sqrt(mean(residuals(m1.6)^2)) ##RMSE:  0.2396335
eval_cv_lm(log(rent) ~ log(surface_m2) + district + elevator + log(metro_dist_m + 1) + 
             floor + rooms + energy_cert + parking + log(building_age+1) + terrace + 
             furnished + ac+ floor * elevator ,train) 
#0.2406315


m1.7 <- lm(
  log(rent) ~ log(surface_m2) + district + elevator + log(metro_dist_m + 1) + 
    floor + rooms + energy_cert + parking + log(building_age+1) + terrace + 
    furnished + ac+ floor * elevator+log(surface_m2) * district  ,
  train)
summary(m1.7)
eval_cv_lm(formula(m1.7),train)  #0.2322157


mediana_dist <- sort(tapply(train$rent, train$district, median))
print(mediana_dist)


##add type_district
#Define 3 groups
# Definir los grupos según el análisis en train
premium_zone  <- c("Salamanca", "Retiro", "Chamberí", "Centro")
standard_zone <- c("Moncloa-Aravaca", "Fuencarral-El Pardo", "Hortaleza")
# El resto (Usera, Vallecas y el distrito de referencia) serán "Baja"

# Crear en train
train$type_zone <- factor(
  ifelse(train$district %in% premium_zone, "Premium",
         ifelse(train$district %in% standard_zone, "Standard", "Low")),
  levels = c("Premium", "Standard", "Low")
)



m1.8 <- lm(
  log(rent) ~ log(surface_m2) + type_zone + elevator + log(metro_dist_m + 1) + 
    floor + rooms + energy_cert + parking + log(building_age+1) + terrace + 
    furnished + ac+ floor * elevator+log(surface_m2) * type_zone  ,
  train)
summary(m1.8)
eval_cv_lm(formula(m1.8),train)  #0.2442

#Define 2 groups
premium_zone  <- c("Salamanca", "Retiro", "Chamberí", "Centro")
standard_zone <- c("Moncloa-Aravaca", "Fuencarral-El Pardo", "Hortaleza")
# El resto (Usera, Vallecas y el distrito de referencia) serán "Baja"

# Crear en train

train$type_zone <- factor(
  ifelse(train$district %in% premium_zone, "Premium", "Standard"),
  levels = c("Premium", "Standard")
)

#Function to transform data
transform_data <- function(df) {
  medians_distrito <- train %>%
    group_by(district) %>%
    summarise(media_metro = median(metro_dist_m, na.rm = TRUE), .groups = "drop")
  
  df %>%
    left_join(medians_distrito, by = "district") %>%
    mutate(metro_dist_m = coalesce(metro_dist_m, media_metro)) %>%
    select(-media_metro)
  
  df$energy_cert[is.na(df$energy_cert) | trimws(df$energy_cert) == ""]="Missing"
  
  
  return(df)
}


