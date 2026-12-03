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
sqrt(mean(residuals(m1)^2))
#0.2941235
##Without transformations
#1.1.Stepforward
summary(regsubsets(log(rent)~.,train,nvmax=100) )
m1.1.1 <- lm(log(rent)~surface_m2,train)
sqrt(mean(residuals(m1.1.1)^2))
#0.5401514
m1.1.2 <- lm(log(rent)~surface_m2+metro_dist_m,train)
sqrt(mean(residuals(m1.1.2)^2))
#0.5071505
m1.1.3 <- lm(log(rent)~surface_m2+metro_dist_m+elevator,train)
sqrt(mean(residuals(m1.1.3)^2))
#0.4729814
m1.1.4 <- lm(log(rent)~surface_m2+metro_dist_m+elevator+district,train)
sqrt(mean(residuals(m1.1.4)^2))
#0.346513
m1.1.5 <- lm(log(rent)~surface_m2+metro_dist_m+elevator+district+floor,train)
sqrt(mean(residuals(m1.1.5)^2))
#0.3321447
m1.1.6 <- lm(log(rent)~surface_m2+metro_dist_m+elevator+district+floor+rooms,train)
sqrt(mean(residuals(m1.1.6)^2))
#0.3200943
m1.1.7 <- lm(log(rent)~surface_m2+metro_dist_m+elevator+district+floor+rooms+parking,train)
sqrt(mean(residuals(m1.1.7)^2))
#0.3126912
m1.1.8 <- lm(log(rent)~surface_m2+metro_dist_m+elevator+district+floor+rooms+parking+building_age,train)
sqrt(mean(residuals(m1.1.8)^2))
#0.3087179
m1.1.9 <- lm(log(rent)~surface_m2+metro_dist_m+elevator+district+floor+rooms+parking+building_age+energy_cert,train)
sqrt(mean(residuals(m1.1.9)^2))
#0.2980916
m1.1.10 <- lm(log(rent)~surface_m2+metro_dist_m+elevator+district+floor+rooms+parking+building_age+energy_cert+terrace,train)
sqrt(mean(residuals(m1.1.10)^2))
summary(m1.1.10)
#0.2965059



m1_ <- lm(log(rent)~.-rooms,train)
summary(m1)
anova(m1_,m1)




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

# Ejemplo de uso:
# eval_cv_lm(log(rent) ~ surface_m2 + metro_dist_m + district, data = train)