library(corrplot)
library("tidyverse")
library(GGally)
library(car)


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
#with all variables
m1 <- lm(log(rent)~.,train)
vif(m1)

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

##
