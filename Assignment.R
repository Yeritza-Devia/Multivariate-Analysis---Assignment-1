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

#Qualitative variables
v_qual <- setdiff(names(train), c(v_quant, "id"))


#Create a subsets of train
train_quant <- train[v_quant]
train_qual <- train[v_qual]
summary(train_quant)

#Correlation/distributions
p_pairs <- ggpairs(
  train_quant,
  title = NULL, 
  lower = list(continuous = wrap("points", alpha = 0.5, size = 1.1, color = "#2166AC")),
  diag  = list(continuous = wrap("densityDiag", fill = "#7FB3D5", alpha = 0.6, color = "#2166AC")),
  upper = list(continuous = wrap("cor", size = 3, color = "#1B4F72"))
) +
  theme_bw(base_size = 10) +
  theme(
    strip.background = element_rect(fill = "#F0F4F8", color = "gray70"),
    strip.text = element_text(face = "bold", size = 9), 
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    axis.text.y = element_text(size = 7),
    panel.grid.minor = element_blank(),
    panel.spacing = unit(0.15, "lines")
  )
p_pairs
ggsave("ggpairs_rent.png", plot = p_pairs, width = 12, height = 10, dpi = 300)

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
plot(m1)
eval_cv_lm(m1, train)
residualPlots(m1,layout = c(1, 1), ask = TRUE)

#Building age transformations by decades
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
#building_age: ns(building_age, 3) or age_dec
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
residualPlots(m2.1,layout = c(1, 1), ask = TRUE)
#Choose m2.1 by vals and graphs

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
plot(m3)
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
plot(m5)

m6 <- lm(log(rent) ~ rooms + bathrooms + floor + elevator + parking + 
           terrace + furnished + ac + energy_cert + district + 
           log(surface_m2) + log(building_age) + log(metro_dist_m + 1) + floor:elevator + 
           district:log(surface_m2), train)

#Comparing models
m_4_5_6 <- list(m4=m4,m5=m5,m6=m6)
data.frame(
  Model     = names(m_4_5_6),
  Adj_R2     = sapply(m_4_5_6, function(f) round(summary(lm(f, data = train))$adj.r.squared, 4)),
  AIC        = sapply(m_4_5_6, function(f) round(AIC(lm(f, data = train)), 2)),
  BIC        = sapply(m_4_5_6, function(f) round(BIC(lm(f, data = train)), 2)),
  RMSE_Train = sapply(m_4_5_6, function(f) round(sqrt(mean(residuals(lm(f, data = train))^2)), 5)),
  RMSE_CV    = sapply(m_4_5_6, function(f) round(eval_cv_lm(f, data = train), 5))
)


##Best mode: m5. Validation of model assumptions-----------------
summary(m5)
plot(m5, which = 1)
residualPlots(m5,layout = c(1, 1), ask = TRUE)
plot(m5, which = 2)

##Validation of Outliers---------------------------------
plot(m5, which = 5)
plot(m5, which = 4)
inf <- influence.measures(m5)
dim(inf$infmat)
inf$infmat[inf$is.inf[, "cook.d"], 73:74]
top_cook <- order(inf$infmat[, "cook.d"], decreasing = TRUE)[1:5]
inf$infmat[top_cook, c("cook.d", "hat")]

##Interpretation----------

#Which variable contributes the most to explaining the variability in rent? 
summary(m5)
#Anova for variables
#Surface + interaction
anova(update(m5, . ~ . - ns(surface_m2, 4) - district:ns(surface_m2, 4)), m5)
#RSS: 108.05
#District + interaction 
anova(update(m5, . ~ . - district - district:ns(surface_m2, 4)), m5)
#RSS: 219.86
#Floor + interaction
anova(update(m5, . ~ . - floor - floor:elevator), m5)
#RSS: 29.825
#Elevator + interaction
anova(update(m5, . ~ . - elevator - floor:elevator), m5)
#RSS: 39.556
#Single variables
drop1(m5, test = "F")
#Top 5 contribution variables:
#District with surface:district: #RSS: 219.86
#Surface with district:surface: #RSS: 108.05
#Metro distance: #RSS: 83.654
#Elevator with floor interaction: #RSS: 39.556
#Floor with elevator interaction: #RSS: 29.825
#Conclusion: District, Surface, metro Distance, Elevator, Floor

#What are the characteristics of the cheapest and most expensive apartments? 
#Interpret the coefficients:
summary(m5)
#Any other question that you consider interesting about the Madrid rental market.

#1.The change of the value of rent with floors and elevators 
summary(m5)
#Lines for elevator
grid_floor <- expand.grid(
  floor = 0:8,
  elevator = factor(c(0, 1), levels = levels(train$elevator)),
  rooms = median(train$rooms),
  bathrooms = median(train$bathrooms),
  parking = factor(0, levels = levels(train$parking)),
  terrace = factor(0, levels = levels(train$terrace)),
  furnished = factor(0, levels = levels(train$furnished)),
  ac = factor(0, levels = levels(train$ac)),
  energy_cert = factor("E", levels = levels(train$energy_cert)),
  district = factor("Centro", levels = levels(train$district)),
  surface_m2 = median(train$surface_m2),
  building_age = median(train$building_age),
  metro_dist_m = median(train$metro_dist_m)
)

grid_floor$pred_rent <- exp(predict(m5, newdata = grid_floor))

ggplot(grid_floor, aes(x = floor, y = pred_rent, color = elevator)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 2.5) +
  scale_color_manual(values = c("#D95F02", "#1B9E77"), labels = c("Withouth elevator", "With elevator")) +
  labs(
    x = "Floor", y = "Rent", color = "Elevator"
  ) +
  theme_minimal()

#2.Rent for surface_m2 for district:
#Interpret this interaction
district:ns(surface_m2, 4)
#3.Impact of the building age and energy_cert, ac: see the efficient energetic,
#Interpret the respective coefficients

#4.What happen if we use a floor for the prices if <400 then 400
#Comparison:
#Predicted values and predicted values corrected
fitted_orig <- fitted(m5)
res_orig    <- residuals(m5)
suelo_log   <- log(min(train$rent))
fitted_corr <- pmax(fitted_orig, suelo_log)
res_corr    <- log(train$rent) - fitted_corr
#Visual Comparison
par(mfrow = c(1, 2))
plot(fitted_orig, res_orig, pch = 1, cex = 0.6,
     xlab = "Fitted values (original)", ylab = "Residuals",
     main = "Original: Residuals vs Fitted")
lines(lowess(fitted_orig, res_orig), col = "red", lwd = 2)
abline(h = 0, lty = 2, col = "gray50")
plot(fitted_corr, res_corr, pch = 1, cex = 0.6,
     xlab = "Fitted values (with floor)", ylab = "Residuals corrected",
     main = "Corrected: Residuals vs Fitted")
lines(lowess(fitted_corr, res_corr), col = "red", lwd = 2)
abline(h = 0, lty = 2, col = "gray50")
par(mfrow = c(1, 1))


##Predictions---------------------------
transform_data <- function(df, train_ref = train) {
  #Calculate median of train
  medians_distrito <- train_ref %>%
    group_by(district) %>%
    summarise(median_metro = median(metro_dist_m, na.rm = TRUE), .groups = "drop")
  
  #Change with the median
  df <- df %>%
    left_join(medians_distrito, by = "district") %>%
    mutate(metro_dist_m = coalesce(metro_dist_m, median_metro)) %>%
    select(-median_metro)
  
  #Change to Missing in energy cert
  clean_ec <- function(x) {
    x_char <- as.character(x)
    x_char[is.na(x_char) | trimws(x_char) == ""] <- "Missing"
    return(x_char)
  }
  df$energy_cert <- factor(clean_ec(df$energy_cert), 
                           levels = levels(factor(clean_ec(train_ref$energy_cert))))
  #Change to 0 in n_photos
  df$n_photos[is.na(df$n_photos)]=0
  
  #Create decades
  df$age_dec <- cut(df$building_age, breaks = c(-Inf, 10, 20, 30, 40, 50, 60, 70, 80, Inf))
  
  #Change to factor
  vars_factor <- c("district", "elevator", "parking", "terrace", "furnished", "ac","age_dec")
  
  for (col in vars_factor) {
    df[[col]] <- factor(as.character(df[[col]]), 
                        levels = levels(factor(as.character(train_ref[[col]]))))
  }
  
  return(df)
}
test_transform <- transform_data(test)
pred_log <- predict(m5,test_transform)
df_predictions <- data.frame(
  id               = if ("id" %in% names(test_transform)) test_transform$id else seq_len(nrow(test_transform)),
  pred_log         = pred_log,
  pred_rent        = exp(pred_log)
)
df_predictions


