library(corrplot)
#test <- read.csv("test_1.csv")

train <- read.csv("train_1.csv", stringsAsFactors = TRUE)
summary(train)
dim(train)
#Verify missing values
sum(is.na(train))
train_clean = na.omit(train)
train_clean<- droplevels(train_clean)
dim(train_clean)

#Qualitative variables
v_quali <- c(
  "energy_cert","district"
)

#Quantitative variables

corrplot(train)
