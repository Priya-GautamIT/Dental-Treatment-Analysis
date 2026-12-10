#############################
#ICT513 Project 
#############################
#read data
dental<-read.csv("C:/Users/admin/OneDrive - Murdoch University/桌面/ICT513/project/dentaldat.csv")

# check data
names(dental)
str(dental)
summary(dental)
colSums(is.na(dental))


#Numerical variable
num_vars <- c("Age_start_treatment", "Treatment_time",
              "Pre_surgery_time", "Post_surgery_time")
summary(dental[, num_vars])
sd(dental$Pre_surgery_time)

#Categorical variable
table(dental$Hospital)
table(dental$Sex)
table(dental$Skeletal_AP)
table(dental$Single_Bimax)


#Distribution of treatment time
hist(dental$Treatment_time, breaks = 30,
     main = "Distribution of treatment time",
     xlab = "Days")

#Treatment time with type of surgery
boxplot(Treatment_time ~ Single_Bimax, data = dental,
        main = "Treatment Time by surgery type",
        xlab = "Single vs Bimax", ylab = "Days")

#Pre-surgery time distribution
hist(dental$Pre_surgery_time, breaks = 30,
     main = "Distribution of pre-surgery time",
     xlab = "Days")


##################################################
#Question1：Which clinical and demographic factors 
#significantly affect pre-surgery time?
##################################################

# factorize categorical variables
dental$Sex<- factor(dental$Sex)
dental$Skeletal_AP<- factor(dental$Skeletal_AP, levels = c("Cl I","Cl II","Cl III"))
dental$Vertical<- factor(dental$Vertical, levels = c("normo","hypo","hyper"))
dental$Transverse<- factor(dental$Transverse, levels = c("normal","narrow"))
dental$Single_Bimax <- factor(dental$Single_Bimax, levels = c("S","B"))
dental$Exo <- factor(dental$Exo)
dental$Other <- factor(dental$Other)
dental$Hospital <- factor(dental$Hospital)

#Two candidate models: A raw, B log 
modelA <- lm(Pre_surgery_time ~ Age_start_treatment + Sex +
               Skeletal_AP + Vertical + Transverse +
               Single_Bimax + Exo + Other + Hospital, data = dental)

modelB <- lm(log(Pre_surgery_time) ~ Age_start_treatment + Sex +
               Skeletal_AP + Vertical + Transverse +
               Single_Bimax + Exo + Other + Hospital, data = dental)

summary(modelA)
summary(modelB)

# direction and effect size
confint(modelA)
confint(modelB)
exp(coef(modelB))
exp(confint(modelB))

#Diagrams for model A
par(mfrow = c(1,3))
plot(modelA$fitted.values, modelA$residuals,
     xlab = "fitted values", ylab = "residuals",
     main = "ModelA: Residuals vs fitted"); abline(h = 0)
qqnorm(modelA$residuals, main = "ModelA: Normal QQ plot"); qqline(modelA$residuals)
plot(density(modelA$residuals), xlab = "residuals", ylab = "density",
     main = "ModelA: Density plot of residuals")

#Diagrams for model B
par(mfrow = c(1,3))
plot(modelB$fitted.values, modelB$residuals,
     xlab = "fitted values", ylab = "residuals",
     main = "ModelB: Residuals vs fitted"); abline(h = 0)
qqnorm(modelB$residuals, main = "ModelB: Normal QQ plot"); qqline(modelB$residuals)
plot(density(modelB$residuals), xlab = "residuals", ylab = "density",
     main = "ModelB: Density plot of residuals")


# 10-fold CV MSE/RMSE
library(bootstrap)
model.fit <- function(x, y){ return(lm(y ~ x - 1)) }
predicted.values <- function(model.fit, x){ return(x %*% model.fit$coefficients) }
squared.residual <- function(Y, Y.hat){ return((Y - Y.hat)^2) }

set.seed(2026)
ncrossval <- 100
ngroup <- 10
MSE.mat  <- matrix(NA, nrow = ncrossval, ncol = 9)
RMSE.mat <- matrix(NA, nrow = ncrossval, ncol = 9)

for(i in 1:ncrossval)
{
  # 1 Age
  cv1 <- crossval(model.matrix(Pre_surgery_time ~ Age_start_treatment, data = dental),
                  dental$Pre_surgery_time,
                  theta.fit = model.fit, theta.predict = predicted.values, ngroup = ngroup)
  MSE.mat[i,1]  <- mean((dental$Pre_surgery_time - cv1$cv.fit)^2)
  RMSE.mat[i,1] <- sqrt(MSE.mat[i,1])
  
  # 2 Sex
  cv2 <- crossval(model.matrix(Pre_surgery_time ~ Sex, data = dental),
                  dental$Pre_surgery_time,
                  theta.fit = model.fit, theta.predict = predicted.values, ngroup = ngroup)
  MSE.mat[i,2]  <- mean((dental$Pre_surgery_time - cv2$cv.fit)^2)
  RMSE.mat[i,2] <- sqrt(MSE.mat[i,2])
  
  # 3 Skeletal_AP
  cv3 <- crossval(model.matrix(Pre_surgery_time ~ Skeletal_AP, data = dental),
                  dental$Pre_surgery_time,
                  theta.fit = model.fit, theta.predict = predicted.values, ngroup = ngroup)
  MSE.mat[i,3]  <- mean((dental$Pre_surgery_time - cv3$cv.fit)^2)
  RMSE.mat[i,3] <- sqrt(MSE.mat[i,3])
  
  # 4 Vertical
  cv4 <- crossval(model.matrix(Pre_surgery_time ~ Vertical, data = dental),
                  dental$Pre_surgery_time,
                  theta.fit = model.fit, theta.predict = predicted.values, ngroup = ngroup)
  MSE.mat[i,4]  <- mean((dental$Pre_surgery_time - cv4$cv.fit)^2)
  RMSE.mat[i,4] <- sqrt(MSE.mat[i,4])
  
  # 5 Transverse
  cv5 <- crossval(model.matrix(Pre_surgery_time ~ Transverse, data = dental),
                  dental$Pre_surgery_time,
                  theta.fit = model.fit, theta.predict = predicted.values, ngroup = ngroup)
  MSE.mat[i,5]  <- mean((dental$Pre_surgery_time - cv5$cv.fit)^2)
  RMSE.mat[i,5] <- sqrt(MSE.mat[i,5])
  
  # 6 Single_Bimax
  cv6 <- crossval(model.matrix(Pre_surgery_time ~ Single_Bimax, data = dental),
                  dental$Pre_surgery_time,
                  theta.fit = model.fit, theta.predict = predicted.values, ngroup = ngroup)
  MSE.mat[i,6]  <- mean((dental$Pre_surgery_time - cv6$cv.fit)^2)
  RMSE.mat[i,6] <- sqrt(MSE.mat[i,6])
  
  # 7 Exo
  cv7 <- crossval(model.matrix(Pre_surgery_time ~ Exo, data = dental),
                  dental$Pre_surgery_time,
                  theta.fit = model.fit, theta.predict = predicted.values, ngroup = ngroup)
  MSE.mat[i,7]  <- mean((dental$Pre_surgery_time - cv7$cv.fit)^2)
  RMSE.mat[i,7] <- sqrt(MSE.mat[i,7])
  
  # 8 Other
  cv8 <- crossval(model.matrix(Pre_surgery_time ~ Other, data = dental),
                  dental$Pre_surgery_time,
                  theta.fit = model.fit, theta.predict = predicted.values, ngroup = ngroup)
  MSE.mat[i,8]  <- mean((dental$Pre_surgery_time - cv8$cv.fit)^2)
  RMSE.mat[i,8] <- sqrt(MSE.mat[i,8])
  
  # 9 Hospital
  cv9 <- crossval(model.matrix(Pre_surgery_time ~ Hospital, data = dental),
                  dental$Pre_surgery_time,
                  theta.fit = model.fit, theta.predict = predicted.values, ngroup = ngroup)
  MSE.mat[i,9]  <- mean((dental$Pre_surgery_time - cv9$cv.fit)^2)
  RMSE.mat[i,9] <- sqrt(MSE.mat[i,9])
}

MSE_CV  <- apply(MSE.mat, 2, mean)
RMSE_CV <- apply(RMSE.mat, 2, mean)

names(MSE_CV)  <- c("Age","Sex","Skeletal_AP","Vertical","Transverse",
                    "Single_Bimax","Exo","Other","Hospital")
names(RMSE_CV) <- names(MSE_CV)

MSE_CV
RMSE_CV

## Model B
# 10-fold CV RMSE: Model B
library(bootstrap)

model.fit <- function(x, y){ return(lm.fit(x, y)) }  
predicted.values <- function(model.fit, x){ return(x %*% model.fit$coefficients) }

set.seed(2026)
ncrossval <- 100
ngroup    <- 10

MSE.mat  <- matrix(NA, nrow = ncrossval, ncol = 9)
RMSE.mat <- matrix(NA, nrow = ncrossval, ncol = 9)

y_raw <- dental$Pre_surgery_time
y_log <- log(dental$Pre_surgery_time)

for(i in 1:ncrossval)
{
  cv1 <- crossval(model.matrix(~ Age_start_treatment, data = dental), y_log,
                  theta.fit = model.fit, theta.predict = predicted.values, ngroup = ngroup)
  MSE.mat[i,1]  <- mean((y_raw - exp(cv1$cv.fit))^2)
  RMSE.mat[i,1] <- sqrt(MSE.mat[i,1])
  
  cv2 <- crossval(model.matrix(~ Sex, data = dental), y_log,
                  theta.fit = model.fit, theta.predict = predicted.values, ngroup = ngroup)
  MSE.mat[i,2]  <- mean((y_raw - exp(cv2$cv.fit))^2)
  RMSE.mat[i,2] <- sqrt(MSE.mat[i,2])
  
  cv3 <- crossval(model.matrix(~ Skeletal_AP, data = dental), y_log,
                  theta.fit = model.fit, theta.predict = predicted.values, ngroup = ngroup)
  MSE.mat[i,3]  <- mean((y_raw - exp(cv3$cv.fit))^2)
  RMSE.mat[i,3] <- sqrt(MSE.mat[i,3])
  
  cv4 <- crossval(model.matrix(~ Vertical, data = dental), y_log,
                  theta.fit = model.fit, theta.predict = predicted.values, ngroup = ngroup)
  MSE.mat[i,4]  <- mean((y_raw - exp(cv4$cv.fit))^2)
  RMSE.mat[i,4] <- sqrt(MSE.mat[i,4])
  
  cv5 <- crossval(model.matrix(~ Transverse, data = dental), y_log,
                  theta.fit = model.fit, theta.predict = predicted.values, ngroup = ngroup)
  MSE.mat[i,5]  <- mean((y_raw - exp(cv5$cv.fit))^2)
  RMSE.mat[i,5] <- sqrt(MSE.mat[i,5])
  
  cv6 <- crossval(model.matrix(~ Single_Bimax, data = dental), y_log,
                  theta.fit = model.fit, theta.predict = predicted.values, ngroup = ngroup)
  MSE.mat[i,6]  <- mean((y_raw - exp(cv6$cv.fit))^2)
  RMSE.mat[i,6] <- sqrt(MSE.mat[i,6])
  
  cv7 <- crossval(model.matrix(~ Exo, data = dental), y_log,
                  theta.fit = model.fit, theta.predict = predicted.values, ngroup = ngroup)
  MSE.mat[i,7]  <- mean((y_raw - exp(cv7$cv.fit))^2)
  RMSE.mat[i,7] <- sqrt(MSE.mat[i,7])
  
  cv8 <- crossval(model.matrix(~ Other, data = dental), y_log,
                  theta.fit = model.fit, theta.predict = predicted.values, ngroup = ngroup)
  MSE.mat[i,8]  <- mean((y_raw - exp(cv8$cv.fit))^2)
  RMSE.mat[i,8] <- sqrt(MSE.mat[i,8])
  
  cv9 <- crossval(model.matrix(~ Hospital, data = dental), y_log,
                  theta.fit = model.fit, theta.predict = predicted.values, ngroup = ngroup)
  MSE.mat[i,9]  <- mean((y_raw - exp(cv9$cv.fit))^2)
  RMSE.mat[i,9] <- sqrt(MSE.mat[i,9])
}

MSE_CV  <- apply(MSE.mat, 2, mean)
RMSE_CV <- apply(RMSE.mat, 2, mean)

names(MSE_CV)  <- c("Age","Sex","Skeletal_AP","Vertical","Transverse",
                    "Single_Bimax","Exo","Other","Hospital")
names(RMSE_CV) <- names(MSE_CV)

MSE_CV
RMSE_CV

##########################################
#Question 2
##########################################
cat("DATASET DIMENSIONS\n")
print(dim(dental))
cat("FIRST SIX OBSERVATIONS\n")
print(head(dental))
cat("MISSING VALUES BY VARIABLE\n")
print(colSums(is.na(dental)))
cat("DUPLICATE PATIENT IDS\n")
print(sum(duplicated(dental$Number)))

# Check outcome consistency without using its component times as predictors.
cat("TREATMENT TIME COMPONENT MISMATCHES\n")
print(sum(dental$Treatment_time !=
            dental$Pre_surgery_time + dental$Post_surgery_time,
          na.rm = TRUE))

# 2. Treat categorical predictors as factors (as in Workshop 4).
dental$Sex <- factor(dental$Sex)
dental$Skeletal_AP <- factor(dental$Skeletal_AP)
dental$Vertical <- factor(dental$Vertical)
dental$Transverse <- factor(dental$Transverse)
dental$Single_Bimax <- factor(dental$Single_Bimax)
dental$Exo <- factor(dental$Exo)
dental$Other <- factor(dental$Other)
dental$Hospital <- factor(dental$Hospital)

# Set the reference category for comparison.
dental$Sex <- relevel(dental$Sex, ref = "F")
dental$Skeletal_AP <- relevel(dental$Skeletal_AP, ref = "Cl II")
dental$Vertical <- relevel(dental$Vertical, ref = "normo")
dental$Transverse <- relevel(dental$Transverse, ref = "normal")
dental$Single_Bimax <- relevel(dental$Single_Bimax, ref = "S")
dental$Exo <- relevel(dental$Exo, ref = "no")
dental$Other <- relevel(dental$Other, ref = "No")
dental$Hospital <- relevel(dental$Hospital, ref = "Private")

# Use complete observations for the variables in the fitted model.
model_data <- na.omit(dental[, c(
  "Treatment_time", "Age_start_treatment", "Sex", "Skeletal_AP",
  "Vertical", "Transverse", "Single_Bimax", "Exo", "Other", "Hospital"
)])
cat("PATIENTS IN MODEL\n")
print(nrow(model_data))

# 3. Basic descriptive statistics and group summaries.
cat("TREATMENT TIME SUMMARY\n")
print(summary(model_data$Treatment_time))
cat("AGE SUMMARY\n")
print(summary(model_data$Age_start_treatment))
cat("TREATMENT TIME STANDARD DEVIATION\n")
print(sd(model_data$Treatment_time))
cat("HOSPITAL COUNTS\n")
print(table(model_data$Hospital))
cat("MEAN TREATMENT TIME BY HOSPITAL\n")
print(tapply(model_data$Treatment_time, model_data$Hospital, mean))
cat("SURGERY TYPE COUNTS\n")
print(table(model_data$Single_Bimax))

# 4. Save basic exploratory graphs in the same folder as dentaldat.csv.
png("Dental_Figure1_Treatment_Distribution.png", width=1000, height=700, res=120)
hist(model_data$Treatment_time,
     main="Distribution of Total Dental Treatment Time",
     xlab="Treatment Time (Days)", ylab="Number of Patients",
     col="lightblue", border="white")
dev.off()

png("Dental_Figure2_Hospital_Comparison.png", width=1000, height=700, res=120)
boxplot(Treatment_time ~ Hospital, data=model_data,
        main="Treatment Time by Hospital Type",
        xlab="Hospital Type", ylab="Treatment Time (Days)",
        col=c("lightblue", "lightgreen"))
dev.off()

png("Dental_Figure3_Surgery_Comparison.png", width=1000, height=700, res=120)
boxplot(Treatment_time ~ Single_Bimax, data=model_data,
        names=c("Single Jaw", "Double Jaw"),
        main="Treatment Time by Surgery Type",
        xlab="Surgery Type", ylab="Treatment Time (Days)",
        col=c("lightblue", "lightgreen"))
dev.off()

png("Dental_Figure4_Age_Relationship.png", width=1000, height=700, res=120)
plot(model_data$Age_start_treatment, model_data$Treatment_time,
     main="Patient Age and Total Treatment Time",
     xlab="Age at Start of Treatment (Years)",
     ylab="Treatment Time (Days)", pch=19, col="steelblue")
abline(lm(Treatment_time ~ Age_start_treatment, data=model_data),
       col="red", lwd=2)
dev.off()

# 5. Fit multiple linear regression using lm().
# Pre- and post-surgery time are excluded because they sum to total time.
model <- lm(Treatment_time ~ Age_start_treatment + Sex + Skeletal_AP +
              Vertical + Transverse + Single_Bimax + Exo + Other + Hospital,
            data=model_data)
cat("MULTIPLE LINEAR REGRESSION SUMMARY\n")
print(summary(model))
cat("95% CONFIDENCE INTERVALS\n")
print(confint(model))

# 6. Save the two diagnostic plots.
png("Dental_Figure5_Residuals_vs_Fitted.png", width=1000, height=700, res=120)
plot(fitted(model), residuals(model),
     main="Residuals vs Fitted Values",
     xlab="Fitted Treatment Time (Days)", ylab="Residuals (Days)",
     pch=19, col="steelblue")
abline(h=0, col="red", lwd=2)
dev.off()

png("Dental_Figure6_Normal_QQ.png", width=1000, height=700, res=120)
qqnorm(residuals(model), main="Normal Q-Q Plot of Regression Residuals",
       pch=19, col="steelblue")
qqline(residuals(model), col="red", lwd=2)
dev.off()

# 7. Save a straightforward comparison of fitted and observed values.
png("Dental_Figure7_Actual_vs_Predicted.png", width=1000, height=700, res=120)
plot(fitted(model), model_data$Treatment_time,
     main="Actual vs Predicted Treatment Time",
     xlab="Predicted Treatment Time (Days)",
     ylab="Actual Treatment Time (Days)", pch=19, col="steelblue")
abline(a=0, b=1, col="red", lwd=2)
dev.off()

cat("\nREGRESSION ANALYSIS COMPLETE\n")
cat("Graphs saved in: ", getwd(), "\n", sep="")
print(list.files(pattern="^Dental_Figure[1-7]_.*\\.png$"))



############################################################
#Question3
############################################################

## Data for the SVM

library(e1071)       # svm, tune
library(ggplot2)     # Figure 7

# Only 4 patients are Skeletal Class I, which is too few to learn from, so they
# are removed.
table(dental$Skeletal_AP)
svm.data <- subset(dental, Skeletal_AP != "Cl I")

# The response must be a factor. Max and Mand define the outcome, and Exo,
# Other and the times are only known later, so only the characteristics known
# before surgery are kept as predictors.
svm.data$Surgery <- factor(svm.data$Single_Bimax, levels = c("S", "B"),
                           labels = c("Single", "Double"))
svm.data <- svm.data[, c("Age_start_treatment", "Sex", "Skeletal_AP", "Vertical",
                         "Transverse", "Hospital", "Surgery")]
svm.data$Sex         <- factor(svm.data$Sex)
svm.data$Skeletal_AP <- factor(svm.data$Skeletal_AP)
svm.data$Vertical    <- factor(svm.data$Vertical)
svm.data$Transverse  <- factor(svm.data$Transverse)
svm.data$Hospital    <- factor(svm.data$Hospital)
str(svm.data)

## Training and test sets

# 80% of the patients for training, 20% for testing
set.seed(123)
train_index <- sample(1:nrow(svm.data), 0.8 * nrow(svm.data))
train_data <- svm.data[train_index, ]
test_data <- svm.data[-train_index, ]
table(train_data$Surgery)
table(test_data$Surgery)

## Tune the SVM by 10-fold cross-validation

# Linear kernel. scale = TRUE scales every predictor, so that Age (in years)
# does not dominate the 0/1 dummy variables of the categorical predictors
set.seed(1)
tune.linear <- tune(svm, Surgery ~ ., data = train_data, kernel = "linear",
                    scale = TRUE, ranges = list(cost = c(0.001, 0.01, 0.1, 1, 5, 10, 100)))
summary(tune.linear)

# Radial kernel: tune both cost and gamma
set.seed(1)
tune.radial <- tune(svm, Surgery ~ ., data = train_data, kernel = "radial",
                    scale = TRUE, ranges = list(cost = c(0.1, 1, 10), gamma = c(0.5, 1)))
summary(tune.radial)

# Cross-validation error across the cost values of the linear SVM
cv_results <- as.data.frame(tune.linear$performances)
cv_results$cost <- as.factor(cv_results$cost)
ggplot(cv_results, aes(x = cost, y = error, group = 1)) +
  geom_line(color = "darkslategray") +
  geom_point(color = "red", size = 3) +
  labs(x = "Cost", y = "Cross-Validation Error") +
  theme_minimal()

## Best models and prediction on the test set

# The best model of each kernel, refitted on the whole training set
best.linear <- tune.linear$best.model
best.radial <- tune.radial$best.model
summary(best.linear)
summary(best.radial)

# Classification of the training patients
train.linear <- table(Predicted = best.linear$fitted, Actual = train_data$Surgery)
train.linear
sum(diag(train.linear)) / sum(train.linear)
train.radial <- table(Predicted = best.radial$fitted, Actual = train_data$Surgery)
train.radial
sum(diag(train.radial)) / sum(train.radial)

# Cross-validation hit rate = 1 - best cross-validation error
1 - tune.linear$best.performance
1 - tune.radial$best.performance

# Prediction on the test set: confusion matrix and hit rate (Table 6)
pred.linear <- predict(best.linear, newdata = test_data)
conf.linear <- table(Predicted = pred.linear, Actual = test_data$Surgery)
conf.linear
sum(diag(conf.linear)) / sum(conf.linear)

pred.radial <- predict(best.radial, newdata = test_data)
conf.radial <- table(Predicted = pred.radial, Actual = test_data$Surgery)
conf.radial
sum(diag(conf.radial)) / sum(conf.radial)

# For comparison: hit rate from always predicting the larger (single-jaw) group
max(table(train_data$Surgery)) / nrow(train_data)
max(table(test_data$Surgery)) / nrow(test_data)





