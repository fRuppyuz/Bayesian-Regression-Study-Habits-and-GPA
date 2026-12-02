# Group 04-P | Person 1: Data Collection & EDA
# Student: Serikov Nurbolat | ID: 240183001
# Base R only: no external packages required.
# Run from the project directory with: Rscript Group04P_EDA.R
# This is descriptive EDA; Bayesian posterior inference is a separate group task.

options(stringsAsFactors = FALSE)
dir.create("figures", showWarnings = FALSE)
dir.create("tables", showWarnings = FALSE)
file_name <- "student_lifestyle_dataset.csv"
if (!file.exists(file_name)) stop("Place student_lifestyle_dataset.csv in the current folder.")
d <- read.csv(file_name, check.names = FALSE)
stopifnot(nrow(d) > 0)
needed <- c("Student_ID", "Study_Hours_Per_Day", "Sleep_Hours_Per_Day", "GPA")
if (!all(needed %in% names(d))) stop("Required columns are missing.")
d$Study_Hours_Per_Week <- 7 * d$Study_Hours_Per_Day

cat("Rows:", nrow(d), " Columns:", ncol(d), "\n")
cat("Missing cells:", sum(is.na(d)), "\n")
cat("Duplicate rows:", sum(duplicated(d)), "\n")
cat("Duplicate Student IDs:", sum(duplicated(d$Student_ID)), "\n")
print(table(d$Stress_Level, useNA = "ifany"))

# No rows are automatically dropped: documented flags are preferable.
write.csv(d, "Group04P_Data_Cleaned.csv", row.names = FALSE)
missing <- data.frame(Variable = names(d), Missing_Count = colSums(is.na(d)))
write.csv(missing, "tables/missing_values.csv", row.names = FALSE)

num_cols <- c("Study_Hours_Per_Day", "Study_Hours_Per_Week", "Sleep_Hours_Per_Day",
              "GPA", "Social_Hours_Per_Day", "Extracurricular_Hours_Per_Day",
              "Physical_Activity_Hours_Per_Day")
desc <- do.call(rbind, lapply(num_cols, function(nm) {
 x <- d[[nm]]
 data.frame(Variable = nm, Count = sum(!is.na(x)), Mean = mean(x, na.rm=TRUE),
            Median = median(x, na.rm=TRUE), SD = sd(x, na.rm=TRUE),
            Min = min(x, na.rm=TRUE), Max = max(x, na.rm=TRUE))
}))
print(desc)
write.csv(desc, "tables/descriptive_statistics.csv", row.names=FALSE)

# Standard 1.5 x IQR flags: flags are not proof of data entry errors.
outlier_flags <- do.call(rbind, lapply(num_cols, function(nm) {
 x <- d[[nm]]; q <- quantile(x, c(.25,.75),na.rm=TRUE)
 lo <- q[1] - 1.5*(q[2]-q[1]); hi <- q[2] + 1.5*(q[2]-q[1])
 data.frame(Variable=nm, Q1=unname(q[1]), Q3=unname(q[2]),
            Lower_Fence=unname(lo), Upper_Fence=unname(hi),
            Flagged_Count=sum(x < lo | x > hi,na.rm=TRUE))
}))
write.csv(outlier_flags, "tables/iqr_outlier_flags.csv", row.names=FALSE)
print(outlier_flags)

# Scatterplots (OLS trend is for EDA only; it is not a posterior estimate).
plot_scatter <- function(x, y, xlab, main, output) {
 png(output,width=1100,height=700,res=145)
 plot(x,y,pch=16,cex=.5,col=adjustcolor("steelblue4",alpha.f=.24),
      xlab=xlab,ylab="GPA (0-4)",main=main,ylim=c(2.1,4.1))
 abline(lm(y~x),col="firebrick",lwd=2)
 legend("topleft",legend="OLS trend (descriptive only)",col="firebrick",lwd=2,bty="n")
 dev.off()
}
plot_scatter(d$Study_Hours_Per_Week,d$GPA,"Study hours per week (daily x 7)",
             "Weekly study hours vs GPA","figures/study_vs_gpa.png")
plot_scatter(d$Sleep_Hours_Per_Day,d$GPA,"Sleep hours per night",
             "Sleep duration vs GPA","figures/sleep_vs_gpa.png")
png("figures/gpa_distribution.png",width=1100,height=700,res=145)
hist(d$GPA,breaks=30,col="steelblue3",border="white",main="Distribution of GPA",xlab="GPA")
dev.off()

vars <- c("Study_Hours_Per_Week","Sleep_Hours_Per_Day","GPA")
corr <- cor(d[,vars],use="complete.obs",method="pearson")
print(round(corr,4))
write.csv(corr,"tables/correlations.csv")
png("figures/correlation_heatmap.png",width=950,height=800,res=145)
par(mar=c(8,8,3,5))
image(1:3,1:3,t(corr[3:1,]),axes=FALSE,col=colorRampPalette(c("#2166ac","white","#b2182b"))(100),
      zlim=c(-1,1),main="Correlation matrix")
axis(1,at=1:3,labels=c("Study/week","Sleep/night","GPA"),las=2)
axis(2,at=1:3,labels=rev(c("Study/week","Sleep/night","GPA")),las=2)
for(i in 1:3) for(j in 1:3) text(j,4-i,sprintf("%.3f",corr[i,j]))
dev.off()

# VIF without external packages: regress each predictor on the other predictors.
# VIF_j = 1 / (1 - R-squared_j).
predictors <- c("Study_Hours_Per_Week","Sleep_Hours_Per_Day")
vifs <- sapply(predictors,function(nm) {
 others <- setdiff(predictors,nm)
 fit <- lm(reformulate(others,response=nm),data=d)
 1/(1-summary(fit)$r.squared)
})
vif_table <- data.frame(Predictor=names(vifs),VIF=as.numeric(vifs))
print(vif_table)
write.csv(vif_table,"tables/vif.csv",row.names=FALSE)

# OLS is a supplementary descriptive benchmark, NOT the Bayesian fit.
ols <- lm(GPA ~ Study_Hours_Per_Week + Sleep_Hours_Per_Day,data=d)
print(summary(ols))
ols_tab <- data.frame(Parameter=rownames(coef(summary(ols))),coef(summary(ols)),row.names=NULL)
write.csv(ols_tab,"tables/ols_diagnostic_only.csv",row.names=FALSE)

# 24-hour time budget: check whether activities sum to 24 hours.
activities <- c("Study_Hours_Per_Day","Sleep_Hours_Per_Day","Social_Hours_Per_Day",
                "Extracurricular_Hours_Per_Day","Physical_Activity_Hours_Per_Day")
daily_sum <- rowSums(d[,activities])
cat("Maximum absolute difference from 24 hours:",max(abs(daily_sum-24)),"\n")
cat("GPA values at upper boundary 4.0:",sum(d$GPA==4),"\n")
cat("EDA complete. Files written to figures/ and tables/.\n")
