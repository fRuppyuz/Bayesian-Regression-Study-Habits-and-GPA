# Serikov Almat | Additional report quantities and R versions of report figures.
# Run after steps 01-04, from the working outputs/ directory.
# The submitted PDF used Python/Matplotlib rendering for three figures; these
# base-R figures reproduce their analytical content, not identical pixels/RNG.
out <- 'Report_Extras'
dir.create(out, showWarnings = FALSE)
d <- read.csv('Group04P_Data_Cleaned.csv')
fit <- readRDS('Person3_Results/Person3_Fitted_Model.rds')
a <- fit$draws
pooled <- do.call(rbind, lapply(seq_len(dim(a)[2]), function(k) a[, k, ]))
colnames(pooled) <- c('beta0','beta1','beta2','sigma')
b <- pooled[, 1:3]; sigma <- pooled[, 'sigma']
profiles <- read.csv('Person3_Results/Profile_Predictions.csv')
znew <- sweep(sweep(as.matrix(profiles[, c('Study_Hours_Per_Week',
                  'Sleep_Hours_Per_Day')]), 2, fit$centers, '-'), 2, fit$scales, '/')
mu <- b %*% t(cbind(1, znew))
profiles$prob_outside_0_4 <- colMeans(pnorm(-mu/sigma) +
                                   pnorm((4-mu)/sigma, lower.tail = FALSE))
write.csv(profiles, file.path(out, 'Profile_Boundary_Probabilities.csv'), row.names = FALSE)
original <- data.frame(
  unit = c('GPA per study hour/week','GPA per study hour/day','GPA per sleep hour/day'),
  mean = c(mean(b[,2])/fit$scales[1],7*mean(b[,2])/fit$scales[1],mean(b[,3])/fit$scales[2]),
  lower = c(quantile(b[,2]/fit$scales[1],.025),quantile(7*b[,2]/fit$scales[1],.025),
            quantile(b[,3]/fit$scales[2],.025)),
  upper = c(quantile(b[,2]/fit$scales[1],.975),quantile(7*b[,2]/fit$scales[1],.975),
            quantile(b[,3]/fit$scales[2],.975)))
write.csv(original, file.path(out,'Slopes_Original_Units_Means.csv'), row.names = FALSE)
fitted <- drop(fit$X %*% colMeans(b)); residual <- fit$y-fitted
write.csv(data.frame(quantity='Descriptive R-squared',
 value=1-sum(residual^2)/sum((fit$y-mean(fit$y))^2)),
 file.path(out,'Explained_Variation.csv'),row.names=FALSE)

png(file.path(out,'Figure1_EDA_R.png'),width=1500,height=600,res=160)
par(mfrow=c(1,2),mar=c(4,4,3,1))
for (j in c('Study_Hours_Per_Week','Sleep_Hours_Per_Day')) {
 plot(d[[j]],d$GPA,pch=16,cex=.5,col=adjustcolor('#1e607e',alpha.f=.18),
      xlab=if(j=='Study_Hours_Per_Week')'Study equivalent (hours/week)' else 'Sleep (hours/day)',
      ylab='GPA',main=if(j=='Study_Hours_Per_Week')'Study and GPA' else 'Sleep and GPA')
 abline(lm(d$GPA~d[[j]]),col='#b34f38',lwd=2)
}
dev.off()
png(file.path(out,'Figure2_Posterior_R.png'),width=1500,height=600,res=160)
par(mfrow=c(1,2),mar=c(4,4,3,1))
for(j in 2:3) {
 hist(b[,j],breaks=55,freq=FALSE,col='#74a5bb',border='white',
      main=if(j==2)'Study coefficient' else 'Sleep coefficient',
      xlab='GPA per one-SD predictor increase')
 abline(v=quantile(b[,j],c(.025,.975)),col='#b34f38',lty=2,lwd=2)
 if(j==3)abline(v=0,lty=3)
}
dev.off()
set.seed(240183054)
idx <- sample(nrow(b),400,replace=FALSE)
yrep <- b[idx,] %*% t(fit$X) + matrix(rnorm(400*nrow(d)),400,nrow(d))*sigma[idx]
breaks <- seq(2,4.35,length.out=45)
# Extend the edge bins for the numerical histogram operation only, so all values
# are counted; display the interior bins used by the PDF figure.
counts <- function(v) {
 h <- hist(v,breaks=c(-Inf,breaks,Inf),plot=FALSE)$counts
 h[2:(length(h)-1)]/(length(v)*diff(breaks))
}
hist_rep <- apply(yrep,1,counts)
lo <- apply(hist_rep,1,quantile,.025); hi <- apply(hist_rep,1,quantile,.975)
mid <- (head(breaks,-1)+tail(breaks,-1))/2
png(file.path(out,'Figure3_Model_Checks_R.png'),width=1500,height=600,res=160)
par(mfrow=c(1,2),mar=c(4,4,3,1))
plot(mid,hi,type='n',ylim=c(0,max(hi)*1.05),xlab='GPA',ylab='Density',
     main='Posterior predictive distribution')
polygon(c(mid,rev(mid)),c(lo,rev(hi)),col='#bcd4df',border=NA)
lines(mid,counts(d$GPA),type='s',lwd=2);abline(v=4,col='#b34f38',lty=2)
legend('topright',c('Observed','Pointwise 95% replicated band'),
 col=c('black','#bcd4df'),lwd=c(2,8),bty='n',cex=.65)
qqnorm(residual/mean(sigma),pch=16,cex=.4,main='Residual Q-Q plot')
abline(0,1,col='#b34f38',lwd=2)
dev.off()
cat('\nReport extras completed. Boundary probabilities:\n');print(profiles)

# The revised PDF uses traces as Figure 2; the full R trace plot is reusable.
stopifnot(file.copy('Person3_Results/Trace_Plots.png',
                   file.path(out, 'Figure2_Traces_R.png'), overwrite=TRUE))
