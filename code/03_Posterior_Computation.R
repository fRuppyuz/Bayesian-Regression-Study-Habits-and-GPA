# Group 04-P | SDS207 | Serikov Almat
# Person 3: Posterior Computation & R Programming
# In RStudio set the working directory to this file's folder, then Source.
# Package needed: install.packages('posterior')
if (!requireNamespace('posterior', quietly=TRUE)) {
  stop("Install the diagnostics package first: install.packages('posterior')")
}
set.seed(207)
out <- 'Person3_Results'
dir.create(out, showWarnings=FALSE)
data_path <- 'Group04P_Data_Cleaned.csv'
d <- read.csv(data_path)
required <- c('GPA','Study_Hours_Per_Week','Sleep_Hours_Per_Day')
stopifnot(all(required %in% names(d)))
keep <- complete.cases(d[,required])
d <- d[keep,]
stopifnot(nrow(d)>3,all(is.finite(as.matrix(d[,required]))))
if ('Study_Hours_Per_Day' %in% names(d)) {
  stopifnot(max(abs(d$Study_Hours_Per_Week - 7*d$Study_Hours_Per_Day)) < 1e-8)
}
z <- scale(d[,required[-1]])
centers <- attr(z,'scaled:center'); scales <- attr(z,'scaled:scale')
stopifnot(all(scales>0))
X <- cbind(beta0=1,beta1=z[,1],beta2=z[,2]); y <- d$GPA
n <- length(y); p <- ncol(X)
m0 <- c(3.116,0,0); prior_sd <- c(.30,.15,.15); sigma_scale <- .30
prior_precision <- diag(1/prior_sd^2)
XtX <- crossprod(X); Xty <- drop(crossprod(X,y)); yty <- sum(y^2)
bhat <- drop(solve(XtX,Xty))
# The independent Normal priors are NOT Normal-Inverse-Gamma priors.
# beta | sigma,y is exactly multivariate Normal with precision Q.
# For t=log(sigma), the conditional log-density includes Jacobian +t:
# log p(t|beta,y) = -(n-1)t - RSS/(2 exp(2t)) - exp(2t)/(2 sigma_scale^2) + C.
conditional_beta <- function(sigma) {
  Q <- XtX/sigma^2 + prior_precision
  U <- chol(Q)
  m <- drop(backsolve(U,forwardsolve(t(U),Xty/sigma^2+prior_precision%*%m0)))
  list(mean=m,chol_precision=U)
}
rss <- function(beta) max(0, yty - 2*sum(beta*Xty) + sum(beta*(XtX%*%beta)))
log_sigma_conditional <- function(t,r) {
  if (!is.finite(t) || t < -350 || t > 350) return(-Inf)
  -(n-1)*t - .5*r*exp(-2*t) - .5*exp(2*t)/sigma_scale^2
}
# Univariate stepping-out/shrinkage slice sampling; width is fixed, not adapted.
slice_log_sigma <- function(current,r,width=.15) {
  threshold <- log_sigma_conditional(current,r)-rexp(1)
  left <- current-runif(1)*width; right <- left+width
  steps<-0L
  while(log_sigma_conditional(left,r)>threshold) {
    left<-left-width;steps<-steps+1L
    if(steps>10000) stop('Left slice bracket did not terminate')
  }
  steps<-0L
  while(log_sigma_conditional(right,r)>threshold) {
    right<-right+width;steps<-steps+1L
    if(steps>10000) stop('Right slice bracket did not terminate')
  }
  for(k in 1:10000) {
    candidate<-runif(1,left,right)
    if(log_sigma_conditional(candidate,r)>=threshold) return(candidate)
    if(candidate<current) left<-candidate else right<-candidate
  }
  stop('Slice shrinkage did not terminate')
}
chains<-4L; warmup<-2000L; retained<-6000L
seeds<-c(207L,1207L,2207L,3207L)
starts<-list(c(2.8,-.3,.2,.10),c(3.4,.4,-.2,.60),
             c(3.0,0,.3,.35),c(3.8,-.2,-.4,.90))
draw_array<-array(NA_real_,c(retained,chains,4),
 dimnames=list(iteration=NULL,chain=paste0('chain',1:chains),
               variable=c('beta0','beta1','beta2','sigma')))
start_time<-proc.time()[3]
for(chain in 1:chains) {
  set.seed(seeds[chain]); beta<-starts[[chain]][1:3]; t<-log(starts[[chain]][4])
  for(iter in 1:(warmup+retained)) {
    cb<-conditional_beta(exp(t))
    beta<-cb$mean+drop(backsolve(cb$chol_precision,rnorm(p)))
    t<-slice_log_sigma(t,rss(beta))
    if(iter>warmup) draw_array[iter-warmup,chain,]<-c(beta,exp(t))
  }
  cat('Finished chain',chain,'\n')
}
elapsed<-proc.time()[3]-start_time
stopifnot(all(is.finite(draw_array)),all(draw_array[,,'sigma']>0))
draws<-posterior::as_draws_array(draw_array)
summary_table<-as.data.frame(posterior::summarise_draws(draws,
 mean=mean,sd=sd,lower=function(x) unname(quantile(x,.025)),
 upper=function(x) unname(quantile(x,.975)),rhat=posterior::rhat,
 ess_bulk=posterior::ess_bulk,ess_tail=posterior::ess_tail,
 mcse_mean=posterior::mcse_mean))
write.csv(summary_table,file.path(out,'Posterior_Summary.csv'),row.names=FALSE)
draw_df<-as.data.frame(posterior::as_draws_df(draws))
write.csv(draw_df,file.path(out,'Posterior_Draws.csv'),row.names=FALSE)
pooled<-as.matrix(draw_df[,c('beta0','beta1','beta2','sigma')])
probabilities<-data.frame(parameter=c('beta1','beta2'),
 probability_positive=colMeans(pooled[,c('beta1','beta2')]>0),
 positive_draws=colSums(pooled[,c('beta1','beta2')]>0),total_draws=nrow(pooled))
write.csv(probabilities,file.path(out,'Posterior_Probabilities.csv'),row.names=FALSE)
if(any(summary_table$rhat>=1.01) || any(summary_table$ess_bulk<400) ||
   any(summary_table$ess_tail<400)) warning('Review computational diagnostics before using estimates.')
write.csv(data.frame(predictor=names(centers),center=centers,sd=scales),
 file.path(out,'Standardization.csv'),row.names=FALSE)
# Back-transformed slopes; no change to model or priors.
original_units<-rbind(
 data.frame(unit='GPA per extra study hour/week', t(quantile(pooled[,'beta1']/scales[1],c(.025,.5,.975)))),
 data.frame(unit='GPA per extra sleep hour/night',t(quantile(pooled[,'beta2']/scales[2],c(.025,.5,.975)))))
names(original_units)<-c('unit','lower','median','upper')
write.csv(original_units,file.path(out,'Slopes_Original_Units.csv'),row.names=FALSE)
# In-range example profiles. Weekly equivalents correspond to 5,7.5,10 h/day.
profiles<-data.frame(Study_Hours_Per_Week=c(35,52.5,70),Sleep_Hours_Per_Day=c(7.5,7.5,7.5))
Znew<-sweep(sweep(as.matrix(profiles),2,centers,'-'),2,scales,'/')
mu_new<-pooled[,1:3]%*%t(cbind(1,Znew))
# Average the conditional Normal CDF over all posterior parameter draws.
# Root-finding avoids an extra layer of simulation noise in individual intervals.
predictive_quantile <- function(j, probability) {
  m <- mu_new[,j]; sg <- pooled[,'sigma']
  uniroot(function(value) mean(pnorm(value, mean=m, sd=sg))-probability,
    lower=min(m)-12*max(sg), upper=max(m)+12*max(sg), tol=1e-10)$root
}
pred_table<-do.call(rbind,lapply(seq_len(nrow(profiles)),function(j) {
 data.frame(profiles[j,],expected_mean=mean(mu_new[,j]),
 expected_lower=quantile(mu_new[,j],.025),expected_upper=quantile(mu_new[,j],.975),
 individual_lower=predictive_quantile(j,.025),individual_upper=predictive_quantile(j,.975))
}))
write.csv(pred_table,file.path(out,'Profile_Predictions.csv'),row.names=FALSE)
# Plots of computation and posterior; substantive model checks belong to Person 4.
cols<-c('#2166AC','#B2182B','#1B7837','#762A83')
png(file.path(out,'Trace_Plots.png'),width=1500,height=1000,res=150)
par(mfrow=c(2,2),mar=c(4,4,3,1))
for(j in 1:4) {
 matplot(draw_array[,,j],type='l',lty=1,col=cols,xlab='Retained iteration',
         ylab=dimnames(draw_array)$variable[j],main=dimnames(draw_array)$variable[j])
 legend('topright',paste('Chain',1:4),col=cols,lty=1,bty='n',cex=.7)
};dev.off()
png(file.path(out,'Posterior_Distributions.png'),width=1500,height=1000,res=150)
par(mfrow=c(2,2),mar=c(4,4,3,1))
for(j in 1:4) {
 plot(density(pooled[,j]),main=colnames(pooled)[j],xlab='Parameter value',lwd=2,col=cols[j])
 abline(v=quantile(pooled[,j],c(.025,.975)),lty=2,col='gray40')
 if(j %in% 2:3)abline(v=0,col='red',lty=3)
};dev.off()
png(file.path(out,'Coefficient_Intervals.png'),width=1200,height=650,res=150)
par(mar=c(4,7,3,1));sl<-summary_table[match(c('beta1','beta2'),summary_table$variable),]
plot(sl$mean,1:2,xlim=range(c(sl$lower,sl$upper,0)),ylim=c(.6,2.4),yaxt='n',
 xlab='GPA difference per 1-SD predictor increase',ylab='',pch=19,main='Posterior means and 95% credible intervals')
axis(2,at=1:2,labels=c('Study','Sleep'),las=1);segments(sl$lower,1:2,sl$upper,1:2,lwd=3,col='#2166AC');points(sl$mean,1:2,pch=19);abline(v=0,lty=2,col='gray40');dev.off()
png(file.path(out,'Autocorrelation.png'),width=1500,height=1000,res=150)
par(mfrow=c(2,2),mar=c(4,4,3,1))
for(j in 1:4)acf(draw_array[,1,j],lag.max=40,main=paste(colnames(pooled)[j],'- chain 1'))
dev.off()
# Independent deterministic check: integrate the 1-D marginal sigma posterior,
# after integrating beta analytically. This is an implementation check, not
# prior sensitivity or a replacement for Person 4's model assessment.
log_marginal_t<-function(t) {
 s<-exp(t);cb<-conditional_beta(s);U<-cb$chol_precision;m<-cb$mean
 -.5*(n*log(2*pi)+2*n*t+sum(log(prior_sd^2))+2*sum(log(diag(U)))+
       yty/s^2+sum(m0^2/prior_sd^2)-sum(m*(XtX%*%m/s^2+prior_precision%*%m)))+
       log(2)+dnorm(s,0,sigma_scale,log=TRUE)+t
}
mode_t<-optimize(log_marginal_t,c(log(.02),log(1.5)),maximum=TRUE)$maximum
peak<-log_marginal_t(mode_t)
# These integration bounds bracket a high-concentration posterior; mass check below.
lo<-mode_t-.7;hi<-mode_t+.7
weight<-function(t)exp(log_marginal_t(t)-peak)
quad<-function(fun) integrate(Vectorize(function(t)weight(t)*fun(t)),lo,hi,
 rel.tol=1e-9,subdivisions=1000)$value
norm_const<-quad(function(t)1)
qmean<-sapply(1:4,function(j)quad(function(t) {
 if(j==4) exp(t) else conditional_beta(exp(t))$mean[j]
})/norm_const)
qprob<-sapply(2:3,function(j)quad(function(t) {
 cb<-conditional_beta(exp(t));v<-chol2inv(cb$chol_precision)
 pnorm(cb$mean[j]/sqrt(v[j,j]))
})/norm_const)
qnegative_study<-quad(function(t) {
 cb<-conditional_beta(exp(t));v<-chol2inv(cb$chol_precision)
 pnorm(-cb$mean[2]/sqrt(v[2,2]))
})/norm_const
integration_bounds<-data.frame(lower_sigma=exp(lo),upper_sigma=exp(hi),
 relative_density_lower=weight(lo),relative_density_upper=weight(hi))
write.csv(integration_bounds,file.path(out,'Quadrature_Bounds.csv'),row.names=FALSE)
verification<-data.frame(parameter=colnames(pooled),quadrature_mean=qmean,
 MCMC_mean=summary_table$mean[match(colnames(pooled),summary_table$variable)],
 MCSE_mean=summary_table$mcse_mean[match(colnames(pooled),summary_table$variable)])
verification$difference<-verification$MCMC_mean-verification$quadrature_mean
verification$difference_in_MCSE<-verification$difference/verification$MCSE_mean
stopifnot(max(abs(verification$difference_in_MCSE)) < 5)
write.csv(verification,file.path(out,'Numerical_Verification.csv'),row.names=FALSE)
write.csv(data.frame(parameter=c('beta1','beta2'),quadrature_prob_positive=qprob,
 quadrature_prob_negative=c(qnegative_study,1-qprob[2])),
 file.path(out,'Probability_Quadrature_Check.csv'),row.names=FALSE)
# All fitted quantities and conventions needed by Person 4; base-R readable object.
fit<-list(method='Blocked Gibbs with log-sigma slice step',draws=draw_array,
 data=d,X=X,y=y,centers=centers,scales=scales,
 priors=list(beta_mean=m0,beta_sd=prior_sd,sigma_halfnormal_scale=sigma_scale),
 settings=list(chains=chains,warmup=warmup,retained_per_chain=retained,seeds=seeds,
 starts=starts,slice_width=.15,elapsed_seconds=elapsed),
 posterior_summary=summary_table,probabilities=probabilities,
 input_md5=unname(tools::md5sum(data_path)),session_info=sessionInfo())
saveRDS(fit,file.path(out,'Person3_Fitted_Model.rds'),compress='xz')
saveRDS(draws,file.path(out,'Person3_Posterior_Draws.rds'),compress='xz')
capture.output(sessionInfo(),file=file.path(out,'R_Session_Info.txt'))
writeLines(c(paste('Complete cases:',n),paste('Dropped:',sum(!keep)),
 paste('Four chains; total post-warmup draws:',nrow(pooled)),
 paste('Elapsed sampling seconds:',round(elapsed,2)),
 'No HMC used: divergences, tree depth and E-BFMI are not applicable.',
 'Sampling diagnostics do not establish substantive model adequacy.',
 'Model checking and sensitivity are assigned to Person 4.'),file.path(out,'Run_Notes.txt'))
print(summary_table);print(probabilities);print(verification);print(pred_table)
cat('PERSON 3 COMPUTATION COMPLETED\n')
