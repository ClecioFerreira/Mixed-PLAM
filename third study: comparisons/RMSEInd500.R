## storing the "task id"
k <- commandArgs(trailingOnly = TRUE)[1]

library(mgcv)  # gamm() and gam(..., family = scat()) for Gaussian and Student-t models.
library(nlme)  # corARMA() for the AR(2) residual structure inside gamm().
library(gss)   # ssanova() for the Gu and Ma nonparametric mixed model.
source('functions.R')
source('residual_quantile.R')
require(nortest)

n <- 500        # Number of independent subjects.
m <- 20         # Number of observations per subject (n_i = 50).
N <- n * m      # Total number of observations.

id <- factor(rep(1:n, each = m))        # Subject label, repeated m times.
visit <- rep(1:m, times = n)            # Integer visit index 1,...,m inside each subject.
t <- rep(seq(0, 1, length.out = m), n)  # Observation times in [0,1], same grid for all subjects.

f <- cos(4 * pi * t) * exp(-t^2 / 2)    # True nonlinear (Doppler-type) effect f(t).
f <- f - mean(f)                        # Center f so it is identifiable next to an intercept.
beta1 <- 1                              # True coefficient of x1.
beta2 <- 2                              # True coefficient of x2.

nu <- 5          # Degrees of freedom of the skew-t distribution.
lambda <- 3      # Skewness of the random intercept.
D <- 2           # Scale parameter of the random intercept.
sigma2 <- 0.25   # Scale parameter of the errors.
thetav=c(beta1,beta2,sigma2,sqrt(D))

delta <- lambda / sqrt(1 + lambda^2)                          # Skewness on the delta scale.
k1 <- sqrt(nu / 2) * gamma((nu - 1) / 2) / gamma(nu / 2)       # E(U^(-1/2)) for U ~ Gamma(nu/2, nu/2).
location <- -sqrt(D) * delta * sqrt(2 / pi) * k1               # Location that gives E(b_i) = 0.

x1 <- runif(N, 0, 10)                           # First linear covariate, U(0,10).
x2 <- runif(N, 0, 2)                            # Second linear covariate, U(0,2).
mu <- beta1 * x1 + beta2 * x2 + f               # True population mean (intercept = 0).

nin=m*rep(1,n)
ind=1:(n*m)
y=c()  
b=c()
for (i in 1:n){
  ni=nin[i]
  indi = ind[(ni*(i-1)+1):(ni*i)]
  mui=mu[indi]
  Zi=rep(1,length(indi))
  auxi=rsmsn.lmm(1:ni,mui,Zi,sigma2,D,matrix(c(beta1,beta2)),lambda,depStruct="UNC",distr="st",nu=nu)
  y=rbind(y,matrix(auxi$y)) 
  b=rbind(b,matrix(auxi$bi))
}
b=unique(b)# only for contant random effects
data1 <- data.frame(y, x1, x2, t, id, visit)  # Store the data; mu = true mean, for the RMSE.

# Our model, ST independent
alphas=1
knots=6#(ncol(aa)-1)/2-3# 1 do intercepto (beta0) e 3 dos nos adicionais na minha funcao
N0=bsplinec(t,knots,4)

t01=Sys.time()   
m0=smsn.lmm(data1, formFixed = y ~ -1+x1+x2, formFixedNL= ~ -1+ t, formRandom = ~ 1, distr = 'st', groupVar = "id", timeVar="visit", depStruct = "UNC", pAR=length(phi), control = lmmControl(algorithm = "EM", quiet = TRUE,alphas=alphas,nknots=knots,parallelphi=FALSE,parallelnu=FALSE))
t02=Sys.time()
tempo0=as.numeric(t02-t01) # tempo2 <- as.numeric(difftime(t02, t01, units = "mins"))

theta0=as.vector(m0$theta)
gammaest=m0$estimates$gammas[[1]]
fest=N0%*%as.matrix(gammaest)
muest=x1*theta0[1]+x2*theta0[2]+fest
mse_m0 <- mean((data1$y - muest)^2) # Estima $\mu_i$ (Média Populacional), Yest=mu_i
mse_m0b <- mean((muest-mu)^2) 
Yest=m0$fitted
mse_m0c <- mean((Yest-data1$y)^2) # Estima $Y_i$ (Predição Individual / Condicional),Yest=mu+Z*b
ASEf0=mean((fest-f)^2)
theta0est=as.vector(theta0[1:6]) # thetas: beta0, sigma2e,phi,Dmeio, lambda, nu

# Random effects
b0=m0$random.effects
RMSEb0=sqrt(mean((b0-b)^2))

# Residuos
Z0=resMahalSMSN(m0)
ADest0=ad.test(Z0)$statistic
ADpv0=ad.test(Z0)$p.value
Sk0=skewness(Z0)
K0=kurtosis(Z0)

###################################################################################################
# Gaussian additive mixed model
t01=Sys.time() 
m1 <- gamm(y ~ -1+x1 + x2 + s(t, bs = "cr", k = 20), random = list(id = ~1), method = "REML", data = data1,verbosePQL = FALSE)
t02=Sys.time()
tempo1=as.numeric(t02-t01)
thetam1=as.matrix(m1$gam$coefficients)
N11 <- model.matrix(m1$gam)
l1=ncol(N11)
fest=N11[,3:l1]%*%thetam1[3:l1]
muest=N11%*%thetam1
mse_m1 <- mean((data1$y - muest)^2)
mse_m1b <- mean((muest-mu)^2)
Yest=predict(m1$lme)
mse_m1c <- mean((Yest-data1$y)^2) # Estima $Y_i$ (Predição Individual / Condicional)
ASEf1=mean((fest-f)^2)

m1_coef_fixed=as.matrix(m1$gam$coefficients)
betam1=as.numeric(m1_coef_fixed[1:2])
aa=VarCorr(m1$lme)
sigma2em1=m1$lme$sigma^2
Dmeiom1=as.numeric(aa[(nrow(aa)-1),1])
theta1est=c(betam1,sigma2em1,Dmeiom1,0,0)

# Random effects
b1 <- as.vector(ranef(m1$lme)$id[,1])
RMSEb1=sqrt(mean((b1-b)^2)) 

# Residuals
Z1 <- residuals(m1$lme,type = "normalized")
ADest1=ad.test(Z1)$statistic
ADpv1=ad.test(Z1)$p.value
Sk1=skewness(Z1)
K1=kurtosis(Z1)

#########################################################################################################
# Student-T additive mixed
t01=Sys.time() 
m2=smn.lmm(data1, formFixed = y ~ -1+x1+x2, formFixedNL= ~ -1+ t, formRandom = ~ 1, distr = 't', groupVar = "id", timeVar="visit", depStruct = "UNC", control = lmmControl(max.iter=100,algorithm = "EM", quiet = TRUE,alphas=alphas,nknots=knots,parallelphi=FALSE,parallelnu=FALSE))
t02=Sys.time()
tempo2=as.numeric(t02-t01)
theta=as.vector(m2$theta)
gammaest2=m2$estimates$gammas[[1]]
fest=N0%*%as.matrix(gammaest2)
muest=x1*theta[1]+x2*theta[2]+fest
mse_m2 <- mean((data1$y - muest)^2) # Estima $\mu_i$ (Média Populacional), Yest=mu_i
mse_m2b <- mean((muest-mu)^2) 
Yest=m2$fitted
mse_m2c <- mean((Yest-data1$y)^2) # Estima $Y_i$ (Predição Individual / Condicional),Yest=mu+Z*b
ASEf2=mean((fest-f)^2)
theta2est=as.vector(c(theta[1:5],0)) # only the comparables thetas: beta0, sigma2e,phi,Dmeio, nu

# Random effects
b2=m2$random.effects
RMSEb2=sqrt(mean((b2-b)^2))

# Residuos
Z2=resMahalSMSN(m2)
ADest2=ad.test(Z2)$statistic
ADpv2=ad.test(Z2)$p.value
Sk2=skewness(Z2)
K2=kurtosis(Z2)

#########################################################################################################
# Student-t additive model independent
t01=Sys.time() 
m3 <- gam(y ~ -1+x1+x2+s(t, bs = "cr") + s(id, bs = "re"), family = scat(), data = data1,method = "REML") 
t02=Sys.time()
tempo3=as.numeric(t02-t01)
N3 <- model.matrix(m3)
thetam3=as.matrix(m3$coefficients)
muest=N3[,1:12]%*%thetam3[1:12]
fest=N3[,4:12]%*%thetam3[4:12]
mse_m3 <- mean((data1$y - muest)^2)
mse_m3b <- mean((muest-mu)^2)
Yest=m3$fitted.values
mse_m3c <- mean((data1$y - Yest)^2)
ASEf3=mean((fest-f)^2)

betam3=as.numeric(summary(m3)$p.table[,1])
sigma2em3=as.numeric(m3$family$getTheta(TRUE)[2])
vc <- gam.vcomp(m3)
Dmeiom3=vc$all[2] 
theta3est=c(betam3,sigma2em3,Dmeiom3,0,0)

# Random effects
b3 <- coef(m3)[grep("^s\\(id\\)", names(coef(m3)))]
RMSEb3=sqrt(mean((b3-b)^2))

# Residuos
Z3 <- residuals(m3,type="pearson")
ADest3=ad.test(Z3)$statistic
ADpv3=ad.test(Z3)$p.value
Sk3=skewness(Z3)
K3=kurtosis(Z3)

###################################################################################################################
t01=Sys.time() 
m4 <- ssanova(y ~ t,                                    # Nonparametric effect of t.
              partial = ~ x1 + x2,                      # x1 and x2 enter linearly.
              random = ~ 1 | id,                        # Gaussian random intercept per subject.
              method = "v", alpha = 1,                  # Smoothing chosen by plain GCV.
              data = data1)
              #id.basis = which(!duplicated(data1$t)),     # One knot per distinct time (50 knots).
              #data = data1)
t02=Sys.time()
tempo4=as.numeric(t02-t01)
muest=predict(m4,new=data1,se=FALSE)
mse_m4 <- mean((data1$y - muest)^2)
mse_m4b <- mean((muest-mu)^2)
Yest <- fitted(m4)
mse_m4c <- mean((data1$y - Yest)^2)

# EQM
betam4=c(m4$d[3]/m4$partial$scale["x1"],m4$d[4]/m4$partial$scale["x2"])
sigma2em4=m4$ran.scal^2
Dmeiom4=sqrt(m4$varht)
theta4est=c(betam4,sigma2em4,Dmeiom4,0,0)

bhat <- m4$b# m4$random$z # Efeitos aleatórios estimados b_i (BLUPs de cada Subject)
b.obs <- bhat[data1$id]
fest <- Yest -betam4[1]*data1$x1 -betam4[2]*data1$x2 -  b.obs
ASEf4=mean((fest-f)^2)

# Random effects
b4=m4$b
RMSEb4=sqrt(mean((b4-b)^2))

# Residuos
Z4 <- residuals(m4)/sqrt(m4$varht)
ADest4=ad.test(Z4)$statistic
ADpv4=ad.test(Z4)$p.value
Sk4=skewness(Z4)
K4=kurtosis(Z4)

################################################################################################
thetafm0=c(theta0est,RMSEb0,ASEf0,mse_m0,mse_m0b,mse_m0c,ADest0,ADpv0,Sk0,K0,tempo0)
thetafm1=c(theta1est,RMSEb1,ASEf1,mse_m1,mse_m1b,mse_m1c,ADest1,ADpv1,Sk1,K1,tempo1)
thetafm2=c(theta2est,RMSEb2,ASEf2,mse_m2,mse_m2b,mse_m2c,ADest2,ADpv2,Sk2,K2,tempo2)
thetafm3=c(theta3est,RMSEb3,ASEf3,mse_m3,mse_m3b,mse_m3c,ADest3,ADpv3,Sk3,K3,tempo3)
thetafm4=c(theta4est,RMSEb4,ASEf4,mse_m4,mse_m4b,mse_m4c,ADest4,ADpv4,Sk4,K4,tempo4)
result=rbind(thetafm0,thetafm1,thetafm2,thetafm3,thetafm4)
colnames(result)=c()
rownames(result)=c()
## saving results
filename <-
  sprintf("RevInd500/RMSE500_%s.rds", k)  # Verificar nova pasta no servidor UConn
saveRDS(result, file = filename)

