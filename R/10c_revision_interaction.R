# --- paths ------------------------------------------------------------------
# Resolved by R/config.R. Run R from the repository root, or set
# CHARLS_REPO_ROOT. The raw CHARLS data file is located through CHARLS_DATA_DIR.
source("R/config.R")
# ----------------------------------------------------------------------------

# 单独重跑 C14/C17 性别交互检验
suppressPackageStartupMessages({library(haven);library(dplyr)})
ORIG <- file.path(DIR_PROSPECTIVE, "analysis_data_with_class.csv")
OUT  <- DIR_REVISION
COV <- c("age","female","education","married","urban","smoking","drinking","adl","bmi")
d <- read.csv(ORIG)
d$lca_class<-factor(d$lca_class,levels=c("Class 1","Class 2","Class 3"))
d$class2<-as.integer(d$lca_class=="Class 2"); d$class3<-as.integer(d$lca_class=="Class 3")
f<-as.formula(paste("incident_depression ~ class2*female + class3*female +",paste(setdiff(COV,"female"),collapse=" + ")))
dat<-d[complete.cases(d[,c("incident_depression","class2","class3","female",COV)]),]
g<-glm(f,data=dat,family=quasipoisson(link="log"))
coi<-coef(summary(g)); V<-sandwich::vcovHC(g,type="HC3"); sei<-sqrt(diag(V))
nm<-names(coi[,1])
i2<-grep("class2.*female|female.*class2",nm); i3<-grep("class3.*female|female.*class3",nm)
ints<-c(i2,i3)
ri<-data.frame(term=nm[ints], rr=exp(coi[ints,1]),
   lo=exp(coi[ints,1]-1.96*sei[ints]), hi=exp(coi[ints,1]+1.96*sei[ints]),
   p=2*pnorm(-abs(coi[ints,1]/sei[ints])))
b<-coi[ints,1]; VV<-V[ints,ints]
wstat<-as.numeric(t(b)%*%solve(VV)%*%b); pjoint<-pchisq(wstat,df=length(ints),lower.tail=FALSE)
write.csv(ri,file.path(OUT,"tab_rev_c14_c17_interaction.csv"),row.names=FALSE)
write.csv(data.frame(wald=wstat,df=length(ints),p=pjoint),file.path(OUT,"tab_rev_c14_c17_joint.csv"),row.names=FALSE)
cat("=== 交互项 ===\n"); print(ri,row.names=FALSE,digits=4)
cat("\n联合 Wald P =",signif(pjoint,4),"\n")
