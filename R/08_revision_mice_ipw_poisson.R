# --- paths ------------------------------------------------------------------
# Resolved by R/config.R. Run R from the repository root, or set
# CHARLS_REPO_ROOT. The raw CHARLS data file is located through CHARLS_DATA_DIR.
source("R/config.R")
# ----------------------------------------------------------------------------

# 08_revision_mice_ipw_poisson.R — 用 modified Poisson 重算 MICE 与 IPW 敏感性
# 输出 output_revision/，不覆盖原始。与 06_extensions.R 的 MICE/IPW 逻辑一致，仅把 Cox 换成 Poisson(log, HC3)
suppressPackageStartupMessages({
  library(haven); library(dplyr); library(poLCA); library(mice)
  library(sandwich); library(lmtest); library(pROC)
})
SEED <- 20261124
OUT <- DIR_REVISION
ORIG <- DIR_PROSPECTIVE
COV <- c("age","female","education","married","urban","smoking","drinking","adl","bmi")
LCA_R3 <- c(dyslipidemia="r3dyslipe", diabetes="r3diabe", cancer="r3cancre",
            lung_disease="r3lunge", liver_disease="r3livere", heart_disease="r3hearte",
            stroke="r3stroke", kidney_disease="r3kidneye", digestive_disease="r3digeste",
            arthritis="r3arthre", asthma="r3asthmae", memory_disease="r3memrye")
LCA_IND <- names(LCA_R3)
COLS <- c("ID","ragender","raeduc_c",unname(LCA_R3),"r3hibpe","r3cesd10","r4cesd10",
          "r3agey","r3mbmi","r3mstat","r3hukou","r3smokev","r3drinkev","r3adlfive")

d <- haven::read_dta(CHARLS_DTA,
                     col_select=dplyr::all_of(COLS)); d <- d[, COLS]
d <- d %>% mutate(across(everything(), function(x) if(inherits(x,"haven_labelled")) as.numeric(x) else x))
d$female<-as.integer(d$ragender==2); d$education<-d$raeduc_c
d$married<-as.integer(d$r3mstat %in% c(1,3)); d$urban<-as.integer(d$r3hukou %in% c(2,3))
d$smoking<-as.integer(d$r3smokev==1); d$drinking<-as.integer(d$r3drinkev==1)
d$adl<-d$r3adlfive; d$age<-d$r3agey; d$bmi<-d$r3mbmi
d$bmi[!is.na(d$bmi)&(d$bmi<10|d$bmi>60)]<-NA
for(ln in LCA_IND) d[[ln]]<-d[[LCA_R3[ln]]]
d$multimorbidity_count<-rowSums(d[,LCA_IND],na.rm=TRUE)
d0<-d%>%filter(!is.na(age),age>=45,r3hibpe==1,!is.na(r3cesd10))
d0<-d0%>%filter(if_all(all_of(LCA_IND),~!is.na(.)))
dbase<-d0%>%filter(r3cesd10<10)
d_risk<-dbase; d_risk$outcome_available<-as.integer(!is.na(d_risk$r4cesd10))
dbase<-dbase%>%filter(!is.na(r4cesd10))
dbase$incident_depression<-as.integer(dbase$r4cesd10>=10)
# 用固定种子重新拟合3类LCA得到类别分配（与 05/07 脚本完全一致，避免ID前导零匹配问题）
lca_df<-dbase[,LCA_IND]
lca_df12<-as.data.frame(lapply(lca_df,function(x) as.integer(x)+1L))
f<-as.formula(paste("cbind(",paste(LCA_IND,collapse=", "),") ~ 1"))
set.seed(SEED+3)
m3<-poLCA(f,data=lca_df12,nclass=3,nrep=20,maxiter=5000,verbose=FALSE,graphs=FALSE,na.rm=TRUE)
p3<-sapply(m3$probs,function(mm) mm[,2]); bur<-rowSums(p3)
low<-which.min(bur); ord<-c(low,setdiff(order(bur),low))
mp<-setNames(seq_along(ord),paste0("Class ",ord))
cls<-factor(paste0("Class ",mp[paste0("Class ",m3$predclass)]),levels=paste0("Class ",1:3))
dbase$lca_class<-cls
# 风险集类别用同一模型 posterior 分配
risk_df12<-as.data.frame(lapply(d_risk[,LCA_IND],function(x) as.integer(x)+1L))
rpst<-poLCA.posterior(m3,risk_df12); rpred<-apply(rpst,1,which.max)
d_risk$lca_class<-factor(paste0("Class ",mp[paste0("Class ",rpred)]),levels=paste0("Class ",1:3))
cat("dbase n=",nrow(dbase)," 风险集 n=",nrow(d_risk),"\n")
cat("3类分布:",paste(table(dbase$lca_class),collapse="/"),"\n")

# ---------- MICE + Poisson ----------
cat("\n=== MICE + modified Poisson ===\n")
md<-dbase[,c("incident_depression","lca_class",COV,"multimorbidity_count","r3cesd10")]
md$class2<-as.integer(md$lca_class=="Class 2"); md$class3<-as.integer(md$lca_class=="Class 3")
md$lca_class<-NULL
meth<-make.method(md); meth[c("incident_depression","class2","class3")]<-""
meth["bmi"]<-"pmm"; meth["adl"]<-"pmm"
pm<-make.predictorMatrix(md); pm[,]<-1; diag(pm)<-0
pm[c("incident_depression","class2","class3"),]<-0
pm["bmi","incident_depression"]<-1; pm["adl","incident_depression"]<-1
set.seed(SEED)
imp<-mice(md,m=20,maxit=20,method=meth,predictorMatrix=pm,seed=SEED,print=FALSE)
f_p<-as.formula(paste("incident_depression ~ class2 + class3 +",paste(COV,collapse=" + ")))
pars<-c("class2","class3")
fit_p<-lapply(1:imp$m,function(i) glm(f_p,data=mice::complete(imp,i),family=poisson(link="log")))
# Rubin 规则（用 robust (HC3) 方差）
rubin<-function(fits,pars){
  est<-sapply(fits,function(f) coef(f)[pars])
  vv<-sapply(fits,function(f){ vc<-sandwich::vcovHC(f,type="HC3"); diag(vc)[pars] })
  m<-length(fits); qbar<-rowMeans(est); b<-apply(est,1,var); ub<-rowMeans(vv)
  t<-ub+(1+1/m)*b; se<-sqrt(t)
  df<-(m-1)*(1+ub/((1+1/m)*b))^2; df[!is.finite(df)|b<=0]<-Inf
  data.frame(term=pars,estimate=qbar,est_transformed=exp(qbar),
             lo=exp(qbar-qt(0.975,df)*se),hi=exp(qbar+qt(0.975,df)*se),
             p=2*pt(abs(qbar/se),df,lower.tail=FALSE),
             fraction_missing_info=b/t,df=df)
}
r_p<-rubin(fit_p,pars); r_p$analysis<-"Poisson_RR"
write.csv(r_p,file.path(OUT,"tab_rev_mice_poisson_RR.csv"),row.names=FALSE)
print(r_p,digits=4)

# ---------- IPW + Poisson ----------
cat("\n=== IPW + modified Poisson ===\n")
r<-read.csv(file.path(ORIG,"baseline_risk_set_with_class.csv"))
r$lca_class<-factor(r$lca_class,levels=paste0("Class ",1:3))
r$incident_depression<-as.integer(r$r4cesd10>=10)
ps_cov<-c(COV,"multimorbidity_count","r3cesd10","lca_class")
rp<-r[stats::complete.cases(r[,ps_cov]),]
f_ps<-as.formula(paste("outcome_available ~",paste(ps_cov,collapse=" + ")))
ps<-glm(f_ps,data=rp,family=binomial()); rp$ps<-as.numeric(predict(ps,type="response"))
ps_auc<-as.numeric(pROC::roc(rp$outcome_available,rp$ps,quiet=TRUE)$auc)
p_keep<-mean(rp$outcome_available)
rp$sw<-ifelse(rp$outcome_available==1,p_keep/rp$ps,0)
q<-quantile(rp$sw[rp$outcome_available==1],c(0.01,0.99))
rp$sw_t<-pmin(pmax(rp$sw,q[1]),q[2])
ra<-rp[rp$outcome_available==1,]
ess<-sum(ra$sw_t)^2/sum(ra$sw_t^2)
f_p2<-as.formula(paste("incident_depression ~ lca_class +",paste(COV,collapse=" + ")))
pp<-c("lca_classClass 2","lca_classClass 3")
mp_w<-glm(f_p2,data=ra,weights=sw_t,family=poisson(link="log"))
cw<-coeftest(mp_w,vcov=vcovHC(mp_w,type="HC0"))
mp_u<-glm(f_p2,data=ra,family=poisson(link="log"))
cu<-coeftest(mp_u,vcov=vcovHC(mp_u,type="HC0"))
res<-data.frame(
  analysis=rep(c("Poisson_RR_weighted","Poisson_RR_unweighted"),each=2),
  term=rep(c("Class 2","Class 3"),2),
  estimate=c(exp(cw[pp,1]),exp(cu[pp,1])),
  lo=c(exp(cw[pp,1]-1.96*cw[pp,2]),exp(cu[pp,1]-1.96*cu[pp,2])),
  hi=c(exp(cw[pp,1]+1.96*cw[pp,2]),exp(cu[pp,1]+1.96*cu[pp,2])),
  p=c(cw[pp,4],cu[pp,4]))
write.csv(res,file.path(OUT,"tab_rev_ipw_poisson_RR.csv"),row.names=FALSE)
meta<-data.frame(ps_model_auc=ps_auc,weight_lo=q[1],weight_hi=q[2],
                 weight_mean=mean(ra$sw_t),ess=round(ess),
                 risk_set_n=nrow(r),lost_n=sum(r$outcome_available==0),
                 weighted_n=nrow(ra))
write.csv(meta,file.path(OUT,"tab_rev_ipw_weights.csv"),row.names=FALSE)
print(res,digits=4); print(meta,digits=4)
cat("\n=== DONE ===\n")
