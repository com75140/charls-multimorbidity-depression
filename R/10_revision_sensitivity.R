# --- paths ------------------------------------------------------------------
# Resolved by R/config.R. Run R from the repository root, or set
# CHARLS_REPO_ROOT. The raw CHARLS data file is located through CHARLS_DATA_DIR.
source("R/config.R")
# ----------------------------------------------------------------------------

# 10_revision_sensitivity.R — 第五批 6 条可选重跑（C06/C07/C08/C11/C14/C17）
# 全部用真实数据 + modified Poisson（与主分析一致），输出 output_revision/，不覆盖原结果。
suppressPackageStartupMessages({library(haven); library(dplyr)})
set.seed(20261124)
HARM <- CHARLS_DTA
ORIG_DIR <- DIR_PROSPECTIVE
OUT_DIR  <- DIR_REVISION
dir.create(OUT_DIR, showWarnings=FALSE, recursive=TRUE)
COV <- c("age","female","education","married","urban","smoking","drinking","adl","bmi")

# 从分析数据出发，补取三分类所需的原始细分变量
an <- read.csv(file.path(ORIG_DIR,"analysis_data_with_class.csv"), colClasses=c("ID"="character"))
dx <- haven::read_dta(HARM, col_select=dplyr::all_of(c("ID","r3smoken","r3drinkl")))
dx$ID<-as.character(dx$ID); dx$r3smoken<-as.numeric(dx$r3smoken); dx$r3drinkl<-as.numeric(dx$r3drinkl)
d <- an %>% left_join(dx, by="ID")
for(v in c("r3smokev","r3drinkev","raeduc_c")) d[[v]]<-as.numeric(d[[v]])
d$lca_class<-factor(d$lca_class, levels=c("Class 1","Class 2","Class 3"))
# 三分类变量
d$smoke3 <- ifelse(d$r3smokev==0,"never", ifelse(d$r3smoken==1,"current","former"))
d$drink3 <- ifelse(d$r3drinkev==0,"never", ifelse(d$r3drinkl==1,"current","former"))
d$edu3   <- ifelse(d$raeduc_c<=4,"primary_or_less", ifelse(d$raeduc_c==5,"middle","high_school_plus"))
d$smoke3<-factor(d$smoke3, levels=c("never","former","current"))
d$drink3<-factor(d$drink3, levels=c("never","former","current"))
d$edu3  <-factor(d$edu3, levels=c("primary_or_less","middle","high_school_plus"))
cat("样本 n =", nrow(d), "\n")

# Poisson 提取函数（RR + HC3 Wald CI）
pois <- function(formula, dat, terms) {
  fit <- glm(formula, data=dat, family=quasipoisson(link="log"))
  co <- coef(summary(fit))   # quasipoisson: col2 = robust-ish SE via dispersion
  vc <- sandwich::vcovHC(fit, type="HC3")
  se <- sqrt(diag(vc))[terms]
  res <- data.frame(term=names(co[terms,1]), rr=exp(co[terms,1]),
                    lo=exp(co[terms,1]-1.96*se), hi=exp(co[terms,1]+1.96*se),
                    p=2*pnorm(-abs(co[terms,1]/se)))
  rownames(res)<-NULL
  res
}
cc <- function(dat, vars) dat[stats::complete.cases(dat[,vars]), ]

# ============ C06: CESD>=12 敏感性 ============
cat("\n=== C06 CESD>=12 ===\n")
d$dep12 <- as.integer(d$r4cesd10 >= 12)
f12 <- as.formula(paste("dep12 ~ lca_class +", paste(COV, collapse=" + ")))
dat12 <- cc(d, c("dep12","lca_class",COV))
r12 <- pois(f12, dat12, 2:3)
write.csv(data.frame(threshold="CESD>=12", r12), file.path(OUT_DIR,"tab_rev_c06_cesd12.csv"), row.names=FALSE)
print(r12)

# ============ C07: 教育三分类 ============
cat("\n=== C07 教育三分类 ===\n")
COV7 <- c("age","female","edu3","married","urban","smoking","drinking","adl","bmi")
f7 <- as.formula(paste("incident_depression ~ lca_class +", paste(COV7, collapse=" + ")))
dat7 <- cc(d, c("incident_depression","lca_class",COV7))
co7 <- coef(summary(glm(f7, data=dat7, family=quasipoisson(link="log"))))
vc7 <- sandwich::vcovHC(glm(f7,data=dat7,family=quasipoisson(link="log")), type="HC3")
se7 <- sqrt(diag(vc7))
idx7 <- grep("^lca_class", names(co7[,1]))
eduidx <- grep("^edu3", names(co7[,1]))
mk <- function(idx, prefix) data.frame(
  variable=paste0(prefix, gsub("lca_class|edu3","",names(co7[idx,1]))),
  rr=exp(co7[idx,1]), lo=exp(co7[idx,1]-1.96*se7[idx]),
  hi=exp(co7[idx,1]+1.96*se7[idx]), p=2*pnorm(-abs(co7[idx,1]/se7[idx])))
r7 <- rbind(mk(idx7,"class_"), mk(eduidx,"edu_"))
write.csv(r7, file.path(OUT_DIR,"tab_rev_c07_education3.csv"), row.names=FALSE)
print(r7)

# ============ C08: 吸烟饮酒三分类 ============
cat("\n=== C08 吸烟饮酒三分类 ===\n")
COV8 <- c("age","female","education","married","urban","smoke3","drink3","adl","bmi")
f8 <- as.formula(paste("incident_depression ~ lca_class +", paste(COV8, collapse=" + ")))
dat8 <- cc(d, c("incident_depression","lca_class",COV8))
g8 <- glm(f8, data=dat8, family=quasipoisson(link="log"))
co8 <- coef(summary(g8)); se8 <- sqrt(diag(sandwich::vcovHC(g8,type="HC3")))
idx8 <- grep("^lca_class",names(co8[,1])); i8s<-grep("^smoke3",names(co8[,1])); i8d<-grep("^drink3",names(co8[,1]))
r8 <- rbind(
 data.frame(variable=paste0("class_",gsub("lca_class","",names(co8[idx8,1]))), rr=exp(co8[idx8,1]),
   lo=exp(co8[idx8,1]-1.96*se8[idx8]), hi=exp(co8[idx8,1]+1.96*se8[idx8]), p=2*pnorm(-abs(co8[idx8,1]/se8[idx8]))),
 data.frame(variable=paste0("smoke_",gsub("smoke3","",names(co8[i8s,1]))), rr=exp(co8[i8s,1]),
   lo=exp(co8[i8s,1]-1.96*se8[i8s]), hi=exp(co8[i8s,1]+1.96*se8[i8s]), p=2*pnorm(-abs(co8[i8s,1]/se8[i8s]))),
 data.frame(variable=paste0("drink_",gsub("drink3","",names(co8[i8d,1]))), rr=exp(co8[i8d,1]),
   lo=exp(co8[i8d,1]-1.96*se8[i8d]), hi=exp(co8[i8d,1]+1.96*se8[i8d]), p=2*pnorm(-abs(co8[i8d,1]/se8[i8d]))))
write.csv(r8, file.path(OUT_DIR,"tab_rev_c08_smoke_drink3.csv"), row.names=FALSE)
print(r8)

# ============ C11: bootstrap 500 次（复用 06_extensions 逻辑）============
cat("\n=== C11 bootstrap 500 ===\n")
LCA_IND <- c("dyslipidemia","diabetes","cancer","lung_disease","liver_disease","heart_disease",
             "stroke","kidney_disease","digestive_disease","arthritis","asthma","memory_disease")
B <- 500
orig_prob <- as.matrix(read.csv(file.path(ORIG_DIR,"tab_lca_item_probabilities.csv"), check.names=FALSE)[, LCA_IND])
bd <- cc(d, c("lca_class",COV))
orig_class <- as.integer(bd$lca_class)
lca_df <- as.data.frame(lapply(bd[, LCA_IND], function(x) as.integer(x) + 1L))
f_lca <- as.formula(paste("cbind(", paste(LCA_IND, collapse=", "), ") ~ 1"))
adj_rand <- function(a, b) {
  a<-as.integer(as.factor(a)); b<-as.integer(as.factor(b)); n<-length(a)
  tab<-table(a,b); c2<-function(x) sum(x*(x-1)/2)
  ij<-c2(tab); ia<-c2(rowSums(tab)); ib<-c2(colSums(tab)); tot<-choose(n,2)
  expv<-ia*ib/tot; mx<-(ia+ib)/2
  if(mx==expv) return(1); (ij-expv)/(mx-expv)
}
perms3 <- rbind(c(1,2,3),c(1,3,2),c(2,1,3),c(2,3,1),c(3,1,2),c(3,2,1))
res <- matrix(NA_real_, B, 4, dimnames=list(NULL,c("corr_prob","max_abs_diff","ari","k_best")))
for (b in seq_len(B)) {
  idx <- sample(nrow(lca_df), replace=TRUE)
  db <- lca_df[idx,,drop=FALSE]
  set.seed(20261124 + 10000 + b)
  mb <- try(poLCA::poLCA(f_lca, data=db, nclass=3, nrep=1, maxiter=500,
                         verbose=FALSE, graphs=FALSE, na.rm=TRUE), silent=TRUE)
  if (inherits(mb,"try-error")) next
  pb <- as.matrix(sapply(mb$probs, function(m) m[,2]))
  ds <- apply(perms3, 1, function(pm) sum((pb[pm,,drop=FALSE]-orig_prob)^2))
  pm <- perms3[which.min(ds),]; mapv<-integer(3); mapv[pm]<-1:3
  res[b,"corr_prob"] <- cor(as.vector(pb[pm,,drop=FALSE]), as.vector(orig_prob))
  res[b,"max_abs_diff"] <- max(abs(pb[pm,,drop=FALSE]-orig_prob))
  res[b,"ari"] <- adj_rand(orig_class[idx], mapv[mb$predclass])
  bicv <- numeric(4)
  for (j in 1:4) {
    k <- j+1
    if (k==3) { bicv[j]<-mb$bic; next }
    set.seed(20261124 + 20000 + b*10 + k)
    mk <- try(poLCA::poLCA(f_lca, data=db, nclass=k, nrep=1, maxiter=500,
                           verbose=FALSE, graphs=FALSE, na.rm=TRUE), silent=TRUE)
    if (!inherits(mk,"try-error")) bicv[j]<-mk$bic
  }
  res[b,"k_best"] <- (1:4)[which.min(bicv)]+1
  if (b %% 50 == 0) cat("  bootstrap", b, "/", B, "\n")
}
rb <- as.data.frame(res)
write.csv(rb, file.path(OUT_DIR,"tab_rev_c11_bootstrap500_replicates.csv"), row.names=FALSE)
sumk <- data.frame(k=2:5, n=tabulate(rb$k_best,nbins=5)[2:5], pct=tabulate(rb$k_best,nbins=5)[2:5]/B*100)
sumall <- data.frame(
  metric=c("B","k3_pct","k4_pct","ari_mean","ari_sd","ari_q025","ari_q975","corr_prob_mean"),
  value=c(B, mean(rb$k_best==3,na.rm=TRUE)*100, mean(rb$k_best==4,na.rm=TRUE)*100,
          mean(rb$ari,na.rm=TRUE), sd(rb$ari,na.rm=TRUE),
          quantile(rb$ari,0.025,na.rm=TRUE), quantile(rb$ari,0.975,na.rm=TRUE),
          mean(rb$corr_prob,na.rm=TRUE)))
write.csv(sumall, file.path(OUT_DIR,"tab_rev_c11_bootstrap500.csv"), row.names=FALSE)
print(sumk); print(sumall, row.names=FALSE, digits=4)

# ============ C14/C17: 性别交互检验 ============
cat("\n=== C14/C17 性别交互 ===\n")
d$class2 <- as.integer(d$lca_class=="Class 2")
d$class3 <- as.integer(d$lca_class=="Class 3")
fint <- as.formula(paste("incident_depression ~ class2*female + class3*female +",
                         paste(setdiff(COV,"female"), collapse=" + ")))
dati <- cc(d, c("incident_depression","class2","class3","female",COV))
gi <- glm(fint, data=dati, family=quasipoisson(link="log"))
coi <- coef(summary(gi)); sei <- sqrt(diag(sandwich::vcovHC(gi,type="HC3")))
ints <- grep("class[23]:female", names(coi[,1]))
ri <- data.frame(term=names(coi[ints,1]), rr=exp(coi[ints,1]),
                 lo=exp(coi[ints,1]-1.96*sei[ints]), hi=exp(coi[ints,1]+1.96*sei[ints]),
                 p=2*pnorm(-abs(coi[ints,1]/sei[ints])))
# 联合检验（Wald）
if(length(ints)>=2){ V<-sandwich::vcovHC(gi,type="HC3")[ints,ints]; b<-coi[ints,1]; wstat<-as.numeric(t(b)%*%solve(V)%*%b); pjoint<-pchisq(wstat,df=length(ints),lower.tail=FALSE)
} else { wstat<-NA; pjoint<-NA }
write.csv(ri, file.path(OUT_DIR,"tab_rev_c14_c17_interaction.csv"), row.names=FALSE)
write.csv(data.frame(wald=wstat, df=length(ints), p=pjoint), file.path(OUT_DIR,"tab_rev_c14_c17_joint.csv"), row.names=FALSE)
print(ri); cat("联合交互 P =", signif(pjoint,4), "\n")

cat("\n全部完成。输出在", OUT_DIR, "\n")
