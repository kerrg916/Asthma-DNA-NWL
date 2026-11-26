
'%!in%' <- function(x,y)!('%in%'(x,y))

.libPaths("/home/azureuser/R")
library(tidyverse)
library(glmmTMB)

blk<-read_csv("asthma_opa_dummy.csv")

blk$ethnicity<-relevel(factor(blk$ethnicity), ref="White")
blk$Property<-relevel(factor(blk$Property), ref="Flat/Apartment")
blk$AE_bin<-factor(blk$AE_bin)
blk$agecat2<-factor(ifelse(blk$Age>=16, 1, 0))

#### dataset overview ####

length(unique(blk$PATIENT_KEY))
blk %>%
  filter(DNA=="DNA") %>%
  distinct(PATIENT_KEY) %>% nrow()
blk %>%
  filter(Mode=="Remote") %>%
  distinct(PATIENT_KEY) %>% nrow()

table(blk$DNA)
table(blk$Mode)
table(blk$FirstOrFU)

# Virtual appts by specialty
bb <- blk %>% count(TreatmentFunctionTitle) %>%mutate(perc=100*n/nrow(blk))
bb <- blk %>% count(TreatmentFunctionTitle, Mode) %>%
  pivot_wider(names_from=Mode, values_from=n) %>%
  mutate(vc_perc=Remote/(Remote+F2F)) %>%
  filter((Remote+F2F)>=100)


# counts of appts per characteristic
cols<-colnames(blk %>% select(agecat2, GENDER, ethnicity, IMDQuintile, Property,ltc_cat))
for(a in cols) {
  print(a)
  blk$var<-blk[[a]]
  
  print(blk%>%
          count(var))
}
for(a in cols) {
  print(a)
  blk$var<-blk[[a]]
  
  print(blk%>%
          filter(Mode=="Remote") %>%
          count(var))
}

for(a in cols) {
  print(a)
  blk$var<-blk[[a]]
  
  print(blk%>%
          filter(DNA=="DNA") %>%
          count(var))
}
rm(a, cols)

# remote appts per patient
aa<-blk %>%
  count(PATIENT_KEY, Mode) %>%
  pivot_wider(names_from=Mode, values_from=n)
aa$Remote[is.na(aa$Remote)]<-0
aa$F2F[is.na(aa$F2F)]<-0
aa$vp<-aa$Remote/(aa$Remote+aa$F2F)*100

rm(bb, aa)

#### REMOTE MODEL ####
dta<-blk %>%
  filter(GENDER!="Other", GENDER!="Unknown",
         ethnicity!="Not Stated or Unknown",
         # FirstOrFU=="FUp"
  ) %>%
  select(Mode, DNA, Age, GENDER, ethnicity, Property, ltc_cat,
         IMDQuintile,FirstOrFU,
         PATIENT_KEY, TreatmentFunctionTitle, AE_bin) %>%
  na.omit()
dta$y<-ifelse(dta$Mode=="Remote", 1, 0)

modr<-glmmTMB(y ~ splines::ns(Age, knots=c(12,16,21)) + GENDER + AE_bin+ltc_cat+
                ethnicity+IMDQuintile +Property +
                (1|PATIENT_KEY) + (1|TreatmentFunctionTitle),
              family=binomial(link="logit"),
              data=dta)

outr<-broom.mixed::tidy(modr, conf.int=T) %>%
  mutate(estimate=exp(estimate), conf.low=exp(conf.low),
         conf.high=exp(conf.high),
         sig=ifelse(p.value<=0.05, 1, 0)) %>%
  select(-c(effect, component, statistic)) %>%
  filter(term!="(Intercept)") %>%
  mutate(estimate=round(estimate, 2), lwr=round(conf.low, 2), upr=round(conf.high, 2),
         p.value=round(p.value, 5),
         term=ifelse(grepl("splines", term), "Age", term)) %>%
  select(term, estimate, lwr, upr, p.value)


modr$sdr$pdHess
glmmTMB::diagnose(modr)
AIC(modr)
VarCorr(modr)
performance::check_collinearity(modr)


o<-data.frame(ggeffects::ggeffect(modr, terms=c("Age")))
o %>%
  ggplot(aes(x, predicted*100)) +
  geom_line() +
  geom_ribbon(aes(ymin=conf.low*100, ymax=conf.high*100), alpha=0.1, linewidth=0.05) +
  labs(x="Age (years)", y="Predicted Virtual Appointment %")+
  scale_y_continuous(limits=c(0, NA), breaks=seq(0,100,5)) +
  theme_bw(base_size=16)


re<-ranef(modr)$cond
pre<-re$PATIENT_KEY
tre<-re$TreatmentFunctionTitle

tre %>%
  mutate(specialty=rownames(tre)) %>%
  mutate(specialty=fct_reorder(factor(rownames(tre)), `(Intercept)`)) %>%
  ggplot(aes(`(Intercept)`, specialty)) +
  geom_point()

qqnorm(tre$`(Intercept)`)
qqline(tre$`(Intercept)`)
qqnorm(pre$`(Intercept)`)
qqline(pre$`(Intercept)`)



#### DNA MODEL ####
dta<-blk %>%
  filter(GENDER!="Other", GENDER!="Unknown",
         ethnicity!="Not Stated or Unknown"
         # ,FirstOrFU=="FUp"
  ) %>%
  select(Mode, DNA, Age, GENDER, ethnicity, Property, IMDQuintile, ltc_cat,
         PATIENT_KEY,   TreatmentFunctionTitle, AE_bin) %>%
  na.omit()
dta$y<-factor(ifelse(dta$DNA=="DNA", 1, 0))
modD<-glmmTMB(y ~ Mode+ splines::ns(Age, knots=c(12,16,21))+GENDER+AE_bin+ltc_cat+
                ethnicity+IMDQuintile +Property +
                (1|PATIENT_KEY) + (1|TreatmentFunctionTitle),
              family=binomial(link="logit"),
              data=dta)

sim<-DHARMa::simulateResiduals(modD)
plot(sim)


outD<-broom.mixed::tidy(modD, conf.int=T) %>%
  mutate(estimate=exp(estimate), conf.low=exp(conf.low),
         conf.high=exp(conf.high),
         sig=ifelse(p.value<=0.05, 1, 0)) %>%
  select(-c(effect, component, statistic)) %>%
  filter(term!="(Intercept)") %>%
  mutate(estimate=round(estimate, 2), lwr=round(conf.low, 2), upr=round(conf.high, 2),
         p.value=round(p.value, 5),
         term=ifelse(grepl("splines", term), "Age", term)) %>%
  select(term, estimate, lwr, upr, p.value)

modD$sdr$pdHess
glmmTMB::diagnose(modD)
AIC(modD)
VarCorr(modD)

data.frame(ggeffects::ggeffect(modD, terms=c("Age"))) %>%
  ggplot(aes(x, predicted, group=group)) +
  geom_line() +
  geom_ribbon(aes(ymin=conf.low, ymax=conf.high), alpha=0.3) +
  labs(x="Age (years)", y="Predicted DNA %")+
  theme_bw(base_size=16)

re<-ranef(modD)$cond
qqnorm(re$TreatmentFunctionTitle$`(Intercept)`)
qqline(re$TreatmentFunctionTitle$`(Intercept)`)
qqnorm(re$PATIENT_KEY$`(Intercept)`)
qqline(re$PATIENT_KEY$`(Intercept)`)

rm(modr, modD, o, re, dta)

#### DNA +Remote MODEL ####
dta<-blk %>%
  filter(GENDER!="Other", GENDER!="Unknown",
         ethnicity!="Not Stated or Unknown"
         # ,FirstOrFU=="FUp"
  ) %>%
  select(Mode, DNA, Age, GENDER, ethnicity, Property,
         IMDQuintile, ltc_cat, FirstOrFU,
         PATIENT_KEY, TreatmentFunctionTitle, AE_bin) %>%
  na.omit()

dta$y<-factor(ifelse(dta$DNA=="DNA", 1, 0))

modi<-glmmTMB(y ~ Mode +splines::ns(Age, knots=c(12,16,21)) + GENDER + AE_bin + ltc_cat+
                ethnicity+IMDQuintile +Property +(1|PATIENT_KEY) + (1|TreatmentFunctionTitle),
              family=binomial(link="logit"),
              data=dta)

o<-data.frame(ggeffects::ggeffect(modi, terms=c("Age")))
o %>%
  ggplot(aes(x, predicted*100)) +
  geom_line() +
  geom_ribbon(aes(ymin=conf.low*100, ymax=conf.high*100), alpha=0.1, linewidth=0.05) +
  labs(x="Age (years)", y="Predicted Non-attendance %")+
  scale_y_continuous(limits=c(0, NA), breaks=seq(0,40,2)) +
  theme_bw(base_size=16)

# sim<-DHARMa::simulateResiduals(modi)
# plot(sim)

outi<-broom.mixed::tidy(modi, conf.int=T) %>%
  mutate(estimate=exp(estimate), conf.low=exp(conf.low),
         conf.high=exp(conf.high),
         sig=ifelse(p.value<=0.05, 1, 0)) %>%
  select(-c(effect, component, statistic)) %>%
  filter(term!="(Intercept)") %>%
  mutate(estimate=round(estimate, 2), lwr=round(conf.low, 2), upr=round(conf.high, 2),
         p.value=round(p.value, 5),
         term=ifelse(grepl("splines", term), "Age", term)) %>%
  select(term, estimate, lwr, upr, p.value)


modi$sdr$pdHess # should be T
glmmTMB::diagnose(modi)
AIC(modi)
VarCorr(modi)
performance::check_collinearity(modi)

re<-ranef(modi)$cond
qqnorm(re$TreatmentFunctionTitle$`(Intercept)`)
qqline(re$TreatmentFunctionTitle$`(Intercept)`)
qqnorm(re$PATIENT_KEY$`(Intercept)`)
qqline(re$PATIENT_KEY$`(Intercept)`)

rm(modi, o, dta)

#### DNA +Remote IPTW model #### 
dta<-blk %>%
  filter(GENDER!="Other", GENDER!="Unknown",
         ethnicity!="Not Stated or Unknown"
         # ,FirstOrFU=="FUp"
  ) %>%
  select(Mode, DNA, Age, GENDER, ethnicity, Property, IMDQuintile, ltc_cat,
         PATIENT_KEY,   TreatmentFunctionTitle, AE_bin) %>%
  na.omit()
dta$y<-factor(ifelse(dta$DNA=="DNA", 1, 0))
dta$yr<-factor(ifelse(dta$Mode=="Remote", 1, 0))

bb<-dta %>%count(TreatmentFunctionTitle, Mode) %>%
  pivot_wider(names_from=Mode, values_from=n) %>%
  replace(is.na(.),0) %>%
  mutate(appts=F2F+Remote, vc_perc=Remote/appts,
         sep=ifelse(vc_perc==1 | vc_perc==0, 1, 0)) %>%
  filter(sep==0)

dta<-dta %>%filter(TreatmentFunctionTitle%in% bb$TreatmentFunctionTitle)
dta$TreatmentFunctionTitle<-relevel(factor(dta$TreatmentFunctionTitle), ref="General Medicine")

modr<-glmmTMB(yr ~ splines::ns(Age, knots=c(12,16,21))+GENDER+AE_bin+ltc_cat+
                ethnicity+IMDQuintile +Property  +TreatmentFunctionTitle,
              family=binomial(link="logit"),
              data=dta)

dta$p_remote<-predict(modr, dta, type="response")

p_remote_marginal<-mean(dta$yr==1)
dta$iptw<-ifelse(dta$yr==1,
                 p_remote_marginal/dta$p_remote,
                 (1-p_remote_marginal)/(1-dta$p_remote))
hist(dta$iptw)

print(sum(dta$iptw)^2/sum(dta$iptw^2))
print(sum(dta$iptw)^2/sum(dta$iptw^2))/nrow(dta)

# test/apply truncation
dta$iptw99<-pmin(dta$iptw, quantile(dta$iptw, 0.99, na.rm=T))
print(sum(dta$iptw99, na.rm=T)^2/sum(dta$iptw99^2, na.rm=T))
print(sum(dta$iptw99, na.rm=T)^2/sum(dta$iptw99^2, na.rm=T))/nrow(dta)

# covariate balance
covs<-dta[,c(3:8, 11)]
library(cobalt)
bb<-bal.tab(covs, 
            treat=dta$yr, 
            weight=dta$iptw99,
            method="weighting", un=T, 
            s.d.denom="pooled")
love.plot(bb, threshold=0.1, abs=T) # looks good


dta %>%
  filter(iptw<2) %>%
  ggplot(aes(iptw99, fill=Mode)) +
  geom_density()

modf<-glmmTMB(y ~ Mode +
                (1|PATIENT_KEY) + (1|TreatmentFunctionTitle),
              family=binomial(link="logit"),
              weights = iptw99,
              data=dta)

outr<-broom.mixed::tidy(modr, conf.int=T) %>%
  mutate(estimate=exp(estimate), conf.low=exp(conf.low),
         conf.high=exp(conf.high),
         sig=ifelse(p.value<=0.05, 1, 0)) %>%
  select(-c(effect, component, statistic)) %>%
  filter(term!="(Intercept)")

outf<-broom.mixed::tidy(modf, conf.int=T) %>%
  mutate(estimate=exp(estimate), conf.low=exp(conf.low),
         conf.high=exp(conf.high),
         sig=ifelse(p.value<=0.05, 1, 0)) %>%
  select(-c(effect, component, statistic)) %>%
  filter(term!="(Intercept)")

modf$sdr$pdHess
glmmTMB::diagnose(modf)
AIC(modf)
VarCorr(modf)

rm(modr, modf, dta)

#### DNA +Mode stratified Model #### 
dta<-blk %>%
  filter(GENDER!="Other", GENDER!="Unknown",
         ethnicity!="Not Stated or Unknown") %>%
  select(Mode, DNA, Age, GENDER, ethnicity, Property, IMDQuintile, ltc_cat,
         PATIENT_KEY, TreatmentFunctionTitle, AE_bin) %>%
  na.omit()

dta$y<-factor(ifelse(dta$DNA=="DNA", 1, 0))

df1<-dta %>%filter(Mode=="Remote")
modr<-glmmTMB(y ~ splines::ns(Age, knots=c(12,16,21)) + GENDER + AE_bin + ltc_cat+
                ethnicity+IMDQuintile +Property +(1|PATIENT_KEY) +(1|TreatmentFunctionTitle),
              family=binomial(link="logit"),
              data=df1)
df2<-dta %>%filter(Mode=="F2F")
modf<-glmmTMB(y ~ splines::ns(Age, knots=c(12,16,21)) + GENDER + AE_bin + ltc_cat+
                ethnicity+IMDQuintile +Property +(1|PATIENT_KEY) +(1|TreatmentFunctionTitle),
              family=binomial(link="logit"),
              data=df2)

modr$sdr$pdHess
glmmTMB::diagnose(modr)
AIC(modr)
VarCorr(modr)

modf$sdr$pdHess
glmmTMB::diagnose(modf)
AIC(modf)
VarCorr(modf)

performance::icc(modr) ; performance::icc(modf)
performance::check_collinearity(modr) ; performance::check_collinearity(modf)

outi<-broom.mixed::tidy(modf, conf.int=T) %>%
  mutate(estimate=exp(estimate), conf.low=exp(conf.low),
         conf.high=exp(conf.high),
         sig=ifelse(p.value<=0.05, 1, 0)) %>%
  select(-c(effect, component, statistic)) %>%
  filter(term!="(Intercept)") %>%
  mutate(estimate=round(estimate, 2), lwr=round(conf.low, 2), upr=round(conf.high, 2),
         p.value=round(p.value, 5),
         term=ifelse(grepl("splines", term), "Age", term)) %>%
  select(term, estimate, lwr, upr, p.value)


r<-data.frame(ggeffects::ggeffect(modr, terms=c("Age"))) %>%
  mutate(Mode="Virtual")
f<-data.frame(ggeffects::ggeffect(modf, terms=c("Age"))) %>%
  mutate(Mode="In-person")
r %>% rbind(f) %>%
  ggplot(aes(x, predicted*100, colour=Mode, fill=Mode)) +
  geom_line() +
  geom_ribbon(aes(ymin=conf.low*100, ymax=conf.high*100), alpha=0.3) +
  labs(x="Age (years)", y="Predicted Non-attendance %")+
  scale_y_continuous(limits=c(0, NA), breaks=seq(0,40,5)) +
  theme_bw(base_size=16)



re<-ranef(modr)$cond
qqnorm(re$TreatmentFunctionTitle$`(Intercept)`)
qqline(re$TreatmentFunctionTitle$`(Intercept)`)
qqnorm(re$PATIENT_KEY$`(Intercept)`)
qqline(re$PATIENT_KEY$`(Intercept)`)

