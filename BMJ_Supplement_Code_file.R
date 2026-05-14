##################################################################################################################################
# BMJ Statistical code Appendix
# Study: Ten-year clinical and health economic impact of NHS Health Check attendance: a linked whole population cohort study
# Software: R version 4.4.1
################################################################################################################################

# 0. Packages

library(dplyr)
library(MatchIt)
library(gtsummary)
library(ggplot2)
library(readr)
library(stringr)
library(crayon)
library(cobalt)
library(broom)
library(tableone)
library(survival)
library(survminer)
library(emmeans)
library(purrr)
library(riskRegression)
library(survRM2)
library(readr)
library(knitr)

# 1. Dataframe imports


# dataframe contains patients demographics, covariates, outcomes
nova_survival_df <- read_csv("/mnt/workspaceblobstore/NOVA/nova_survival_df.csv", 
                             col_types = cols(IMD_2019_DECILE = col_character()))


# Time varying data frame to fit TV COX PH model mace
nova_mace_tv_cox <- read_csv("/mnt/workspaceblobstore/NOVA/mace/nova_mace_tv_cox.csv", 
                             col_types = cols(IMD_2019_DECILE = col_character()))


# Time varying data frame to fit TV COX PH model mortality
nova_survival_tv_mortality <- read_csv("/mnt/workspaceblobstore/NOVA/nova_iptw_tv_df_mortality.csv", 
                                       col_types = cols(IMD_2019_DECILE = col_character()))


# Healthcare utilisation and cost dataframe informs health economics, ICER, QALYs
nova_hcu <- read_csv("/mnt/workspaceblobstore/NOVA/nova_hcu_regression_df_2026-02-03-1021.csv", 
                     col_types = cols(IMD_2019_DECILE = col_character()))

# Healthcheck component outcomes dataframe
nova_outcomes <- read_csv("/mnt/workspaceblobstore/NOVA/nova_outcome_values.csv", 
                          col_types = cols(IMD_2019_DECILE = col_character()))

# 2. Summary tables


nova_pat_sum <- nova_survival_df %>%
  dplyr::select(COHORT,WD_AGE, WD_ETHNIC_CATEGORY, GENDER_DESCRIPTION,SMOKING_STATUS, IMD_2019_DECILE,WD_HEALTH_BOROUGH_NAME
                , COHORTDEFINITION,MACEEVENTFLAG,DEATHEVENTFLAG,DIABETESDIAG,HYPERTENSIONDIAG)


tbl1 <- tbl_summary(nova_pat_sum,
                           by=COHORT,
                           statistic = list(
                             all_continuous()~"{mean}({sd}) {median}",
                             all_categorical()~"{n} ({p}%)"),
                           percent = "column",
                           missing = "ifany",
)%>%add_p()%>%add_ci()%>%
  as_gt()%>% 
  gt::tab_header(title= "NOVA patient cohort")


nova_out <- nova_outcomes %>%
  dplyr::select(BMI_CATEGORY, HDL_CATEGORY, CHOLESTEROL_CATEGORY,BP_CATEGORY,QRISK_10_ABOVE,QRISK_20_ABOVE,HBA1C_CATEGORY ,PHYSUCAL_ACTIVITY_CAT,
                BMIVAL,SYSVAL,DIASVAL,CHOLVAL,HDLVAL,HBA1CVAL,ALCCVAL,QRISKVAL,COHORT)


tbl2 <- tbl_summary(nova_out,
                   by=COHORT,
                   statistic = list(
                     all_continuous()~"{mean}({sd}) {median}",
                     all_categorical()~"{n} ({p}%)"),
                   percent = "column",
                   missing = "ifany",
                   missing_text = "% with event",
                   missing_stat = "{p_nonmiss}%"
)%>%add_p()%>%add_ci()%>%
  as_gt()%>% 
  gt::tab_header(title= "NOVA patient cohort - outcome values")


tbl1
tbl2

#3. Define exposure

nova_survival_df <- nova_survival_df %>%
  mutate(TREAT = case_when(
    COHORT == "Attendees" ~ 1,
    TRUE ~ 0
  )) 


#4. Check for covariate balance pre adjustments

covariates <- c("WD_AGE","WD_ETHNIC_CATEGORY","GENDER_DESCRIPTION","SMOKING_STATUS","IMD_2019_DECILE","COHORTDEFINITION","WD_HEALTH_BOROUGH_NAME")
factorVars <- c("WD_ETHNIC_CATEGORY","GENDER_DESCRIPTION","SMOKING_STATUS","IMD_2019_DECILE","COHORTDEFINITION","WD_HEALTH_BOROUGH_NAME")

tab.before <- CreateTableOne(
  vars = covariates,
  strata = "TREAT",
  data = nova_survival_df, 
  factorVars = factorVars
)

smd <- ExtractSmd(tab.before)

love.plot(
  TREAT ~ WD_AGE + WD_ETHNIC_CATEGORY + GENDER_DESCRIPTION+SMOKING_STATUS + IMD_2019_DECILE + COHORTDEFINITION+WD_HEALTH_BOROUGH_NAME,
  data= nova_survival_df,
  stats = "mean.diffs",
  abs = TRUE,
  binary = "std",
  stars="raw",
  thresholds = c(m=0.1),
  title = "Unadjusted Love Plot (Baseline Only)"
)

#5. IPTW ATE WEIGHTING 


ps_model <- glm(
  TREAT ~ WD_AGE + WD_ETHNIC_CATEGORY + GENDER_DESCRIPTION + IMD_2019_DECILE + COHORTDEFINITION+WD_HEALTH_BOROUGH_NAME,
  data = nova_survival_df,
  family = binomial()
  
)

nova_survival_df$ps <- predict(ps_model, type = "response")
summary(nova_survival_df$ps)


p_treated <- mean(nova_survival_df$TREAT)
nova_survival_df$stab_ate <- with(
  nova_survival_df, 
  ifelse(TREAT==1,
         p_treated/ps,
         (1-p_treated)/(1-ps))
)

#6. Check covariate balance after ITPW weighting

love.plot(
  TREAT ~ WD_AGE + WD_ETHNIC_CATEGORY + GENDER_DESCRIPTION + IMD_2019_DECILE + COHORTDEFINITION+WD_HEALTH_BOROUGH_NAME,
  data = nova_survival_df, 
  weights = nova_survival_df$stab_ate, 
  threshold = 0.1, 
  title = "NOVA - IPTW Covariate balance applying stabilised ATE weights"
)



ggplot(nova_survival_df, aes(x=stab_ate, fill=COHORT))+
  geom_histogram(position = "identity", alpha = 0.3,binwidth = 1, color="black")+
  scale_fill_manual(values = c("skyblue","orange"))+
  xlim(0,10)+
  scale_y_continuous(labels = scales::comma)+
  labs(
    title = "Overlapping histograms of ATE by cohort", 
    x = "ATE",   
    y="Count"
  )+
  theme_minimal()


ggplot(nova_survival_df, aes(x=ps, fill = factor(TREAT)))+
  geom_density(alpha=0.4)+
  labs(title = "Propensity Score Overlap",
       x="Propensity Score",
       fill="Treatment")


ggplot(nova_survival_df, aes(x=ps, weight=stab_ate ,fill = factor(TREAT)))+
  geom_density(alpha=0.4)+
  labs(title = "Weighted Propensity Score Distributions",
       x="Propensity Score",
       fill="Treatment")



#7. TIME VARYING COX PH RATIO 

nova_survival_tv_mace <- merge(nova_survival_tv_mace,
                               nova_survival_df[,c("PATIENT_KEY","stab_ate")],
                               by="PATIENT_KEY",
                               all.x=TRUE)


nova_survival_tv_mortality <- merge(nova_survival_tv_mortality,
                                    nova_survival_df[,c("PATIENT_KEY","stab_ate")],
                                    by="PATIENT_KEY",
                                    all.x=TRUE)



nova_survival_tv_mace <- nova_survival_tv_mace %>%
  filter(!is.na(stab_ate))

nova_survival_tv_mortality <- nova_survival_tv_mortality %>%
  filter(!is.na(stab_ate))


nova_survival_tv_mace$start_time <- as.numeric(nova_survival_tv_mace$START_DATE)
nova_survival_tv_mace$end_time <- as.numeric(nova_survival_tv_mace$END_DATE)


nova_survival_tv_mace <- subset(
  nova_survival_tv_mace,
  !is.na(start_time) &
    !is.na(end_time) &
    end_time > start_time
)



nova_survival_tv_mortality$start_time <- as.numeric(nova_survival_tv_mortality$START_DATE)
nova_survival_tv_mortality$end_time <- as.numeric(nova_survival_tv_mortality$END_DATE)


nova_survival_tv_mortality <- subset(
  nova_survival_tv_mortality,
  !is.na(start_time) &
    !is.na(end_time) &
    end_time > start_time
)



nova_survival_tv_mace <- nova_survival_tv_mace %>%
  group_by(PATIENT_KEY) %>%
  mutate(
    index_date = min(START_DATE, na.rm=TRUE),
    start_time = as.numeric(difftime(START_DATE, index_date, units = "days"))/365.25,
    end_time = as.numeric(difftime(END_DATE, index_date, units = "days"))/365.25
    
  ) %>%
  ungroup()


nova_survival_tv_mortality <- nova_survival_tv_mortality %>%
  group_by(PATIENT_KEY) %>%
  mutate(
    index_date = min(START_DATE, na.rm=TRUE),
    start_time = as.numeric(difftime(START_DATE, index_date, units = "days"))/365.25,
    end_time = as.numeric(difftime(END_DATE, index_date, units = "days"))/365.25
    
  ) %>%
  ungroup()


colnames(nova_survival_tv_mace)
colnames(nova_survival_tv_mortality)


nova_mace_tv_cox <- coxph(Surv(start_time,end_time,EVENT_FLAG)~TREAT_STATUS, data = nova_survival_tv_mace, weights = stab_ate, x=TRUE)
nova_mortality_tv_cox <- coxph(Surv(start_time,end_time,EVENT_FLAG)~TREAT_STATUS, data = nova_survival_tv_mortality, weights = stab_ate, x=TRUE)


mods <- list(
  IPTW_TV_MACE = nova_mace_tv_cox,
  IPTW_TV_MORTALITY = nova_mortality_tv_cox
  
)

main_exposure <- "TREAT_STATUS"

res <- imap_dfr(mods, ~ tidy(.x, exponentiate = TRUE  ,conf.int = TRUE) %>%
                  filter(term == main_exposure) %>%
                  transmute(
                    model = .y,
                    term,
                    HR = 1/estimate,
                    CI_low =  1/conf.high,
                    CI_high = 1/conf.low,
                    pval = p.value
                  ))

res <- res %>%
  mutate(
    pval_fmt = if_else(
      pval < 0.001,
      "<0.001",
      formatC(pval,format = "f", digits=3)
    )
  )

res


#8. PH Assumption checks

mace_ph_test <- cox.zph(nova_mace_tv_cox)
print(nova_mace_tv_cox)
plot(nova_mace_tv_cox)

mace_ph_test <- cox.zph(nova_mortality_tv_cox)
print(nova_mortality_tv_cox)
plot(nova_mortality_tv_cox)

#9. PRDICTING RISK AND CALCULATING ARR, NNT

# MACE 
bh <- basehaz(nova_mace_tv_cox, centered = FALSE)

range(bh$time)

t0 <- min(bh$time)
t3 <- t0+3
t5 <- t0+5
t10 <- t0+10


H0_3 <- bh$hazard[max(which(bh$time <= t3))]
H0_5 <- bh$hazard[max(which(bh$time <= t5))]
H0_10 <- bh$hazard[max(which(bh$time <= t10))]

beta_treat <- coef(nova_mace_tv_cox)["TREAT_STATUS"]

lp_att <- beta_treat*1
lp_non <- beta_treat*0


S_att_3 <- exp(-H0_3 * exp(lp_att))
S_non_3 <- exp(-H0_3 * exp(lp_non))
S_att_5 <- exp(-H0_5 * exp(lp_att))
S_non_5 <- exp(-H0_5 * exp(lp_non))
S_att_10 <- exp(-H0_10 * exp(lp_att))
S_non_10 <- exp(-H0_10 * exp(lp_non))


risk_att <- c(1-S_att_3, 1-S_att_5, 1-S_att_10)
risk_non <- c(1-S_non_3, 1-S_non_5, 1-S_non_10)

ARR <- risk_non - risk_att
NNT <- 1/ARR


out <- data.frame(
  horizon = c("3y","5y","10y"),
  risk_att = risk_att,
  risk_non = risk_non,
  ARR = ARR,
  NNT = NNT
)
out




# MORTALITY
bh <- basehaz(nova_mortality_tv_cox, centered = FALSE)

range(bh$time)

t0 <- min(bh$time)
t3 <- t0+3
t5 <- t0+5
t10 <- t0+10


H0_3 <- bh$hazard[max(which(bh$time <= t3))]
H0_5 <- bh$hazard[max(which(bh$time <= t5))]
H0_10 <- bh$hazard[max(which(bh$time <= t10))]

beta_treat <- coef(nova_mortality_tv_cox)["TREAT_STATUS"]

lp_att <- beta_treat*1
lp_non <- beta_treat*0


S_att_3 <- exp(-H0_3 * exp(lp_att))
S_non_3 <- exp(-H0_3 * exp(lp_non))
S_att_5 <- exp(-H0_5 * exp(lp_att))
S_non_5 <- exp(-H0_5 * exp(lp_non))
S_att_10 <- exp(-H0_10 * exp(lp_att))
S_non_10 <- exp(-H0_10 * exp(lp_non))


risk_att <- c(1-S_att_3, 1-S_att_5, 1-S_att_10)
risk_non <- c(1-S_non_3, 1-S_non_5, 1-S_non_10)

ARR <- risk_non - risk_att
NNT <- 1/ARR


out <- data.frame(
  horizon = c("3y","5y","10y"),
  risk_att = risk_att,
  risk_non = risk_non,
  ARR = ARR,
  NNT = NNT
)
out


#10. RMST 


nova_rmst <- nova_rmst %>%
  mutate(TREAT = case_when(
    COHORT == "Attendees" ~ 1,
    TRUE ~ 0
  )) 

#MACE
with(nova_rmst, tapply(TIMETOMACEEVENT, TREAT, max, na.rm=TRUE))

tau <- 9.9

res <- survRM2::rmst2(
  time = nova_rmst$TIMETOMACEEVENT,
  status = nova_rmst$MACEEVENTFLAG,
  arm = nova_rmst$TREAT,
  tau = tau
  #weight = stab_ate_sub
)

res

#MORTALITY
res <- survRM2::rmst2(
  time = nova_rmst$TIMETOMORTALITY,
  status = nova_rmst$MORTALITYEVENTFLAG,
  arm = nova_rmst$TREAT,
  tau = tau
  #weight = stab_ate_sub
)

res


#11. Healthcare utilisation crude rats


nova_hcu_df2 <- nova_hcu %>%
  dplyr::select(COHORT,AEATTENDANCES, NELADMISSIONS, ELADMISSIONS, OPAPPOINTMENTS, AECOST, NELCOST, ELCOST, OPCOST,GPAPPOINTMENTS, GPCOST ,PY)


AE_RR_df <- nova_hcu_df2 %>%
  dplyr::select(COHORT, AEATTENDANCES, PY, AECOST)


AE_PY <- AE_RR_df %>%
  group_by(COHORT) %>%
  summarise(
    persons = n(),
    total_ae_attendances = sum(AEATTENDANCES, na.rm = TRUE),
    total_ae_cost = sum(AECOST, na.rm = TRUE),
    total_py = sum(PY, na.rm = TRUE), 
    rate_per_py = total_ae_attendances/total_py,
    cost_per_py = total_ae_cost/total_py,
    
    total_py_poscost = sum(PY[AECOST >0], na.rm = TRUE),
    persons_poscost = sum(AECOST > 0, na.rm = TRUE),
    
    cost_per_py_poscost = total_ae_cost/total_py_poscost
  )



rd <- AE_PY %>%
  dplyr::select(COHORT, total_ae_attendances, total_ae_cost, rate_per_py, cost_per_py) %>%
  tidyr::pivot_wider(
    names_from = COHORT,
    values_from = c(total_ae_attendances, total_ae_cost, rate_per_py, cost_per_py)
  ) %>%
  mutate(
    rr = rate_per_py_NonAttendees / rate_per_py_Attendees,
    se_log_rr = sqrt(
      1 / total_ae_attendances_Attendees+
        1 / total_ae_attendances_NonAttendees
    ),
    lcl = exp(log(rr) - 1.96 * se_log_rr),
    ucl = exp(log(rr) + 1.96 * se_log_rr)
  ) %>%
  dplyr::select(rr,lcl,ucl)


kable(
  AE_PY,
  format = "pipe",
  align = "lrrrrrrrr"
)


kable(
  rd,
  format = "pipe",
  align = "lrrrrrrrr"
)

AE_PY



nova_hcu_df2 <- nova_hcu %>%
  dplyr::select(COHORT,AEATTENDANCES, NELADMISSIONS, ELADMISSIONS, OPAPPOINTMENTS, AECOST, NELCOST, ELCOST, OPCOST, PY)


AE_RR_df <- nova_hcu_df2 %>%
  dplyr::select(COHORT, NELADMISSIONS, PY, NELCOST)


AE_PY <- AE_RR_df %>%
  group_by(COHORT) %>%
  summarise(
    persons = n(),
    total_nel_admissions = sum(NELADMISSIONS, na.rm = TRUE),
    total_nel_cost = sum(NELCOST, na.rm = TRUE),
    total_py = sum(PY, na.rm = TRUE), 
    rate_per_py = total_nel_admissions/total_py,
    cost_per_py = total_nel_cost/total_py,
    total_py_poscost = sum(PY[NELCOST >0], na.rm = TRUE),
    persons_poscost = sum(NELCOST > 0, na.rm = TRUE),
    
    cost_per_py_poscost = total_nel_cost/total_py_poscost
  )


rd <- AE_PY %>%
  dplyr::select(COHORT, total_nel_admissions, total_nel_cost, rate_per_py, cost_per_py) %>%
  tidyr::pivot_wider(
    names_from = COHORT,
    values_from = c(total_nel_admissions, total_nel_cost, rate_per_py, cost_per_py)
  ) %>%
  mutate(
    rr = rate_per_py_NonAttendees / rate_per_py_Attendees,
    se_log_rr = sqrt(
      1 / total_nel_admissions_Attendees+
        1 / total_nel_admissions_NonAttendees
    ),
    lcl = exp(log(rr) - 1.96 * se_log_rr),
    ucl = exp(log(rr) + 1.96 * se_log_rr)
  ) %>%
  dplyr::select(rr,lcl,ucl)

kable(
  AE_PY,
  format = "pipe",
  align = "lrrrrrrrr"
)


kable(
  rd,
  format = "pipe",
  align = "lrrrrrrrr"
)

AE_PY





nova_hcu_df2 <- nova_hcu %>%
  dplyr::select(COHORT,AEATTENDANCES, NELADMISSIONS, ELADMISSIONS, OPAPPOINTMENTS, AECOST, NELCOST, ELCOST, OPCOST, PY)


AE_RR_df <- nova_hcu_df2 %>%
  dplyr::select(COHORT, ELADMISSIONS, PY, ELCOST)


AE_PY <- AE_RR_df %>%
  group_by(COHORT) %>%
  summarise(
    persons = n(),
    total_el_admissions = sum(ELADMISSIONS, na.rm = TRUE),
    total_el_cost = sum(ELCOST, na.rm = TRUE),
    total_py = sum(PY, na.rm = TRUE), 
    rate_per_py = total_el_admissions/total_py,
    cost_per_py = total_el_cost/total_py,
    total_py_poscost = sum(PY[ELCOST >0], na.rm = TRUE),
    persons_poscost = sum(ELCOST > 0, na.rm = TRUE),
    
    cost_per_py_poscost = total_el_cost/total_py_poscost
  )


rd <- AE_PY %>%
  dplyr::select(COHORT, total_el_admissions, total_el_cost, rate_per_py, cost_per_py) %>%
  tidyr::pivot_wider(
    names_from = COHORT,
    values_from = c(total_el_admissions, total_el_cost, rate_per_py, cost_per_py)
  ) %>%
  mutate(
    rr = rate_per_py_NonAttendees / rate_per_py_Attendees,
    se_log_rr = sqrt(
      1 / total_el_admissions_Attendees+
        1 / total_el_admissions_NonAttendees
    ),
    lcl = exp(log(rr) - 1.96 * se_log_rr),
    ucl = exp(log(rr) + 1.96 * se_log_rr)
  ) %>%
  dplyr::select(rr,lcl,ucl)

kable(
  AE_PY,
  format = "pipe",
  align = "lrrrrrrrr"
)


kable(
  rd,
  format = "pipe",
  align = "lrrrrrrrr"
)

AE_PY






nova_hcu_df2 <- nova_hcu %>%
  dplyr::select(COHORT,AEATTENDANCES, NELADMISSIONS, ELADMISSIONS, OPAPPOINTMENTS, AECOST, NELCOST, ELCOST, OPCOST, PY)


AE_RR_df <- nova_hcu_df2 %>%
  dplyr::select(COHORT, OPAPPOINTMENTS, PY, OPCOST)


AE_PY <- AE_RR_df %>%
  group_by(COHORT) %>%
  summarise(
    persons = n(),
    total_op_appointments = sum(OPAPPOINTMENTS, na.rm = TRUE),
    total_op_cost = sum(OPCOST, na.rm = TRUE),
    total_py = sum(PY, na.rm = TRUE), 
    rate_per_py = total_op_appointments/total_py,
    cost_per_py = total_op_cost/total_py,
    total_py_poscost = sum(PY[OPCOST >0], na.rm = TRUE),
    persons_poscost = sum(OPCOST > 0, na.rm = TRUE),
    
    cost_per_py_poscost = total_op_cost/total_py_poscost
  )


rd <- AE_PY %>%
  dplyr::select(COHORT, total_op_appointments, total_op_cost, rate_per_py, cost_per_py) %>%
  tidyr::pivot_wider(
    names_from = COHORT,
    values_from = c(total_op_appointments, total_op_cost, rate_per_py, cost_per_py)
  ) %>%
  mutate(
    rr = rate_per_py_NonAttendees / rate_per_py_Attendees,
    se_log_rr = sqrt(
      1 / total_op_appointments_Attendees+
        1 / total_op_appointments_NonAttendees
    ),
    lcl = exp(log(rr) - 1.96 * se_log_rr),
    ucl = exp(log(rr) + 1.96 * se_log_rr)
  ) %>%
  dplyr::select(rr,lcl,ucl)

kable(
  AE_PY,
  format = "pipe",
  align = "lrrrrrrrr"
)


kable(
  rd,
  format = "pipe",
  align = "lrrrrrrrr"
)


AE_PY





nova_hcu_df2 <- nova_hcu %>%
  dplyr::select(COHORT,AEATTENDANCES, NELADMISSIONS, ELADMISSIONS, OPAPPOINTMENTS, AECOST, NELCOST, ELCOST, OPCOST, PY, MACEADMISSIONS, MACECOST)


AE_RR_df <- nova_hcu_df2 %>%
  dplyr::select(COHORT, MACEADMISSIONS, PY, MACECOST)


AE_PY <- AE_RR_df %>%
  group_by(COHORT) %>%
  summarise(
    persons = n(),
    total_MACE_Admissions = sum(MACEADMISSIONS, na.rm = TRUE),
    total_MACE_cost = sum(MACECOST, na.rm = TRUE),
    total_py = sum(PY, na.rm = TRUE), 
    rate_per_py = total_MACE_Admissions/total_py,
    cost_per_py = total_MACE_cost/total_py,
    total_py_poscost = sum(PY[MACECOST >0], na.rm = TRUE),
    persons_poscost = sum(MACECOST > 0, na.rm = TRUE),
    
    cost_per_py_poscost = total_MACE_cost/total_py_poscost
  )


rd <- AE_PY %>%
  dplyr::select(COHORT, total_MACE_Admissions, total_MACE_cost, rate_per_py, cost_per_py) %>%
  tidyr::pivot_wider(
    names_from = COHORT,
    values_from = c(total_MACE_Admissions, total_MACE_cost, rate_per_py, cost_per_py)
  ) %>%
  mutate(
    rr = rate_per_py_NonAttendees / rate_per_py_Attendees,
    se_log_rr = sqrt(
      1 / total_MACE_Admissions_Attendees+
        1 / total_MACE_cost_NonAttendees
    ),
    lcl = exp(log(rr) - 1.96 * se_log_rr),
    ucl = exp(log(rr) + 1.96 * se_log_rr)
  ) %>%
  dplyr::select(rr,lcl,ucl)

kable(
  AE_PY,
  format = "pipe",
  align = "lrrrrrrrr"
)


kable(
  rd,
  format = "pipe",
  align = "lrrrrrrrr"
)


AE_PY


#12 Negative binomial health utilisation models

library(MASS)

nova_hcu <- nova_hcu %>%
  mutate(TREAT = case_when(
    COHORT == "Attendees" ~ 1,
    TRUE ~ 0
  )) 

nova_ae_nb <- glm.nb(AEATTENDANCES ~ COHORT + offset(log(PY2)),weights = stab_ate, data = analysis_df)
nova_nel_nb <- glm.nb(NELADMISSIONS ~ COHORT + offset(log(PY2)),weights = stab_ate, data = analysis_df)
nova_el_nb <- glm.nb(ELADMISSIONS ~ COHORT + offset(log(PY2)),weights = stab_ate, data = analysis_df)
nova_op_nb <- glm.nb(OPAPPOINTMENTS ~ COHORT + offset(log(PY2)),weights = stab_ate, data = analysis_df)
nova_mace_nb <- glm.nb(MACEADMISSIONS ~ COHORT + offset(log(PY2)),weights = stab_ate, data = analysis_df)
nova_gp_nb <- glm.nb(GPAPPOINTMENTS ~ COHORT + offset(log(PY2)),weights = stab_ate, data = analysis_df)



nova_asthma_nb <- glm.nb(ASTHMAADMISSIONS ~ COHORT + offset(log(PY2)),weights = stab_ate, data = analysis_df)
nova_mh_nb <- glm.nb(MHADMISSIONS ~ COHORT + offset(log(PY2)),weights = stab_ate, data = analysis_df)
nova_asthma_nb_unadj <- glm.nb(ASTHMAADMISSIONS ~ COHORT + offset(log(PY2)), data = analysis_df)
nova_mh_nb_unadj <- glm.nb(MHADMISSIONS ~ COHORT+ offset(log(PY2)), data = analysis_df)


extract_irr <- function(model, label, term = "COHORTNonAttendees", vcov_type = "HC0") {
  V <- sandwich::vcovHC(model, type = vcov_type)
  ct <- lmtest::coeftest(model, vcov. = V)
  
  est <- ct[term,"Estimate"]
  se <- ct[term,"Std. Error"]
  p <- ct[term, "Pr(>|z|)"]
  
  tibble(
    outcome = label,
    IRR = exp(est),
    LCL = exp(est - 1.96*se),
    UCL = exp(est+1.96*se),
    p_value = format.pval(p, digits = 3, eps = 1e-6)
  )
}

summary_tbl <- bind_rows(
  extract_irr(nova_ae_nb, "AE Attendances NonAttendees vs Attendees nb"),
  extract_irr(nova_nel_nb, "NEL Admissions NonAttendees vs Attendees nb"),
  extract_irr(nova_el_nb, "EL Admissions NonAttendees vs Attendees nb"),
  extract_irr(nova_op_nb, "OP Appointments NonAttendees vs Attendees nb"),
  extract_irr(nova_mace_nb, "MACE Admissions NonAttendees vs Attendees nb"),
  extract_irr(nova_gp_nb, "GP Appointments NonAttendees vs Attendees nb"),
  extract_irr(nova_asthma_nb,"Asthma Admissions NonAttendees vs Attendees nb"),
  extract_irr(nova_asthma_nb_unadj,"Asthma Admissions (Unadjusted) NonAttendees vs Attendees nb"),
  extract_irr(nova_mh_nb, "MH Admissions NonAttendees vs Attendees nb"),
  extract_irr(nova_mh_nb_unadj, "MH Admissions (Unadjusted) NonAttendees vs Attendees nb")
  
) %>%
  mutate(
    IRR = round(IRR,3),
    LCL = round(LCL,3),
    UCL = round(UCL,3),
    CI = paste0(LCL, "-", UCL)
  ) %>%
  dplyr::select(outcome, IRR, CI, p_value)

kable(
  summary_tbl,
  format = "pipe",
  align = "lrrrrrrrr"
)

#13 health care utilisation cost two part model

#### Cost analysis 
##### Part 1: Binomial Logistic Regression to calculate odds ration for cost > 0
##### AE Cost fitting the model

analysis_df$cost_ae <- as.integer(analysis_df$AECOST > 0)
analysis_df$cost_nel <- as.integer(analysis_df$NELCOST > 0)
analysis_df$cost_el <- as.integer(analysis_df$ELCOST > 0)
analysis_df$cost_op <- as.integer(analysis_df$OPCOST > 0)
analysis_df$cost_mace <- as.integer(analysis_df$MACECOST > 0)
analysis_df$cost_gp <- as.integer(analysis_df$GPCOST > 0)

part1_ae <- glm(cost_ae~COHORT, family = quasibinomial(link = "logit"), weights = stab_ate,data = analysis_df)
part1_nel <- glm(cost_nel~COHORT, family = quasibinomial(link = "logit"), weights = stab_ate,data = analysis_df)
part1_el <- glm(cost_el~COHORT, family = quasibinomial(link = "logit"), weights = stab_ate,data = analysis_df)
part1_op <- glm(cost_op~COHORT, family = quasibinomial(link = "logit"), weights = stab_ate,data = analysis_df)
part1_mace <- glm(cost_mace~COHORT, family = quasibinomial(link = "logit"), weights = stab_ate,data = analysis_df)
part1_gp <- glm(cost_gp~COHORT, family = quasibinomial(link = "logit"), weights = stab_ate,data = analysis_df)


extract_or <- function(model, label, term = "COHORTNonAttendees", vcov_type = "HC0") {
  V <- sandwich::vcovHC(model, type = vcov_type)
  ct <- lmtest::coeftest(model, vcov. = V)
  
  est <- ct[term,"Estimate"]
  se <- ct[term,"Std. Error"]
  p <- ct[term, "Pr(>|z|)"]
  
  tibble(
    outcome = label,
    OR = exp(est),
    LCL = exp(est - 1.96*se),
    UCL = exp(est+1.96*se),
    p_value = format.pval(p, digits = 3, eps = 1e-6)
  )
}

summary_tbl <- bind_rows(
  extract_or(part1_ae, "AE Odds ratio of cost (IPTW, quasibinomial) Non Attendees vs Attendees"),
  extract_or(part1_nel, "NEL Odds ratio of cost (IPTW, quasibinomial)  Non Attendees vs Attendees"),
  extract_or(part1_el, "EL Odds ratio of cost (IPTW, quasibinomial)  Non Attendees vs Attendees"),
  extract_or(part1_op, "OP Odds ratio of cost (IPTW, quasibinomial)  Non Attendees vs Attendees"),
  extract_or(part1_mace, "MACE Odds ratio of cost (IPTW, quasibinomial)  Non Attendees vs Attendees"),
  extract_or(part1_gp, "GP Odds ratio of cost (IPTW, quasibinomial)  Non Attendees vs Attendees"),
  
) %>%
  mutate(
    OR = round(OR,3),
    LCL = round(LCL,3),
    UCL = round(UCL,3),
    CI = paste0(LCL, "-", UCL)
  ) %>%
  dplyr::select(outcome, OR, CI, p_value)

kable(
  summary_tbl,
  format = "pipe",
  align = "lrrrrrrrr"
)



##### Part 2: Gamma regression comparing the means for patients with associated costs between groups
##### AE Cost fitting the model

part2_ae <- glm(AECOST ~ COHORT+offset(log(PY)),family = Gamma(link = "log"),weights = stab_ate,data = subset(analysis_df, AECOST > 0))
part2_nel <- glm(NELCOST ~ COHORT+offset(log(PY)),family = Gamma(link = "log"),weights = stab_ate,data = subset(analysis_df, NELCOST > 0))
part2_el <- glm(ELCOST ~ COHORT+offset(log(PY)),family = Gamma(link = "log"),weights = stab_ate,data = subset(analysis_df, ELCOST > 0))
part2_op <- glm(OPCOST ~ COHORT+offset(log(PY)),family = Gamma(link = "log"),weights = stab_ate,data = subset(analysis_df, OPCOST > 0))
part2_mace <- glm(MACECOST ~ COHORT+offset(log(PY)),family = Gamma(link = "log"),weights = stab_ate,data = subset(analysis_df, MACECOST > 0))
part2_gp <- glm(GPCOST ~ COHORT+offset(log(PY)),family = Gamma(link = "log"),weights = stab_ate,data = subset(analysis_df, GPCOST > 0))



extract_or <- function(model, label, term = "COHORTNonAttendees", vcov_type = "HC0") {
  V <- sandwich::vcovHC(model, type = vcov_type)
  ct <- lmtest::coeftest(model, vcov. = V)
  
  est <- ct[term,"Estimate"]
  se <- ct[term,"Std. Error"]
  p <- ct[term, "Pr(>|z|)"]
  
  tibble(
    outcome = label,
    Ratio = exp(est),
    LCL = exp(est - 1.96*se),
    UCL = exp(est+1.96*se),
    p_value = format.pval(p, digits = 3, eps = 1e-6)
  )
}

summary_tbl <- bind_rows(
  extract_or(part2_ae, "AE cost (IPTW, Gamma, log-link) positive costs, Non Attendees vs Attendees"),
  extract_or(part2_nel, "NEL cost (IPTW, Gamma, log-link) positive costs, Non Attendees vs Attendees"),
  extract_or(part2_el, "EL cost (IPTW, Gamma, log-link) positive costs, Non Attendees vs Attendees"),
  extract_or(part2_op, "OP cost (IPTW, Gamma, log-link) positive costs, Non Attendees vs Attendees"),
  extract_or(part2_mace, "MACE cost (IPTW, Gamma, log-link) positive costs, Non Attendees vs Attendees"), 
  extract_or(part2_gp, "GP cost (IPTW, Gamma, log-link) positive costs, Non Attendees vs Attendees")
  
) %>%
  mutate(
    Ratio = round(Ratio,3),
    LCL = round(LCL,3),
    UCL = round(UCL,3),
    CI = paste0(LCL, "-", UCL)
  ) %>%
  dplyr::select(outcome, Ratio, CI, p_value)

kable(
  summary_tbl,
  format = "pipe",
  align = "lrrrrrrrr"
)




## MARGINAL RATE COSTS 



analysis_df <- analysis_df %>%
  mutate(
    routine_cost = ELCOST+OPCOST+GPCOST, 
    emergency_cost = AECOST + NELCOST, 
    
    any_routine = as.integer(routine_cost >0),
    any_emergency = as.integer(emergency_cost >0)
  )







two_part_marginal <- function(data, cost_var, any_var, 
                              group_var = "COHORT", w_var = "stab_ate", 
                              ref="Attendees", comp="NonAttendees"){
  data[[group_var]] <- as.factor(data[[group_var]])
  
  f1 <- as.formula(paste(any_var, "~", group_var))
  m1 <- glm(f1, 
            family = quasibinomial(link = "logit"),
            weights = data[[w_var]],
            data = data)
  
  pos <- dplyr::filter(data, .data[[cost_var]] >0, !is.na(.data[[cost_var]]))
  f2 <- as.formula(paste(cost_var, "~", group_var))
  m2 <- glm(f2, 
            family = Gamma(link="log"),
            weights = pos[[w_var]],
            data = pos)
  
  nd <- data.frame(COHORT = c(ref,comp))
  p_hat <- as.numeric(predict(m1, newdata = nd, type="response"))
  mu_hat <- as.numeric(predict(m2, newdata = nd, type="response"))
  
  e_hat <- p_hat * mu_hat
  names(e_hat) <- c(ref,comp)
  
  delta <- e_hat[comp] - e_hat[ref]
  
  list(
    E = e_hat, 
    delta = delta,
    part1 = m1,
    part2 = m2
  )
  
}

res_routine <- two_part_marginal(
  analysis_df, 
  cost_var = "routine_cost", 
  any_var = "any_routine"
)

res_emergency <- two_part_marginal(
  analysis_df, 
  cost_var = "emergency_cost",
  any_var = "any_emergency"
)

E_routine <- res_routine$E
E_emergency <- res_emergency$E

E_total <- E_routine + E_emergency 
delta_total <- E_total["NonAttendees"] - E_total["Attendees"]

E_routine
E_emergency
E_total
delta_total


py_mean <- analysis_df %>%
  group_by(COHORT) %>%
  summarise(
    py_mean = weighted.mean(PY, stab_ate_sub, na.rm = TRUE), 
    .groups = "drop"
  )


py_mean_vec <- setNames(py_mean$py_mean, py_mean$COHORT)



E_total_py <- E_total/py_mean_vec[names(E_total)]
delta_total_py <- E_total_py["NonAttendees"] - E_total_py["Attendees"]

E_routine_py <- E_routine/py_mean_vec[names(E_routine)]
delta_routine_py <- E_routine_py["NonAttendees"] - E_routine_py["Attendees"]

E_emergency_py <- E_emergency/py_mean_vec[names(E_emergency)]
delta_remergency_py <- E_emergency_py["NonAttendees"] - E_emergency_py["Attendees"]

E_total_py
delta_total_py

E_routine_py
delta_routine_py

E_emergency_py
delta_remergency_py

