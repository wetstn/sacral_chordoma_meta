# meta analysis for sacral chordoma
library(metafor)
library(mice) 
library(pROC)
library(googlesheets4)
library(dplyr)
library(finalfit)
library(ggplot2)
library(data.table)

raw_sacral_chordoma_df <- read_sheet("https://docs.google.com/spreadsheets/d/1ZD8xMpGwA_4XtFqxgRMUPNDRIaJ3SOQ4IVjVnVoeQIo/edit?usp=sharing", sheet = "raw_sacral_chordoma_df")

df <- raw_sacral_chordoma_df

# cleaning

df <- df %>%
  mutate(
    has_os3 = !is.na(group_1_os_3y) | !is.na(group_3_os_3y),
    has_dfs = !is.na(group_1_dfs) | !is.na(group_3_dfs),
    includable = has_os3 | has_dfs
  )

analysis_df <- df %>% filter(includable)

# print the included studies sheet

# write_sheet(analysis_df, ss = 
#              "https://docs.google.com/spreadsheets/d/1ZD8xMpGwA_4XtFqxgRMUPNDRIaJ3SOQ4IVjVnVoeQIo/edit?usp=sharing", 
#            sheet = "analysis_df")


# compute sample sizes
n_summary <- analysis_df %>%
  summarise(
    total_studies   = n(),
    total_patients  = sum(sacral_patients, na.rm=TRUE),
    total_group1    = sum(group_1, na.rm=TRUE),
    total_group3    = sum(group_3, na.rm=TRUE)
  )

# compute demographics summary
demo_summary <- analysis_df %>%
  summarise(
    mean_age   = mean(age, na.rm=TRUE),
    sd_age     = sd(age, na.rm=TRUE),
    median_age = median(age, na.rm=TRUE),
    n_age      = sum(!is.na(age)),
    
    mean_followup   = mean(follow_up, na.rm=TRUE),
    median_followup = median(follow_up, na.rm=TRUE),
    n_followup      = sum(!is.na(follow_up)),
    
    prop_male   = mean(gender_prop, na.rm=TRUE), # if given as proportion
    n_gender    = sum(!is.na(gender_prop)),
    
    neg_margin_rate = mean(negative_margins, na.rm=TRUE), # if reported as proportion
    tumor_size_mean = mean(tumor_size, na.rm=TRUE),
    tumor_size_median = median(tumor_size, na.rm=TRUE),
    n_size = sum(!is.na(tumor_size))
  )

# table by group for transparency
group_counts <- analysis_df %>%
  select(first_author, create_date, group_1, group_3, sacral_patients, age, gender_prop, follow_up) %>%
  arrange(desc(sacral_patients))

# review outputs
n_summary
demo_summary
group_counts

# weighted averages for 3yOS and DFS
# 3yOS
avg_os <- df_os3 %>%
  summarise(
    n1_total = sum(n1, na.rm=TRUE),
    n3_total = sum(n3, na.rm=TRUE),
    surv1    = sum(e1, na.rm=TRUE) / sum(n1, na.rm=TRUE),
    surv3    = sum(e3, na.rm=TRUE) / sum(n3, na.rm=TRUE)
  )

# DFS
avg_dfs <- df_dfs %>%
  summarise(
    n1_total = sum(n1, na.rm=TRUE),
    n3_total = sum(n3, na.rm=TRUE),
    surv1    = sum(e1, na.rm=TRUE) / sum(n1, na.rm=TRUE),
    surv3    = sum(e3, na.rm=TRUE) / sum(n3, na.rm=TRUE)
  )

avg_os
avg_dfs

# pooled totals 3yOS
E1 <- sum(df_os3$e1, na.rm=TRUE); N1 <- sum(df_os3$n1, na.rm=TRUE)
E3 <- sum(df_os3$e3, na.rm=TRUE); N3 <- sum(df_os3$n3, na.rm=TRUE)

# 2x2 table 3yOS
tab_os <- matrix(c(E1, N1-E1, E3, N3-E3), nrow=2, byrow=TRUE,
                 dimnames=list(Group=c("Surgery","Surg+RT"), Outcome=c("Alive3y","Dead3y")))

prop.test(tab_os[,1], rowSums(tab_os))   # chi-sq test of proportions


# pooled totals DFS
E1 <- sum(df_dfs$e1, na.rm=TRUE); N1 <- sum(df_dfs$n1, na.rm=TRUE)
E3 <- sum(df_dfs$e3, na.rm=TRUE); N3 <- sum(df_dfs$n3, na.rm=TRUE)

# 2x2 table DFS
tab_os <- matrix(c(E1, N1-E1, E3, N3-E3), nrow=2, byrow=TRUE,
                 dimnames=list(Group=c("Surgery","Surg+RT"), Outcome=c("Alive3y","Dead3y")))

prop.test(tab_os[,1], rowSums(tab_os))   # chi-sq test of proportions

# meta regression
# start with 3yOS

# set helper function
events_from_prop <- function(n, p){
  if (is.na(n) | is.na(p)) return(NA_real_)
  pp <- ifelse(p > 1, p/100, p)     # allow % or proportion
  round(pp * n)
}

# pull df for 3-year OS (G3 vs G1) - excluding missingness
df_os3 <- raw_sacral_chordoma_df %>%
  mutate(
    n1 = as.numeric(group_1),
    n3 = as.numeric(group_3),
    e1 = mapply(events_from_prop, n1, as.numeric(group_1_os_3y)),
    e3 = mapply(events_from_prop, n3, as.numeric(group_3_os_3y))
  ) %>%
  filter(!is.na(n1), !is.na(n3), n1 > 0, n3 > 0, !is.na(e1), !is.na(e3))

# apply continuity correction +0.5
df_os3 <- df_os3 %>%
  mutate(
    f1 = n1 - e1,
    f3 = n3 - e3,
    cc = (e1==0 | e3==0 | f1==0 | f3==0)
  ) %>%
  mutate(
    e1 = ifelse(cc, e1 + 0.5, e1),
    e3 = ifelse(cc, e3 + 0.5, e3),
    f1 = ifelse(cc, f1 + 0.5, f1),
    f3 = ifelse(cc, f3 + 0.5, f3),
    n1 = e1 + f1,
    n3 = e3 + f3
  )

# compute study level effect sizes and model (RR of survival, >1 favors surgery+radiation)
esc_os3 <- escalc(measure="RR", ai=e3, bi=f3, ci=e1, di=f1, data=df_os3)
fit_os3 <- rma(yi, vi, data=esc_os3, method="REML")
cbind(RR=exp(fit_os3$b), `CI.L`=exp(fit_os3$ci.lb), `CI.U`=exp(fit_os3$ci.ub))

# DFS (swap for 3yOS manually)
df_dfs <- raw_sacral_chordoma_df %>%
  mutate(
    n1 = as.numeric(group_1),
    n3 = as.numeric(group_3),
    e1 = mapply(events_from_prop, n1, as.numeric(group_1_dfs)),
    e3 = mapply(events_from_prop, n3, as.numeric(group_3_dfs))
  ) %>%
  filter(!is.na(n1), !is.na(n3), n1 > 0, n3 > 0, !is.na(e1), !is.na(e3)) %>%
  mutate(f1 = n1 - e1, f3 = n3 - e3,
         cc = (e1==0 | e3==0 | f1==0 | f3==0),
         e1 = ifelse(cc, e1 + 0.5, e1),
         e3 = ifelse(cc, e3 + 0.5, e3),
         f1 = ifelse(cc, f1 + 0.5, f1),
         f3 = ifelse(cc, f3 + 0.5, f3),
         n1 = e1 + f1, n3 = e3 + f3)

esc_dfs <- escalc(measure="RR", ai=e3, bi=f3, ci=e1, di=f1, data=df_dfs)
fit_dfs <- rma(yi, vi, data=esc_dfs, method="REML")
cbind(RR=exp(fit_dfs$b), `CI.L`=exp(fit_dfs$ci.lb), `CI.U`=exp(fit_dfs$ci.ub))

# forest plots
# 3y OS

df_os3 <- df_os3 %>%
  mutate(year = as.numeric(substr(create_date, 1, 4))) %>%
  arrange(year)

esc_os3 <- escalc(measure="RR", ai=e3, bi=f3, ci=e1, di=f1, data=df_os3)
fit_os3 <- rma(yi, vi, data=esc_os3, method="REML")

slab_os3 <- paste0(df_os3$first_author_et_al, " (", df_os3$year, ")")

pdf("forest_os3_ordered.pdf", width=9, height=7)
par(mar=c(4,9,3.5,2))

forest(
  fit_os3,
  slab    = slab_os3,
  atransf = exp,
  xlab    = "Risk Ratio (3-year OS: Surgery+RT vs Surgery alone)",
  at      = log(c(0.5, 1, 2)),
  refline = log(1),
  cex     = 1.0,
  psize   = 1.0
)

title("Sacral chordoma: 3-year Overall Survival", line=1.5, cex.main=1.0)
dev.off()

# --- DFS at end of study (chronologically ordered) ---
df_dfs <- df_dfs %>%
  mutate(year = as.numeric(substr(create_date, 1, 4))) %>%
  arrange(year)

esc_dfs <- escalc(measure="RR", ai=e3, bi=f3, ci=e1, di=f1, data=df_dfs)
fit_dfs <- rma(yi, vi, data=esc_dfs, method="REML")

slab_dfs <- paste0(df_dfs$first_author_et_al, " (", df_dfs$year, ")")

pdf("forest_dfs_ordered.pdf", width=9, height=7)
par(mar=c(4,9,3.5,2))

forest(
  fit_dfs,
  slab    = slab_dfs,
  atransf = exp,
  xlab    = "Risk Ratio (DFS: Surgery+RT vs Surgery alone)",
  at      = log(c(0.5, 1, 2)),
  refline = log(1),
  cex     = 1.0,
  psize   = 1.0
)

title("Sacral chordoma: Disease-Free Survival (end of study)", line=1.5, cex.main=1.0)
dev.off()