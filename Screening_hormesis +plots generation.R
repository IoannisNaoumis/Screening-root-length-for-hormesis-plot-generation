library(tidyverse)
library(readr)
library(ggplot2)
library(readxl)
library(dplyr)
library(car)       
library(rstatix)
library(dunn.test)
library(gridExtra)
library(RColorBrewer)

#SCREENING1
dat1 <- read_excel("SCREENING_Se.xlsx", sheet = 1) |>
  select(-COL) |>
  tidyr::drop_na(LER, HOD, `NA-1`, WS, EST)         


# 2) Make sure factors are factors and exclude COL
dat1 <- dat1 |>
  mutate(
    Treatment = factor(Treatment),
    Replicate = factor(Replicate)
  ) 

dat1_long <- dat1 |>
  tidyr::pivot_longer(
    cols = c(LER, HOD, `NA-1`, WS, EST),
    names_to = "accession",
    values_to = "rootlength"
  )
dat1_long$accession <- factor(dat1_long$accession)

dat1_long <- dat1_long |>
  drop_na(rootlength)          

dat1_long$rootlength <- as.numeric(as.character(dat1_long$rootlength))
dat1_long <- dat1_long |> drop_na(rootlength)

#Statistical analysis
m1 <- lm(rootlength ~ Treatment * accession, data = dat1_long)
shapiro.test(residuals(m1))
plot(m1, which = 2)  # QQ plot

leveneTest(rootlength ~ Treatment * accession, data = dat1_long)
fligner.test(rootlength ~ Treatment, data = dat1_long)
plot(m1, which = 1)  # residuals vs fitted

#KRUSKALL TEST/ DUNN TEST
kruskal.test(rootlength ~ Treatment, data = dat1_long)
# Then Dunn post-hoc if significant

dunn.test(dat1_long$rootlength, dat1_long$Treatment, method="holm")
dunn.test(dat1_long$rootlength, dat1_long$Treatment, method="holm", table=TRUE)

# Mean ranks by treatment 
dat1_long %>%
  group_by(Treatment) %>%
  summarise(mean_rootlength = round(mean(rootlength, na.rm=TRUE), 2)) %>%
  arrange(desc(mean_rootlength))

# For each treatment, test if accessions differ

dat1_long %>%
  group_by(Treatment) %>%
  summarise(p_kruskal = kruskal.test(rootlength ~ accession)$p.value, .groups='drop') 

# p-values for accessions within each treatment
library(dplyr)
pvals <- dat1_long %>%
  group_by(Treatment) %>%
  summarise(p_kruskal = kruskal.test(rootlength ~ accession)$p.value, .groups='drop')

print(pvals)

ggplot(dat1_long, aes(Treatment, rootlength, color=accession)) + 
  geom_boxplot() + 
  theme(axis.text.x = element_text(angle=45, hjust=1))

dev.off(); dev.new()

#hormesis_Selenate

# Selenate only (control + selenate doses)
selenate_data <- dat1_long %>% 
  filter(grepl("Selenate|control", Treatment)) %>%
  mutate(dose = case_when(
    Treatment == "control" ~ 0,
    Treatment == "Selenate 1μM" ~ 1,
    Treatment == "Selenate 5μM" ~ 5,
    Treatment == "Selenate 20μM" ~ 20,
    Treatment == "Selenate 50μM" ~ 50
  ))



# SELENATE only: ordered control,1,5,20,50 μM (all accessions pooled)
selenate_all <- dat1_long %>% 
  filter(Treatment %in% c("control", "Selenate 1μM", "Selenate 5μM", "Selenate 20μM", "Selenate 50μM")) %>%
  mutate(dose_order = factor(Treatment, levels = c("control", "Selenate 1μM", "Selenate 5μM", "Selenate 20μM", "Selenate 50μM")))


ggplot(selenate_all, aes(x = dose_order, y = rootlength)) +  
  geom_boxplot(fill = "steelblue", alpha = 0.7) +
  labs(x = "Selenate concentration", y = "Root length") +
  theme_bw() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


#control and 1μM selenate

control_1uM <- selenate_all %>% 
  filter(dose_order %in% c("control", "Selenate 1μM"))

wilcox.test(rootlength ~ dose_order, data = control_1uM)


#Selenate_accession specific response


selenate_accessions <- dat1_long %>% 
  filter(Treatment %in% c("control", "Selenate 1μM", "Selenate 5μM", "Selenate 20μM", "Selenate 50μM")) %>%
  mutate(dose_order = factor(Treatment, 
                             levels = c("control", "Selenate 1μM", "Selenate 5μM", "Selenate 20μM", "Selenate 50μM"))) %>%
  mutate(accession_order = factor(accession, levels = c("EST", "LER", "HOD", "NA-1", "WS")))

ggplot(selenate_accessions, aes(x = dose_order, y = rootlength, fill = accession_order)) + 
  geom_boxplot(alpha = 0.8, width = 0.7) +
  facet_grid(. ~ accession_order) +
  scale_fill_manual(values = c(
    "EST" = "#E31A1C",
    "LER" = "#FFFF99",
    "HOD" = "#33A02C",
    "NA-1" = "#1F78B4",
    "WS" = "#A6CEE3"
  )) +
  labs(x = "Selenate concentration (μM)", y = "Root length (mm)", 
       title = "Selenate hormesis by accession", fill = "Accession") +
  theme_bw() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text = element_text(size = 12, face = "bold"))

#test for accession specific hormesis
# Selenate hormesis tests 

hormesis_tests <- dat1_long %>%
  filter(Treatment %in% c("control", "Selenate 1μM")) %>%
  group_by(accession) %>%
  summarise(
    w_stat = wilcox.test(rootlength ~ Treatment, data = cur_data())$statistic,
    p_value = wilcox.test(rootlength ~ Treatment, data = cur_data())$p.value,
    mean_control = mean(rootlength[Treatment == "control"], na.rm = TRUE),
    mean_1uM = mean(rootlength[Treatment == "Selenite 1μM"], na.rm = TRUE),
    diff_1uM_vs_ctrl = mean_1uM - mean_control,
    .groups = 'drop'
  ) %>%
  mutate(
    sig = ifelse(p_value < 0.05, "**Significant!**", "Not significant"),
    p_formatted = format.pval(p_value, digits = 3)
  )

print(hormesis_tests)


#hormesis_Selenite

selenite_data <- dat1_long %>% 
  filter(grepl("Selenite|control", Treatment)) %>%
  mutate(dose = case_when(
    Treatment == "control" ~ 0,
    Treatment == "Selenite 1μM" ~ 1,
    Treatment == "Selenite 5μM" ~ 5,
    Treatment == "Selenite 20μM" ~ 20,
    Treatment == "Selenite 50μM" ~ 50
  ))
# SELENITE only: ordered control,1,5,20,50 μM (all accessions pooled)
selenite_all <- dat1_long %>% 
  filter(Treatment %in% c("control", "Selenite 1μM", "Selenite 5μM", "Selenite 20μM", "Selenite 50μM")) %>%
  mutate(dose_order = factor(Treatment, levels = c("control", "Selenite 1μM", "Selenite 5μM", "Selenite 20μM", "Selenite 50μM")))

ggplot(selenite_all, aes(x = dose_order, y = rootlength)) + 
  geom_boxplot(fill = "salmon", alpha = 0.7) +
  labs(x = "Selenite concentration", y = "Root length", 
       title = "General performance across Selenite treatments") +
  theme_bw() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Control and 1μM selenite (all accessions pooled)

control_1uM_selenite <- selenite_all %>% 
  filter(dose_order %in% c("control", "Selenite 1μM"))

wilcox.test(rootlength ~ dose_order, data = control_1uM_selenite)


# Selenite accession specific response

selenite_accessions <- dat1_long %>% 
  filter(Treatment %in% c("control", "Selenite 1μM", "Selenite 5μM", "Selenite 20μM", "Selenite 50μM")) %>%
  mutate(dose_order = factor(Treatment, 
                             levels = c("control", "Selenite 1μM", "Selenite 5μM", "Selenite 20μM", "Selenite 50μM"))) %>%
  mutate(accession_order = factor(accession, levels = c("EST", "LER", "HOD", "NA-1", "WS")))

ggplot(selenite_accessions, aes(x = dose_order, y = rootlength, fill = accession_order)) + 
  geom_boxplot(alpha = 0.8, width = 0.7) +
  facet_grid(. ~ accession_order) +
  scale_fill_manual(values = c(
    "EST" = "#E31A1C",
    "LER" = "#FFFF99",
    "HOD" = "#33A02C",
    "NA-1" = "#1F78B4",
    "WS" = "#A6CEE3"
  )) +
  labs(x = "Selenite concentration (μM)", y = "Root length (mm)", 
       title = "Selenite hormesis by accession", fill = "Accession") +
  theme_bw() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text = element_text(size = 12, face = "bold"))


# Selenite hormesis tests  
hormesis_tests_selenite <- dat1_long %>%
  filter(Treatment %in% c("control", "Selenite 1μM")) %>%
  group_by(accession) %>%
  summarise(
    w_stat = wilcox.test(rootlength ~ Treatment, data = cur_data())$statistic,
    p_value = wilcox.test(rootlength ~ Treatment, data = cur_data())$p.value,
    mean_control = mean(rootlength[Treatment == "control"], na.rm = TRUE),
    mean_1uM = mean(rootlength[Treatment == "Selenite 1μM"], na.rm = TRUE),
    diff_1uM_vs_ctrl = mean_1uM - mean_control,
    .groups = 'drop'
  ) %>%
  mutate(
    sig = ifelse(p_value < 0.05, "**Significant!**", "Not significant"),
    p_formatted = format.pval(p_value, digits = 3)
  )

print(hormesis_tests_selenite)



#Screening2 data

dat2 <- read_excel("SCREENING_Se.xlsx", sheet = 2) |>
  select(-COL) |>
  tidyr::drop_na(LER, HOD, `NA-1`, WS, EST)  

dat2_long <- dat2 %>%
  pivot_longer(
    cols = -c(Treatment, Replicate),
    names_to = "accession",
    values_to = "rootlength"
  )

dat2_long <- dat2 %>%
  pivot_longer(
    cols = -c(Treatment, Replicate),
    names_to = "accession",
    values_to = "rootlength"
  ) %>%
  mutate(rootlength = as.numeric(rootlength)) %>%  
  filter(!is.na(rootlength)) %>%                    
  mutate(rootlength = rootlength / 1000)


#statistical analysis 2

m2 <- lm(rootlength ~ Treatment * accession, data = dat2_long)
shapiro.test(residuals(m1))
plot(m1, which = 2)  # QQ plot

leveneTest(rootlength ~ Treatment * accession, data = dat2_long)
fligner.test(rootlength ~ Treatment, data = dat2_long)
plot(m2, which = 1)  # residuals vs fitted


# KRUSKAL–WALLIS / DUNN TEST
kruskal.test(rootlength ~ Treatment, data = dat2_long)

library(dunn.test)
dunn.test(dat2_long$rootlength, dat2_long$Treatment, method = "holm")
dunn.test(dat2_long$rootlength, dat2_long$Treatment, method = "holm", table = TRUE)

# Mean ranks by treatment
dat2_long %>%
  group_by(Treatment) %>%
  summarise(mean_rootlength = round(mean(rootlength, na.rm = TRUE), 2)) %>%
  arrange(desc(mean_rootlength))

# For each treatment, test if accessions differ
dat2_long %>%
  group_by(Treatment) %>%
  summarise(
    p_kruskal = kruskal.test(rootlength ~ accession)$p.value,
    .groups = "drop"
  )

# Store p-values
pvals <- dat2_long %>%
  group_by(Treatment) %>%
  summarise(
    p_kruskal = kruskal.test(rootlength ~ accession)$p.value,
    .groups = "drop"
  )

print(pvals)

# Test treatment differences by accession (non-parametric interaction-style)

#hormesis Selenate

selenate_all <- dat2_long %>% 
  filter(Treatment %in% c(
    "control",
    "Selenate_1.5μM",
    "Selenate_7.5μM",
    "Selenate_30μM"
  )) %>%
  mutate(
    Treatment = factor(
      Treatment,
      levels = c(
        "control",
        "Selenate_1.5μM",
        "Selenate_7.5μM",
        "Selenate_30μM"
      )
    )
  )

ggplot(selenate_all, aes(x = Treatment, y = rootlength)) +  
  geom_boxplot(fill = "steelblue", alpha = 0.7) +
  labs(x = "Selenate concentration", y = "Root length") +
  theme_bw() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


control_1.5uM <- selenate_all %>%
  filter(Treatment %in% c("control", "Selenate_1.5μM"))
wilcox.test(rootlength ~ Treatment, data = control_1.5uM)


selenate_accessions <- dat2_long %>% 
  filter(Treatment %in% c(
    "control",
    "Selenate_1.5μM",
    "Selenate_7.5μM",
    "Selenate_30μM"
  )) %>%
  mutate(
    dose_order = factor(
      Treatment,
      levels = c(
        "control",
        "Selenate_1.5μM",
        "Selenate_7.5μM",
        "Selenate_30μM"
      )
    ),
    accession_order = factor(
      accession,
      levels = c("EST", "LER", "HOD", "NA-1", "WS")
    )
  )

ggplot(
  selenate_accessions,
  aes(x = dose_order, y = rootlength, fill = accession_order)
) + 
  geom_boxplot(alpha = 0.8, width = 0.7) +
  facet_grid(. ~ accession_order) +
  scale_fill_manual(
    values = c(
      "EST" = "#E31A1C",
      "LER" = "#FFFF99",
      "HOD" = "#33A02C",
      "NA-1" = "#1F78B4",
      "WS" = "#A6CEE3"
    )
  ) +
  labs(
    x = "Selenate concentration (μM)",
    y = "Root length (mm)",
    title = "Selenate hormesis by accession",
    fill = "Accession"
  ) +
  theme_bw() + 
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(size = 12, face = "bold")
  )

# 1.5 μM selenate vs control t-tests FOR EACH ACCESSION (Welch, unequal variance)
hormesis_tests <- dat2_long %>%
  filter(Treatment %in% c("control", "Selenate_1.5μM")) %>%
  group_by(accession) %>%
  summarise(
    t_stat = t.test(rootlength ~ Treatment, data = cur_data(), var.equal = FALSE)$statistic,
    p_value = t.test(rootlength ~ Treatment, data = cur_data(), var.equal = FALSE)$p.value,
    mean_control = mean(rootlength[Treatment == "control"], na.rm = TRUE),
    mean_1p5uM = mean(rootlength[Treatment == "Selenate_1.5μM"], na.rm = TRUE),
    diff_1p5uM_vs_ctrl = mean_1p5uM - mean_control,
    .groups = 'drop'
  ) %>%
  mutate(
    sig = ifelse(p_value < 0.05, "**Hormesis!**", "No hormesis"),
    p_formatted = format.pval(p_value, digits = 3)
  )

print(hormesis_tests)



#Selenite


selenite_all <- dat2_long %>% 
  filter(Treatment %in% c(
    "control",
    "Selenite_1.5μM",
    "Selenite_7.5μM",
    "Selenite_30μM"
  )) %>%
  mutate(
    dose_order = factor(
      Treatment,
      levels = c(
        "control",
        "Selenite_1.5μM",
        "Selenite_7.5μM",
        "Selenite_30μM"
      )
    )
  )

ggplot(selenite_all, aes(x = dose_order, y = rootlength)) + 
  geom_boxplot(fill = "salmon") +
  labs(
    title = "Selenite hormesis – ALL accessions",
    x = "Selenite concentration",
    y = "Root length"
  ) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))



selenite_accessions <- selenite_all %>%
  mutate(
    accession_order = factor(accession, levels = c("EST", "LER", "HOD", "NA-1", "WS"))
  )

ggplot(selenite_accessions, aes(x = dose_order, y = rootlength, fill = accession_order)) + 
  geom_boxplot(alpha = 0.8, width = 0.7) +
  facet_grid(. ~ accession_order) +
  scale_fill_manual(
    values = c(
      "EST" = "#E31A1C",
      "LER" = "#FFFF99",
      "HOD" = "#33A02C",
      "NA-1" = "#1F78B4",
      "WS" = "#A6CEE3"
    )
  ) +
  labs(
    x = "Selenite concentration (μM)",
    y = "Root length (mm)",
    title = "Selenite hormesis by accession",
    fill = "Accession"
  ) +
  theme_bw() + 
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(size = 12, face = "bold")
  )




control_1p5_selenite <- selenite_accessions %>%
  filter(dose_order %in% c("control", "Selenite_1.5μM"))

# Wilcoxon (non-parametric)
wilcox.test(rootlength ~ dose_order, data = control_1p5_selenite)


hormesis_selenite <- selenite_accessions %>%
  filter(dose_order %in% c("control", "Selenite_1.5μM")) %>%
  group_by(accession) %>%
  summarise(
    t_stat = t.test(rootlength ~ dose_order, data = cur_data(), var.equal = FALSE)$statistic,
    p_value = t.test(rootlength ~ dose_order, data = cur_data(), var.equal = FALSE)$p.value,
    mean_control = mean(rootlength[dose_order == "control"], na.rm = TRUE),
    mean_1p5uM = mean(rootlength[dose_order == "Selenite_1.5μM"], na.rm = TRUE),
    diff_1p5uM_vs_ctrl = mean_1p5uM - mean_control,
    .groups = 'drop'
  ) %>%
  mutate(
    sig = ifelse(p_value < 0.05, "**Hormesis!**", "No hormesis"),
    p_formatted = format.pval(p_value, digits = 3)
  )

print(hormesis_selenite)



# Plot visualization (merge plots in one image)
## First dataset: dat1_long 
selenate_all1 <- dat1_long %>%
  filter(Treatment %in% c("control",
                          "Selenate 1μM",
                          "Selenate 5μM",
                          "Selenate 20μM",
                          "Selenate 50μM")) %>%
  mutate(dose_order = factor(Treatment,
                             levels = c("control",
                                        "Selenate 1μM",
                                        "Selenate 5μM",
                                        "Selenate 20μM",
                                        "Selenate 50μM")))

p1 <- ggplot(selenate_all1, aes(x = dose_order, y = rootlength)) +
  geom_boxplot(fill = "steelblue", alpha = 0.7) +
  labs(x = "Selenate concentration", y = "Root length") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


## Second dataset: dat2_long --------------------------------------------
selenate_all2 <- dat2_long %>%
  filter(Treatment %in% c("control",
                          "Selenate_1.5μM",
                          "Selenate_7.5μM",
                          "Selenate_30μM")) %>%
  mutate(Treatment = factor(Treatment,
                            levels = c("control",
                                       "Selenate_1.5μM",
                                       "Selenate_7.5μM",
                                       "Selenate_30μM")))

p2 <- ggplot(selenate_all2, aes(x = Treatment, y = rootlength)) +
  geom_boxplot(fill = "steelblue", alpha = 0.7) +
  labs(x = "Selenate concentration", y = "Root length") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


## Combine both plots in one image --------------------------------------
# Side by side:
combined <- grid.arrange(p1, p2, ncol = 2)

# or, stacked vertically:
# combined <- grid.arrange(p1, p2, nrow = 2)


## Save to file ----------------------------------------------------------
ggsave("selenate_combined.png", combined,
       width = 10, height = 5, dpi = 300)


## First dataset: dat1_long (selenite, 0–50 μM) --------------------------
selenite_all1 <- dat1_long %>% 
  filter(Treatment %in% c("control",
                          "Selenite 1μM",
                          "Selenite 5μM",
                          "Selenite 20μM",
                          "Selenite 50μM")) %>%
  mutate(
    dose_order = factor(
      Treatment,
      levels = c("control",
                 "Selenite 1μM",
                 "Selenite 5μM",
                 "Selenite 20μM",
                 "Selenite 50μM")
    )
  )

p1 <- ggplot(selenite_all1, aes(x = dose_order, y = rootlength)) + 
  geom_boxplot(fill = "salmon", alpha = 0.7) +
  labs(
    x = "Selenite concentration",
    y = "Root length",
    title = "General performance across Selenite treatments"
  ) +
  theme_bw() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


## Second dataset: dat2_long (selenite 0–30 μM) -------------------------
selenite_all2 <- dat2_long %>% 
  filter(Treatment %in% c(
    "control",
    "Selenite_1.5μM",
    "Selenite_7.5μM",
    "Selenite_30μM"
  )) %>%
  mutate(
    dose_order = factor(
      Treatment,
      levels = c(
        "control",
        "Selenite_1.5μM",
        "Selenite_7.5μM",
        "Selenite_30μM"
      )
    )
  )

p2 <- ggplot(selenite_all2, aes(x = dose_order, y = rootlength)) + 
  geom_boxplot(fill = "salmon", alpha = 0.7) +
  labs(
    title = "Selenite hormesis – ALL accessions",
    x = "Selenite concentration",
    y = "Root length"
  ) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


## Combine both plots in one figure --------------------------------------
# Side by side:
combined <- grid.arrange(p1, p2, ncol = 2)



#combined tolerance plots/Screening1

# ---- Filter only 20 and 50 µM ----
selenate_20_50 <- selenate_ti %>%
  filter(Dose %in% c("20 μM", "50 μM")) %>%
  mutate(Type = "Selenate")

selenite_20_50 <- selenite_ti %>%
  filter(Dose %in% c("20 μM", "50 μM")) %>%
  mutate(Type = "Selenite")

# ---- Combine both ----
combined_ti <- bind_rows(selenate_20_50, selenite_20_50)

# ---- Single simplified plot ----
ggplot(combined_ti,
       aes(x = Dose, y = Tolerance_Index, fill = Accession)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "black") +
  facet_wrap(~ Type, ncol = 2) +
  scale_fill_manual(values = c(
    "EST" = "#E31A1C",
    "LER" = "#FFFF99",
    "HOD" = "#33A02C",
    "NA-1" = "#1F78B4",
    "WS"  = "#A6CEE3"
  )) +
  labs(
    y = "Tolerance Index",
    x = "Dose (μM)",
    fill = "Accession"
  ) +
  theme_classic(base_size = 12)


#combined tolerance plots/Screening2


# ---- Keep only 30 μM ----
selenate_30 <- selenate_ti_s2 %>%
  filter(Dose == "30 μM") %>%
  mutate(Type = "Selenate")

selenite_30 <- selenite_ti_s2 %>%
  filter(Dose == "30 μM") %>%
  mutate(Type = "Selenite")

# ---- Combine ----
combined_s2_30 <- bind_rows(selenate_30, selenite_30)

# ---- Single simplified plot ----
ggplot(combined_s2_30,
       aes(x = Dose, y = Tolerance_Index, fill = Accession)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  facet_wrap(~ Type, ncol = 2) +
  scale_fill_manual(values = c(
    "EST" = "#E31A1C",
    "LER" = "#FFFF99",
    "HOD" = "#33A02C",
    "NA-1" = "#1F78B4",
    "WS"  = "#A6CEE3"
  )) +
  labs(
    y = "Tolerance Index",
    x = "30 μM",
    fill = "Accession"
  ) +
  theme_classic(base_size = 12)



