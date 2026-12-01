
##Input_files:

otu_table <- read.csv("C:\\Users\\hibaorsud\\Desktop\\SILVA-PR2-R-NR\\Input\\otu-table.csv", row.names = 1)
otu_table <- otu_table(otu_table, taxa_are_rows = TRUE)

tax_table <- read.csv("C:\\Users\\hibaorsud\\Desktop\\SILVA-PR2-R-NR\\Input\\taxa-table.csv", row.names = 1)

tax_table <- as.matrix(tax_table)

sample_data <- read.csv("C:\\Users\\hibaorsud\\Desktop\\SILVA-PR2-R-NR\\Input\\meta_data_confd_alpha_Beta.csv", row.names = 1)

sample_data <- sample_data(sample_data)


# Step 2: Convert the data frame to a matrix
tax_matrix <- as.matrix(tax_table)

# Step 3: Create a tax_table object
tax_table <- tax_table(tax_matrix)

# Check the tax_table
print(tax_table)


# Convert OTU table and taxonomy table to appropriate formats
otu_table <- otu_table(as.matrix(otu_table), taxa_are_rows = TRUE)
tax_matrix <- as.matrix(tax_table)
tax_table <- tax_table(tax_matrix)

# Ensure sample data is formatted correctly
sample_data <- sample_data(sample_data)


# Create phyloseq object
physeq <- phyloseq(otu_table, tax_table, sample_data)
# Print phyloseq object
print(physeq)



ps <- physeq


alpha_df <- data.frame(
  sample_data(ps),
  estimate_richness(
    ps,
    measures = c("Observed", "Chao1", "Shannon", "Simpson", "InvSimpson", "Pielou")
  )
)

# Calculate Pielou's evenness
alpha_df$Pielou <- alpha_df$Shannon / log(alpha_df$Observed)


head(alpha_df)

write.csv(alpha_df, "alpha_df__R-NR_pr.csv")

##unadjusted_alpha
unad_shan <- lm(
  Shannon ~ Event.status,
  data = alpha_df
)

summary(unad_shan)
confint(unad_shan)

library(broom)

summary_unad_shan <- tidy(
  unad_shan,
  conf.int = TRUE,
  conf.level = 0.95
)

summary_unad_shan


#Simpson_diversity
unad_simp <- lm(
  Simpson ~ Event.status,
  data = alpha_df
)

summary(unad_simp)
confint(unad_simp)

summary_unad_simp <- tidy(
  unad_simp,
  conf.int = TRUE,
  conf.level = 0.95
)

summary_unad_simp


#observed_diversity
unad_obs <- lm(
  Observed ~ Event.status,
  data = alpha_df
)

summary(unad_obs)
confint(unad_obs)
summary_unad_obs <- tidy(
  unad_obs,
  conf.int = TRUE,
  conf.level = 0.95
)

summary_unad_obs


#chao_diversity
unad_chao <- lm(
  Chao1 ~ Event.status,
  data = alpha_df
)

summary(unad_chao)
confint(unad_chao)
summary_unad_chao <- tidy(
  unad_chao,
  conf.int = TRUE,
  conf.level = 0.95
)

summary_unad_chao

#InvSimpson_diversity
unad_invs <- lm(
  InvSimpson ~ Event.status,
  data = alpha_df
)

summary(unad_invs)
confint(unad_invs)
summary_unad_invs <- tidy(
  unad_invs,
  conf.int = TRUE,
  conf.level = 0.95
)

summary_unad_invs

#pielou_diversity
unad_pielou <- lm(
  Pielou ~ Event.status,
  data = alpha_df
)

summary(unad_pielou)
confint(unad_pielou)
summary_unad_pielou <- tidy(
  unad_pielou,
  conf.int = TRUE,
  conf.level = 0.95
)

summary_unad_pielou

##save outputs
write.csv(summary_unad_shan, "summary_unad_shannon_R-NR_pr.csv")
write.csv(summary_unad_simp, "summary_unad_simpson_R-NR_pr.csv")
write.csv(summary_unad_obs, "summary_unad_onserve_R-NR_pr.csv")
write.csv(summary_unad_chao, "summary_unad_chao1_R-NR_pr.csv")
write.csv(summary_unad_invs, "summary_unad_InvSimpson_R-NR_pr.csv")
write.csv(summary_unad_pielou, "summary_unad_pielou_R-NR_pr.csv")

--------------------------------------------------------------------------------
--------------------------------------------------------------------------------
  
##adjusted-alpha
#Shannon diversity
lm(Shannon ~ Event.status + age + gender + BMI + Chemotherapy, data = alpha_df)

alpha_shan <- lm(
  Shannon ~ Event.status + age + gender + BMI + Chemotherapy,
  data = alpha_df
)

summary(alpha_shan)
confint(alpha_shan)
summary_alpha_shan <- tidy(
  alpha_shan,
  conf.int = TRUE,
  conf.level = 0.95
)

summary_alpha_shan

#Simpson_diversity
lm(Simpson ~ Event.status + age + gender + BMI + Chemotherapy, data = alpha_df)

alpha_simp <- lm(
  Simpson ~ Event.status + age + gender + BMI + Chemotherapy,
  data = alpha_df
)

summary(alpha_simp)
confint(alpha_simp)
summary_alpha_simp <- tidy(
  alpha_simp,
  conf.int = TRUE,
  conf.level = 0.95
)

summary_alpha_simp

#observed_diversity
lm(Observed ~ Event.status + age + gender + BMI + Chemotherapy, data = alpha_df)

alpha_obs <- lm(
  Observed ~ Event.status + age + gender + BMI + Chemotherapy,
  data = alpha_df
)

summary(alpha_obs)
confint(alpha_obs)

summary_alpha_obs <- tidy(
  alpha_obs,
  conf.int = TRUE,
  conf.level = 0.95
)

summary_alpha_obs


#chao_diversity
lm(Chao1 ~ Event.status + age + gender + BMI + Chemotherapy, data = alpha_df)

alpha_chao <- lm(
  Chao1 ~ Event.status + age + gender + BMI + Chemotherapy,
  data = alpha_df
)

summary(alpha_chao)
confint(alpha_chao)

summary_alpha_chao <- tidy(
  alpha_chao,
  conf.int = TRUE,
  conf.level = 0.95
)

summary_alpha_chao

#InvSimpson_diversity
lm(InvSimpson ~ Event.status + age + gender + BMI + Chemotherapy, data = alpha_df)

alpha_invs <- lm(
  InvSimpson ~ Event.status + age + gender + BMI + Chemotherapy,
  data = alpha_df
)

summary(alpha_invs)
confint(alpha_invs)

summary_alpha_invs <- tidy(
  alpha_invs,
  conf.int = TRUE,
  conf.level = 0.95
)

summary_alpha_invs

#pielou_diversity
lm(Pielou ~ Event.status + age + gender + BMI + Chemotherapy, data = alpha_df)

alpha_pielou <- lm(
  Pielou ~ Event.status + age + gender + BMI + Chemotherapy,
  data = alpha_df
)

summary(alpha_pielou)
confint(alpha_pielou)
summary_alpha_pielou <- tidy(
  alpha_pielou,
  conf.int = TRUE,
  conf.level = 0.95
)

summary_alpha_pielou

##save Outputs;;
write.csv(summary_alpha_shan, "summary_alpha_shannon_R-NR_pr.csv")
write.csv(summary_alpha_simp, "summary_alpha_simpson_R-NR_pr.csv")
write.csv(summary_alpha_obs, "summary_alpha_onserve_R-NR_pr.csv")
write.csv(summary_alpha_chao, "summary_alpha_chao1_R-NR_pr.csv")
write.csv(summary_alpha_invs, "summary_alpha_InvSimpson_R-NR_pr.csv")
write.csv(summary_alpha_pielou, "summary_alpha_pielou_R-NR-pr.csv")




library(tidyverse)

alpha_long <- alpha_df %>%
  select(Event.status,
         alpha_obs,
         alpha_chao,
         alpha_shan,
         alpha_simp,
         alpha_pielou,
         alpha_inv) %>%
  pivot_longer(
    cols =Event.status,
    names_to = "Index",
    values_to = "Value"
  )

alpha_long$Index <- factor(alpha_long$Index,
                           levels = c("Observed","Chao1","InvSimpson",
                                      "Shannon","Pielou","Simpson"),
                           labels = c("Observed richness",
                                      "Chao1 richness",
                                      "Inverse Simpson",
                                      "Shannon diversity",
                                      "Pielou evenness",
                                      "Simpson diversity"))

descriptions <- c(
  "Observed richness" = "Number of observed taxa",
  "Chao1 richness" = "Estimated species richness",
  "Inverse Simpson" = "Overall diversity",
  "Shannon diversity" = "Richness and evenness",
  "Pielou evenness" = "Species evenness",
  "Simpson diversity" = "Species dominance"
)

alpha_long$Description <- descriptions[alpha_long$Index] 

library(ggplot2)

alpha <- ggplot(alpha_long,
       aes(x = Event.status,
           y = Value,
           fill = Event.status)) +
  
  geom_boxplot(width = 0.65,
               outlier.shape = 16,
               outlier.size = 2,
               colour = "black") +
  
  geom_jitter(width = 0.10,
              alpha = 0.6,
              size = 1.8,
              colour = "black") +
  
  facet_wrap(~Index,
             scales = "free_y",
             ncol = 3) +
  
  scale_fill_manual(values = c("R" = "#00BA38",
                               "Non-R" = "#F8766D")) +
  
  labs(
    x = "Event status",
    y = "Alpha diversity"
  ) +
  
  theme_bw(base_size = 14) +
  
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey90"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

alpha
Q
ggsave(
  "alpha-all.tiff",
  plot = alpha,
  width = 16,
  height = 8,
  dpi = 600,
  compression = "lzw"
)

--------------------------------------------------------------------------------
#diagnostic plots for the linear regression model, arrange multiple plots in one graphics window:
  
par(mfrow = c(2,2))
plot(alpha_shan)

par(mfrow = c(2,2))
plot(alpha_simp)

par(mfrow = c(2,2))
plot(alpha_obs)

par(mfrow = c(2,2))
plot(alpha_chao)

par(mfrow = c(2,2))
plot(alpha_invs)

par(mfrow = c(2,2))
plot(alpha_pielou)

--------------------------------------------------------------------------------
##plot with_sig;;
library(ggpubr)
  
library(tidyverse)

alpha_long <- alpha_df %>%
  pivot_longer(
    cols = c(Observed, Chao1, Shannon, Simpson, InvSimpson, Pielou),
    names_to = "Metric",
    values_to = "Value"
  )

p <- ggplot(alpha_long, aes(x = Cancer.types, y = Value, fill = Cancer.types)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, size = 2, alpha = 0.7) +
  facet_wrap(~Metric, scales = "free_y") +
  theme_bw() +
  theme(
    legend.position = "right",
    strip.background = element_blank()
  ) +
  labs(title ="Alpha diversity by Cancer types", x = NULL, y = "Diversity indices")+
scale_fill_manual(values = c("GI" = "#00BA38",
                             "NonGI" = "#F8766D")) +
  
  theme_bw(base_size = 14) +
  
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey90"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

p

##save;;
ggsave(
  "alpha-al_sig.tiff",
  plot = p,
  width = 16,
  height = 8,
  dpi = 600,
  compression = "lzw"
)

________________________________________________________________________________
________________________________________________________________________________
library(dplyr)
library(tidyr)

# Mean and standard deviation for each cancer group
alpha_summary <- alpha_long %>%
  dplyr::group_by(Metric, Cancer.types) %>%
  dplyr::summarise(
    Mean = mean(Value, na.rm = TRUE),
    SD   = sd(Value, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    `Mean ± SD` = sprintf("%.3f ± %.3f", Mean, SD)
  ) %>%
  dplyr::select(
    Metric,
    Cancer.types,
    `Mean ± SD`
  ) %>%
  tidyr::pivot_wider(
    names_from = Cancer.types,
    values_from = `Mean ± SD`
  )

alpha_summary

# Wilcoxon test for every alpha-diversity metric
alpha_table <- alpha_summary %>%
  dplyr::left_join(alpha_pvalues, by = "Metric") %>%
  dplyr::select(
    Metric,
    GI,
    NonGI,
    P_value_formatted,
    Significance
  ) %>%
  dplyr::rename(
    `GI, mean ± SD` = GI,
    `NonGI, mean ± SD` = NonGI,
    `Wilcoxon p-value` = P_value_formatted
  )

alpha_table


write.csv(alpha_table, "alpha_summar-table.csv")

________________________________________________________________________________
##corrected plotting code
library(ggplot2)
library(dplyr)
library(tidyr)

# Convert alpha diversity data to long format
alpha_long <- alpha_df %>%
  pivot_longer(
    cols = c(Observed, Chao1, Shannon, Simpson, InvSimpson, Pielou),
    names_to = "Metric",
    values_to = "Value"
  ) %>%
  filter(is.finite(Value), !is.na(Cancer.types))

# Ensure cancer types are factors
alpha_long$Cancer.types <- factor(
  alpha_long$Cancer.types,
  levels = c("GI", "NonGI")
)

# Create plot
library(ggplot2)
library(dplyr)

# Correct adjusted p-values from your regression models
pvalues <- data.frame(
  Metric = c("Chao1", "InvSimpson", "Observed",
             "Pielou", "Shannon", "Simpson"),
  p_adjusted = c(0.3333, 0.12425, 0.1922,
                 0.0883, 0.0762, 0.0830)
)

pvalues$p_label <- paste0(
  "Adjusted p = ",
  sprintf("%.3f", pvalues$p_adjusted)
)

# Create a NEW plot without old p-value annotations
p_clean <- ggplot(
  alpha_long,
  aes(
    x = Cancer.types,
    y = Value,
    fill = Cancer.types,
    color = Cancer.types
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    alpha = 0.5,
    linewidth = 0.8
  ) +
  geom_jitter(
    width = 0.2,
    size = 2,
    alpha = 0.8
  ) +
  geom_text(
    data = pvalues,
    aes(
      x = 1.5,
      y = Inf,
      label = p_label
    ),
    inherit.aes = FALSE,
    color = "black",
    size = 3.5,
    fontface = "bold",
    vjust = 1.5
  ) +
  facet_wrap(
    ~Metric,
    scales = "free_y",
    ncol = 3
  ) +
  scale_fill_manual(
    values = c(
      "GI" = "#00BA38",
      "NonGI" = "#F8766D"
    )
  ) +
  scale_color_manual(
    values = c(
      "GI" = "#00BA38",
      "NonGI" = "#F8766D"
    )
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.20))
  ) +
  labs(
    title = "Alpha diversity by Cancer types",
    x = NULL,
    y = "Diversity indices",
    fill = "Cancer types",
    color = "Cancer types"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey90"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

print(p_clean)


ggsave(
  "alpha-al_sig_pr.tiff",
  plot = p_clean,
  width = 16,
  height = 8,
  dpi = 600,
  compression = "lzw"
)




graphics.off()


###################################################################################corrected plotting code;;
library(dplyr)
library(tidyr)
library(ggplot2)
Q
head(alpha_df)

alpha_df <- alpha_df %>%
  dplyr::rename(Sample = Event.status)

names(alpha_df)
names(cyt_matched)

alpha_vars <- c(
  "Observed",
  "Chao1",
  "Shannon",
  "Simpson",
  "InvSimpson",
  "Pielou"
)

alpha_long <- alpha_df %>%
  dplyr::select(
    Event.status,
    dplyr::all_of(alpha_vars)
  ) %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(alpha_vars),
    names_to = "Index",
    values_to = "Value"
  ) %>%
  mutate(
    Index = factor(
      Index,
      levels = c(
        "Observed",
        "Chao1",
        "InvSimpson",
        "Shannon",
        "Pielou",
        "Simpson"
      ),
      labels = c(
        "Observed richness",
        "Chao1 richness",
        "Inverse Simpson",
        "Shannon diversity",
        "Pielou evenness",
        "Simpson diversity"
      )
    ),
    
    Description = case_when(
      Index == "Observed richness" ~ "Number of observed taxa",
      Index == "Chao1 richness" ~ "Estimated species richness",
      Index == "Inverse Simpson" ~ "Overall diversity",
      Index == "Shannon diversity" ~ "Richness and evenness",
      Index == "Pielou evenness" ~ "Species evenness",
      Index == "Simpson diversity" ~ "Species dominance",
      TRUE ~ NA_character_
    ),
    
    Event.status = factor(
      Event.status,
      levels = c("R", "Non-R")
    )
  )


##plot

alpha <- ggplot(
  alpha_long,
  aes(
    x = Event.status,
    y = Value,
    fill = Event.status
  )
) +
  geom_boxplot(
    width = 0.65,
    outlier.shape = 16,
    outlier.size = 2,
    colour = "black"
  ) +
  geom_jitter(
    width = 0.10,
    alpha = 0.6,
    size = 1.8,
    colour = "black"
  ) +
  facet_wrap(
    ~ Index,
    scales = "free_y",
    ncol = 3
  ) +
  scale_fill_manual(
    values = c(
      "R" = "#00BA38",
      "Non-R" = "#F8766D"
    ),
    drop = FALSE
  ) +
  labs(
    title = "Alpha diversity by event status",
    x = "Event status",
    y = "Alpha diversity"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey90"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    )
  )

print(alpha)







