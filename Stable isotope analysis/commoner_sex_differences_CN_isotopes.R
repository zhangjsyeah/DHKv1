library(ggplot2)
library(ggpubr)
library(tidyr)
library(dplyr)
library(readxl)

# Run this script from the repository root directory.
# Load the input dataset
df <- read_excel("04_CN_commoner_male_female.xlsx")

# Reshape the data to long format for faceting
df_long <- pivot_longer(df, cols = c(C, N), names_to = "Element", values_to = "value")
# Define colors for boxplot fills and data points
group_colors <- c("Commoner_Male" = "#4c7ec1",
                  "Commoner_Female" = "#d7634f")


my_labeller <- labeller(Element = c(C = "δ13C (‰,VPDB) (p = 0.0575)", N = "δ15N (‰,AIR) (p = 0.5259)"))
my_comparisons <- list(c("Commoner_Male", "Commoner_Female"))

# 3. Test for differences using the Wilcoxon rank-sum test.
# δ13C values
wilcox_C <- wilcox.test(C ~ group, data = df, exact = FALSE)
# δ15N values
wilcox_N <- wilcox.test(N ~ group, data = df, exact = FALSE)

# 4. Print test results
cat("=== Sex differences in δ13C ===\n")
print(wilcox_C)

cat("\n=== Sex differences in δ15N ===\n")
print(wilcox_N)

"`****` = 1e-04, `***` = 0.001, `**` = 0.01, `*` = 0.05, ns = Inf"

# Compare groups and generate the plot
ggplot(df_long, aes(x = group, y = value, fill = group,color = group)) +
  geom_boxplot(outlier.shape = NA,color="black") +
  geom_jitter(width = 0.2, size = 4, alpha = 0.6) +
  stat_compare_means(comparisons = my_comparisons,
                     label = "p.signif",
                     method = "wilcox.test",
                     tip.length = 0.03,
                     step.increase = 0.1,
                     aes(group = group))+
  # scale_y_continuous(limits = c(-10, -6)) +
  scale_fill_manual(values = group_colors, name = "") +   # Custom fill colors
  scale_color_manual(values = group_colors, name = "") +  # Custom point colors
  # stat_compare_means(aes(label = ..p.signif..), method = "t.test", label.y.npc = "top", hide.ns = TRUE) +  # Significance symbols
  # stat_compare_means(label.y.npc = "top", label.x.npc = "center", size = 4) +  # Display p-values
  facet_wrap(~ Element, scales = "free_y",labeller = my_labeller) +  # Facet by carbon and nitrogen isotope values
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "grey90"),
    panel.border = element_rect(color = "black", fill = NA))+
  labs(y="")+
  labs(x="")
