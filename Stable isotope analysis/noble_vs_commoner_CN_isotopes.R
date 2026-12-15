library(ggplot2)
library(ggpubr)
library(tidyr)
library(dplyr)
library(readxl)

# Run this script from the repository root directory.
# Load the input dataset
df <- read_excel("06_CN_nobles_vs_commoners.xlsx")

# Reshape the data to long format for faceting
df_long <- pivot_longer(df, cols = c(C, N), names_to = "Element", values_to = "value")
# Define colors for boxplot fills and data points
group_colors <- c("Commoners" = "#848ac3",
                  "Nobles" = "#ec8c91")


my_labeller <- labeller(Element = c(C = "δ13C (‰,VPDB) (p = 1.8e-05)", N = "δ15N (‰,AIR) (p = 9.4e-07)"))
my_comparisons <- list(c("Commoners", "Nobles"))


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
