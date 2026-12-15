library(ggplot2)
library(ggpubr)
library(tidyr)
library(dplyr)
library(readxl)

# Run this script from the repository root directory.
# Load the input dataset
df <- read_excel("03_CN_age_groups.xlsx")

# Reshape the data to long format for faceting
df_long <- pivot_longer(df, cols = c(C, N), names_to = "Element", values_to = "value")
# Define colors for boxplot fills and data points
group_colors <- c("adolescent" = "#37964b",
                  "young adults" = "#5dbfeb",
                  "middle adults"="#ccadd0",
                  "old adults"="#ed9a4b")


my_labeller <- labeller(Element = c(C = "δ13C (‰,VPDB) (p = 0.9528)", N = "δ15N (‰,AIR) (p = 0.6531)"))
my_comparisons <- list(
  c("adolescent", "young adults"),
  c("adolescent", "middle adults"),
  c("adolescent", "old adults"),
  c("young adults", "middle adults"),
  c("young adults", "old adults"),
  c("middle adults", "old adults")
)


# The input data frame must contain the columns: group, C, and N.
# Non-parametric test for overall group differences: Kruskal-Wallis test
# Test δ13C values
kruskal_C <- kruskal.test(C ~ group, data = df)
print(kruskal_C)
# Kruskal-Wallis chi-squared = 0.33753, df = 3, p-value = 0.9528
# Test δ15N values
kruskal_N <- kruskal.test(N ~ group, data = df)
print(kruskal_N)
# Kruskal-Wallis chi-squared = 1.628, df = 3, p-value = 0.6531

# Compare groups and generate the plot
ggplot(df_long, aes(x = group, y = value, fill = group,color = group)) +
  geom_boxplot(outlier.shape = NA,color="black") +
  geom_jitter(width = 0.2, size = 4, alpha = 0.6) +
  #stat_compare_means(comparisons = my_comparisons, label = "p.signif", method = "wilcox.test", tip.length = 0.03, step.increase = 0.1, aes(group = group))+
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
