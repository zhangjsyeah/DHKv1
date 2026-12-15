
# Load required packages
library(ggplot2)

setwd("")

# Read CSV file (assuming the file is named data.csv)
data <- read.csv("DHK-Sex.csv", stringsAsFactors = FALSE)

# Create scatter plot
ggplot(data, aes(x = Kx, y = Ky)) +
  
  # Scatter points
  geom_point(aes(
    shape = Genetic_Sex,
    fill  = Genetic_Sex,
    size  = size
  ), color = "black", stroke = 0.4, alpha = 0.9) +
  
  # Confidence ellipse fill (50% transparency)
  stat_ellipse(
    data = subset(data, Genetic_Sex %in% c("Female", "Male")),
    aes(fill = Genetic_Sex),
    geom = "polygon",
    type = "norm",
    level = 0.95,
    alpha = 0.3,
    color = NA,
    show.legend = FALSE
  ) +
  
  # Confidence ellipse boundaries (dashed lines)
  stat_ellipse(
    data = subset(data, Genetic_Sex %in% c("Female", "Male")),
    aes(color = Genetic_Sex),
    type = "norm",
    level = 0.95,
    linewidth = 0.6,
    linetype = "dashed",
    alpha = 0.5,
    show.legend = FALSE
  ) +
  
  scale_shape_manual(values = c(
    "Female" = 21,
    "Male"   = 22,
    "Male?"  = 22
  )) +
  scale_fill_manual(values = c(
    "Female" = "#f15754",
    "Male"   = "#4c7ec1",
    "Male?"  = "grey"
  )) +
  scale_color_manual(values = c(
    "Female" = "#f15754",
    "Male"   = "#4c7ec1"
  )) +
  scale_size_continuous(breaks = c(1.3, 1.31, 1.32),
                        labels = c(">=200,000 & < 1,000,000", ">= 1,000,000", ">= 10,000,000")) +
  
  # Axis tick marks
  scale_x_continuous(breaks = seq(floor(min(data$Kx)), ceiling(max(data$Kx)), by = 0.1)) +
  scale_y_continuous(breaks = seq(floor(min(data$Ky)), ceiling(max(data$Ky)), by = 0.5)) +
  
  labs(
    x = "Kx (observed/expected chrX reads)",
    y = "Ky (observed/expected chrY reads)",
    shape = "Genetic Sex",
    fill  = "Genetic Sex",
    size  = "Total Reads"
  ) +
  
  theme_minimal(base_size = 14) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    panel.grid = element_blank(),
    panel.background = element_blank(),
    plot.background = element_blank(),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    axis.ticks.length = unit(2, "mm"),
    axis.line = element_line(color = "black", linewidth = 0.01),
    
    # Legend settings
    legend.position = c(0.98, 0.98),
    legend.justification = c(1, 1),
    legend.background = element_rect(fill = alpha("white", 0.7), color = NA),
    legend.margin = margin(2, 2, 2, 2)
  ) +
  
  # Adjust legend point sizes (enlarge point symbols)
  guides(
    shape = guide_legend(override.aes = list(size = 5)),
    fill  = guide_legend(override.aes = list(size = 5))
  )
