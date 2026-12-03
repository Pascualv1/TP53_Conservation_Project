# TP53 Conservation Analysis
# R visualizations

library(ggplot2)

# Read conservation results from Python
conservation_data <- read.csv("results/conservation_scores.csv")

# Create output directory
dir.create("results/graphs", recursive = TRUE, showWarnings = FALSE)

# Remove positions with low sequence coverage
high_coverage <- subset(
  conservation_data,
  Sequences_Compared >= 10
)

# Plot 1: Conservation across alignment positions
conservation_plot <- ggplot(
  high_coverage,
  aes(x = Position, y = Conservation_Percentage)
) +
  geom_line(color = "steelblue", linewidth = 0.7) +
  labs(
    title = "TP53 Amino Acid Conservation Across Vertebrate Species",
    x = "Alignment Position",
    y = "Conservation (%)"
  ) +
  theme_minimal()

# Save conservation plot
ggsave(
  "results/graphs/tp53_conservation.png",
  plot = conservation_plot,
  width = 10,
  height = 5,
  dpi = 300
)

# Plot 2: Sequence coverage across alignment positions
coverage_plot <- ggplot(
  conservation_data,
  aes(x = Position, y = Coverage_Percentage)
) +
  geom_line(color = "darkgreen", linewidth = 0.7) +
  labs(
    title = "TP53 Sequence Coverage Across Alignment Positions",
    x = "Alignment Position",
    y = "Sequence Coverage (%)"
  ) +
  theme_minimal()

# Save coverage plot
ggsave(
  "results/graphs/tp53_coverage.png",
  plot = coverage_plot,
  width = 10,
  height = 5,
  dpi = 300
)

# Display plots
print(conservation_plot)
print(coverage_plot)

cat("Both TP53 graphs were successfully created.\n")

# Plot 3: Conservation across TP53 functional regions

region_data <- read.csv(
  "results/functional_region_conservation.csv"
)

region_plot <- ggplot(
  region_data,
  aes(
    x = reorder(Region, Average_Conservation),
    y = Average_Conservation
  )
) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  labs(
    title = "Conservation Across TP53 Functional Regions",
    x = "Functional Region",
    y = "Average Conservation (%)"
  ) +
  theme_minimal()

# Save functional region graph
ggsave(
  "results/graphs/tp53_functional_regions.png",
  plot = region_plot,
  width = 10,
  height = 6,
  dpi = 300
)

# Display functional region graph
print(region_plot)

cat("Functional region graph successfully created.\n")

# Plot 4: Pairwise TP53 sequence identity heatmap

identity_data <- read.csv(
  "results/pairwise_identity.csv",
  row.names = 1,
  check.names = FALSE
)

# Convert matrix into a format suitable for ggplot
identity_long <- as.data.frame(as.table(as.matrix(identity_data)))

colnames(identity_long) <- c(
  "Species_1",
  "Species_2",
  "Identity"
)

# Create heatmap
identity_plot <- ggplot(
  identity_long,
  aes(x = Species_1, y = Species_2, fill = Identity)
) +
  geom_tile(color = "white") +
  scale_fill_gradient(
    low = "white",
    high = "steelblue",
    limits = c(0, 100)
  ) +
  labs(
    title = "Pairwise TP53 Protein Sequence Identity",
    x = "Species",
    y = "Species",
    fill = "Identity (%)"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 7
    ),
    axis.text.y = element_text(size = 7)
  )

# Save heatmap
ggsave(
  "results/graphs/tp53_pairwise_identity.png",
  plot = identity_plot,
  width = 11,
  height = 9,
  dpi = 300
)

# Display heatmap
print(identity_plot)

cat("Pairwise identity heatmap successfully created.\n")