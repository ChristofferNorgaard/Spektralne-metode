library(ggplot2)
library(dplyr)
library(Cairo)

# Option B: For a clean modern look (Sans-serif)
# font_add_google("Roboto", "roboto")
# target_font <- "roboto"

# =========================================================
# 2. PREPARE DATA & LABELS
# =========================================================
data <- read.csv("bspline_data.csv")

# 3. Processing
data <- data %>%
  mutate(
    # Time label in ms
    time_ms = cpu_time * 1000,
    time_label = sprintf("%.1f ms", time_ms),
    
    # Log Error
    log_error = log10(error),
    
    # Add a column for method label (for title/subtitle logic)
    method = "Kubični B-zlepki"
  )

# Factors for ordering
data$dt_factor <- factor(sprintf("%.0e", data$dt), 
                         levels = sprintf("%.0e", sort(unique(data$dt), decreasing = TRUE)))
data$N_factor <- as.factor(data$N)

# 4. Plot
p <- ggplot(data, aes(x = dt_factor, y = N_factor)) +
  
  # Heatmap
  geom_tile(aes(fill = log_error), color = "white", linewidth = 0.5) +
  
  # Text (Time)
  geom_text(aes(label = time_label), 
            family = "custom_font", 
            size = 3.5, 
            fontface = "bold",
            color = ifelse(data$log_error < -5, "white", "black")) +
  
  # Colors
  scale_fill_viridis_c(
    option = "plasma", 
    name = "Log10(Napaka)",
    direction = 1
  ) +
  
  # Labels
  labs(
    title = "Analiza: Kubični B-zlepki",
    subtitle = "Dirichletov robni pogoj",
    x = "Časovni korak (\u0394t)",
    y = "Število točk (N)"
  ) + theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    strip.text = element_text(size = 12, face = "bold") # Make BC labels bigger
  )

# =========================================================
# 4. SAVE (Use standard pdf device with showtext)
# =========================================================

ggsave(
  filename = "spline_error.pdf",
  plot = p,
  width = 12,
  height = 6,
  units = "in",
  device=cairo_pdf, family="Arial Unicode MS"
)

print("Saved with consistent fonts.")
