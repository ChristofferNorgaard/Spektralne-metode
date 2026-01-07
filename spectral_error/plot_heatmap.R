library(ggplot2)
library(dplyr)
library(Cairo)

# Option B: For a clean modern look (Sans-serif)
# font_add_google("Roboto", "roboto")
# target_font <- "roboto"

# =========================================================
# 2. PREPARE DATA & LABELS
# =========================================================
data <- read.csv("diffusion_heatmap_data.csv")

# Rename BCs as requested
data <- read.csv("full_analysis_data.csv")

data <- data %>%
  mutate(
    # Rename BCs to Slovenian
    bc = factor(bc, 
                levels = c("Dirichlet", "Periodic"),
                labels = c("Dirichletov robni pogoj", "Periodični robni pogoj")),
    
    # Format Time Label (ms)
    time_ms = cpu_time * 1000,
    time_label = sprintf("%.1f ms", time_ms),
    
    # Log Error for Color Scale
    log_error = log10(error)
  )

# Formatting Axis Factors
data$dt_factor <- factor(sprintf("%.0e", data$dt), 
                         levels = sprintf("%.0e", sort(unique(data$dt), decreasing = TRUE)))
data$N_factor <- as.factor(data$N)

# =========================================================
# 3. PLOT
# =========================================================
p <- ggplot(data, aes(x = dt_factor, y = N_factor)) +
  
  # Heatmap Tile (Color = Error)
  geom_tile(aes(fill = log_error), color = "white", linewidth = 0.5) +
  
  # Overlay Text (Label = Time)
  geom_text(aes(label = time_label), 
            family = "custom_font", 
            size = 3.2, 
            fontface = "bold",
            # Change text color based on background darkness for readability
            color = ifelse(is.na(data$log_error) | data$log_error < -6, "white", "black")) +
  
  # Colors
  scale_fill_viridis_c(
    option = "plasma", 
    name = "Log10(Napaka)",
    na.value = "grey85", # Gray for Instability
    direction = 1
  ) +
  
  # Layout
  facet_wrap(~bc) +
  labs(
    title = "Natančnost spektralne metode za difuzijsko enačbo",
    subtitle = "Primerjava z analitično rešitvijo in čas izvajanja programa",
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
  filename = "spectral_error.pdf",
  plot = p,
  width = 12,
  height = 6,
  units = "in",
  device=cairo_pdf, family="Arial Unicode MS"
)

print("Saved with consistent fonts.")
