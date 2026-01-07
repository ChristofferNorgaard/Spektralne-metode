library(ggplot2)
library(dplyr)
library(Cairo)

# Option B: For a clean modern look (Sans-serif)
# font_add_google("Roboto", "roboto")
# target_font <- "roboto"

# =========================================================
# 2. PREPARE DATA & LABELS
# =========================================================
data <- read.csv("square_wave_data.csv")

# Process Data
data <- data %>%
  mutate(
    # Create Slovenian Labels
    Method_Label = factor(method, 
                          levels = c("Spectral", "B-Splines"),
                          labels = c("Spektralna metoda", "B-Zlepki")),
    
    # Convert Time to Factor for discrete colors
    Time_Label = as.factor(sprintf("\u03C4 = %g", time)) # tau = ...
  )

# Plot
p <- ggplot(data, aes(x = epsilon, y = temperature, color = Time_Label)) +
  
  # Lines
  geom_line(linewidth = 0.8) +
  
  # Split by Method
  facet_wrap(~Method_Label) +
  
  # Colors (Viridis Plasma is great for time evolution)
  scale_color_viridis_d(option = "plasma", end = 0.9, direction = 1) +
  
  # Labels
  labs(
    title = "Difuzija kvadratnega vala",
    x = "Položaj (\u03B5)",
    y = "Temperatura (T)",
    color = "Čas"
  ) +
  
  # Theme
  theme_minimal(base_family = "custom_font") +
  theme(
    strip.text = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 16, face = "bold"),
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "grey", fill = NA)
  )
# =========================================================
# 4. SAVE (Use standard pdf device with showtext)
# =========================================================

ggsave(
  filename = "square_wave.pdf",
  plot = p,
  width = 12,
  height = 6,
  units = "in",
  device=cairo_pdf, family="Arial Unicode MS"
)

print("Saved with consistent fonts.")
