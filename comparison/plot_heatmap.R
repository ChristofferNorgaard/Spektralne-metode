library(ggplot2)
library(dplyr)
library(Cairo)

# Option B: For a clean modern look (Sans-serif)
# font_add_google("Roboto", "roboto")
# target_font <- "roboto"

# =========================================================
# 2. PREPARE DATA & LABELS
# =========================================================
data <- read.csv("comparison_results.csv")

# Filter out unstable spectral runs (NaN)
data <- data %>% 
  filter(!is.na(Error)) %>%
  mutate(
    # Create Labels for Plot
    Method_Label = ifelse(Method == "Spectral", 
                          "Spektralna metoda", 
                          "B-Zlepki"),
    N_label = as.factor(N)
  )

# =========================================================
# WORK-PRECISION DIAGRAM
# =========================================================

p <- ggplot(data, aes(x = Time, y = Error, color = Method_Label, group = interaction(Method, N))) +
  
  # Lines connecting same N (varying dt)
  geom_line(linewidth = 0.8, alpha = 0.6) +
  
  # Points representing specific simulations
  geom_point(aes(shape = N_label), size = 3) +
  
  # Scales (Log-Log is standard for this analysis)
  scale_x_log10(labels = scales::label_number(accuracy = 0.001)) +
  scale_y_log10(labels = scales::label_scientific()) +
  
  # Colors: High contrast
  scale_color_manual(values = c("B-Zlepki" = "#E69F00", 
                                "Spektralna metoda" = "#56B4E9")) +
  
  # Labels
  labs(
    title = "Diagram učinkovitosti",
    subtitle = "Primerjava: Natančnost in Čas izvajanja",
    x = "Čas izvajanja [s]",
    y = "Napaka RMSE",
    color = "Metoda",
    shape = "Velikost mreže (N)"
  ) + theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    strip.text = element_text(size = 12, face = "bold") # Make BC labels bigger
  ) +
  
  # Annotation for "Better" region
  annotate("text", x = min(data$Time), y = min(data$Error), 
           label = "\u2190 Optimalno območje", hjust = 0, vjust = 1, 
           family = "custom_font", color = "grey40", size = 3)

# =========================================================
# 4. SAVE (Use standard pdf device with showtext)
# =========================================================

ggsave(
  filename = "comparison.pdf",
  plot = p,
  width = 12,
  height = 6,
  units = "in",
  device=cairo_pdf, family="Arial Unicode MS"
)

print("Saved with consistent fonts.")
