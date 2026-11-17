rm(list = ls())

source("./LoadPackages/RDependPackages.R")

ate_file <- "./result/case/all_ATE_orginal_scale.RData"
required_ate_objects <- c(
  "JSTVC_OP.ATE",
  "JSTVC_smooth.ATE"
)

if (file.exists(ate_file)) {
  load(ate_file)
}

if (!all(required_ate_objects %in% ls())) {
  source("./plot/case/Ranking/0_all_ATE_orginal_scale.R")
}

if (!all(required_ate_objects %in% ls())) {
  stop(
    "The required ATE objects were not created: ",
    paste(setdiff(required_ate_objects, ls()), collapse = ", ")
  )
}

figure_dir <- "./figure/"
if (!dir.exists(figure_dir)) {
  dir.create(figure_dir, recursive = TRUE)
}

colour <- c("#2ca02c", "#1f77b4", "skyblue", "red", "#8856a7", "#ff7f0e")
c.alpha <- 0.3
Colo <- scales::alpha(colour, alpha = c.alpha)

arm_names <- c(
  "Arm 1: CWT, CWT, CWT, CWT",
  "Arm 2: CWT, CWT, SBT, SBT",
  "Arm 3: CWT, CWT, No, No",
  "Arm 4: SBT, SBT, SBT, SBT",
  "Arm 5: SBT, SBT, No, No",
  "Arm 6: SBT, No, SBT, No"
)

ATE.1 <- colSums(JSTVC_OP.ATE)
ATE.2 <- colSums(JSTVC_smooth.ATE)

if (length(ATE.1) != 6L || length(ATE.2) != 6L) {
  stop("Both ATE matrices must contain exactly six treatment-arm columns.")
}

ranking.1 <- order(as.numeric(ATE.1))
ranking.2 <- order(as.numeric(ATE.2))

# Use the orthogonal-projection ranking for the common vertical order so that
# arm-specific estimates can be compared directly across the two panels.
plot_order <- ranking.1
causal_effect.1 <- as.numeric(ATE.1[plot_order])
causal_effect.2 <- as.numeric(ATE.2[plot_order])
plot_names <- arm_names[plot_order]
plot_colours <- Colo[plot_order]

effect_range <- range(c(causal_effect.1, causal_effect.2, 0), finite = TRUE)
effect_width <- diff(effect_range)
if (!is.finite(effect_width) || effect_width == 0) {
  effect_width <- 1
}
xlim.common <- effect_range + c(-0.08, 0.08) * effect_width
text_shift <- 1e-3 * effect_width

Title.1 <- "(A) Orthogonal projection"
Title.2 <- "(B) Ensemble Kalman smoothing"
panel.width <- c(0.7, 0.7, 0.48)
bar_height <- 0.6

draw_ate_panel <- function(effects, title, ranking) {
  plot(
    NA,
    xlim = xlim.common,
    ylim = c(0.5, 6),
    xlab = "",
    ylab = "",
    main = "",
    axes = FALSE
  )
  axis(1, labels = FALSE, tck = 0)
  mtext(title, side = 3, line = 2.6, adj = 0.1, cex = 1.3)
  mtext(expression(ATE == DE + IE), side = 3, line = 0.2, adj = 0.87, cex = 1)
  mtext("Ranking of arms: ", side = 1, line = 1.1, adj = 0.08, cex = 1.5)
  mtext(
    paste0("(", paste(ranking, collapse = ", "), ")"),
    side = 1,
    line = 1.1,
    adj = 0.90,
    cex = 1.5
  )

  for (i in seq_along(effects)) {
    y_center <- i
    rect(
      xleft = effects[i],
      ybottom = y_center - bar_height / 2,
      xright = 0,
      ytop = y_center + bar_height / 2,
      col = plot_colours[i],
      border = NA
    )

    label_x <- effects[i] + if (effects[i] <= 0) text_shift else -text_shift
    text(
      x = label_x,
      y = y_center,
      labels = sprintf("%.3f", effects[i]),
      col = "black",
      adj = if (effects[i] <= 0) 0 else 1
    )
  }
}

pdf(
  file = file.path(figure_dir, "FigS22_Rankings_OP_smoothing.pdf"),
  width = 12,
  height = 5
)

layout(matrix(c(1, 2, 3), nrow = 1, ncol = 3), widths = panel.width)

par(
  mar = c(2.8, 0, 4, 0),
  mgp = c(3, 0.8, 0),
  cex = 1.2,
  cex.axis = 1.2,
  cex.lab = 1.1,
  cex.main = 1,
  lwd = 1
)

draw_ate_panel(causal_effect.1, Title.1, ranking.1)
draw_ate_panel(causal_effect.2, Title.2, ranking.2)

par(mar = c(5, 0, 4, 0), mgp = c(3, 0.8, 0))
plot.new()
plot.window(xlim = c(0, 1), ylim = c(0.5, 3.5))
usr <- par("usr")
label_x <- usr[1] + 0.1
y.x <- c(-0.05, 0.58, 1.25, 1.88, 2.52, 3.2)

for (i in seq_len(6)) {
  text(
    x = label_x,
    y = bar_height / 2 + y.x[i],
    labels = plot_names[i],
    adj = 0,
    col = scales::alpha(plot_colours[i], alpha = 0.5),
    xpd = TRUE,
    cex = 1
  )
}

dev.off()

cat("Orthogonal-projection ranking:", paste(ranking.1, collapse = ", "), "\n")
cat("Ensemble-smoothing ranking:", paste(ranking.2, collapse = ", "), "\n")
