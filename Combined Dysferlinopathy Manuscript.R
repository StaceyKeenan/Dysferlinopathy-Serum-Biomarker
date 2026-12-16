# ============================================================
# DYSFERLINOPATHY SERUM PROTEOMICS MANUSCRIPT
# ============================================================
#   Figure 2  - Protein 
#   sPLS-DA cross-validation in mixOmics: perf(), 10-fold CV repeated 20
#   times. Section sPLS-DA CROSS-VALIDATED PERFORMANCE 
# ============================================================

suppressPackageStartupMessages({
  library(mixOmics)
  library(pROC)
  library(ggplot2)
  library(readxl)
  library(writexl)
  library(gridExtra)
  library(grid)
  library(ragg)
})

# ============================================================
# SETTINGS
# ============================================================

input_file <- "PLSDA_batch_corrected_protein_data.xlsx"
output_dir <- file.path(getwd(), "sPLSDA_CV")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# cross-validation settings for the sPLS-DA
cv_folds <- 10
cv_nrepeat <- 20
cv_seed <- 123

output_suffix <- "all_remaining_samples"

output_file <- function(prefix, extension) {
  file.path(output_dir, paste0(prefix, "_", output_suffix, ".", extension))
}

clean_protein_names <- function(x) {
  sub("_HUMAN$", "", as.character(x))
}

exclude_samples <- c(
  "Dysferlin_6_Male",
  "Dysferlin_160_Male",
  "Dysferlin_33_Male"
)

group_colours <- c(
  "Control" = "hotpink",
  "Dysferlinopathy" = "#57b5ea"
)

roc_colours <- c(
  "Unrestricted optimal" = "#E6194B",
  "10 proteins on Component 1" = "#F04FA0",
  "7 proteins on Component 1" = "#9955DD",
  "5 proteins on Component 1" = "goldenrod1",
  "2 proteins on Component 1" = "#FF7700"
)

plot_theme <- theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 24),
    plot.subtitle = element_text(size = 14),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 16),
    legend.text = element_text(size = 15.5),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    plot.margin = margin(12, 12, 12, 12)
  )

# ============================================================
# IMPORT DATA
# ============================================================

protein_data <- readxl::read_excel(input_file, sheet = 1)
metadata <- readxl::read_excel(input_file, sheet = 2)

protein_data <- as.data.frame(protein_data, check.names = FALSE)
metadata <- as.data.frame(metadata, check.names = FALSE)

if (!("Sample" %in% names(protein_data))) {
  stop("The protein data sheet must contain a column named 'Sample'.")
}
if (!("group" %in% names(metadata))) {
  stop("The metadata sheet must contain a column named 'group'.")
}

protein_data$Sample <- trimws(as.character(protein_data$Sample))
metadata[[1]] <- trimws(as.character(metadata[[1]]))

if (anyNA(protein_data$Sample) || any(protein_data$Sample == "")) {
  stop("Missing or blank patient IDs found in the protein data Sample column.")
}
if (anyNA(metadata[[1]]) || any(metadata[[1]] == "")) {
  stop("Missing or blank patient IDs found in the first metadata column.")
}
if (anyDuplicated(protein_data$Sample)) {
  stop("Duplicate patient IDs found in the protein data.")
}
if (anyDuplicated(metadata[[1]])) {
  stop("Duplicate patient IDs found in metadata.")
}

# ============================================================
# EXCLUDE THE THREE PATIENTS FROM BOTH DATASETS
# ============================================================

excluded_from_protein_data <- intersect(
  exclude_samples,
  protein_data$Sample
)
excluded_from_metadata <- intersect(
  exclude_samples,
  metadata[[1]]
)

protein_data <- protein_data[
  !(protein_data$Sample %in% exclude_samples),
  ,
  drop = FALSE
]

metadata <- metadata[
  !(metadata[[1]] %in% exclude_samples),
  ,
  drop = FALSE
]

message(
  "Excluded from protein data: ",
  if (length(excluded_from_protein_data) > 0) {
    paste(excluded_from_protein_data, collapse = ", ")
  } else {
    "none found"
  }
)

message(
  "Excluded from metadata: ",
  if (length(excluded_from_metadata) > 0) {
    paste(excluded_from_metadata, collapse = ", ")
  } else {
    "none found"
  }
)

# Verify exclusions were removed from both data frames.
stopifnot(
  !any(exclude_samples %in% protein_data$Sample),
  !any(exclude_samples %in% metadata[[1]])
)

# ============================================================
# MATCH SAMPLES
# ============================================================

protein_patient_ids <- protein_data$Sample
metadata_patient_ids <- trimws(as.character(metadata[[1]]))

missing_from_metadata <- setdiff(
  protein_patient_ids,
  metadata_patient_ids
)
missing_from_protein_data <- setdiff(
  metadata_patient_ids,
  protein_patient_ids
)

if (length(missing_from_metadata) > 0) {
  stop(
    "These patient IDs in the protein data are missing from metadata: ",
    paste(missing_from_metadata, collapse = ", ")
  )
}

if (length(missing_from_protein_data) > 0) {
  stop(
    "These patient IDs in metadata are missing from the protein data: ",
    paste(missing_from_protein_data, collapse = ", ")
  )
}

model_metadata <- metadata[
  match(protein_patient_ids, metadata_patient_ids),
  ,
  drop = FALSE
]

protein_columns <- setdiff(names(protein_data), "Sample")

if (length(protein_columns) < 2) {
  stop("Fewer than two protein columns were found in the protein data.")
}

protein_values <- protein_data[, protein_columns, drop = FALSE]

protein_values[] <- lapply(
  protein_values,
  function(x) as.numeric(as.character(x))
)

rownames(protein_values) <- protein_patient_ids

X <- as.matrix(protein_values)

stopifnot(
  identical(rownames(X), protein_patient_ids),
  identical(rownames(X), trimws(as.character(model_metadata[[1]]))),
  !any(exclude_samples %in% rownames(X)),
  !any(exclude_samples %in% model_metadata[[1]]),
  is.numeric(X)
)

Y <- factor(
  model_metadata$group,
  levels = c("Control", "Dysferlin")
)

stopifnot(
  !anyNA(Y),
  all(table(Y) >= 10),
  nrow(X) == length(Y)
)

keep_proteins <- apply(
  X,
  2,
  function(x) all(is.finite(x)) && sd(x) > 0
)

X <- X[, keep_proteins, drop = FALSE]

stopifnot(ncol(X) >= 10)

print(table(Y))

plot_groups <- factor(
  ifelse(Y == "Control", "Control", "Dysferlinopathy"),
  levels = c("Control", "Dysferlinopathy")
)

# ============================================================
# sPLS-DA TUNING
# ============================================================

protein.keepX <- c(
  2, 4, 5, 6, 7, 8, 10,
  seq(15, 50, 5),
  seq(60, 150, 10),
  seq(200, 1000, 50),
  1001
)

protein.keepX <- protein.keepX[protein.keepX <= ncol(X)]

if (length(protein.keepX) == 0) {
  stop("No candidate keepX values are available for tuning.")
}

set.seed(123)

tune.plsda_all <- mixOmics::tune.splsda(
  X = X,
  Y = Y,
  ncomp = 5,
  test.keepX = protein.keepX,
  validation = "Mfold",
  folds = 10,
  nrepeat = 20,
  dist = "max.dist",
  progressBar = TRUE
)

print(tune.plsda_all$choice.ncomp$ncomp)
print(tune.plsda_all$choice.keepX)
plot(tune.plsda_all)

png(file.path(output_dir, "Protein_tuning_plot.png"),
    width = 2400, height = 1800, res = 300)
plot(tune.plsda_all)
dev.off()


optimal_ncomp <- 2L
optimal_keepX <- as.integer(
  tune.plsda_all$choice.keepX[seq_len(optimal_ncomp)]
)

if (length(optimal_keepX) < 2 || anyNA(optimal_keepX)) {
  stop("Tuning did not return keepX values for Components 1 and 2.")
}

cat(
  "Unrestricted optimal signature [Component 1:Component 2:...]: ",
  paste(optimal_keepX, collapse = ":"),
  "\n",
  sep = ""
)

model_all <- mixOmics::splsda(
  X = X,
  Y = Y,
  ncomp = optimal_ncomp,
  keepX = optimal_keepX
)

selected_all_by_component <- lapply(seq_len(optimal_ncomp), function(comp) {
  mixOmics::selectVar(model_all, comp = comp)$name
})

names(selected_all_by_component) <- paste0(
  "Component ",
  seq_len(optimal_ncomp)
)

selected_all <- unique(
  unlist(selected_all_by_component[seq_len(2)], use.names = FALSE)
)

if (length(selected_all) != 14) {
  stop(
    "The unrestricted optimal from Components 1 and 2 contains ",
    length(selected_all),
    " unique proteins; expected 14. Check the component selections."
  )
}

# Tune Component 2 while fixing Component 1 at the requested size.
tune_fixed_component1 <- function(k) {
  set.seed(123)
  
  mixOmics::tune.splsda(
    X = X,
    Y = Y,
    ncomp = 2,
    test.keepX = protein.keepX,
    already.tested.X = k,
    validation = "Mfold",
    folds = 10,
    nrepeat = 20,
    dist = "max.dist",
    progressBar = TRUE
  )
}

tune.plsda_10 <- tune_fixed_component1(10)
print(tune.plsda_10$choice.ncomp$ncomp)
print(tune.plsda_10$choice.keepX[1:2])
plot(tune.plsda_10)

tune.plsda_7 <- tune_fixed_component1(7)
print(tune.plsda_7$choice.ncomp$ncomp)
print(tune.plsda_7$choice.keepX[1:2])
plot(tune.plsda_7)

tune.plsda_5 <- tune_fixed_component1(5)
print(tune.plsda_5$choice.ncomp$ncomp)
print(tune.plsda_5$choice.keepX[1:2])
plot(tune.plsda_5)

tune.plsda_2 <- tune_fixed_component1(2)
print(tune.plsda_2$choice.ncomp$ncomp)
print(tune.plsda_2$choice.keepX[1:2])
plot(tune.plsda_2)

keepX_10 <- c(10, as.integer(tune.plsda_10$choice.keepX[2]))
keepX_7 <- c(7, as.integer(tune.plsda_7$choice.keepX[2]))
keepX_5 <- c(5, as.integer(tune.plsda_5$choice.keepX[2]))
keepX_2 <- c(2, as.integer(tune.plsda_2$choice.keepX[2]))

model_10 <- mixOmics::splsda(
  X = X, Y = Y, ncomp = 2, keepX = keepX_10
)
model_7 <- mixOmics::splsda(
  X = X, Y = Y, ncomp = 2, keepX = keepX_7
)
model_5 <- mixOmics::splsda(
  X = X, Y = Y, ncomp = 2, keepX = keepX_5
)
model_2 <- mixOmics::splsda(
  X = X, Y = Y, ncomp = 2, keepX = keepX_2
)

selected_10 <- mixOmics::selectVar(model_10, comp = 1)$name
selected_7 <- mixOmics::selectVar(model_7, comp = 1)$name
selected_5 <- mixOmics::selectVar(model_5, comp = 1)$name
selected_2 <- mixOmics::selectVar(model_2, comp = 1)$name

stopifnot(
  length(selected_10) == 10,
  length(selected_7) == 7,
  length(selected_5) == 5,
  length(selected_2) == 2
)

signatures <- list(
  "Unrestricted optimal" = selected_all,
  "10 proteins on Component 1" = selected_10,
  "7 proteins on Component 1" = selected_7,
  "5 proteins on Component 1" = selected_5,
  "2 proteins on Component 1" = selected_2
)

print(signatures)



# ============================================================
# sPLS-DA CROSS-VALIDATED PERFORMANCE (Fig 2F-G)
# ============================================================
#
# perf() runs 10-fold CV repeated 20 times: in every fold the sPLS-DA,
# including the selection of the proteins, is refitted on the training
# samples and predicts the held-out samples. All performance values come
# from perf(): BER, sensitivity and specificity (max.dist) and AUC
# (auc = TRUE), as means (and SD) over the 20 repeats.

cv_models <- list("Unrestricted optimal" = model_all)
for (k in c(10, 7, 5, 2)) {
  cv_models[[paste(k, "proteins on Component 1")]] <-
    mixOmics::splsda(X = X, Y = Y, ncomp = 1, keepX = k)
}
stopifnot(identical(names(cv_models), names(signatures)))
for (nm in names(cv_models)[-1]) {
  stopifnot(setequal(
    mixOmics::selectVar(cv_models[[nm]], comp = 1)$name,
    signatures[[nm]]
  ))
}

# Component at which each model's performance is read.
cv_comp <- c(optimal_ncomp, 1, 1, 1, 1)
names(cv_comp) <- names(cv_models)

cv_perf <- lapply(cv_models, function(model) {
  mixOmics::perf(
    model,
    dist = "max.dist",
    validation = "Mfold",
    folds = cv_folds,
    nrepeat = cv_nrepeat,
    auc = TRUE,
    seed = cv_seed
  )
})

# ------------------------------------------------------------
# Performance (Fig 2F)
# ------------------------------------------------------------
cv_results <- do.call(rbind, lapply(names(cv_perf), function(nm) {
  pf <- cv_perf[[nm]]
  comp <- paste0("comp", cv_comp[[nm]])
  class_error <- pf$error.rate.class$max.dist[, comp]

  data.frame(
    Model = nm,
    N_proteins = length(signatures[[nm]]),
    Signature_proteins = paste(clean_protein_names(signatures[[nm]]), collapse = ", "),
    BER_percent = 100 * pf$error.rate$BER[comp, "max.dist"],
    BER_SD_percent = 100 * pf$error.rate.sd$BER[comp, "max.dist"],
    Sensitivity_percent = 100 * (1 - class_error[["Dysferlin"]]),
    Specificity_percent = 100 * (1 - class_error[["Control"]]),
    AUC = pf$auc[[comp]][["AUC.mean"]],
    AUC_SD = pf$auc[[comp]][["AUC.sd"]]
  )
}))
print(cv_results)

# ------------------------------------------------------------
# Proteins selected during CV
# ------------------------------------------------------------
# Proteins are reselected in each of the cv_folds x cv_nrepeat training sets.
#   Selection_frequency: every protein selected at least once, with the
#     fraction of training sets that selected it.
#   Selection_summary: Same_in_every_training_set = TRUE means every training
#     set selected exactly the proteins selected on all samples
#     (e.g. MYH7 and CAPN3 for the 2-protein model).
cv_selection <- list()
cv_selection_summary <- list()

for (nm in names(cv_perf)) {
  for (comp in seq_len(cv_comp[[nm]])) {
    freq <- cv_perf[[nm]]$features$stable[[paste0("comp", comp)]]
    all_samples <- mixOmics::selectVar(cv_models[[nm]], comp = comp)$name

    cv_selection[[length(cv_selection) + 1]] <- data.frame(
      Model = nm,
      Component = comp,
      Protein = clean_protein_names(names(freq)),
      Selected_on_all_samples = names(freq) %in% all_samples,
      Selection_frequency = as.numeric(freq)
    )

    cv_selection_summary[[length(cv_selection_summary) + 1]] <- data.frame(
      Model = nm,
      Component = comp,
      keepX = length(all_samples),
      Selected_on_all_samples = paste(clean_protein_names(all_samples), collapse = ", "),
      Same_in_every_training_set = isTRUE(all(freq[all_samples] == 1)),
      Other_proteins_selected_in_CV = paste(
        clean_protein_names(setdiff(names(freq), all_samples)),
        collapse = ", "
      )
    )
  }
}

cv_selection <- do.call(rbind, cv_selection)
cv_selection_summary <- do.call(rbind, cv_selection_summary)
print(cv_selection_summary)

# ------------------------------------------------------------
# ROC curves (Fig 2G)
# ------------------------------------------------------------
# Held-out predicted values from perf(): for each model, the ROC curves of
# the 20 repeats are averaged (mean sensitivity at each 1 - specificity).
# pROC is only used to get the curve points; the AUC in the legend is the
# perf() AUC.
fpr_grid <- seq(0, 1, length.out = sum(Y == "Control") + 1)

roc_data <- do.call(rbind, lapply(names(cv_perf), function(nm) {
  comp <- paste0("comp", cv_comp[[nm]])
  predicted <- cv_perf[[nm]]$predict[[comp]][, "Dysferlin", ]  # samples x repeats

  sensitivity <- apply(predicted, 2, function(score) {
    roc <- pROC::roc(Y, score, levels = c("Control", "Dysferlin"),
                     direction = "<", quiet = TRUE)
    stats::approx(1 - roc$specificities, roc$sensitivities,
                  xout = fpr_grid, ties = max)$y
  })

  data.frame(
    FPR = c(0, fpr_grid),
    Sensitivity = c(0, rowMeans(sensitivity)),
    Model = nm
  )
}))

roc_data$Model <- factor(roc_data$Model, levels = names(roc_colours))

roc_labels <- setNames(
  paste0(cv_results$Model, " (AUC = ", sprintf("%.3f", cv_results$AUC), ")"),
  cv_results$Model
)

# Plot layout unchanged from the previous logistic regression ROC plot.
roc_plot <- ggplot(
  roc_data,
  aes(x = FPR, y = Sensitivity, colour = Model, group = Model)
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "grey65"
  ) +
  geom_path(linewidth = 1.5) +
  scale_colour_manual(
    values = roc_colours,
    breaks = names(roc_colours),
    labels = roc_labels[names(roc_colours)],
    drop = FALSE
  ) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    expand = expansion(add = 0.03)
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    expand = expansion(add = 0.03)
  ) +
  coord_fixed() +
  labs(
    x = "1 − Specificity",
    y = "Sensitivity",
    colour = NULL
  ) +
  plot_theme +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 14),
    axis.title = element_text(size = 20)
  ) +
  guides(colour = guide_legend(ncol = 1))

print(roc_plot)

ggsave(
  output_file("ROC_sPLSDA_CV_unrestricted_and_fixed_Component1_signatures", "png"),
  plot = roc_plot,
  width = 7,
  height = 8,
  units = "in",
  dpi = 300,
  bg = "white"
)

# ------------------------------------------------------------
# Export
# ------------------------------------------------------------
writexl::write_xlsx(
  list(
    Performance = cv_results,
    Selection_summary = cv_selection_summary,
    Selection_frequency = cv_selection,
    Signature_selection_tuning = data.frame(
      Component = seq_along(optimal_keepX),
      Selected_keepX = optimal_keepX
    )
  ),
  output_file("sPLSDA_CV_performance_results", "xlsx")
)

message("Plots and results exported to: ", normalizePath(output_dir))


# ============================================================
# PERFORMANCE RESULTS (Fig 2F table)
# cross-validated results (cv_results, mean across the 20 repeats) 
# ============================================================

protein_counts <- sort(
  lengths(signatures),
  decreasing = TRUE
)

performance_results <- do.call(
  rbind,
  lapply(names(protein_counts), function(model_name) {
    cv_row <- cv_results[cv_results$Model == model_name, , drop = FALSE]
    stopifnot(nrow(cv_row) == 1)

    data.frame(
      Model = if (model_name == "Unrestricted optimal") "Unrestricted optimal" else paste0(protein_counts[[model_name]], "-protein"),
      N_proteins = protein_counts[[model_name]],
      Signature_proteins = paste(
        clean_protein_names(signatures[[model_name]]),
        collapse = ", "
      ),
      BER = cv_row$BER_percent,
      Sensitivity = cv_row$Sensitivity_percent,
      Specificity = cv_row$Specificity_percent,
      AUC = cv_row$AUC
    )
  })
)

rownames(performance_results) <- NULL

# Table formatting settings
table_font_size <- 24
table_font_family <- "Arial"
signature_wrap_width <- 28

# Confirm the columns this version of performance_results contains
required_columns <- c(
  "Model",
  "N_proteins",
  "Signature_proteins",
  "BER",
  "Sensitivity",
  "Specificity",
  "AUC"
)

missing_columns <- setdiff(required_columns, names(performance_results))

if (length(missing_columns) > 0) {
  stop(
    "Missing column(s) in performance_results: ",
    paste(missing_columns, collapse = ", "),
    "\nAvailable columns: ",
    paste(names(performance_results), collapse = ", ")
  )
}

table_results <- performance_results[
  order(as.numeric(performance_results[["N_proteins"]]), decreasing = TRUE),
  ,
  drop = FALSE
]

table_data <- data.frame(
  Model = table_results[["Model"]],
  "Signature proteins" = vapply(
    seq_len(nrow(table_results)),
    function(i) {
      paste(
        strwrap(
          as.character(table_results[["Signature_proteins"]][i]),
          width = signature_wrap_width
        ),
        collapse = "\n"
      )
    },
    character(1)
  ),
  "BER\n(%)" = sprintf("%.2f", as.numeric(table_results[["BER"]])),
  "Sensitivity\n(%)" = sprintf("%.1f", as.numeric(table_results[["Sensitivity"]])),
  "Specificity\n(%)" = sprintf("%.1f", as.numeric(table_results[["Specificity"]])),
  AUC = sprintf("%.3f", as.numeric(table_results[["AUC"]])),
  check.names = FALSE
)

performance_table <- gridExtra::tableGrob(
  table_data,
  rows = NULL,
  theme = gridExtra::ttheme_minimal(
    base_size = table_font_size,
    base_family = table_font_family,
    padding = grid::unit(c(6, 2), "mm"),
    colhead = list(
      fg_params = list(fontface = "bold", hjust = 0.5, vjust = 0.5, x = 0.5, y = 0.5),
      bg_params = list(fill = "grey93", col = NA)
    ),
    core = list(
      fg_params = list(hjust = 0.5, vjust = 0.5, x = 0.5, y = 0.5, lineheight = 1.15),
      bg_params = list(fill = "white", col = NA)
    )
  )
)

performance_table$heights <-
  performance_table$heights + grid::unit(6, "mm")

for (i in seq_len(nrow(performance_table))) {
  performance_table <- gtable::gtable_add_grob(
    performance_table,
    grobs = grid::segmentsGrob(
      x0 = grid::unit(0, "npc"),
      x1 = grid::unit(1, "npc"),
      y0 = grid::unit(0, "npc"),
      y1 = grid::unit(0, "npc"),
      gp = grid::gpar(col = "grey50", lwd = 1.5)
    ),
    t = i,
    b = i,
    l = 1,
    r = ncol(performance_table),
    z = Inf,
    clip = "off",
    name = paste0("row_separator_", i)
  )
}

export_width <- grid::convertWidth(
  sum(performance_table$widths),
  "in",
  valueOnly = TRUE
) + 0.4

export_height <- grid::convertHeight(
  sum(performance_table$heights),
  "in",
  valueOnly = TRUE
) + 0.4

grid::grid.newpage()
grid::grid.draw(performance_table)

# file name now says sPLSDA_CV.
table_file <- output_file("Protein_model_performance_table_sPLSDA_CV", "png")

ragg::agg_png(
  filename = table_file,
  width = export_width,
  height = export_height,
  units = "in",
  res = 300,
  background = "white"
)

grid::grid.newpage()
grid::grid.draw(performance_table)
grDevices::dev.off()

message("Performance table saved to: ", normalizePath(table_file))

# ============================================================
# INDIVIDUAL PROTEIN ROC CURVES
# ============================================================

individual_roc_dir <- file.path(
  output_dir,
  "Individual_ROC_Optimised_Signature"
)

dir.create(
  individual_roc_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

selected_optimised <- unique(as.character(selected_all))

stopifnot(
  length(selected_optimised) > 0,
  !anyNA(selected_optimised),
  !anyDuplicated(selected_optimised),
  all(selected_optimised %in% colnames(X)),
  nrow(X) == length(Y),
  !anyNA(Y),
  all(as.character(Y) %in% c("Control", "Dysferlin")),
  !any(
    rownames(X) %in% c(
      "Dysferlin_6_Male",
      "Dysferlin_160_Male",
      "Dysferlin_33_Male"
    )
  )
)

# Create display labels for protein names.
individual_roc_labels <- clean_protein_names(selected_optimised)

# Use original IDs if cleaned labels are duplicated.
if (anyDuplicated(individual_roc_labels)) {
  individual_roc_labels <- selected_optimised
}

individual_roc_colour_values <- c(
  "#E6194B",  # Crimson
  "#0072FF",  # Bright blue
  "#F032E6",  # Magenta
  "#FF8C00",  # Orange
  "#00BFFF",  # Deep sky blue
  "#9B19F5",  # Purple
  "#FFD700",  # Gold
  "#3F51B5",  # Indigo
  "#FF1493",  # Deep pink
  "#009E73",  # Teal green
  "darkturquoise",  # Violet
  "#FF4F81",  # Pink
  "#6A5ACD",  # Slate blue
  "#B0005A"   # Raspberry
)

individual_roc_colours <- setNames(
  individual_roc_colour_values,
  selected_optimised
)

if (length(selected_optimised) > length(individual_roc_colour_values)) {
  stop(
    "The palette has ",
    length(individual_roc_colour_values),
    " colours but selected_all contains ",
    length(selected_optimised),
    " proteins. Add more colours to individual_roc_colour_values."
  )
}

individual_roc_colours <- stats::setNames(
  individual_roc_colour_values[seq_along(selected_optimised)],
  selected_optimised
)

individual_roc_theme <- ggplot2::theme_classic(base_size = 18) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(
      size = 20,
      face = "bold",
      hjust = 0.5
    ),
    axis.text = ggplot2::element_text(colour = "black"),
    axis.line = ggplot2::element_line(linewidth = 0.7),
    legend.title = ggplot2::element_blank(),
    legend.text = ggplot2::element_text(size = 12),
    plot.margin = ggplot2::margin(12, 16, 12, 12)
  )

individual_roc_objects <- list()
individual_roc_data <- list()
individual_auc_results <- list()

# ============================================================
# CALCULATE AND EXPORT EACH PROTEIN'S ROC CURVE
# ============================================================

for (j in seq_along(selected_optimised)) {
  
  protein <- selected_optimised[j]
  protein_label <- individual_roc_labels[j]
  
  abundance <- as.numeric(X[, protein])
  valid <- is.finite(abundance) & !is.na(Y)
  
  abundance_valid <- abundance[valid]
  
  response <- factor(
    as.character(Y[valid]),
    levels = c("Control", "Dysferlin")
  )
  
  if (any(table(response) < 2)) {
    stop("Fewer than two usable samples per group for: ", protein)
  }
  
  median_control <- median(abundance_valid[response == "Control"])
  median_dysferlin <- median(abundance_valid[response == "Dysferlin"])
  
  roc_direction <- if (median_dysferlin >= median_control) "<" else ">"
  
  roc_object <- pROC::roc(
    response = response,
    predictor = abundance_valid,
    levels = c("Control", "Dysferlin"),
    direction = roc_direction,
    quiet = TRUE
  )
  
  auc_value <- as.numeric(pROC::auc(roc_object))
  
  curve_data <- data.frame(
    FPR = rev(1 - roc_object$specificities),
    Sensitivity = rev(roc_object$sensitivities),
    Protein = protein
  )
  
  individual_roc_objects[[protein]] <- roc_object
  individual_roc_data[[protein]] <- curve_data
  
  individual_auc_results[[protein]] <- data.frame(
    Protein = protein,
    Label = protein_label,
    AUC = auc_value,
    N_Control = sum(response == "Control"),
    N_Dysferlin = sum(response == "Dysferlin"),
    Direction = if (roc_direction == "<") {
      "Higher abundance predicts Dysferlin"
    } else {
      "Lower abundance predicts Dysferlin"
    },
    stringsAsFactors = FALSE
  )
  
  individual_plot <- ggplot2::ggplot(
    curve_data,
    ggplot2::aes(FPR, Sensitivity)
  ) +
    ggplot2::geom_abline(
      slope = 1,
      intercept = 0,
      linetype = "dashed",
      colour = "grey65",
      linewidth = 0.6
    ) +
    ggplot2::geom_path(
      colour = individual_roc_colours[[protein]],
      linewidth = 1.5
    ) +
    ggplot2::annotate(
      "text",
      x = 0.97,
      y = 0.08,
      label = paste0("AUC = ", sprintf("%.3f", auc_value)),
      hjust = 1,
      size = 5.5
    ) +
    ggplot2::scale_x_continuous(
      breaks = seq(0, 1, 0.2),
      expand = ggplot2::expansion(mult = 0, add = 0)
    ) +
    ggplot2::scale_y_continuous(
      breaks = seq(0, 1, 0.2),
      expand = ggplot2::expansion(mult = 0, add = 0)
    ) +
    ggplot2::coord_fixed(
      xlim = c(-0.08, 1.08),
      ylim = c(-0.08, 1.08),
      expand = FALSE,
      clip = "off"
    ) +
    ggplot2::labs(
      title = protein_label,
      subtitle = "Apparent ROC; protein selected using the full dataset",
      x = "1 − Specificity",
      y = "Sensitivity"
    ) +
    individual_roc_theme
  
  safe_label <- gsub(
    "[^A-Za-z0-9_-]",
    "_",
    protein_label
  )
  
  ggplot2::ggsave(
    filename = file.path(
      individual_roc_dir,
      paste0("ROC_", sprintf("%02d", j), "_", safe_label, ".png")
    ),
    plot = individual_plot,
    width = 6,
    height = 6,
    units = "in",
    dpi = 300,
    bg = "white"
  )
}

individual_auc_table <- do.call(
  rbind,
  individual_auc_results
)
rownames(individual_auc_table) <- NULL

combined_roc_data <- do.call(
  rbind,
  individual_roc_data
)
rownames(combined_roc_data) <- NULL

combined_roc_data$Protein <- factor(
  combined_roc_data$Protein,
  levels = selected_optimised
)

combined_roc_labels <- stats::setNames(
  paste0(
    individual_auc_table$Label,
    " (AUC = ",
    sprintf("%.3f", individual_auc_table$AUC),
    ")"
  ),
  individual_auc_table$Protein
)

# ============================================================
# COMBINED ROC PLOT
# ============================================================

combined_individual_roc_plot <- ggplot2::ggplot(
  combined_roc_data,
  ggplot2::aes(
    FPR,
    Sensitivity,
    colour = Protein,
    group = Protein
  )
) +
  ggplot2::geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "grey65",
    linewidth = 0.6
  ) +
  ggplot2::geom_path(
    linewidth = 1.2,
    alpha = 0.9
  ) +
  ggplot2::scale_colour_manual(
    values = individual_roc_colours,
    breaks = selected_optimised,
    labels = combined_roc_labels[selected_optimised]
  ) +
  ggplot2::scale_x_continuous(
    breaks = seq(0, 1, 0.2),
    expand = ggplot2::expansion(mult = 0, add = 0)
  ) +
  ggplot2::scale_y_continuous(
    breaks = seq(0, 1, 0.2),
    expand = ggplot2::expansion(mult = 0, add = 0)
  ) +
  ggplot2::coord_fixed(
    xlim = c(-0.08, 1.08),
    ylim = c(-0.08, 1.08),
    expand = FALSE,
    clip = "off"
  ) +
  ggplot2::labs(
    title = "Individual protein ROC curves",
    subtitle = NULL,
    x = "1 − Specificity",
    y = "Sensitivity",
    colour = NULL
  ) +
  individual_roc_theme +
  ggplot2::theme(
    axis.title = ggplot2::element_text(size = 12),
    axis.text = ggplot2::element_text(size = 10),
    legend.position = "right",
    legend.text = ggplot2::element_text(size = 12),
    legend.key.width = grid::unit(0.7, "cm"),
    legend.key.height = grid::unit(0.45, "cm")
  ) +
  ggplot2::guides(
    colour = ggplot2::guide_legend(
      ncol = 1,
      byrow = TRUE
    )
  )

print(combined_individual_roc_plot)

ggplot2::ggsave(
  filename = file.path(
    individual_roc_dir,
    "ROC_all_optimised_signature_proteins.png"
  ),
  plot = combined_individual_roc_plot,
  width = 6,
  height = 4,
  units = "in",
  dpi = 300,
  bg = "white"
)

utils::write.csv(
  individual_auc_table,
  file = file.path(
    individual_roc_dir,
    "Individual_protein_ROC_AUC_summary.csv"
  ),
  row.names = FALSE
)

message(
  "Exported individual ROC plots, combined ROC plot, and AUC table to: ",
  normalizePath(individual_roc_dir)
)

# ============================================================
# PROTEIN–PROTEIN CORRELATION HEATMAP
# ============================================================

if (!requireNamespace("reshape2", quietly = TRUE)) {
  stop("Install the 'reshape2' package to create the correlation heatmap.")
}

correlation_proteins <- unique(as.character(selected_all))

if (length(correlation_proteins) < 2L) {
  stop("The unrestricted optimal signature must contain at least two proteins.")
}

missing_signature_proteins <- setdiff(correlation_proteins, colnames(X))
if (length(missing_signature_proteins) > 0L) {
  stop(
    "These unrestricted signature proteins are missing from X: ",
    paste(missing_signature_proteins, collapse = ", ")
  )
}

# X and Y contain both Control and Dysferlin samples. The earlier analysis
# has already removed the excluded samples.
correlation_data <- X[, correlation_proteins, drop = FALSE]

if (nrow(correlation_data) != length(Y)) {
  stop("The rows of X do not match the group labels in Y.")
}

# Calculate pairwise Spearman correlations and unadjusted two-sided P values.
n_proteins <- length(correlation_proteins)

rho_matrix <- matrix(
  NA_real_,
  nrow = n_proteins,
  ncol = n_proteins,
  dimnames = list(correlation_proteins, correlation_proteins)
)

p_matrix <- matrix(
  NA_real_,
  nrow = n_proteins,
  ncol = n_proteins,
  dimnames = list(correlation_proteins, correlation_proteins)
)

n_matrix <- matrix(
  0L,
  nrow = n_proteins,
  ncol = n_proteins,
  dimnames = list(correlation_proteins, correlation_proteins)
)

for (i in seq_len(n_proteins)) {
  for (j in seq_len(n_proteins)) {
    x <- as.numeric(correlation_data[, i])
    y <- as.numeric(correlation_data[, j])
    
    keep <- is.finite(x) & is.finite(y)
    x <- x[keep]
    y <- y[keep]
    
    n_matrix[i, j] <- length(x)
    
    if (
      length(x) >= 3L &&
      length(unique(x)) > 1L &&
      length(unique(y)) > 1L
    ) {
      test <- suppressWarnings(
        stats::cor.test(
          x,
          y,
          method = "spearman",
          alternative = "two.sided",
          exact = FALSE
        )
      )
      
      rho_matrix[i, j] <- unname(test$estimate)
      p_matrix[i, j] <- test$p.value
    }
  }
}

# Convert the correlation matrix to long format.
correlation_plot_data <- reshape2::melt(
  rho_matrix,
  varnames = c("Protein_1", "Protein_2"),
  value.name = "Spearman_rho"
)

row_index <- match(
  as.character(correlation_plot_data$Protein_1),
  correlation_proteins
)
column_index <- match(
  as.character(correlation_plot_data$Protein_2),
  correlation_proteins
)

upper_triangle <- upper.tri(rho_matrix, diag = TRUE)

keep_upper_triangle <- upper_triangle[
  cbind(row_index, column_index)
]

correlation_plot_data <- correlation_plot_data[
  keep_upper_triangle,
  ,
  drop = FALSE
]

plot_row_index <- match(
  as.character(correlation_plot_data$Protein_1),
  correlation_proteins
)
plot_column_index <- match(
  as.character(correlation_plot_data$Protein_2),
  correlation_proteins
)

correlation_plot_data$P_value <- p_matrix[
  cbind(plot_row_index, plot_column_index)
]

correlation_plot_data$N <- n_matrix[
  cbind(plot_row_index, plot_column_index)
]

correlation_plot_data$Coefficient <- ifelse(
  is.finite(correlation_plot_data$Spearman_rho),
  sprintf("%.2f", correlation_plot_data$Spearman_rho),
  "NA"
)

correlation_plot_data$Star <- ifelse(
  is.finite(correlation_plot_data$P_value) &
    correlation_plot_data$P_value < 0.05,
  "*",
  ""
)

correlation_display_names <- clean_protein_names(correlation_proteins)

if (anyDuplicated(correlation_display_names)) {
  correlation_display_names <- correlation_proteins
}

correlation_plot_data$Protein_1_label <- factor(
  correlation_display_names[
    match(
      as.character(correlation_plot_data$Protein_1),
      correlation_proteins
    )
  ],
  levels = correlation_display_names
)

correlation_plot_data$Protein_2_label <- factor(
  correlation_display_names[
    match(
      as.character(correlation_plot_data$Protein_2),
      correlation_proteins
    )
  ],
  levels = correlation_display_names
)

protein_correlation_heatmap <- ggplot2::ggplot(
  correlation_plot_data,
  ggplot2::aes(
    x = Protein_1_label,
    y = Protein_2_label,
    fill = Spearman_rho
  )
) +
  ggplot2::geom_tile(
    colour = "white",
    linewidth = 0.5
  ) +
  ggplot2::geom_text(
    ggplot2::aes(label = Coefficient),
    size = 3.2,
    colour = "black"
  ) +
  ggplot2::geom_text(
    ggplot2::aes(label = Star),
    size = 5.5,
    nudge_y = 0.22,
    colour = "black"
  ) +
  ggplot2::scale_fill_gradient2(
    low = "#2D5685",
    mid = "white",
    high = "#A83232",
    midpoint = 0,
    limits = c(-1, 1),
    breaks = c(-1, -0.5, 0, 0.5, 1),
    na.value = "grey85",
    name = "Spearman rho"
  ) +
  ggplot2::scale_x_discrete(
    limits = correlation_display_names,
    drop = FALSE
  ) +
  ggplot2::scale_y_discrete(
    limits = rev(correlation_display_names),
    labels = correlation_display_names,
    drop = FALSE
  ) +
  ggplot2::coord_fixed() +
  ggplot2::labs(
    title = "Protein–protein correlations",
    subtitle = paste0(
      "n = ",
      nrow(correlation_data),
      " samples"
    ),
    x = NULL,
    y = NULL,
    caption = "* Unadjusted P < 0.05"
  ) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(
    panel.grid = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(
      face = "bold",
      hjust = 0.5,
      size = 16
    ),
    plot.subtitle = ggplot2::element_text(hjust = 0.5),
    axis.text.x = ggplot2::element_text(
      angle = 45,
      hjust = 1,
      size = 14,
      colour = "black"
    ),
    axis.text.y = ggplot2::element_text(colour = "black", size = 14),
    legend.title = ggplot2::element_text(size = 10),
    plot.caption = ggplot2::element_text(size = 9, hjust = 1),
    plot.margin = ggplot2::margin(10, 12, 10, 10)
  )

print(protein_correlation_heatmap)

correlation_heatmap_file <- output_file(
  "Unrestricted_optimal_protein_protein_correlations_both_groups_bottom_left",
  "png"
)

ggplot2::ggsave(
  filename = correlation_heatmap_file,
  plot = protein_correlation_heatmap,
  width = max(7, 0.4 * n_proteins + 3),
  height = max(6, 0.4 * n_proteins + 2),
  units = "in",
  dpi = 300,
  bg = "white"
)

writexl::write_xlsx(
  list(
    Spearman_rho = data.frame(
      Protein = correlation_proteins,
      as.data.frame(rho_matrix, check.names = FALSE),
      check.names = FALSE
    ),
    P_values = data.frame(
      Protein = correlation_proteins,
      as.data.frame(p_matrix, check.names = FALSE),
      check.names = FALSE
    ),
    Pairwise_N = data.frame(
      Protein = correlation_proteins,
      as.data.frame(n_matrix, check.names = FALSE),
      check.names = FALSE
    ),
    Samples_included = data.frame(
      Sample = rownames(correlation_data),
      Group = as.character(Y)
    )
  ),
  output_file(
    "Unrestricted_optimal_protein_protein_correlations_both_groups",
    "xlsx"
  )
)

message(
  "Protein–protein correlation heatmap saved to: ",
  normalizePath(correlation_heatmap_file)
)

# ============================================================
# UNRESTRICTED sPLS-DA COMPONENT WEIGHTING PLOTS
# ============================================================

component_colours <- c(
  "Component 1" = "#9955DD",
  "Component 2" = "#FF7700"
)

make_component_weight_plot <- function(component_number) {
  component_name <- paste("Component", component_number)
  
  selected_proteins <- unique(as.character(
    selected_all_by_component[[component_name]]
  ))
  
  if (length(selected_proteins) == 0L) {
    stop("No selected proteins found for ", component_name, ".")
  }
  
  loading_matrix <- model_all$loadings$X
  
  if (is.null(rownames(loading_matrix)) ||
      ncol(loading_matrix) < component_number) {
    stop("Could not find the loading values for ", component_name, ".")
  }
  
  missing_proteins <- setdiff(selected_proteins, rownames(loading_matrix))
  if (length(missing_proteins) > 0L) {
    stop(
      "Selected proteins for ", component_name,
      " are missing from the loading matrix: ",
      paste(missing_proteins, collapse = ", ")
    )
  }
  
  weight_data <- data.frame(
    Protein = selected_proteins,
    Weight = abs(as.numeric(
      loading_matrix[selected_proteins, component_number]
    )),
    stringsAsFactors = FALSE
  )
  
  weight_data$Protein_label <- clean_protein_names(weight_data$Protein)
  weight_data <- weight_data[order(weight_data$Weight), , drop = FALSE]
  weight_data$Protein_label <- factor(
    weight_data$Protein_label,
    levels = weight_data$Protein_label
  )
  
  weight_plot <- ggplot2::ggplot(
    weight_data,
    ggplot2::aes(x = Protein_label, y = Weight)
  ) +
    ggplot2::geom_col(
      width = 0.75,
      fill = component_colours[[component_name]]
    ) +
    ggplot2::coord_flip() +
    ggplot2::labs(
      title = component_name,
      x = NULL,
      y = "Absolute sPLS-DA loading"
    ) +
    ggplot2::theme_classic(base_size = 14) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        size = 18, face = "bold", hjust = 0.5
      ),
      axis.title.x = ggplot2::element_text(size = 13),
      axis.text = ggplot2::element_text(size = 12, colour = "black"),
      plot.margin = ggplot2::margin(10, 15, 10, 10)
    )
  
  print(weight_plot)
  
  filename_prefix <- paste0(
    "Unrestricted_optimal_",
    gsub(" ", "_", component_name),
    "_protein_weightings"
  )
  
  ggplot2::ggsave(
    filename = output_file(filename_prefix, "png"),
    plot = weight_plot,
    width = 3.5,
    height = max(4.5, 0.22 * nrow(weight_data) + 1.5),
    dpi = 300,
    bg = "white"
  )
  
  utils::write.csv(
    weight_data[, c("Protein", "Weight"), drop = FALSE],
    file = output_file(filename_prefix, "csv"),
    row.names = FALSE
  )
  
  invisible(weight_data)
}

component_1_protein_weights <- make_component_weight_plot(1)
component_2_protein_weights <- make_component_weight_plot(2)

# ============================================================
# UNRESTRICTED COMPONENT SCORE PLOT (SIGNATURE SELECTION)
# ============================================================

# Check that the plotted group labels correspond to the model group labels.
stopifnot(
  length(plot_groups) == length(Y),
  identical(
    as.character(plot_groups),
    ifelse(Y == "Control", "Control", "Dysferlinopathy")
  )
)

# Fit a PLS-DA projection using proteins selected by the unrestricted sPLS-DA.
panel_projection <- mixOmics::plsda(
  X = X[, selected_all, drop = FALSE],
  Y = Y,
  ncomp = 2
)

scores <- data.frame(
  Sample = rownames(X),
  Component1 = panel_projection$variates$X[, 1],
  Component2 = panel_projection$variates$X[, 2],
  Group = plot_groups
)

n_comp1 <- length(selected_all_by_component[["Component 1"]])
n_comp2 <- length(selected_all_by_component[["Component 2"]])

splsda_plot <- ggplot2::ggplot(
  scores,
  ggplot2::aes(Component1, Component2, colour = Group)
) +
  ggplot2::stat_ellipse(
    ggplot2::aes(group = Group, fill = Group),
    geom = "polygon",
    type = "norm",
    level = 0.95,
    alpha = 0.3,
    colour = NA,
    show.legend = FALSE
  ) +
  ggplot2::geom_point(size = 4) +
  ggplot2::scale_colour_manual(values = group_colours) +
  ggplot2::scale_fill_manual(values = group_colours) +
  ggplot2::scale_x_continuous(
    expand = ggplot2::expansion(mult = 0.10)
  ) +
  ggplot2::scale_y_continuous(
    expand = ggplot2::expansion(mult = 0.10)
  ) +
  ggplot2::coord_cartesian(clip = "off") +
  ggplot2::labs(
    title = "Unrestricted sPLS-DA panel",
    subtitle = paste0(
      n_comp1, " proteins on Component 1; ",
      n_comp2, " proteins on Component 2"
    ),
    x = "PLS-DA component 1",
    y = "PLS-DA component 2",
    colour = NULL,
    fill = NULL
  ) +
  plot_theme

print(splsda_plot)

ggplot2::ggsave(
  output_file("sPLSDA_unrestricted_panel", "png"),
  plot = splsda_plot,
  width = 5.6,
  height = 6,
  units = "in",
  dpi = 300,
  bg = "white"
)

# ============================================================
# Figure 5 - Lipids
# sPLS-DA CROSS-VALIDATED PERFORMANCE - LIPIDS (Fig 5C-D)
# Added by Eva (2026-12-15): the whole script is new.
# ============================================================
# Fig 5C (performance table) and Fig 5D (ROC curves) for the unrestricted
# optimal lipid sPLS-DA model and the 10-, 7-, 5- and 2-lipid signatures on
# Component 1, using sPLS-DA cross-validation in mixOmics (perf(), 10-fold
# CV repeated 20 times). Same method as the proteins (Fig 2F-G) in
# "sPLSDA analysis - log regression.R".
# In every CV fold the sPLS-DA, including the selection of the lipids, is
# refitted on the training samples and predicts the held-out samples. All
# performance values come from perf(): BER, sensitivity and specificity
# (max.dist) and AUC (auc = TRUE), as means (and SD) over the 20 repeats.
#
# HOW TO RUN
#   1. Edit "SETTINGS - EDIT HERE" below.
#   2. Run the whole script (RStudio: Source).
#   3. Results are written to `output_dir`:
#        Lipid_model_performance_table_sPLSDA_CV.png   Fig 5C
#        ROC_sPLSDA_CV_lipid_signatures.png            Fig 5D
#        sPLSDA_CV_lipid_performance_results.xlsx      Performance,
#          Selection_summary, Selection_frequency (lipids selected during CV)
#
# INPUT: one Excel file, same layout as the protein data
#   - data sheet: one row per sample; a sample ID column and one column per
#     lipid, with the processed values used for the original lipid sPLS-DA
#     (log2-transformed, normalised, batch corrected);
#   - metadata sheet: sample IDs and the group of each sample.
#
# Packages (install once if needed):
#   BiocManager::install("mixOmics")   # tested with mixOmics 6.32.0
#   install.packages(c("pROC", "ggplot2", "readxl", "writexl",
#                      "gridExtra", "gtable", "ragg"))
# ============================================================

suppressPackageStartupMessages({
  library(mixOmics)
  library(pROC)
  library(ggplot2)
  library(readxl)
  library(writexl)
  library(gridExtra)
  library(grid)
  library(ragg)
})

# ============================================================
# SETTINGS - EDIT HERE
# ============================================================

input_file <- "PLSDA_batch_corrected_lipid_data.xlsx"
data_sheet <- 1               # sheet with the lipid values
metadata_sheet <- 2           # sheet with the groups
sample_column <- "Lipid"     # sample ID column in the data sheet
metadata_id_column <- 1       # sample ID column in the metadata sheet
group_column <- "group"       # group column in the metadata sheet

# Samples to exclude, as in the original lipid analysis, e.g. c("ID1", "ID2").
exclude_samples <- character(0)

# Number of lipids in the reduced signatures on Component 1.
signature_sizes <- c(10, 7, 5, 2)

cv_folds <- 10
cv_nrepeat <- 20
cv_seed <- 123

output_dir <- file.path(getwd(), "sPLSDA_CV_lipids")

# ============================================================
# END OF SETTINGS
# ============================================================

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_file <- function(prefix, extension) {
  file.path(output_dir, paste0(prefix, ".", extension))
}

# ============================================================
# IMPORT DATA
# ============================================================

lipid_data <- as.data.frame(read_excel(input_file, sheet = data_sheet), check.names = FALSE)
metadata <- as.data.frame(read_excel(input_file, sheet = metadata_sheet), check.names = FALSE)

lipid_data[[sample_column]] <- trimws(as.character(lipid_data[[sample_column]]))
metadata_ids <- trimws(as.character(metadata[[metadata_id_column]]))

lipid_data <- lipid_data[!(lipid_data[[sample_column]] %in% exclude_samples), , drop = FALSE]
sample_ids <- lipid_data[[sample_column]]
stopifnot(!anyDuplicated(sample_ids))

group <- ifelse(
  grepl("^Control_", sample_ids),
  "Control",
  ifelse(grepl("^Dysferlin_", sample_ids), "Dysferlin", NA_character_)
)

if (anyNA(group)) {
  stop("Could not determine group for: ",
       paste(sample_ids[is.na(group)], collapse = ", "))
}

Y <- factor(group, levels = c("Control", "Dysferlin"))
if (anyNA(Y)) {
  stop(
    "Groups must be 'Control' or 'Dysferlin'. Found: ",
    paste(unique(group[is.na(Y)]), collapse = ", ")
  )
}

X <- as.matrix(lipid_data[, setdiff(names(lipid_data), sample_column)])
storage.mode(X) <- "numeric"
rownames(X) <- sample_ids

# Keep lipids with no missing values and some variation (as for proteins).
X <- X[, apply(X, 2, function(x) all(is.finite(x)) && sd(x) > 0), drop = FALSE]

cat("Samples:", nrow(X), " Lipids:", ncol(X), "\n")
print(table(Y))

# ============================================================
# sPLS-DA MODELS (keepX fixed)
# ============================================================

# Tune the unrestricted lipid sPLS-DA model using the same settings as the protein code
lipid.keepX <- c(
  2, 4, 5, 6, 7, 8, 10,
  seq(15, 50, 5),
  seq(60, 150, 10),
  seq(200, 1000, 50),
  1001,
  ncol(X)
)

lipid.keepX <- lipid.keepX[lipid.keepX <= ncol(X)]

set.seed(123)

tune.splsda_lipids <- mixOmics::tune.splsda(
  X = X,
  Y = Y,
  ncomp = 5,
  test.keepX = lipid.keepX,
  validation = "Mfold",
  folds = 10,
  nrepeat = 20,
  dist = "max.dist",
  progressBar = TRUE
)

print(tune.splsda_lipids$choice.ncomp$ncomp)
print(tune.splsda_lipids$choice.keepX)

png(file.path(output_dir, "Lipid_tuning_plot.png"),
    width = 2400, height = 1800, res = 300)
plot(tune.splsda_lipids)
dev.off()

# Use the tuned keepX values for Components 1 and 2
unrestricted_keepX <- as.integer(
  tune.splsda_lipids$choice.keepX[1:2]
)

if (length(unrestricted_keepX) < 2 || anyNA(unrestricted_keepX)) {
  stop("Tuning did not return keepX values for Components 1 and 2.")
}

cat(
  "Tuned lipid keepX, Components 1 and 2: ",
  paste(unrestricted_keepX, collapse = ", "),
  "\n",
  sep = ""
)

cv_models <- list(
  "Unrestricted optimal" = splsda(X, Y, ncomp = length(unrestricted_keepX),
                                  keepX = unrestricted_keepX)
)
for (k in signature_sizes) {
  cv_models[[paste(k, "lipids on Component 1")]] <- splsda(X, Y, ncomp = 1, keepX = k)
}

# Component at which each model's performance is read.
cv_comp <- c(length(unrestricted_keepX), rep(1, length(signature_sizes)))
names(cv_comp) <- names(cv_models)

# Lipids selected on all samples.
signatures <- lapply(names(cv_models), function(nm) {
  unique(unlist(lapply(seq_len(cv_comp[[nm]]), function(comp) {
    selectVar(cv_models[[nm]], comp = comp)$name
  })))
})
names(signatures) <- names(cv_models)
print(signatures[-1])

# ============================================================
# CROSS-VALIDATION
# ============================================================

cv_perf <- lapply(cv_models, function(model) {
  perf(
    model,
    dist = "max.dist",
    validation = "Mfold",
    folds = cv_folds,
    nrepeat = cv_nrepeat,
    auc = TRUE,
    seed = cv_seed
  )
})

# ------------------------------------------------------------
# Performance (Fig 5C)
# ------------------------------------------------------------
cv_results <- do.call(rbind, lapply(names(cv_perf), function(nm) {
  pf <- cv_perf[[nm]]
  comp <- paste0("comp", cv_comp[[nm]])
  class_error <- pf$error.rate.class$max.dist[, comp]
  
  data.frame(
    Model = nm,
    N_lipids = length(signatures[[nm]]),
    Signature_lipids = paste(signatures[[nm]], collapse = ", "),
    BER_percent = 100 * pf$error.rate$BER[comp, "max.dist"],
    BER_SD_percent = 100 * pf$error.rate.sd$BER[comp, "max.dist"],
    Sensitivity_percent = 100 * (1 - class_error[["Dysferlin"]]),
    Specificity_percent = 100 * (1 - class_error[["Control"]]),
    AUC = pf$auc[[comp]][["AUC.mean"]],
    AUC_SD = pf$auc[[comp]][["AUC.sd"]]
  )
}))
print(cv_results[, names(cv_results) != "Signature_lipids"])

# ------------------------------------------------------------
# Lipids selected during CV
# ------------------------------------------------------------
# Lipids are reselected in each of the cv_folds x cv_nrepeat training sets.
#   Selection_frequency: every lipid selected at least once, with the
#     fraction of training sets that selected it.
#   Selection_summary: Same_in_every_training_set = TRUE means every training
#     set selected exactly the lipids selected on all samples
#     (e.g. LPA 20:4 and FA 13:1 for the 2-lipid model).
cv_selection <- list()
cv_selection_summary <- list()

for (nm in names(cv_perf)) {
  for (comp in seq_len(cv_comp[[nm]])) {
    freq <- cv_perf[[nm]]$features$stable[[paste0("comp", comp)]]
    all_samples <- selectVar(cv_models[[nm]], comp = comp)$name
    
    cv_selection[[length(cv_selection) + 1]] <- data.frame(
      Model = nm,
      Component = comp,
      Lipid = names(freq),
      Selected_on_all_samples = names(freq) %in% all_samples,
      Selection_frequency = as.numeric(freq)
    )
    
    cv_selection_summary[[length(cv_selection_summary) + 1]] <- data.frame(
      Model = nm,
      Component = comp,
      keepX = length(all_samples),
      Selected_on_all_samples = paste(all_samples, collapse = ", "),
      Same_in_every_training_set = isTRUE(all(freq[all_samples] == 1)),
      Other_lipids_selected_in_CV = paste(setdiff(names(freq), all_samples), collapse = ", ")
    )
  }
}

cv_selection <- do.call(rbind, cv_selection)
cv_selection_summary <- do.call(rbind, cv_selection_summary)
print(cv_selection_summary[, c("Model", "Component", "keepX", "Same_in_every_training_set")])

# ============================================================
# ROC CURVES (Fig 5D)
# ============================================================
# Held-out predicted values from perf(): for each model, the ROC curves of
# the 20 repeats are averaged (mean sensitivity at each 1 - specificity).
# pROC is only used to get the curve points; the AUC in the legend is the
# perf() AUC.
fpr_grid <- seq(0, 1, length.out = sum(Y == "Control") + 1)

roc_data <- do.call(rbind, lapply(names(cv_perf), function(nm) {
  comp <- paste0("comp", cv_comp[[nm]])
  predicted <- cv_perf[[nm]]$predict[[comp]][, "Dysferlin", ]  # samples x repeats
  
  sensitivity <- apply(predicted, 2, function(score) {
    roc <- pROC::roc(Y, score, levels = c("Control", "Dysferlin"),
                     direction = "<", quiet = TRUE)
    approx(1 - roc$specificities, roc$sensitivities, xout = fpr_grid, ties = max)$y
  })
  
  data.frame(
    FPR = c(0, fpr_grid),
    Sensitivity = c(0, rowMeans(sensitivity)),
    Model = nm
  )
}))

# Same colours as the protein ROC curves (one colour per model).
roc_colours <- setNames(
  c("#E6194B", "#F04FA0", "#9955DD", "goldenrod1", "#FF7700"),
  names(cv_models)
)
roc_data$Model <- factor(roc_data$Model, levels = names(roc_colours))

roc_labels <- setNames(
  paste0(cv_results$Model, " (AUC = ", sprintf("%.3f", cv_results$AUC), ")"),
  cv_results$Model
)

roc_plot <- ggplot(roc_data, aes(x = FPR, y = Sensitivity, colour = Model)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey65") +
  geom_path(linewidth = 1.5) +
  scale_colour_manual(values = roc_colours, labels = roc_labels[names(roc_colours)]) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2),
                     expand = expansion(add = 0.03)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2),
                     expand = expansion(add = 0.03)) +
  coord_fixed() +
  labs(x = "1 − Specificity", y = "Sensitivity", colour = NULL) +
  theme_classic(base_size = 16) +
  theme(
    axis.text = element_text(size = 16),
    axis.title = element_text(size = 20),
    legend.position = "bottom",
    legend.text = element_text(size = 14),
    plot.margin = margin(12, 12, 12, 12)
  ) +
  guides(colour = guide_legend(ncol = 1))

print(roc_plot)

ggsave(
  output_file("ROC_sPLSDA_CV_lipid_signatures", "png"),
  plot = roc_plot, width = 7, height = 8, units = "in", dpi = 300, bg = "white"
)

# ============================================================
# PERFORMANCE TABLE (Fig 5C)
# ============================================================
# Same layout as the protein table (Fig 2F). Lipid names are listed for
# models with up to 10 lipids; the unrestricted model shows the numbers per
# component.

table_lipids <- sapply(names(cv_models), USE.NAMES = FALSE, function(nm) {
  if (length(signatures[[nm]]) <= 10) {
    paste(strwrap(paste(signatures[[nm]], collapse = ", "), width = 28), collapse = "\n")
  } else {
    paste0(
      length(signatures[[nm]]), " lipid species\n(",
      paste0(unrestricted_keepX, " on Component ", seq_along(unrestricted_keepX),
             collapse = ",\n"),
      ")"
    )
  }
})

table_data <- data.frame(
  Model = c("Unrestricted optimal", paste0(signature_sizes, "-lipid")),
  "Lipid species" = table_lipids,
  "BER\n(%)" = sprintf("%.2f", cv_results$BER_percent),
  "Sensitivity\n(%)" = sprintf("%.1f", cv_results$Sensitivity_percent),
  "Specificity\n(%)" = sprintf("%.1f", cv_results$Specificity_percent),
  AUC = sprintf("%.3f", cv_results$AUC),
  check.names = FALSE
)

performance_table <- tableGrob(
  table_data,
  rows = NULL,
  theme = ttheme_minimal(
    base_size = 24,
    base_family = "Arial",
    padding = unit(c(6, 2), "mm"),
    colhead = list(
      fg_params = list(fontface = "bold", hjust = 0.5, x = 0.5),
      bg_params = list(fill = "grey93", col = NA)
    ),
    core = list(
      fg_params = list(hjust = 0.5, x = 0.5, lineheight = 1.15),
      bg_params = list(fill = "white", col = NA)
    )
  )
)
performance_table$heights <- performance_table$heights + unit(6, "mm")

# Grey line under each row.
for (i in seq_len(nrow(performance_table))) {
  performance_table <- gtable::gtable_add_grob(
    performance_table,
    grobs = segmentsGrob(x0 = unit(0, "npc"), x1 = unit(1, "npc"),
                         y0 = unit(0, "npc"), y1 = unit(0, "npc"),
                         gp = gpar(col = "grey50", lwd = 1.5)),
    t = i, b = i, l = 1, r = ncol(performance_table),
    z = Inf, clip = "off", name = paste0("row_separator_", i)
  )
}

grid.newpage()
grid.draw(performance_table)

table_width <- convertWidth(sum(performance_table$widths), "in", valueOnly = TRUE) + 0.4
table_height <- convertHeight(sum(performance_table$heights), "in", valueOnly = TRUE) + 0.4

agg_png(
  output_file("Lipid_model_performance_table_sPLSDA_CV", "png"),
  width = table_width, height = table_height, units = "in", res = 300,
  background = "white"
)
grid.draw(performance_table)
dev.off()

# ============================================================
# EXPORT
# ============================================================

write_xlsx(
  list(
    Performance = cv_results,
    Selection_summary = cv_selection_summary,
    Selection_frequency = cv_selection,
    Samples_used = data.frame(Sample = rownames(X), Group = Y)
  ),
  output_file("sPLSDA_CV_lipid_performance_results", "xlsx")
)

message("Results written to: ", normalizePath(output_dir))

# LIPID COUNTS BY CLASS FOR UNRESTRICTED COMPONENTS 1 AND 2
# No significance testing; count selected lipids directly
# ============================================================

component_colours <- c(
  "Component 1" = "#9955DD",
  "Component 2" = "#FF7700"
)

make_component_class_counts <- function(component_number) {
  component_name <- paste("Component", component_number)
  unrestricted_model <- cv_models[["Unrestricted optimal"]]
  
  if (is.null(unrestricted_model)) {
    stop("Could not find 'Unrestricted optimal' in cv_models.")
  }
  
  if (component_number > ncol(unrestricted_model$loadings$X)) {
    stop("The unrestricted model does not contain ", component_name, ".")
  }
  
  component_lipids <- unique(as.character(
    mixOmics::selectVar(
      unrestricted_model,
      comp = component_number
    )$name
  ))
  
  if (length(component_lipids) == 0L) {
    stop("No selected lipids found for ", component_name, ".")
  }
  
  missing_lipids <- setdiff(component_lipids, colnames(X))
  if (length(missing_lipids) > 0L) {
    stop(
      "Lipids selected for ", component_name,
      " are missing from X: ",
      paste(missing_lipids, collapse = ", ")
    )
  }
  
  # Extract class prefix: e.g. "TG 54:1" -> "TG",
  # "Cer(d18:1/16:0)" -> "Cer".
  lipid_class <- sub(
    "[[:space:](].*$",
    "",
    trimws(component_lipids)
  )
  
  class_counts <- as.data.frame(
    table(Lipid_Class = lipid_class),
    stringsAsFactors = FALSE
  )
  names(class_counts) <- c("Lipid_Class", "Count")
  class_counts$Count <- as.integer(class_counts$Count)
  
  class_counts <- class_counts[
    order(-class_counts$Count, class_counts$Lipid_Class),
    ,
    drop = FALSE
  ]
  
  class_counts$Lipid_Class <- factor(
    class_counts$Lipid_Class,
    levels = rev(class_counts$Lipid_Class)
  )
  
  class_plot <- ggplot2::ggplot(
    class_counts,
    ggplot2::aes(x = Lipid_Class, y = Count)
  ) +
    ggplot2::geom_col(
      width = 0.75,
      fill = component_colours[[component_name]]
    ) +
    ggplot2::coord_flip() +
    ggplot2::labs(
      title = component_name,
      x = NULL,
      y = "Number of selected lipids"
    ) +
    ggplot2::theme_classic(base_size = 14) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        size = 18,
        face = "bold",
        hjust = 0.5
      ),
      axis.title.x = ggplot2::element_text(size = 13),
      axis.text = ggplot2::element_text(size = 12, colour = "black"),
      plot.margin = ggplot2::margin(10, 15, 10, 10)
    )
  
  cat(
    "\n", component_name, ": ",
    length(component_lipids), " selected lipids\n",
    sep = ""
  )
  print(class_counts)
  print(class_plot)
  
  file_prefix <- paste0(
    "Unrestricted_optimal_Component_",
    component_number,
    "_lipid_class_counts"
  )
  
  ggplot2::ggsave(
    output_file(file_prefix, "png"),
    plot = class_plot,
    width = 4,
    height = 4.5,
    dpi = 300,
    bg = "white"
  )
  
  utils::write.csv(
    class_counts,
    output_file(file_prefix, "csv"),
    row.names = FALSE
  )
  
  invisible(class_counts)
}

component_1_class_counts <- make_component_class_counts(1)
component_2_class_counts <- make_component_class_counts(2)

# ============================================================
# UNRESTRICTED COMPONENT SCORE PLOT (SIGNATURE SELECTION)
# ============================================================

unrestricted_model <- cv_models[["Unrestricted optimal"]]

selected_all_by_component <- lapply(
  seq_len(length(unrestricted_keepX)),
  function(comp) {
    mixOmics::selectVar(unrestricted_model, comp = comp)$name
  }
)
names(selected_all_by_component) <- paste(
  "Component",
  seq_along(selected_all_by_component)
)

selected_all <- unique(unlist(selected_all_by_component, use.names = FALSE))

# Fit a PLS-DA projection using lipids selected by the unrestricted sPLS-DA.
panel_projection <- mixOmics::plsda(
  X = X[, selected_all, drop = FALSE],
  Y = Y,
  ncomp = 2
)

scores <- data.frame(
  Sample = rownames(X),
  Component1 = panel_projection$variates$X[, 1],
  Component2 = panel_projection$variates$X[, 2],
  Group = factor(
    Y,
    levels = c("Control", "Dysferlin"),
    labels = c("Control", "Dysferlinopathy")
  )
)

n_comp1 <- length(selected_all_by_component[["Component 1"]])
n_comp2 <- length(selected_all_by_component[["Component 2"]])

splsda_plot <- ggplot2::ggplot(
  scores,
  ggplot2::aes(Component1, Component2, colour = Group)
) +
  ggplot2::stat_ellipse(
    ggplot2::aes(group = Group, fill = Group),
    geom = "polygon",
    type = "norm",
    level = 0.95,
    alpha = 0.3,
    colour = NA,
    show.legend = FALSE
  ) +
  ggplot2::geom_point(size = 3) +
  ggplot2::scale_colour_manual(
    values = c("Control" = "hotpink", "Dysferlinopathy" = "#57b5ea")
  ) +
  ggplot2::scale_fill_manual(
    values = c("Control" = "hotpink", "Dysferlinopathy" = "#57b5ea")
  )+
  ggplot2::scale_x_continuous(
    expand = ggplot2::expansion(mult = 0.10)
  ) +
  ggplot2::scale_y_continuous(
    expand = ggplot2::expansion(mult = 0.10)
  ) +
  ggplot2::coord_cartesian(clip = "off") +
  ggplot2::labs(
    title = "Unrestricted sPLS-DA panel",
    subtitle = paste0(
      n_comp1, " lipids on Component 1; ",
      n_comp2, " lipids on Component 2"
    ),
    x = "PLS-DA component 1",
    y = "PLS-DA component 2",
    colour = NULL,
    fill = NULL
  ) +
  ggplot2::theme_classic(base_size = 16) +
  ggplot2::theme(legend.position = "top")

print(splsda_plot)

ggplot2::ggsave(
  output_file("sPLSDA_unrestricted_panel", "png"),
  plot = splsda_plot,
  width = 5,
  height = 5.5,
  units = "in",
  dpi = 300,
  bg = "white"
)

# ============================================================
# Combined lipid + protein logistic regression - Figure 6
#
# Run this script in the same R session after running both:
#   1. sPLSDA analysis_log.R
#   2. sPLSDA analysis - log regression.R
#
# Enter the exact feature column names from the source workbooks below.
# ============================================================

suppressPackageStartupMessages({
  library(readxl)
  library(pROC)
  library(ggplot2)
  library(writexl)
})

# ------------------------------------------------------------
# Settings
# ------------------------------------------------------------

setwd("")

# Each source workbook is imported directly from its own analysis folder.
lipid_file <- ""
protein_file <- ""

# Replace the example text with the exact column names for your signatures.
# Protein names should match the protein workbook columns (e.g. ABC_HUMAN).
# Lipid names should match the first column of lipid workbook feature names.
protein_signature <- c("MYH7_HUMAN", "CAPN3_HUMAN")
lipid_signature <- c("LPA 20:4", "FA 13:1")

output_dir <- file.path(
  "Combined_lipid_protein_logistic_regression"
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

exclude_samples <- c(
  "Dysferlin_6_Male",
  "Dysferlin_160_Male",
  "Dysferlin_33_Male"
)

roc_colours <- c(
  "2 proteins" = "#E6194B",
  "2 lipids" = "#FF7700",
  "2 proteins + 2 lipids" = "#4169E1"
)

lipid_signature <- as.character(lipid_signature)
protein_signature <- as.character(protein_signature)

if (length(lipid_signature) != 2L || anyNA(lipid_signature) || any(grepl("^ENTER_", lipid_signature))) {
  stop("Enter exactly two lipid column names in lipid_signature near the top of the script.")
}
if (length(protein_signature) != 2L || anyNA(protein_signature) || any(grepl("^ENTER_", protein_signature))) {
  stop("Enter exactly two protein column names in protein_signature near the top of the script.")
}

# ------------------------------------------------------------
# Helpers
# ------------------------------------------------------------

standardize_sex_suffix <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("(?i)_(M|MALE)$", "_Male", x, perl = TRUE)
  x <- sub("(?i)_(F|FEMALE)$", "_Female", x, perl = TRUE)
  x
}

clean_lipid_names <- function(x) {
  sub("_(NEG|POS)$", "", as.character(x), ignore.case = TRUE)
}

clean_protein_names <- function(x) {
  sub("_HUMAN$", "", as.character(x))
}

read_lipid_matrix <- function(path) {
  d <- as.data.frame(
    readxl::read_excel(path, sheet = 1, .name_repair = "minimal"),
    check.names = FALSE
  )
  if (ncol(d) < 2L) stop("Lipid workbook needs lipid names and sample columns.")
  features <- trimws(as.character(d[[1]]))
  samples <- standardize_sex_suffix(names(d)[-1])
  if (anyNA(features) || any(features == "")) stop("Missing lipid names.")
  if (anyDuplicated(samples)) stop("Duplicate sample IDs in lipid workbook.")
  m <- as.matrix(d[, -1, drop = FALSE])
  storage.mode(m) <- "character"
  values <- as.data.frame(t(m), check.names = FALSE)
  names(values) <- features
  values$Sample <- samples
  values <- values[, c("Sample", features), drop = FALSE]
  if (anyDuplicated(names(values))) {
    values <- values[, !duplicated(names(values)), drop = FALSE]
  }
  values
}

read_protein_matrix <- function(path) {
  d <- as.data.frame(readxl::read_excel(path, sheet = 1), check.names = FALSE)
  meta <- as.data.frame(readxl::read_excel(path, sheet = 2), check.names = FALSE)
  if (!("Sample" %in% names(d))) stop("Protein data sheet must contain 'Sample'.")
  if (!("group" %in% names(meta))) stop("Protein metadata sheet must contain 'group'.")
  d$Sample <- standardize_sex_suffix(d$Sample)
  meta[[1]] <- standardize_sex_suffix(meta[[1]])
  if (anyDuplicated(d$Sample)) stop("Duplicate sample IDs in protein data.")
  if (anyDuplicated(meta[[1]])) stop("Duplicate sample IDs in protein metadata.")
  if (!all(d$Sample %in% meta[[1]])) {
    stop("Some protein data samples are missing from protein metadata.")
  }
  meta <- meta[match(d$Sample, meta[[1]]), , drop = FALSE]
  list(data = d, metadata = meta)
}

as_numeric_features <- function(d, sample_ids, features, modality, name_cleaner = identity) {
  data_feature_names <- setdiff(names(d), "Sample")
  # Accept cleaned display names (for example MYH7) as well as the raw
  # workbook names (for example MYH7_HUMAN) for protein features.
  resolved_features <- features
  if (!all(resolved_features %in% data_feature_names)) {
    cleaned_lookup <- name_cleaner(data_feature_names)
    for (i in seq_along(resolved_features)) {
      if (!(resolved_features[i] %in% data_feature_names)) {
        hits <- data_feature_names[cleaned_lookup == name_cleaner(resolved_features[i])]
        if (length(hits) == 1L) resolved_features[i] <- hits
      }
    }
  }
  absent <- setdiff(resolved_features, data_feature_names)
  if (length(absent)) {
    stop(
      "Selected ", modality, " feature(s) not found in its workbook: ",
      paste(features[match(absent, resolved_features)], collapse = ", ")
    )
  }
  z <- d[match(sample_ids, d$Sample), resolved_features, drop = FALSE]
  z[] <- lapply(z, function(x) suppressWarnings(as.numeric(as.character(x))))
  if (anyNA(z) || any(!is.finite(as.matrix(z)))) {
    stop("Missing/non-numeric values in selected ", modality, " features.")
  }
  z
}

# ------------------------------------------------------------
# Load and align data
# ------------------------------------------------------------

lipid_data <- read_lipid_matrix(path.expand(lipid_file))
protein_import <- read_protein_matrix(path.expand(protein_file))
protein_data <- protein_import$data
protein_metadata <- protein_import$metadata

# Standardize the protein column spelling used by the source analysis.
names(protein_data)[names(protein_data) == "CAN3_HUMAN"] <- "CAPN3_HUMAN"
protein_signature[protein_signature == "CAN3_HUMAN"] <- "CAPN3_HUMAN"

# Class labels are harmonized to Control / Dysferlinopathy.
protein_group <- as.character(protein_metadata$group)
protein_group[protein_group == "Dysferlin"] <- "Dysferlinopathy"
protein_group <- trimws(protein_group)
if (any(!protein_group %in% c("Control", "Dysferlinopathy"))) {
  stop(
    "Unexpected group labels in protein metadata: ",
    paste(unique(protein_group), collapse = ", "),
    ". Expected Control and Dysferlin (or Dysferlinopathy)."
  )
}
protein_labels <- data.frame(
  Sample = protein_data$Sample,
  Outcome = protein_group,
  stringsAsFactors = FALSE
)

lipid_data$Sample <- standardize_sex_suffix(lipid_data$Sample)
protein_data$Sample <- standardize_sex_suffix(protein_data$Sample)

# Use the intersection, while also requiring the two sources to agree on group.
common_samples <- intersect(lipid_data$Sample, protein_data$Sample)
common_samples <- common_samples[!common_samples %in% standardize_sex_suffix(exclude_samples)]
if (length(common_samples) == 0L) stop("No shared patients between lipid and protein data.")

lipid_outcome <- ifelse(
  sub("_.*$", "", common_samples) == "Control",
  "Control", "Dysferlinopathy"
)
protein_outcome <- as.character(
  protein_labels$Outcome[match(common_samples, protein_labels$Sample)]
)
if (anyNA(protein_outcome)) stop("Missing protein group label for a shared sample.")
if (!identical(lipid_outcome, protein_outcome)) {
  bad <- common_samples[lipid_outcome != protein_outcome]
  stop("Group labels disagree between workbooks for: ", paste(bad, collapse = ", "))
}

common_samples <- common_samples[order(common_samples)]
outcome_chr <- protein_labels$Outcome[
  match(common_samples, protein_labels$Sample)
]
if (anyNA(outcome_chr)) {
  stop("Could not assign an outcome to every shared sample.")
}
outcome <- factor(outcome_chr, levels = c("Control", "Dysferlinopathy"))
observed_group_counts <- table(outcome)
if (any(observed_group_counts == 0L)) {
  stop(
    "The shared sample set must contain both outcome groups. Counts after ",
    "matching are: ",
    paste(names(observed_group_counts), observed_group_counts, sep = " = ", collapse = "; "),
    ". Check patient IDs and the group column in both workbooks."
  )
}

lipid_features <- as_numeric_features(
  lipid_data, common_samples, lipid_signature, "lipid"
)
protein_features <- as_numeric_features(
  protein_data,
  common_samples,
  protein_signature,
  "protein",
  name_cleaner = clean_protein_names
)

# Prefix names to avoid collisions between protein and lipid feature names.
names(lipid_features) <- paste0("Lipid: ", clean_lipid_names(names(lipid_features)))
names(protein_features) <- paste0("Protein: ", clean_protein_names(names(protein_features)))

model_data <- data.frame(
  Outcome = as.integer(outcome == "Dysferlinopathy"),
  protein_features,
  lipid_features,
  check.names = FALSE
)
rownames(model_data) <- common_samples

cat("Shared patients included:", length(common_samples), "\n")
print(table(outcome))
cat("Protein signature:\n")
print(protein_signature)
cat("Lipid signature:\n")
print(lipid_signature)

# ------------------------------------------------------------
# Fit logistic regression models on the same shared patients
# ------------------------------------------------------------

protein_vars <- names(protein_features)
lipid_vars <- names(lipid_features)
combined_vars <- c(protein_vars, lipid_vars)
model_features <- list(
  "2 proteins" = protein_vars,
  "2 lipids" = lipid_vars,
  "2 proteins + 2 lipids" = combined_vars
)

models <- lapply(model_features, function(features) {
  # Quote names containing spaces, colons, or other non-syntactic characters.
  quoted_terms <- paste0("`", gsub("`", "\\\\`", features, fixed = TRUE), "`")
  f <- stats::as.formula(
    paste("Outcome ~", paste(quoted_terms, collapse = " + ")),
    env = parent.frame()
  )
  stats::glm(f, data = model_data, family = stats::binomial(link = "logit"))
})

probabilities <- lapply(models, function(m) {
  as.numeric(stats::predict(m, newdata = model_data, type = "response"))
})
names(probabilities) <- names(models)

roc_objects <- lapply(probabilities, function(p) {
  pROC::roc(
    response = outcome,
    predictor = p,
    levels = c("Control", "Dysferlinopathy"),
    direction = "<",
    quiet = TRUE
  )
})

score_cutoff <- 0.5
is_dysferlin <- outcome == "Dysferlinopathy"

equation_for_model <- function(model) {
  coefficients <- stats::coef(model)
  coefficient_terms <- paste0(
    sprintf("%.12g", coefficients[-1]), " * ", names(coefficients)[-1]
  )
  linear_predictor <- paste0(
    sprintf("%.12g", coefficients[1]),
    if (length(coefficient_terms)) {
      paste0(" + ", paste(coefficient_terms, collapse = " + "))
    } else {
      ""
    }
  )
  paste0(
    "P(Dysferlinopathy) = 1 / (1 + exp(-(", linear_predictor, ")))"
  )
}

performance_results <- do.call(rbind, lapply(names(models), function(nm) {
  p <- probabilities[[nm]]
  predicted_dysferlin <- p >= score_cutoff
  sensitivity <- mean(predicted_dysferlin[is_dysferlin])
  specificity <- mean(!predicted_dysferlin[!is_dysferlin])
  ber <- ((1 - sensitivity) + (1 - specificity)) / 2
  data.frame(
    Model = nm,
    Logistic_regression_equation = equation_for_model(models[[nm]]),
    BER_percent = 100 * ber,
    Sensitivity_percent = 100 * sensitivity,
    Specificity_percent = 100 * specificity,
    AUC = as.numeric(pROC::auc(roc_objects[[nm]])),
    stringsAsFactors = FALSE
  )
}))
rownames(performance_results) <- NULL
print(performance_results)
utils::write.csv(
  performance_results,
  file = file.path(output_dir, "Combined_protein_lipid_performance_table.csv"),
  row.names = FALSE
)

# Export the formatted performance table using the same table layout and
# styling as the original analysis code.
table_font_size <- 24
table_font_family <- "Arial"
equation_wrap_width <- 40

required_columns <- c(
  "Model",
  "Logistic_regression_equation",
  "BER_percent",
  "Sensitivity_percent",
  "Specificity_percent",
  "AUC"
)
missing_columns <- setdiff(required_columns, names(performance_results))
if (length(missing_columns) > 0) {
  stop(
    "Missing column(s) in performance_results: ",
    paste(missing_columns, collapse = ", "),
    "\nAvailable columns: ",
    paste(names(performance_results), collapse = ", ")
  )
}

table_results <- performance_results
table_data <- data.frame(
  Model = table_results[["Model"]],
  "Logistic regression equation" = vapply(
    seq_len(nrow(table_results)),
    function(i) {
      paste(
        strwrap(
          as.character(table_results[["Logistic_regression_equation"]][i]),
          width = equation_wrap_width
        ),
        collapse = "\n"
      )
    },
    character(1)
  ),
  "BER\n(%)" = sprintf("%.2f", as.numeric(table_results[["BER_percent"]])),
  "Sensitivity\n(%)" = sprintf("%.1f", as.numeric(table_results[["Sensitivity_percent"]])),
  "Specificity\n(%)" = sprintf("%.1f", as.numeric(table_results[["Specificity_percent"]])),
  AUC = sprintf("%.3f", as.numeric(table_results[["AUC"]])),
  check.names = FALSE
)

performance_table <- gridExtra::tableGrob(
  table_data,
  rows = NULL,
  theme = gridExtra::ttheme_minimal(
    base_size = table_font_size,
    base_family = table_font_family,
    padding = grid::unit(c(6, 2), "mm"),
    colhead = list(
      fg_params = list(fontface = "bold", hjust = 0.5, vjust = 0.5, x = 0.5, y = 0.5),
      bg_params = list(fill = "grey93", col = NA)
    ),
    core = list(
      fg_params = list(hjust = 0.5, vjust = 0.5, x = 0.5, y = 0.5, lineheight = 1.15),
      bg_params = list(fill = "white", col = NA)
    )
  )
)

performance_table$heights <- performance_table$heights + grid::unit(6, "mm")
for (i in seq_len(nrow(performance_table))) {
  performance_table <- gtable::gtable_add_grob(
    performance_table,
    grobs = grid::segmentsGrob(
      x0 = grid::unit(0, "npc"), x1 = grid::unit(1, "npc"),
      y0 = grid::unit(0, "npc"), y1 = grid::unit(0, "npc"),
      gp = grid::gpar(col = "grey50", lwd = 1.5)
    ),
    t = i, b = i, l = 1, r = ncol(performance_table),
    z = Inf, clip = "off", name = paste0("row_separator_", i)
  )
}

export_width <- grid::convertWidth(
  sum(performance_table$widths), "in", valueOnly = TRUE
) + 0.4
export_height <- grid::convertHeight(
  sum(performance_table$heights), "in", valueOnly = TRUE
) + 0.4

grid::grid.newpage()
grid::grid.draw(performance_table)

performance_table_file <- file.path(output_dir, "Combined_protein_lipid_performance_table.png")
ragg::agg_png(
  filename = performance_table_file,
  width = export_width,
  height = export_height,
  units = "in",
  res = 300,
  background = "white"
)
grid::grid.newpage()
grid::grid.draw(performance_table)
grDevices::dev.off()
message("Performance table saved to: ", normalizePath(performance_table_file))

equation_table <- do.call(rbind, lapply(names(models), function(nm) {
  coefficients <- stats::coef(models[[nm]])
  data.frame(
    Model = nm,
    Term = names(coefficients),
    Coefficient = unname(coefficients),
    stringsAsFactors = FALSE
  )
}))

# ------------------------------------------------------------
# ROC plot
# ------------------------------------------------------------

roc_data <- do.call(rbind, lapply(names(roc_objects), function(nm) {
  r <- roc_objects[[nm]]
  data.frame(
    FPR = rev(1 - r$specificities),
    Sensitivity = rev(r$sensitivities),
    Model = nm,
    stringsAsFactors = FALSE
  )
}))
roc_data$Model <- factor(roc_data$Model, levels = names(roc_colours))
roc_auc_labels <- setNames(
  paste0(names(roc_objects), " (AUC = ", sprintf("%.3f", vapply(roc_objects, function(r) as.numeric(pROC::auc(r)), numeric(1))), ")"),
  names(roc_objects)
)

roc_plot <- ggplot2::ggplot(
  roc_data,
  ggplot2::aes(x = FPR, y = Sensitivity, colour = Model, group = Model)
) +
  ggplot2::geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "grey65"
  ) +
  ggplot2::geom_path(linewidth = 1.5) +
  ggplot2::scale_colour_manual(
    values = roc_colours,
    breaks = names(roc_colours),
    labels = roc_auc_labels[names(roc_colours)],
    drop = FALSE
  ) +
  ggplot2::scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    expand = ggplot2::expansion(add = 0.03)
  ) +
  ggplot2::scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    expand = ggplot2::expansion(add = 0.03)
  ) +
  ggplot2::coord_fixed() +
  ggplot2::labs(x = "1 − Specificity", y = "Sensitivity", colour = NULL) +
  ggplot2::theme_classic(base_size = 16) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 24),
    plot.subtitle = ggplot2::element_text(size = 14),
    axis.title = ggplot2::element_text(size = 20),
    axis.text = ggplot2::element_text(size = 16),
    legend.text = ggplot2::element_text(size = 14),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    plot.margin = ggplot2::margin(12, 12, 12, 12)
  ) +
  ggplot2::guides(colour = ggplot2::guide_legend(ncol = 1))

print(roc_plot)
ggplot2::ggsave(
  filename = file.path(output_dir, "Combined_protein_lipid_ROC.png"),
  plot = roc_plot,
  width = 7,
  height = 8,
  units = "in",
  dpi = 300,
  bg = "white"
)

# Save numeric performance, selected features, model coefficients, and IDs.
selected_features <- data.frame(
  Model = c(rep("2 proteins", 2), rep("2 lipids", 2), rep("2 proteins + 2 lipids", 4)),
  Feature = c(
    clean_protein_names(protein_signature),
    clean_lipid_names(lipid_signature),
    paste0("Protein: ", clean_protein_names(protein_signature)),
    paste0("Lipid: ", clean_lipid_names(lipid_signature))
  ),
  stringsAsFactors = FALSE
)

coefficients <- do.call(rbind, lapply(names(models), function(nm) {
  b <- stats::coef(models[[nm]])
  data.frame(Model = nm, Term = names(b), Coefficient = as.numeric(b))
}))

writexl::write_xlsx(
  list(
    Performance = performance_results,
    Selected_features = selected_features,
    Coefficients = equation_table,
    Included_samples = data.frame(Sample = common_samples, Outcome = outcome)
  ),
  path = file.path(output_dir, "Combined_protein_lipid_model_results.xlsx")
)

cat("\nSaved results to:\n", normalizePath(output_dir), "\n")

# ============================================================
# Correlate existing model probabilities with clinical measures
# ============================================================

clinical_file <- ""
layout_file <- ""

clinical_sheet <- 1
layout_sheet <- 1
minimum_pairs <- 3L

# Clinical measures and MRI columns from the first script.
mri_muscles <- c(
  "AM", "BF", "ED", "GRA", "G_LAT", "G_MED", "PER", "SAR",
  "SM", "SOL", "ST", "TA", "TP", "VI", "VL", "VM"
)

mri_sites <- unlist(
  lapply(mri_muscles, function(m) paste(m, c("L", "R"), sep = "_"))
)

mri_families <- list(
  Fat_fraction = paste0("FF_3pt_", mri_sites),
  CSA = paste0("csa_", mri_sites),
  cCSA = paste0("cCSA_3pt_", mri_sites)
)

clinical_groups <- list(
  Blood_markers = c(
    "creat", "tbil", "ck", "crp", "alt", "ast", "ap", "chol", "hdl"
  ),
  Disease_severity = c("nsad_total", "activlim_total"),
  Age_at_symptom_onset = "agesym",
  Age_at_diagnosis = "AGE_DX",
  Disease_duration = "sym_duration",
  MRI = unlist(mri_families, use.names = FALSE)
)

clinical_parameters <- unlist(clinical_groups, use.names = FALSE)

# Check the required objects from the existing logistic-regression code.
model_names <- c("2 proteins", "2 lipids", "2 proteins + 2 lipids")

if (!exists("probabilities") || !exists("common_samples") ||
    !exists("outcome") || !exists("exclude_samples")) {
  stop(
    "Run the established logistic-regression code first. ",
    "It must create probabilities, common_samples, outcome and exclude_samples."
  )
}

if (!all(model_names %in% names(probabilities))) {
  stop("The probabilities object does not contain all three model outputs.")
}

for (f in c(clinical_file, layout_file)) {
  if (!file.exists(path.expand(f))) {
    stop("Required input file not found: ", path.expand(f))
  }
}

clinical <- as.data.frame(
  readxl::read_excel(path.expand(clinical_file), sheet = clinical_sheet)
)
layout <- as.data.frame(
  readxl::read_excel(path.expand(layout_file), sheet = layout_sheet)
)

names(clinical) <- trimws(names(clinical))
names(layout) <- trimws(names(layout))

required_clinical <- c("pat_id", "visitno", clinical_parameters)
missing_clinical <- setdiff(required_clinical, names(clinical))

if (length(missing_clinical)) {
  stop(
    "Clinical workbook is missing required columns: ",
    paste(missing_clinical, collapse = ", ")
  )
}

required_layout <- c("Sample", "Visit No", "ID")
missing_layout <- setdiff(required_layout, names(layout))

if (length(missing_layout)) {
  stop(
    "Plate-layout workbook is missing required columns: ",
    paste(missing_layout, collapse = ", ")
  )
}

# Convert patient IDs to numeric character strings, so 33 and 33.0 match.
numeric_id <- function(x) {
  x <- trimws(as.character(x))
  ok <- !is.na(x) & grepl("^[0-9]+([.]0+)?$", x)
  out <- rep(NA_character_, length(x))
  out[ok] <- as.character(as.numeric(x[ok]))
  out
}

# Extract the numeric patient ID from sample names such as Dysferlin_33_Male.
dysferlin_id <- function(x) {
  x <- trimws(as.character(x))
  ok <- !is.na(x) & grepl("^Dysferlin_[0-9]+($|_)", x, ignore.case = TRUE)
  out <- rep(NA_character_, length(x))
  out[ok] <- numeric_id(sub(
    "^Dysferlin_([0-9]+).*$", "\\1", x[ok], ignore.case = TRUE
  ))
  out
}

strict_numeric <- function(x, label) {
  if (is.numeric(x)) return(as.numeric(x))
  
  x <- trimws(as.character(x))
  absent <- is.na(x) |
    toupper(x) %in% c("", "NA", "N/A", "NAN", "NULL", "ND", "-")
  x[absent] <- NA_character_
  
  out <- suppressWarnings(as.numeric(x))
  bad <- !absent & !is.finite(out)
  
  if (any(bad)) {
    warning(
      label, ": treating nonnumeric values as missing: ",
      paste(unique(x[bad]), collapse = ", ")
    )
  }
  
  out[!is.finite(out)] <- NA_real_
  out
}

# Select Dysferlinopathy samples from the existing model dataset.
dysferlin_samples <- common_samples[
  as.character(outcome) == "Dysferlinopathy"
]
dysferlin_samples <- setdiff(dysferlin_samples, exclude_samples)

if (!length(dysferlin_samples)) {
  stop("No Dysferlinopathy samples remain after exclusions.")
}

dysferlin_patients <- data.frame(
  Sample = dysferlin_samples,
  Patient_ID = dysferlin_id(dysferlin_samples),
  stringsAsFactors = FALSE
)

if (anyNA(dysferlin_patients$Patient_ID)) {
  stop("Could not extract patient IDs from some Dysferlinopathy sample names.")
}

if (anyDuplicated(dysferlin_patients$Patient_ID)) {
  stop(
    "More than one Dysferlinopathy sample maps to the same patient. ",
    "Choose one sample per patient before correlating with clinical data."
  )
}

# Prepare clinical data.
clinical$Patient_ID <- numeric_id(clinical$pat_id)
clinical$Clinical_visit <- strict_numeric(clinical$visitno, "clinical visitno")
clinical$Clinical_row <- seq_len(nrow(clinical))

for (parameter in clinical_parameters) {
  clinical[[parameter]] <- strict_numeric(clinical[[parameter]], parameter)
}

valid_clinical <- !is.na(clinical$Patient_ID) &
  is.finite(clinical$Clinical_visit) &
  clinical$Clinical_visit >= 1 &
  clinical$Clinical_visit == floor(clinical$Clinical_visit)

invalid_clinical_rows <- clinical[!valid_clinical, , drop = FALSE]
clinical <- clinical[valid_clinical, , drop = FALSE]

clinical <- clinical[
  clinical$Patient_ID %in% dysferlin_patients$Patient_ID,
  ,
  drop = FALSE
]

clinical_key <- paste(
  clinical$Patient_ID,
  clinical$Clinical_visit,
  sep = "__"
)

if (anyDuplicated(clinical_key)) {
  stop(
    "Duplicate clinical patient/visit rows found: ",
    paste(unique(clinical_key[duplicated(clinical_key)]), collapse = ", ")
  )
}

# Prepare the plate layout and identify control rows.
layout$Sample <- trimws(as.character(layout$Sample))
layout$MS_visit <- strict_numeric(layout[["Visit No"]], "plate Visit No")

layout$Patient_ID_from_sample <- dysferlin_id(layout$Sample)
layout$Patient_ID_from_id <- dysferlin_id(layout$ID)

numeric_layout_id <- numeric_id(layout$ID)
layout$Patient_ID_from_id[is.na(layout$Patient_ID_from_id)] <-
  numeric_layout_id[is.na(layout$Patient_ID_from_id)]

layout_conflict <- !is.na(layout$Patient_ID_from_sample) &
  !is.na(layout$Patient_ID_from_id) &
  layout$Patient_ID_from_sample != layout$Patient_ID_from_id

if (any(layout_conflict)) {
  stop("Plate layout has conflicting Sample and ID patient identifiers.")
}

layout$Patient_ID <- layout$Patient_ID_from_sample
layout$Patient_ID[is.na(layout$Patient_ID)] <-
  layout$Patient_ID_from_id[is.na(layout$Patient_ID)]

control_layout <- grepl("control|healthy", layout$Sample, ignore.case = TRUE)
if ("Disease" %in% names(layout)) {
  control_layout <- control_layout |
    grepl("control|healthy", layout$Disease, ignore.case = TRUE)
}
layout$Patient_ID[control_layout] <- NA_character_

# Match each patient to the plate visit, then to the nearest clinical visit.
# Ties between clinical visits are resolved in favour of the later visit.
matched_clinical <- vector("list", nrow(dysferlin_patients))
matching_audit <- vector("list", nrow(dysferlin_patients))

for (i in seq_len(nrow(dysferlin_patients))) {
  sample_id <- dysferlin_patients$Sample[i]
  patient_id <- dysferlin_patients$Patient_ID[i]
  
  exact_layout <- which(layout$Sample == sample_id)
  
  if (length(exact_layout)) {
    layout_rows <- exact_layout
  } else {
    layout_rows <- which(layout$Patient_ID == patient_id)
  }
  
  valid_visits <- unique(layout$MS_visit[layout_rows])
  valid_visits <- valid_visits[
    is.finite(valid_visits) &
      valid_visits >= 1 &
      valid_visits == floor(valid_visits)
  ]
  
  if (length(valid_visits) > 1L) {
    stop(
      "More than one plate visit found for ", sample_id,
      ". Add an exact sample match to the plate layout."
    )
  }
  
  if (!length(valid_visits)) {
    matching_audit[[i]] <- data.frame(
      Sample = sample_id,
      Patient_ID = patient_id,
      MS_visit = NA_real_,
      Clinical_visit = NA_real_,
      Match_status = "No valid plate visit",
      stringsAsFactors = FALSE
    )
    next
  }
  
  ms_visit <- valid_visits[1]
  clinical_rows <- which(clinical$Patient_ID == patient_id)
  
  if (!length(clinical_rows)) {
    matching_audit[[i]] <- data.frame(
      Sample = sample_id,
      Patient_ID = patient_id,
      MS_visit = ms_visit,
      Clinical_visit = NA_real_,
      Match_status = "Patient absent from clinical data",
      stringsAsFactors = FALSE
    )
    next
  }
  
  chosen_row <- clinical_rows[
    order(
      abs(clinical$Clinical_visit[clinical_rows] - ms_visit),
      -clinical$Clinical_visit[clinical_rows]
    )[1]
  ]
  
  matched_clinical[[i]] <- data.frame(
    Sample = sample_id,
    Patient_ID = patient_id,
    MS_visit = ms_visit,
    Clinical_visit = clinical$Clinical_visit[chosen_row],
    Clinical_row = clinical$Clinical_row[chosen_row],
    Match_status = if (clinical$Clinical_visit[chosen_row] == ms_visit) {
      "Exact visit"
    } else {
      "Nearest visit"
    },
    stringsAsFactors = FALSE
  )
}

matching_audit <- do.call(rbind, matching_audit)
matched_clinical <- do.call(rbind, matched_clinical)

if (is.null(matched_clinical) || !nrow(matched_clinical)) {
  stop("No Dysferlinopathy patients could be matched to clinical visits.")
}

matched_clinical <- merge(
  matched_clinical,
  clinical[
    , c("Clinical_row", clinical_parameters),
    drop = FALSE
  ],
  by = "Clinical_row",
  all.x = TRUE,
  sort = FALSE
)

# Restore the original patient order after merging.
matched_clinical <- matched_clinical[
  match(dysferlin_patients$Sample, matched_clinical$Sample),
  ,
  drop = FALSE
]

# Add probabilities from the already-fitted models.
# No model is refitted here, so the logistic equations and coefficients stay fixed.
probability_index <- match(matched_clinical$Sample, common_samples)

if (anyNA(probability_index)) {
  stop("Could not match some Dysferlinopathy samples to model probabilities.")
}

for (model_name in model_names) {
  probability_column <- paste0("Probability_", make.names(model_name))
  matched_clinical[[probability_column]] <-
    probabilities[[model_name]][probability_index]
}

# Spearman correlations: higher probability versus each clinical measure.
correlate_pair <- function(x, y, min_n = minimum_pairs) {
  keep <- is.finite(x) & is.finite(y)
  x <- x[keep]
  y <- y[keep]
  n <- length(x)
  
  if (n < min_n) {
    return(data.frame(
      N = n, Rho = NA_real_, P_value = NA_real_,
      Status = "Insufficient pairs"
    ))
  }
  
  if (length(unique(x)) < 2L || length(unique(y)) < 2L) {
    return(data.frame(
      N = n, Rho = NA_real_, P_value = NA_real_,
      Status = "Constant variable"
    ))
  }
  
  test <- stats::cor.test(
    x, y,
    method = "spearman",
    alternative = "two.sided",
    exact = FALSE
  )
  
  data.frame(
    N = n,
    Rho = unname(test$estimate),
    P_value = test$p.value,
    Status = "OK"
  )
}

correlation_results <- do.call(
  rbind,
  lapply(model_names, function(model_name) {
    probability_column <- paste0("Probability_", make.names(model_name))
    
    do.call(
      rbind,
      lapply(names(clinical_groups), function(group_name) {
        do.call(
          rbind,
          lapply(clinical_groups[[group_name]], function(parameter) {
            cbind(
              data.frame(
                Analysis = group_name,
                Model = model_name,
                Parameter = parameter,
                stringsAsFactors = FALSE
              ),
              correlate_pair(
                matched_clinical[[probability_column]],
                matched_clinical[[parameter]]
              )
            )
          })
        )
      })
    )
  })
)

rownames(correlation_results) <- NULL
correlation_results$FDR_BH <- NA_real_

# BH correction within each clinical group and model.
for (group_name in names(clinical_groups)) {
  for (model_name in model_names) {
    rows <- which(
      correlation_results$Analysis == group_name &
        correlation_results$Model == model_name &
        is.finite(correlation_results$P_value)
    )
    
    if (length(rows)) {
      correlation_results$FDR_BH[rows] <-
        p.adjust(correlation_results$P_value[rows], method = "BH")
    }
  }
}

# Export patient-level scores, matching audit, and all correlations.
clinical_results_file <- file.path(
  output_dir,
  "Dysferlinopathy_model_probability_clinical_correlations.xlsx"
)

writexl::write_xlsx(
  list(
    Correlations = correlation_results,
    Patient_probabilities_and_clinical_data = matched_clinical,
    Matching_audit = matching_audit,
    Invalid_clinical_rows = invalid_clinical_rows
  ),
  path = clinical_results_file
)

# Export scatterplots for the two primary disease-severity measures.
severity_parameters <- c("nsad_total", "activlim_total")
severity_labels <- c(
  nsad_total = "NSAD total",
  activlim_total = "ACTIVLIM total"
)

for (model_name in model_names) {
  probability_column <- paste0("Probability_", make.names(model_name))
  
  for (parameter in severity_parameters) {
    plot_data <- matched_clinical[
      is.finite(matched_clinical[[probability_column]]) &
        is.finite(matched_clinical[[parameter]]),
      ,
      drop = FALSE
    ]
    
    if (nrow(plot_data) < minimum_pairs) next
    
    plot <- ggplot2::ggplot(
      plot_data,
      ggplot2::aes(
        x = .data[[probability_column]],
        y = .data[[parameter]]
      )
    ) +
      ggplot2::geom_point(size = 3, colour = "#4169E1", alpha = 0.85) +
      ggplot2::geom_smooth(
        method = "lm",
        formula = y ~ x,
        se = TRUE,
        colour = "#333333",
        linewidth = 0.8
      ) +
      ggplot2::labs(
        x = "Predicted probability of Dysferlinopathy",
        y = unname(severity_labels[parameter]),
        title = paste(model_name, "probability vs", severity_labels[parameter])
      ) +
      ggplot2::theme_classic(base_size = 14) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(hjust = 0.5, face = "bold")
      )
    
    safe_model_name <- gsub("[^A-Za-z0-9]+", "_", model_name)
    ggplot2::ggsave(
      filename = file.path(
        output_dir,
        paste0(
          "Severity_",
          safe_model_name,
          "_",
          parameter,
          ".png"
        )
      ),
      plot = plot,
      width = 7,
      height = 6,
      units = "in",
      dpi = 300,
      bg = "white"
    )
  }
}

print(correlation_results[
  correlation_results$Analysis == "Disease_severity",
  ,
  drop = FALSE
])

message("Clinical correlation results saved to: ", clinical_results_file)


