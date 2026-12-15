
# 0. Set the name of the Excel workbook on YOUR Mac desktop.
#    If the file is actually named differently, edit only this line.
input_file <- "Supplementary S14.xlsx"
output_dir <- "Desktop"
B <- 10000L
seed <- 20261117L

if (!requireNamespace("readxl", quietly = TRUE)) {
  stop("Please install 'readxl': install.packages('readxl')")
}
if (!file.exists(input_file)) {
  stop("Excel file not found: ", input_file,
       "\nPlease change input_file to its exact filename on the Desktop.")
}

# 1. Choose the S14 worksheet in a full supplementary workbook,
#    or the only worksheet in a workbook containing just S14.
sheets <- readxl::excel_sheets(input_file)
s14_candidates <- grep("S14", sheets, ignore.case = TRUE, value = TRUE)
if (length(s14_candidates) == 1L) {
  sheet <- s14_candidates
} else if (length(sheets) == 1L) {
  sheet <- sheets[1]
} else {
  stop("Cannot unambiguously select S14. Sheets: ",
       paste(sheets, collapse = ", "))
}
cat("Reading:", input_file, "| sheet:", sheet, "\n")

# 2. Read the original wide layout of Table S14:
#    FF pairs: columns A/B, f3 column D
#    FM pairs: columns I/J, f3 column L
#    MM pairs: columns Q/R, f3 column T
raw <- readxl::read_excel(input_file, sheet = sheet, col_names = FALSE,
                          .name_repair = "minimal")
if (ncol(raw) < 20) {
  stop("S14 must contain the original wide layout through column T (20 columns).")
}

read_pairs <- function(a, b, f, label) {
  lhs <- trimws(as.character(raw[[a]]))
  rhs <- trimws(as.character(raw[[b]]))
  val <- suppressWarnings(as.numeric(raw[[f]]))
  valid <- grepl("^DHK[0-9]+$", lhs) & grepl("^DHK[0-9]+$", rhs) &
           is.finite(val)
  data.frame(Individual1 = lhs[valid], Individual2 = rhs[valid],
             F3 = val[valid], OriginalGroup = label, stringsAsFactors = FALSE)
}

FF <- read_pairs(1, 2, 4, "FF")
FM <- read_pairs(9, 10, 12, "FM")
MM <- read_pairs(17, 18, 20, "MM")
pairs <- rbind(FF, FM, MM)

# 3. Infer individual sex using the unambiguous FF and MM columns.
#    NOTE: Either of the two IDs in an FM pair can be male; never assume
#    that the first FM column always means male.
individuals <- sort(unique(c(pairs$Individual1, pairs$Individual2)))
sex_label <- setNames(rep(NA_integer_, length(individuals)), individuals)
for (id in unique(c(FF$Individual1, FF$Individual2))) sex_label[id] <- 0L
for (id in unique(c(MM$Individual1, MM$Individual2))) {
  if (!is.na(sex_label[id]) && sex_label[id] != 1L) {
    stop("Conflicting inferred sex for ", id)
  }
  sex_label[id] <- 1L
}
if (anyNA(sex_label)) {
  stop("Some individuals lack sex labels in the FF/MM columns: ",
       paste(names(sex_label)[is.na(sex_label)], collapse = ", "))
}

idx1 <- match(pairs$Individual1, individuals)
idx2 <- match(pairs$Individual2, individuals)
F3 <- pairs$F3

# 4. Validate the ORIGINAL source-data counts.
key <- paste(pmin(pairs$Individual1, pairs$Individual2),
             pmax(pairs$Individual1, pairs$Individual2), sep = "|")
if (anyDuplicated(key)) stop("Duplicated unordered person-pair found in S14.")
orig_group <- sex_label[idx1] + sex_label[idx2]  # 0 FF, 1 FM, 2 MM
if (any(orig_group != match(pairs$OriginalGroup, c("FF","FM","MM")) - 1L)) {
  stop("A sex-pair category in Table S14 contradicts the inferred sex labels.")
}
cat("Individuals:", length(individuals),
    "| males:", sum(sex_label == 1),
    "| females:", sum(sex_label == 0), "\n")
cat("Pairs: total", length(F3), "| FF", nrow(FF),
    "| FM", nrow(FM), "| MM", nrow(MM), "\n")
if (length(individuals) != 164L || sum(sex_label == 1L) != 76L ||
    sum(sex_label == 0L) != 88L || nrow(FF) != 3658L ||
    nrow(FM) != 3759L || nrow(MM) != 2584L) {
  stop("Unexpected input composition. Confirm that this is the original Table S14.")
}

# 5. Original statistic — group MEAN f3 differences, NOT Wilcoxon ranks.
get_mean_differences <- function(labels) {
  g <- labels[idx1] + labels[idx2]
  means <- c(FF = mean(F3[g == 0L]),
             FM = mean(F3[g == 1L]),
             MM = mean(F3[g == 2L]))
  c(MM_vs_FF = means["MM"] - means["FF"],
    FM_vs_FF = means["FM"] - means["FF"],
    MM_vs_FM = means["MM"] - means["FM"])
}
observed <- unname(get_mean_differences(sex_label))
names(observed) <- c("MM_vs_FF", "FM_vs_FF", "MM_vs_FM")

# 6. Shuffle sex labels at the individual level, preserving 76 M / 88 F.
#    The SAME permuted sex label is used for ALL pairs sharing an individual.
set.seed(seed)
extreme <- integer(3)
for (b in seq_len(B)) {
  labels_perm <- sex_label[sample.int(length(sex_label))]
  perm <- unname(get_mean_differences(labels_perm))
  extreme <- extreme + as.integer(abs(perm) >= abs(observed))
  if (b %% 1000L == 0L) cat("Permutations completed:", b, "/", B, "\n")
}

# 7. Empirical TWO-SIDED p-values. No Holm correction here: these are
#    the original p-values discussed in the manuscript review.
p <- (extreme + 1) / (B + 1)
result <- data.frame(
  Comparison = names(observed),
  Observed_Mean_F3_Difference = observed,
  Extreme_Permutations = extreme,
  Number_of_Permutations = B,
  Permutation_P_Two_Sided_Unadjusted = p,
  stringsAsFactors = FALSE
)
cat("\n======= FIG. 3B — ORIGINAL MEAN-DIFFERENCE TEST =======\n")
print(result, row.names = FALSE, digits = 7)
cat("Expected approximate values: MM_vs_FF 0.440, FM_vs_FF 0.214, MM_vs_FM 0.802\n")
cat("R and NumPy use different random-number streams: exact p-values may vary slightly.\n")

out_csv <- file.path(output_dir, "Fig3B_meanF3_permutation_10000_R_results.csv")
write.csv(result, out_csv, row.names = FALSE)
cat("Saved results to:", out_csv, "\n")
