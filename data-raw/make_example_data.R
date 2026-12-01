# data-raw/make_example_data.R -- builds the app's example dataset.
#
# Run from the project root:   Rscript data-raw/make_example_data.R
# Writes inst/extdata/example_results.xlsx and inst/extdata/example_platemap.csv.
#
# The data are MADE UP (no real lab data) and fully deterministic (no random numbers), so
# running the script again gives the same files. They imitate a QuantStudio Design & Analysis
# "Standard Curve Result" export, which has copy numbers and a standard curve.
#
# What the plate shows (an 8 x 12 plate, replicates in triplicate, 4 triplicates per row):
#   * 6 standards, 1e7 .. 1e2 copies         -> a clean standard curve (slope about -3.35)
#   * NC Water (negative control)            -> never amplifies
#   * PC (positive control)                  -> amplifies at about 5.5 log10 copies
#   * CSUEX1, CSUEX2: stock (_S) and days 0, 2, 4, 6 -> two virus growth time courses
#   * CSUEX1_d2, replicate 3                 -> Amp Status INCONCLUSIVE (drawn as a star)
#   * CSUEX2_d0, replicate 3                 -> not detected (that mean is a hollow point)
# The rest of the plate is blank.

# ---- settings (the only numbers in this script) ----------------------------------------------
out_dir <- "inst/extdata"
true_slope <- -3.35      # Cq change per log10 copies
true_intercept <- 39     # Cq at 1 copy
replicate_offsets <- c(-0.12, 0.03, 0.09) # Cq offsets of the three replicates
inconclusive_shift <- 0.8 # the inconclusive replicate amplifies this many cycles late

# ---- plate layout: one name per triplicate, filled row by row ---------------------------------
# name -> log10 copies the well truly holds (NA = no template)
plate_groups <- list(
  "std_1e7" = 7, "std_1e6" = 6, "std_1e5" = 5, "std_1e4" = 4,
  "std_1e3" = 3, "std_1e2" = 2, "NC Water" = NA, "PC" = 5.5,
  "CSUEX1_S" = 6.3, "CSUEX1_d0" = 3.2, "CSUEX1_d2" = 4.1, "CSUEX1_d4" = 5.3,
  "CSUEX1_d6" = 6.2, "CSUEX2_S" = 6.1, "CSUEX2_d0" = 2.2, "CSUEX2_d2" = 3.3,
  "CSUEX2_d4" = 3.8, "CSUEX2_d6" = 4.2
)
n_wells <- 96
group_of_well <- c(rep(names(plate_groups), each = 3), rep(NA_character_, n_wells - 3 * length(plate_groups)))
replicate_of_well <- c(rep(1:3, times = length(plate_groups)), rep(NA_integer_, n_wells - 3 * length(plate_groups)))
log10_true <- unname(unlist(plate_groups))[match(group_of_well, names(plate_groups))]

# Row-major well positions: A1 .. A12, B1 .. B12, ...
well_position <- as.vector(t(outer(LETTERS[1:8], 1:12, paste0)))

# ---- Cq of every well --------------------------------------------------------------------------
# A small, fixed wobble per group keeps the curve realistic without random numbers.
group_index <- match(group_of_well, names(plate_groups))
wobble <- ifelse(is.na(group_index), 0, ((group_index %% 3) - 1) * 0.02)
cq <- true_intercept + true_slope * log10_true + replicate_offsets[replicate_of_well] + wobble

amp_status <- ifelse(is.na(cq), "NO_AMP", "AMP")
# One inconclusive replicate: it amplifies, but late, and QuantStudio does not trust the call.
inconclusive_well <- which(group_of_well == "CSUEX1_d2" & replicate_of_well == 3)
cq[inconclusive_well] <- cq[inconclusive_well] + inconclusive_shift
amp_status[inconclusive_well] <- "INCONCLUSIVE"
# One replicate that was not detected at all.
missed_well <- which(group_of_well == "CSUEX2_d0" & replicate_of_well == 3)
cq[missed_well] <- NA_real_
amp_status[missed_well] <- "NO_AMP"

# ---- the standard curve QuantStudio would report -------------------------------------------------
is_standard <- !is.na(group_of_well) & startsWith(group_of_well, "std_")
fit <- stats::lm(cq[is_standard] ~ log10_true[is_standard])
curve_intercept <- unname(stats::coef(fit)[1])
curve_slope <- unname(stats::coef(fit)[2])
curve_r2 <- summary(fit)$r.squared
curve_efficiency <- (10^(-1 / curve_slope) - 1) * 100

# ---- Quantity: nominal for standards, read off the curve for everything else with a Cq ---------
quantity <- ifelse(is_standard, 10^log10_true, 10^((cq - curve_intercept) / curve_slope))

# ---- the results table (the 35 columns of a Design & Analysis export) ------------------------------
task <- ifelse(is_standard, "STANDARD", ifelse(group_of_well %in% "NC Water", "NTC", "UNKNOWN"))
fmt <- function(x) ifelse(is.na(x), NA_character_, format(signif(x, 10), scientific = FALSE, trim = TRUE))
results <- data.frame(
  `Well` = as.character(seq_len(n_wells)),
  `Well Position` = well_position,
  `Sample` = "Sample",
  `Quantity` = fmt(quantity),
  `Target` = "WNV", `Dye` = "FAM", `Task` = task, `Reporter` = "FAM", `Quencher` = "NFQ-MGB",
  `Amp Status` = amp_status,
  `Cq` = ifelse(is.na(cq), "UNDETERMINED", fmt(round(cq, 4))),
  `Cq Mean` = NA_character_, `Number of replicates` = NA_character_, `Cq Confidence` = NA_character_,
  `Cq SD` = NA_character_, `Quantity Mean` = NA_character_, `Quantity SD` = NA_character_,
  `% CV` = NA_character_, `Auto Threshold` = "FALSE", `Threshold` = "34000", `Auto Baseline` = "FALSE",
  `Baseline Start` = "3", `Baseline End` = "15", `Tm1` = NA_character_, `Tm2` = NA_character_,
  `Tm3` = NA_character_, `Tm4` = NA_character_,
  `Y-Intercept` = fmt(curve_intercept), `R2` = fmt(curve_r2), `Slope` = fmt(curve_slope),
  `Efficiency` = fmt(curve_efficiency),
  `Standard Deviation` = NA_character_, `Standard Error` = NA_character_,
  `Omit` = "FALSE", `Result Issues` = NA_character_,
  check.names = FALSE, stringsAsFactors = FALSE
)

# ---- the sheet: key/value rows, a spacer row, the header row, then the wells ---------------------------
# The reader finds the header as the first row whose first cell is "Well"; the rows above it
# are key/value pairs in the first two columns.
metadata <- list(
  "File Name" = "example_run.eds",
  "Comment" = "Synthetic example data made for labtools; not a real run.",
  "Operator" = "EXAMPLE",
  "Instrument Type" = "QuantStudio 3 System",
  "Instrument Name" = "Example instrument",
  "Instrument Serial Number" = "EXAMPLE",
  "Run Start Date/Time" = "2026-01-01 09:00:00 AM UTC",
  "Run End Data/Time" = "2026-01-01 10:40:00 AM UTC", # sic: QuantStudio's own spelling
  "Software Name and Version" = "Design & Analysis Software v3.2.0",
  "Plugin Name and Version" = "Primary Analysis v1.9.2, Standard Curve v1.8.3"
)
n_columns <- ncol(results)
as_row <- function(values) {
  row <- rep(NA_character_, n_columns)
  row[seq_along(values)] <- values
  stats::setNames(as.list(row), paste0("V", seq_len(n_columns)))
}
meta_rows <- lapply(names(metadata), function(key) as_row(c(key, metadata[[key]])))
sheet_rows <- c(meta_rows, list(as_row(character(0))), list(as_row(names(results))))
sheet <- rbind(
  do.call(rbind, lapply(sheet_rows, as.data.frame, stringsAsFactors = FALSE)),
  stats::setNames(results, paste0("V", seq_len(n_columns)))
)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
writexl::write_xlsx(list("Standard Curve Result" = sheet), file.path(out_dir, "example_results.xlsx"),
                    col_names = FALSE)

# ---- the platemap: 8 x 12, row letters in the first column, column numbers in the header ----------------
platemap <- matrix(group_of_well, nrow = 8, ncol = 12, byrow = TRUE,
                   dimnames = list(LETTERS[1:8], 1:12))
utils::write.table(platemap, file.path(out_dir, "example_platemap.csv"), sep = ",", quote = FALSE,
                   na = "", col.names = NA)

message("Wrote ", file.path(out_dir, "example_results.xlsx"), " and ",
        file.path(out_dir, "example_platemap.csv"))
