# ==============================================================================
# CHECKS ADDED IN RESPONSE TO THE REVIEWERS (S12-S13)
# S12: full collinearity VIF for the nine constructs (Kock, 2015)
# S13: number of participants with a unique combination of background data
# Input: original Anket.csv survey export. Runs on its own; other scripts are
# not needed. Prints summary values only, never individual records.
# ==============================================================================

DATA_FILE <- if (file.exists("/content/Anket.csv")) "/content/Anket.csv" else "Anket.csv"
if (!file.exists(DATA_FILE)) stop("Upload Anket.csv before running this script.")

if (!requireNamespace("plspm", quietly = TRUE)) {
  tryCatch(
    install.packages("plspm", repos = "https://cloud.r-project.org"),
    error = function(e) message("CRAN installation: ", conditionMessage(e))
  )
}
if (!requireNamespace("plspm", quietly = TRUE)) {
  if (!requireNamespace("remotes", quietly = TRUE)) {
    install.packages("remotes", repos = "https://cloud.r-project.org")
  }
  remotes::install_github("gastonstat/plspm", upgrade = "never")
}
if (!requireNamespace("plspm", quietly = TRUE)) stop("The plspm package is unavailable.")

# Read participant records from the original export.
raw_lines <- readLines(DATA_FILE, encoding = "UTF-8", warn = FALSE)
clean_lines <- trimws(sub("^\ufeff", "", raw_lines))
records <- clean_lines[grepl('^"?2026/', clean_lines)]
if (!length(records)) stop("No participant rows matched the original export layout.")

records <- sub(";+$", "", records)
records <- sub('^"', "", records)
records <- sub('"$', "", records)
records <- gsub('""', '"', records, fixed = TRUE)

df <- read.csv(
  text = paste(records, collapse = "\n"),
  header = FALSE, colClasses = "character", check.names = FALSE,
  quote = '"', comment.char = "", fill = FALSE, encoding = "UTF-8"
)

if (!identical(dim(df), c(408L, 47L))) {
  stop("Expected 408 rows and 47 columns. Parsed: ", paste(dim(df), collapse = " x "))
}

demo_names <- c(
  "Timestamp", "Gender", "Age", "Education", "Experience",
  "UniversityType", "Faculty", "AcademicTitle"
)
item_counts <- c(
  LF = 4L, TSP = 4L, IF = 5L, TO = 7L, TI = 2L,
  TC = 5L, TIS = 5L, TU = 3L, WP = 4L
)
constructs <- names(item_counts)
blocks <- setNames(lapply(constructs, function(k) {
  paste0(k, seq_len(item_counts[[k]]))
}), constructs)
items <- unlist(blocks, use.names = FALSE)

names(df) <- c(demo_names, items)
df[] <- lapply(df, trimws)

parse_likert <- function(z) {
  valid <- !is.na(z) & grepl("^[1-5]($|[[:space:][:punct:]])", z)
  out <- rep(NA_integer_, length(z))
  out[valid] <- as.integer(substr(z[valid], 1, 1))
  out
}

X <- as.data.frame(lapply(df[items], parse_likert))
N <- nrow(X)

if (anyNA(X)) stop("Unrecognized item responses found.")

# Same PLS path model as in 01_manuscript_tables.R.
inhibitors <- c("LF", "TSP", "IF")
creators <- c("TO", "TI", "TC", "TIS", "TU")
inner <- matrix(0, length(constructs), length(constructs),
                dimnames = list(constructs, constructs))
inner[creators, inhibitors] <- 1
inner["WP", c(inhibitors, creators)] <- 1
fit_full <- plspm::plspm(
  Data = X, path_matrix = inner, blocks = lapply(blocks, match, table = names(X)),
  modes = rep("A", length(blocks)), scheme = "centroid", scaled = TRUE,
  boot.val = FALSE, dataset = FALSE
)
scores_full <- as.matrix(fit_full$scores[, constructs, drop = FALSE])

# S12. Full collinearity assessment of common method variance (Kock, 2015).
# Each construct score, including WP, is regressed on the other eight scores.
# This differs from the inner VIF in Table S2, which covers only the predictors
# of each equation in the structural model.
full_collinearity <- vapply(constructs, function(k) {
  fit <- lm(reformulate(setdiff(constructs, k), k),
            data = as.data.frame(scores_full))
  1 / (1 - summary(fit)$r.squared)
}, numeric(1))
cat("\nS12. FULL COLLINEARITY VIF (THRESHOLD 3.3)\n")
print(data.frame(
  Construct = constructs, Full_collinearity_VIF = round(unname(full_collinearity), 4),
  Above_3.3 = unname(full_collinearity) > 3.3
), row.names = FALSE)

# S13. Indirect identification risk.
# Number of participants whose combination of seven background characteristics
# is shared with no other participant. The timestamp is not used.
background <- c("Gender", "Age", "Education", "Experience",
                "UniversityType", "Faculty", "AcademicTitle")
combination <- do.call(paste, c(df[background], sep = " | "))
combination_size <- as.integer(table(combination)[combination])
n_unique <- sum(combination_size == 1L)
cat("\nS13. UNIQUE COMBINATIONS OF BACKGROUND CHARACTERISTICS\n")
print(data.frame(
  Participants = N, Unique_participants = n_unique, Percent = round(100 * n_unique / N, 1)
), row.names = FALSE)

cat("\nReviewer response checks completed.\n")
