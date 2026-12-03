# ============================================================
# Runtime benchmark for hdrm
# AM = TRUE versus AM = FALSE
# ============================================================
#
# Reproduction code for the runtime benchmark reported in the hdrm
# package paper. The benchmark compares the complete user-facing
# runtime of hdrm_grouped() with and without the compact hypothesis
# representation (AM = TRUE/FALSE).
#
# Published benchmark design:
#   - EEG data: 160 subjects, 40 repeated-measurement dimensions
#   - 8 sex x diagnosis groups
#   - 3 hypotheses with companion ranks 4, 108, and 252
#   - heterogeneous covariance matrices
#   - subsampling = TRUE
#   - B = 100000
#   - 25 independent benchmark jobs
#   - 5 timing blocks per job
#   - 20 complete function calls per block and AM condition
#   - 25 x 5 x 20 = 2500 calls per hypothesis and AM condition
#
# Corresponding AM = TRUE and AM = FALSE calls use the same seed.
# Timing covers the complete hdrm_grouped() call. Thus, AM = TRUE
# includes construction of the compact representation.
#
# The published timings were obtained from 25 independent cluster jobs.
# For portability, this reproduction script performs the same 25 benchmark
# replicates sequentially in one R session. Absolute runtimes depend on the
# hardware and execution environment.
#
# Full execution is computationally expensive. For a short code check, the
# values of B, NumberOfJobs, BlocksPerJob, and RunsPerBlock can be reduced.
# ============================================================

library(hdrm)

# The benchmark was prepared for hdrm 1.0.0.
if (packageVersion("hdrm") != "1.0.0") {
  warning(
    "The benchmark was prepared for hdrm 1.0.0; installed version is ",
    as.character(packageVersion("hdrm")), "."
  )
}


# ------------------------------------------------------------
# EEG data: 160 subjects x 40 dimensions, 8 groups
# ------------------------------------------------------------

data("EEG", package = "hdrm")

required_columns <- c(
  "group", "value", "sex", "subject", "variable", "region", "dimension"
)

if (!all(required_columns %in% names(EEG))) {
  stop("The EEG data do not contain all required columns.", call. = FALSE)
}

if (nrow(EEG) != 6400L ||
    !is.numeric(EEG$value) ||
    anyNA(EEG$value) ||
    any(!is.finite(EEG$value))) {
  stop("Unexpected EEG data structure.", call. = FALSE)
}

variable_id <- suppressWarnings(as.integer(as.character(EEG$variable)))
region_id <- suppressWarnings(as.integer(as.character(EEG$region)))

if (anyNA(variable_id) || !all(variable_id %in% 1:4)) {
  stop("Unexpected coding in EEG$variable; expected 1,...,4.", call. = FALSE)
}

if (anyNA(region_id) || !all(region_id %in% 1:10)) {
  stop("Unexpected coding in EEG$region; expected 1,...,10.", call. = FALSE)
}

# Explicit repeated-measurement order:
# variable 1 / regions 1:10, ..., variable 4 / regions 1:10.
dimension40 <- (variable_id - 1L) * 10L + region_id

sex_levels <- c("M", "W")
diagnosis_levels <- c("AD", "MCI", "SCC+", "SCC-")

group_levels <- unlist(
  lapply(
    sex_levels,
    function(s) paste(s, diagnosis_levels, sep = "_")
  ),
  use.names = FALSE
)

group8_long <- factor(
  paste(as.character(EEG$sex), as.character(EEG$group), sep = "_"),
  levels = group_levels
)

if (anyNA(group8_long)) {
  stop("Unexpected sex/diagnosis coding in EEG data.", call. = FALSE)
}

# Subject labels can be reused between groups, so sex and diagnosis are
# included in the person identifier.
person_key <- interaction(
  EEG$sex,
  EEG$group,
  EEG$subject,
  drop = TRUE,
  lex.order = TRUE
)

person_levels <- levels(person_key)

if (length(person_levels) != 160L) {
  stop(
    "Expected 160 unique persons, but found ",
    length(person_levels), ".",
    call. = FALSE
  )
}

# Construct the 160 x 40 matrix explicitly. This also checks that every
# subject has exactly one observation in every repeated-measurement dimension.
benchmark_data <- matrix(NA_real_, nrow = 160L, ncol = 40L)
group8_character <- character(160L)

for (i in seq_along(person_levels)) {

  idx <- which(person_key == person_levels[i])

  if (length(idx) != 40L) {
    stop(
      "Person ", person_levels[i],
      " has ", length(idx), " observations instead of 40.",
      call. = FALSE
    )
  }

  dims_i <- dimension40[idx]

  if (length(unique(dims_i)) != 40L || !setequal(dims_i, 1:40)) {
    stop(
      "Person ", person_levels[i],
      " does not have exactly one observation in each dimension.",
      call. = FALSE
    )
  }

  ord_i <- order(dims_i)
  benchmark_data[i, ] <- EEG$value[idx][ord_i]

  group_i <- unique(as.character(group8_long[idx]))

  if (length(group_i) != 1L) {
    stop(
      "Person ", person_levels[i],
      " belongs to more than one group.",
      call. = FALSE
    )
  }

  group8_character[i] <- group_i
}

storage.mode(benchmark_data) <- "double"

group8 <- factor(
  group8_character,
  levels = group_levels
)

stopifnot(
  identical(dim(benchmark_data), c(160L, 40L)),
  length(group8) == 160L,
  nlevels(group8) == 8L,
  !anyNA(benchmark_data),
  !anyNA(group8),
  all(is.finite(benchmark_data)),
  sum(table(group8)) == 160L
)


# ------------------------------------------------------------
# Hypothesis matrices
# ------------------------------------------------------------

P2  <- diag(2)  - matrix(1 / 2,  2,  2)
P4  <- diag(4)  - matrix(1 / 4,  4,  4)
P8  <- diag(8)  - matrix(1 / 8,  8,  8)
P10 <- diag(10) - matrix(1 / 10, 10, 10)

J2  <- matrix(1 / 2,  2,  2)
J4  <- matrix(1 / 4,  4,  4)
J10 <- matrix(1 / 10, 10, 10)

# H1: Sex effect, averaged over diagnosis and region.
# rank(TW) = 1, rank(TS) = 4, companion rank = 4.
H1 <- list(
  TW = kronecker(P2, J4),
  TS = kronecker(diag(4), J10)
)

# H2: Diagnosis x region-profile effect, averaged over sex.
# rank(TW) = 3, rank(TS) = 36, companion rank = 108.
H2 <- list(
  TW = kronecker(J2, P4),
  TS = kronecker(diag(4), P10)
)

# H3: Regional profiles compared across all eight groups.
# rank(TW) = 7, rank(TS) = 36, companion rank = 252.
H3 <- list(
  TW = P8,
  TS = kronecker(diag(4), P10)
)

Hypotheses <- list(
  Sex = H1,
  Diagnosis_region = H2,
  Eight_groups_region = H3
)

CompanionRank <- c(
  Sex = 4L,
  Diagnosis_region = 108L,
  Eight_groups_region = 252L
)

stopifnot(
  qr(H1$TW)$rank * qr(H1$TS)$rank == 4L,
  qr(H2$TW)$rank * qr(H2$TS)$rank == 108L,
  qr(H3$TW)$rank * qr(H3$TS)$rank == 252L
)


# ------------------------------------------------------------
# Benchmark settings
# ------------------------------------------------------------

B <- 100000L
NumberOfJobs <- 25L
BlocksPerJob <- 5L
RunsPerBlock <- 20L

# 25 x 5 x 20 = 2500 calls per hypothesis and AM condition.
stopifnot(NumberOfJobs * BlocksPerJob * RunsPerBlock == 2500L)


# ------------------------------------------------------------
# Benchmark
# ------------------------------------------------------------

Results <- list()
result_id <- 0L

for (Index in seq_len(NumberOfJobs)) {

  BaseSeed <- 10000000L + Index * 100000L

  cat("\nBenchmark replicate", Index, "of", NumberOfJobs, "\n")

  # Warm-up for every benchmark replicate; not included in the timing.
  for (h_id in seq_along(Hypotheses)) {

    H <- Hypotheses[[h_id]]
    warmup_seed <- BaseSeed + 9000L + h_id

    invisible(hdrm_grouped(
      data = benchmark_data,
      hypothesis = H,
      group = group8,
      cov.equal = FALSE,
      subsampling = TRUE,
      B = 1000L,
      AM = TRUE,
      seed = warmup_seed
    ))

    invisible(hdrm_grouped(
      data = benchmark_data,
      hypothesis = H,
      group = group8,
      cov.equal = FALSE,
      subsampling = TRUE,
      B = 1000L,
      AM = FALSE,
      seed = warmup_seed
    ))
  }

  invisible(gc(verbose = FALSE))

  for (h_id in seq_along(Hypotheses)) {

    h_name <- names(Hypotheses)[h_id]
    H <- Hypotheses[[h_id]]

    for (block in seq_len(BlocksPerJob)) {

      # Paired seeds: the same seed is used for corresponding AM=TRUE
      # and AM=FALSE calls.
      seeds <- BaseSeed +
        h_id * 10000L +
        block * 100L +
        seq_len(RunsPerBlock)

      true_values <- matrix(NA_real_, RunsPerBlock, 4L)
      false_values <- matrix(NA_real_, RunsPerBlock, 4L)

      # Alternate which condition is measured first, as in the original
      # cluster benchmark.
      AM_order <- if ((Index + block + h_id) %% 2L == 0L) {
        c(TRUE, FALSE)
      } else {
        c(FALSE, TRUE)
      }

      time_true <- NA_real_
      time_false <- NA_real_

      for (AM_now in AM_order) {

        invisible(gc(verbose = FALSE))
        start_time <- proc.time()[["elapsed"]]

        for (r in seq_len(RunsPerBlock)) {

          fit <- hdrm_grouped(
            data = benchmark_data,
            hypothesis = H,
            group = group8,
            cov.equal = FALSE,
            subsampling = TRUE,
            B = B,
            AM = AM_now,
            seed = seeds[r]
          )

          values <- c(
            statistic = unname(fit$statistic),
            f = unname(fit$f),
            tau = unname(fit$tau),
            p.value = unname(fit$p.value)
          )

          if (AM_now) {
            true_values[r, ] <- values
          } else {
            false_values[r, ] <- values
          }
        }

        elapsed <- proc.time()[["elapsed"]] - start_time

        if (AM_now) {
          time_true <- elapsed / RunsPerBlock
        } else {
          time_false <- elapsed / RunsPerBlock
        }
      }

      result_id <- result_id + 1L

      Results[[result_id]] <- data.frame(
        Job = Index,
        Hypothesis = h_name,
        Block = block,
        OriginalDimension = 320L,
        CompanionRank = CompanionRank[[h_name]],
        AM_TRUE = time_true,
        AM_FALSE = time_false,
        MaxDifference = max(abs(true_values - false_values)),
        stringsAsFactors = FALSE
      )

      cat(
        h_name,
        "| block", block,
        "| TRUE:", round(time_true, 3),
        "| FALSE:", round(time_false, 3),
        "| max diff:", format(max(abs(true_values - false_values)), scientific = TRUE),
        "\n"
      )
    }
  }
}

Results <- do.call(rbind, Results)

stopifnot(
  nrow(Results) == NumberOfJobs * length(Hypotheses) * BlocksPerJob,
  all(is.finite(Results$AM_TRUE)),
  all(is.finite(Results$AM_FALSE)),
  all(is.finite(Results$MaxDifference))
)

write.csv(
  Results,
  "benchmark_runtime_raw.csv",
  row.names = FALSE
)


# ------------------------------------------------------------
# Numerical agreement
# ------------------------------------------------------------

max_difference <- max(Results$MaxDifference)

if (max_difference > 1e-10) {
  warning(
    "Maximum AM=TRUE / AM=FALSE difference exceeds 1e-10: ",
    format(max_difference, scientific = TRUE)
  )
}


# ------------------------------------------------------------
# Paper table
# ------------------------------------------------------------
#
# This mirrors the original evaluation: first average the five timing blocks
# within every benchmark job, then average the 25 independent job means.

JobMeans <- aggregate(
  cbind(AM_TRUE, AM_FALSE) ~ Job + Hypothesis + CompanionRank,
  data = Results,
  FUN = mean
)

stopifnot(
  nrow(JobMeans) == NumberOfJobs * length(Hypotheses)
)

Summary <- list()

for (h_id in seq_along(Hypotheses)) {

  h_name <- names(Hypotheses)[h_id]
  z <- JobMeans[JobMeans$Hypothesis == h_name, ]

  t_true <- mean(z$AM_TRUE)
  t_false <- mean(z$AM_FALSE)

  Summary[[h_id]] <- data.frame(
    Hypothesis = c(
      "Sex",
      "Diagnosis x region",
      "Eight groups x region"
    )[h_id],
    OriginalDimension = 320L,
    CompanionRank = CompanionRank[[h_name]],
    AM_TRUE = t_true,
    AM_FALSE = t_false,
    Speedup = t_false / t_true,
    Reduction = 100 * (1 - t_true / t_false),
    MaxDifference = max(
      Results$MaxDifference[Results$Hypothesis == h_name]
    ),
    stringsAsFactors = FALSE
  )
}

Summary <- do.call(rbind, Summary)

write.csv(
  JobMeans,
  "benchmark_runtime_job_means.csv",
  row.names = FALSE
)

write.csv(
  Summary,
  "benchmark_runtime_summary.csv",
  row.names = FALSE
)

Summary_print <- Summary
Summary_print$AM_TRUE <- round(Summary_print$AM_TRUE, 3)
Summary_print$AM_FALSE <- round(Summary_print$AM_FALSE, 3)
Summary_print$Speedup <- round(Summary_print$Speedup, 3)
Summary_print$Reduction <- round(Summary_print$Reduction, 1)

cat("\nFinal benchmark table:\n")
print(Summary_print, row.names = FALSE)

cat(
  "\nMaximum numerical difference:",
  format(max_difference, scientific = TRUE),
  "\n"
)
