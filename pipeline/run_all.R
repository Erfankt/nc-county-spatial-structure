# run_all.R -- reproduce the full analysis and the app data for one or more states.
# Run from the REPOSITORY ROOT:
#
#   Rscript pipeline/run_all.R                 North Carolina (the default)
#   Rscript pipeline/run_all.R TX              one state
#   Rscript pipeline/run_all.R NC SC VA        several states
#   Rscript pipeline/run_all.R --all           the 50 states and DC, skipping those already built
#
# Options
#   --quick           fast trial build: far fewer permutations and draws (labelled as such in the app)
#   --force           with --all, rebuild states that already have app data
#   --skip-download   reuse data/derived/<ST>/ instead of calling the Census API (same as SKIP_DOWNLOAD=1)
#   --cores=N         worker processes for the slow steps (default: up to 4; same as N_CORES=N)
#
# Needs R >= 4.1 and the packages in pipeline/install_packages.R.
# Step 01 needs CENSUS_API_KEY (see README). Steps 02-04 run offline from data/derived/<ST>/.
#
# A state takes roughly half an hour per 100 counties on one core at the full settings; nearly
# all of that is the margin-of-error stability step, which uses the worker processes. A state
# that fails does not stop the others; the summary at the end lists what happened to each.

.ra <- new.env()
.ra$args <- commandArgs(trailingOnly = TRUE)
.ra$flag <- function(f) f %in% .ra$args
.ra$opts <- grepl("^--", .ra$args)

if (.ra$flag("--quick")) Sys.setenv(QUICK = "1")
if (.ra$flag("--skip-download")) Sys.setenv(SKIP_DOWNLOAD = "1")
.ra$cores <- sub("^--cores=", "", grep("^--cores=", .ra$args, value = TRUE))
if (length(.ra$cores)) Sys.setenv(N_CORES = .ra$cores[1])
.ra$unknown <- setdiff(sub("=.*$", "", .ra$args[.ra$opts]),
                       c("--all", "--quick", "--force", "--skip-download", "--cores"))
if (length(.ra$unknown)) stop("Unknown option: ", paste(.ra$unknown, collapse = " "), call. = FALSE)

# The state table and resolve_state() live in the configuration; load them once to read the arguments.
source("pipeline/R/00_config.R")
.ra$requested <- .ra$args[!.ra$opts]
if (.ra$flag("--all")) {
  .ra$states <- STATE_TABLE$abbr
} else if (length(.ra$requested)) {
  .ra$states <- unique(vapply(.ra$requested, function(s) resolve_state(s)$abbr, character(1)))
} else {
  .ra$states <- resolve_state(Sys.getenv("STATE", unset = DEFAULT_STATE))$abbr
}
if (.ra$flag("--all") && !.ra$flag("--force")) {
  .ra$built  <- file.exists(file.path("app", "data", .ra$states, "metadata.json"))
  if (any(.ra$built)) message("Already built, skipped (use --force to rebuild): ", paste(.ra$states[.ra$built], collapse = " "))
  .ra$states <- .ra$states[!.ra$built]
}

.ra$step <- function(file) source(file, echo = FALSE)
.ra$run_state <- function(st) {
  Sys.setenv(STATE = st)
  skip_dl <- identical(Sys.getenv("SKIP_DOWNLOAD"), "1") &&
    file.exists(file.path("data", "derived", st, "county_indicators.rds")) &&
    file.exists(file.path("data", "derived", st, "county_geometry.rds"))
  if (!skip_dl) .ra$step("pipeline/R/01_data.R")
  source("pipeline/R/00_config.R"); source("pipeline/R/helpers.R")
  scope <- analysis_scope(load_geoms())
  note  <- "full results"
  if (scope$spatial) {
    .ra$step("pipeline/R/02_spatial_structure.R")
    if (scope$models) {
      # The models are a side analysis: if they cannot be fitted for a state, keep the rest.
      ok <- tryCatch({ .ra$step("pipeline/R/03_spatial_models.R"); TRUE },
                     error = function(e) { message("03_spatial_models.R failed for ", st, ": ", conditionMessage(e)); FALSE })
      if (!ok) {
        unlink(file.path("outputs", st, "tables", list.files(file.path("outputs", st, "tables"), pattern = "^model_")))
        note <- "full results, models failed"
      }
    } else {
      unlink(file.path("outputs", st, "tables", list.files(file.path("outputs", st, "tables"), pattern = "^model_")))
      note <- paste0("full results, no models (", count_label(scope$n_latest), ")")
    }
  } else {
    note <- paste0("values only (", count_label(scope$n_latest), ")")
  }
  .ra$step("pipeline/R/04_export.R")
  note
}

.ra$log <- data.frame(state = character(), result = character(), minutes = numeric())
for (.st in .ra$states) {
  .ra$t0 <- Sys.time()
  .ra$res <- tryCatch(.ra$run_state(.st), error = function(e) paste("FAILED:", conditionMessage(e)))
  if (exists(".pipeline_cl", envir = globalenv())) {           # workers left behind by a failed step
    try(parallel::stopCluster(get(".pipeline_cl", envir = globalenv())), silent = TRUE)
    rm(".pipeline_cl", envir = globalenv())
  }
  .ra$log[nrow(.ra$log) + 1, ] <- list(.st, .ra$res, round(as.numeric(difftime(Sys.time(), .ra$t0, units = "mins")), 1))
  if (grepl("^FAILED", .ra$res)) message("\n", .st, " ", .ra$res, "\n")
  rm(list = ls(envir = globalenv()), envir = globalenv())      # nothing carries over to the next state
}

message("\n==== Summary ====")
if (nrow(.ra$log)) print(.ra$log, row.names = FALSE, right = FALSE) else message("Nothing to do.")
if (any(grepl("^FAILED", .ra$log$result))) quit(status = 1)
