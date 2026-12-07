# Whitelist exporter for creating a clean, publishable copy without restricted or derived data.
# Standalone usage from R_stan_results/final_code/:
#   Rscript run.R export-public <target_dir>
#   Rscript scripts/export_public_release.R <target_dir>

export_public_release <- function(target_dir, src_dir = ".") {
  if (missing(target_dir) || !nzchar(trimws(target_dir))) {
    stop("target_dir must be a non-empty directory path.")
  }
  src_norm <- normalizePath(src_dir, winslash = "/", mustWork = TRUE)
  tgt_abs  <- normalizePath(target_dir, winslash = "/", mustWork = FALSE)

  if (identical(tolower(src_norm), tolower(tgt_abs)) ||
      (startsWith(tolower(paste0(tgt_abs, "/")), tolower(paste0(src_norm, "/"))) &&
       identical(basename(tgt_abs), "data"))) {
    stop("Refusing to export into source directory or its data/ subdirectory.")
  }

  if (dir.exists(tgt_abs)) {
    existing <- list.files(tgt_abs, all.files = TRUE, no.. = TRUE)
    if (length(existing) > 0L) {
      stop(
        "Target directory already exists and is not empty: ", tgt_abs,
        ". Please choose a new directory name or remove the previous export manually."
      )
    }
  }

  r_files      <- sort(list.files(file.path(src_norm, "R"), pattern = "\\.R$", full.names = FALSE))
  script_files <- sort(list.files(file.path(src_norm, "scripts"), pattern = "\\.R$", full.names = FALSE))

  whitelist <- c(
    ".gitignore",
    "final_code.Rproj",
    "README.md",
    "renv.lock",
    "run.R",
    file.path("config", "config.R"),
    file.path("stan", "bass_ce_seirs.stan"),
    file.path("R", r_files),
    file.path("scripts", script_files),
    file.path("data", "derived", ".gitkeep")
  )

  missing_src <- whitelist[!file.exists(file.path(src_norm, whitelist))]
  if (length(missing_src)) {
    stop("Missing whitelisted source file(s): ", paste(missing_src, collapse = ", "))
  }

  dir.create(tgt_abs, recursive = TRUE, showWarnings = FALSE)
  for (rel in whitelist) {
    dst <- file.path(tgt_abs, rel)
    dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
    ok <- file.copy(file.path(src_norm, rel), dst, overwrite = TRUE, copy.date = TRUE)
    if (!ok) stop("Failed to copy whitelisted file: ", rel)
  }

  raw_placeholder_dir <- file.path(tgt_abs, "data", "raw_restricted")
  dir.create(raw_placeholder_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(
    enc2utf8(c(
      "Restricted raw data files are intentionally omitted from this public release.",
      "After obtaining access from the Zhejiang Provincial CDC / participating hospitals,",
      "place the following 5 workbooks into this directory before running `Rscript --vanilla run.R all`:",
      "  1. SARI_ILI_data.xlsx",
      "  2. 浙江省人口-年龄数据.xlsx",
      "  3. 年出生死亡率.xlsx",
      "  4. RSV住院费用.xlsx",
      "  5. RSV门诊费用.xlsx",
      "",
      "To verify software setup and run an end-to-end synthetic smoke test without restricted data:",
      "  Rscript --vanilla run.R check",
      "  Rscript --vanilla run.R demo"
    )),
    file.path(raw_placeholder_dir, "README.txt"),
    useBytes = TRUE
  )

  # Strict post-export boundary assertions
  data_files <- list.files(file.path(tgt_abs, "data"), recursive = TRUE, all.files = TRUE, no.. = TRUE)
  forbidden_data <- data_files[grepl("\\.(xlsx|xls|csv|rds|rda|rdata)$", data_files, ignore.case = TRUE)]
  if (length(forbidden_data)) {
    unlink(tgt_abs, recursive = TRUE, force = TRUE)
    stop("Security check failed: unexpected data file(s) in export: ", paste(forbidden_data, collapse = ", "))
  }
  if (dir.exists(file.path(tgt_abs, "outputs"))) {
    unlink(tgt_abs, recursive = TRUE, force = TRUE)
    stop("Security check failed: outputs/ directory must not exist in public export.")
  }

  message(sprintf(
    "[export-public] Exported %d whitelisted files to %s (0 restricted/derived data files included).",
    length(whitelist) + 1L, tgt_abs
  ))
  invisible(tgt_abs)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L || startsWith(args[1L], "-")) {
    stop("Usage: Rscript scripts/export_public_release.R <new_target_dir>")
  }
  export_public_release(args[1L], src_dir = ".")
}
