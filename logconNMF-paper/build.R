# Reproducible build script for the logconNMF IEEE Transactions on Signal Processing manuscript.
# Run from logconNMF-paper/:  Rscript build.R [--figures]

args <- commandArgs(trailingOnly = TRUE)
if ("--figures" %in% args || !file.exists("figures/fig_gcms_real.pdf")) {
  cat("Generating publication figures...\n")
  stopifnot(system2("Rscript", "generate_figures.R") == 0L)
}

tinytex_bin <- file.path(Sys.getenv("APPDATA"), "TinyTeX", "bin", "windows")
pdflatex <- file.path(tinytex_bin, "pdflatex.exe")
bibtex   <- file.path(tinytex_bin, "bibtex.exe")
if (!file.exists(pdflatex)) pdflatex <- "pdflatex"
if (!file.exists(bibtex))   bibtex   <- "bibtex"

run_step <- function(cmd, args) {
  status <- system2(cmd, args)
  if (!identical(status, 0L)) {
    stop(sprintf("Command failed (%d): %s %s", status, cmd, paste(args, collapse = " ")))
  }
}

run_step(pdflatex, c("-interaction=nonstopmode", "logconNMF.tex"))
run_step(bibtex,   c("logconNMF"))
run_step(pdflatex, c("-interaction=nonstopmode", "logconNMF.tex"))
run_step(pdflatex, c("-interaction=nonstopmode", "logconNMF.tex"))
cat("Successfully compiled logconNMF.pdf\n")
