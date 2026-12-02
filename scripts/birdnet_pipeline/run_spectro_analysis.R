suppressMessages(library(warbleR))
work <- Sys.getenv("BIRDNET_WORK", "birdnet_work")  # relative to the project root
dir.create(work, showWarnings = FALSE)
est <- readRDS("data/raw/extended_selection_table.RDS")
sp <- spectro_analysis(X = est, bp = c(0.5, 8), wl = 512, ovlp = 50, parallel = 5, pb = FALSE)
saveRDS(sp, file.path(work, "spectro_analysis.RDS"))
cat("done", nrow(sp), ncol(sp), "\n")
