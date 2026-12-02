# Export call waveforms from the extended selection table for the BirdNET pipeline.
# Writes, into BIRDNET_WORK (default: birdnet_work/, relative to the project root):
#   calls_int16.bin  concatenated 16-bit samples of every call's wave object
#   calls_meta2.csv  one row per call: file name, length, sample rate, offset in the binary,
#                    call start/end (s) within the wave, recording, bird ID and block
# Run from the project root. Requires tuneR (the wave objects are stored in the table).
suppressMessages(library(tuneR))
work <- Sys.getenv("BIRDNET_WORK", "birdnet_work")
dir.create(work, showWarnings = FALSE)

e <- readRDS("data/raw/extended_selection_table.RDS")
w <- attr(e, "wave.objects")
stopifnot(identical(names(w), e$sound.files))

lens  <- vapply(w, function(z) length(z@left), numeric(1))
rates <- vapply(w, function(z) z@samp.rate, numeric(1))
offset <- c(0, cumsum(lens)[-length(lens)])

con <- file(file.path(work, "calls_int16.bin"), "wb")
for (z in w) writeBin(as.integer(z@left), con, size = 2)
close(con)

meta <- data.frame(
  sound.files = e$sound.files,
  n_samples = lens, samp_rate = rates, offset = offset,
  start_s = e$start, end_s = e$end,
  recording = sub("\\.wav_.*$", "", e$sound.files),
  ID = e$ID, record.block = e$record.block)
write.csv(meta, file.path(work, "calls_meta2.csv"), row.names = FALSE)
cat("exported", nrow(meta), "calls to", work, "\n")
