# ==============================================================================
# STATE -- download the public data used in the empirical example
#
# Dataset: Neurophysiological Dataset of Stress Resilience During
#          Human-Computer Interaction, v1.0.0 (Roy & Nuamah, 2026), PhysioNet.
#          https://doi.org/10.13026/x3vc-p627   License: ODbL v1.0
#
# Only the light files are downloaded (no EEG, fNIRS or eye tracking):
#   demographicCDrisk.csv      age, gender, CD-RISC score per participant
#   PPG/<participant>/IBI.csv  inter-beat intervals from the Empatica E4 wristband
#   PPG/<participant>/tags.csv protocol event markers (Unix time)
#
# Run from the repository root:   Rscript R/data/download-physionet.R
# Output: data-raw/physionet/ (same folder layout as on PhysioNet)
# Base R only. Files already downloaded are skipped.
# ==============================================================================

base_url <- "https://physionet.org/files/neuro-stress-resilience-hci/1.0.0"
out_dir  <- "data-raw/physionet"

dir.create(file.path(out_dir, "PPG"), recursive = TRUE, showWarnings = FALSE)


# ---- helpers -----------------------------------------------------------------

# download one file unless it is already there
fetch <- function(remote, local) {
  if (file.exists(local)) return(invisible(local))
  dir.create(dirname(local), recursive = TRUE, showWarnings = FALSE)
  download.file(remote, local, mode = "wb", quiet = TRUE)
  invisible(local)
}

# subfolders listed on a PhysioNet directory page (links that end in "/")
list_folders <- function(url) {
  page  <- readLines(url, warn = FALSE)
  links <- regmatches(page, gregexpr('href="[^"?#]+/"', page))
  links <- unlist(links)
  links <- sub('^href="', "", sub('/"$', "", links))
  links <- basename(links)
  unique(links[links != "" & links != ".." & !grepl("^https?:", links)])
}


# ---- demographics ------------------------------------------------------------

fetch(
  remote = file.path(base_url, "demographicCDrisk.csv"),
  local  = file.path(out_dir, "demographicCDrisk.csv")
)


# ---- inter-beat intervals and event markers ----------------------------------

participants <- list_folders(file.path(base_url, "PPG", ""))
participants <- participants[grepl("^[Pp]", participants)]

cat("participants found:", length(participants), "\n")

for (id in participants) {

  for (f in c("IBI.csv", "tags.csv")) {

    ok <- tryCatch(
      {
        fetch(
          remote = file.path(base_url, "PPG", id, f),
          local  = file.path(out_dir, "PPG", id, f)
        )
        TRUE
      },
      error   = function(e) { unlink(file.path(out_dir, "PPG", id, f)); FALSE },
      warning = function(w) { unlink(file.path(out_dir, "PPG", id, f)); FALSE }
    )

    if (!ok) cat("  missing:", id, f, "\n")
  }
}

cat("done ->", out_dir, "\n")
