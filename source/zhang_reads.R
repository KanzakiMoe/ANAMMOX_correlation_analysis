# Based on the study's archived Zhang DADA2 analysis. Do not install packages at runtime.
if (!requireNamespace("dada2", quietly = TRUE)) {
  stop("Install Bioconductor dada2 first. See DOWNLOADS.md.")
}
suppressPackageStartupMessages({
  library(dada2)
})

# --- Simple CLI argument parser (no extra package dependency) ---
parse_args <- function(args) {
  res <- list(
    fastq_dir = "data",
    out_dir   = "zhang2026_gtdb_out",
    threads   = 6,
    fwd_primer = "AGRGTTYGATYMTGGCTCAG", # PacBio full-length 16S 27F
    rev_primer = "RGYTACCTTGTTACGACTT"   # PacBio full-length 16S 1492R
  )
  i <- 1L
  while (i <= length(args)) {
    key <- sub("^--", "", args[i])
    if (i < length(args) && key %in% names(res)) {
      val <- args[i + 1L]
      if (key == "threads") val <- as.integer(val)
      res[[key]] <- val
      i <- i + 2L
    } else {
      i <- i + 1L
    }
  }
  res
}

set.seed(42)
opt <- parse_args(commandArgs(trailingOnly = TRUE))
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)
nop_dir  <- file.path(opt$out_dir, "01_noprimers")
filt_dir <- file.path(opt$out_dir, "02_filtered")
dir.create(nop_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(filt_dir, recursive = TRUE, showWarnings = FALSE)

# --- 1. Discover PacBio HiFi FASTQ files ---
fns <- sort(list.files(opt$fastq_dir, pattern = "\\.fastq(\\.gz)?$", full.names = TRUE))
if (length(fns) != 10L) stop("Expected ten FASTQ inputs in: ", opt$fastq_dir)

sample_short <- sub("_GBT.*$", "", sub("\\.fastq(\\.gz)?$", "", basename(fns)))
sample_ids   <- paste0("Zhang2026_", sample_short)
stopifnot(length(unique(sample_ids)) == 10)
# Use explicit file ordering to avoid differences in locale-specific collation.
fixed <- c("A0923","A1022","B1022","BLFloatedSludge","Haru-A","Haru-B",
           "Haru-LS","Haru-L","TWTAerobic","TWTAnaerobic")
ix <- match(fixed, sample_short)
stopifnot(!anyNA(ix))
fns <- fns[ix]
sample_short <- sample_short[ix]
sample_ids <- sample_ids[ix]
message(sprintf("Found %d HiFi FASTQ files: %s", length(fns), paste(sample_short, collapse = ", ")))

# --- 2. Orient reads & remove PacBio 27F/1492R primers ---
nops <- file.path(nop_dir, paste0(sample_short, "_noprimer.fastq.gz"))
message("[1/4] Removing primers & orienting full-length 16S HiFi reads...")
prim <- removePrimers(
  fns, nops,
  primer.fwd = opt$fwd_primer,
  primer.rev = dada2:::rc(opt$rev_primer),
  orient = TRUE,
  verbose = TRUE
)

# --- 3. Quality & length filtering (full-length 16S: 1000-1600 bp) ---
filts <- file.path(filt_dir, paste0(sample_short, "_filt.fastq.gz"))
message("[2/4] Filtering HiFi reads (minLen=1000, maxLen=1600, maxEE=2)...")
track_filt <- filterAndTrim(
  nops, filts,
  minQ = 3,
  minLen = 1000,
  maxLen = 1600,
  maxN = 0,
  rm.phix = FALSE,
  maxEE = 2,
  multithread = opt$threads
)

# Keep only samples with >0 passing reads
keep <- file.exists(filts) & track_filt[, "reads.out"] > 0
filts <- filts[keep]
sample_short <- sample_short[keep]
sample_ids   <- sample_ids[keep]

# --- 4. PacBio HiFi error learning, ASV inference & chimera removal ---
message("[3/4] Dereplicating & learning PacBio HiFi error model...")
drp <- derepFastq(filts, verbose = TRUE)
names(drp) <- sample_ids
err <- learnErrors(drp, errorEstimationFunction = PacBioErrfun, BAND_SIZE = 32, multithread = opt$threads)

message("[4/4] Running DADA2 ASV inference & chimera removal...")
dd <- dada(drp, err = err, BAND_SIZE = 32, multithread = opt$threads)
seqtab <- makeSequenceTable(dd)
seqtab_nochim <- removeBimeraDenovo(
  seqtab,
  method = "consensus",
  minFoldParentOverAbundance = 3.5,
  multithread = opt$threads,
  verbose = TRUE
)
rownames(seqtab_nochim) <- sample_ids


# Keep the read counts independent of stochastic bootstrap classification.
write.csv(data.frame(Sequence=colnames(seqtab_nochim), t(seqtab_nochim), check.names=FALSE),
          file.path(opt$out_dir, "zhang_counts_by_sequence.csv"), row.names=FALSE)
writeLines(capture.output(sessionInfo()), file.path(opt$out_dir, "R_session.txt"))
