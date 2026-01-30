suppressMessages(suppressWarnings({
  library(Biostrings)
  library(parallel)
  library(ShortRead)
  library(dplyr)
  library(data.table)
  library(optparse)
}))

expressions <- 2.5e5

# Define command-line options
option_list <- list(
  make_option(c("--input.dir"), type = "character", default = NULL, help = "Input directory that has the filtered fastq.gz files", metavar = "character"),
  make_option(c("--wt.max.mismatch"), type = "integer", default = 0, help = "Max mismatch for wild type sequence", metavar = "integer"),
  make_option(c("--mut.max.mismatch"), type = "integer", default = 0, help = "Max mismatch for mutant sequence", metavar = "integer"),
  make_option(c("--reverse.complement"), type = "logical", default = F, help = "Flag for reverse complement", metavar = "logical"),
  make_option(c("--testing"), type = "logical", default = F, help = "Testing flag", metavar = "logical"),
  make_option(c("--which.read"), type = "character", default = "R1", help = "Which read to use", metavar = "character"),
  make_option(c("--atac.barcodes"), type = "logical", default = F, help = "ATAC barcodes flag", metavar = "logical"),
  make_option(c("--primer.sequence"), type = "character", default = NULL, help = "Primer sequence", metavar = "character"),
  make_option(c("--primed.max.mismatch"), type = "integer", default = 3, help = "Max mismatch for primed sequence", metavar = "integer"),
  make_option(c("--atac.barcodes.file.path"), type = "character", default = NA, help = "ATAC barcodes file path", metavar = "character"),
  make_option(c("--wt.sequence"), type = "character", default = NULL, help = "Wild type sequence", metavar = "character"),
  make_option(c("--mut.sequence"), type = "character", default = NULL, help = "Mutant sequence", metavar = "character"),
  make_option(c("--mutation.start"), type = "integer", default = NULL, help = "Mutation start position", metavar = "integer"),
  make_option(c("--mutation.end"), type = "integer", default = NULL, help = "Mutation end position", metavar = "integer"),
  make_option(c("--chunk.size"), type = "integer", default = 0, help = "Chunk size and chunk==0 means not using chunks", metavar = "integer"),
  make_option(c("--out.file.path"), type = "character", default = NULL, help = "Output file path", metavar = "character"),
  make_option(c("--ncores"), type = "integer", default = 1, help = "Number of cores", metavar = "integer"),
  make_option(c("--id.path"), type = "character", default = NULL, help = "Cell barcodes to be kept", metavar = "character")
)

# Parse command-line options
opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# Check for required arguments
required_args <- c("input.dir", "wt.max.mismatch", "mut.max.mismatch",
                   "reverse.complement", "testing", "which.read", "atac.barcodes",
                   "primer.sequence", "primed.max.mismatch", "atac.barcodes.file.path",
                   "wt.sequence", "mut.sequence", "mutation.start", "mutation.end",
                   "chunk.size", "out.file.path","ncores","id.path")

missing_args <- setdiff(required_args, names(opt)[!sapply(opt, is.null)])

if (length(missing_args) > 0) {
  stop(paste("Missing required arguments:", paste(missing_args, collapse = ", ")))
}

# Convert the parsed options to a list
config <- list(
  input.dir = opt$input.dir,
  wt.max.mismatch = opt$wt.max.mismatch,
  mut.max.mismatch = opt$mut.max.mismatch,
  reverse.complement = opt$reverse.complement,
  testing = opt$testing,
  which.read = opt$which.read,
  atac.barcodes = opt$atac.barcodes,
  primer.sequence = opt$primer.sequence,
  primed.max.mismatch = opt$primed.max.mismatch,
  atac.barcodes.file.path = opt$atac.barcodes.file.path,
  wt.sequence = opt$wt.sequence,
  mut.sequence = opt$mut.sequence,
  mutation.start = opt$mutation.start,
  mutation.end = opt$mutation.end,
  chunk.size = opt$chunk.size,
  out.file.path = opt$out.file.path,
  ncores = opt$ncores,
  id.path = opt$id.path
)

# Load the config list into the global environment
list2env(config, envir = .GlobalEnv)

# Print out the configuration
message("Configuration:")
print(config)


WTcount <- MUTcount <- WT <- MUT <- NULL # To prevent non-declared global variables
message("------- BEGIN MUTATION CALLING FUNCTION -------")

##############################################################
#######################Preprare data##########################
##############################################################

## Load in fastq.gz files (after Split and Filter)
fastq.files = as.list(dir(path = input.dir, pattern = ".fastq.gz"))
if(length(fastq.files) == 0){
    stop("---> No fastq files detected in folder <---")
}

## Extract sequences from fastq files
# Filter fastq.files to include only those containing "R3"
filtered_fastq_files <- grep(which.read, fastq.files, value = TRUE)

# Ensure there is only one file
if (length(filtered_fastq_files) != 1) {
    stop("There should be exactly one file containing 'R3'.")
}

# Function to extract sequences and IDs (barcodes)
process_fastq_file <- function(file) {
    temp <- readFastq(dirPath = input.dir, pattern = file)
    message("------- SEQUENCES OBTAINED FROM FASTQ FILES -------")
    sequences <- sread(temp)  # Extract sequences
    ids <- ShortRead::id(temp)  # Extract IDs (barcodes)
    
    # Convert to data frame
    df <- data.frame(
        sequences = as.character(sequences),
        ids = as.character(ids)
    )
    message("------- DATAFRAME FOR THE SAMPLE GENERATED -------")
    return(df)
}

# Process the single FASTQ file
fastq.files.sequences <- tryCatch({
    process_fastq_file(filtered_fastq_files)
}, error = function(e) {
    stop(sprintf("Error processing file %s: %s", filtered_fastq_files, e$message))
})

# Extract barcodes from ids (string after 'r' and before space)
fastq.files.sequences$ids <- sub(".*:r([A-Z]+).*", "\\1", fastq.files.sequences$ids)

# Subset fastq files for testing
if (testing == TRUE) {
    if (nrow(fastq.files.sequences) > 1000) {
        fastq.files.sequences <- fastq.files.sequences[1:1000, ]
    }
    message("------- FASTQ FILES SUBSAMPLED TO 1K READS FOR TESTING -------")
}

#str(fastq.files.sequences) # dataframe

##############################################################
#######################Primed sequences#######################
##############################################################

# Convert fastq.files.sequences to data.table for faster processing
fastq.files.sequences <- as.data.table(fastq.files.sequences)
message(nrow(fastq.files.sequences), " reads in total.")
message(length(unique(fastq.files.sequences$ids)), " cells in total.")

if (!is.null(id.path)){
    # Read ids from the id.path file, ignoring the first row
    ids <- read.table(id.path, header = FALSE, stringsAsFactors = FALSE)[-1, ]
    #print(head(ids))
    #print(head(fastq.files.sequences$ids))
    #fastq.files.sequences$ids <- as.character(fastq.files.sequences$ids)
    #ids <- as.character(ids)

    # Subset fastq.files.sequences to only contain rows with ids in the id list
    match_condition <- fastq.files.sequences$ids %in% ids
    fastq.files.sequences <- fastq.files.sequences[match_condition, ]
    message(length(unique(fastq.files.sequences$ids)), " cells were lefted with matched barcodes.")
}

# Define the function to identify cell barcodes with primed reads
FindPrimedSeq <- function(seqs) {
  primed.index <- vcountPattern(
    primer.sequence,
    substr(as.character(seqs), 1, nchar(primer.sequence)),
    max.mismatch = primed.max.mismatch,
    with.indels = FALSE
  ) == 1
  return(primed.index)
}

if (chunk.size == 0) {
  # Identify cell barcodes with primed reads
  primed.index <- FindPrimedSeq(fastq.files.sequences$sequences)
} else {
  # Split the data into chunks
  chunks <- split(fastq.files.sequences$sequences, (seq(nrow(fastq.files.sequences)) - 1) %/% chunk.size)
  # Process each chunk in parallel
  primed.index.list <- mclapply(chunks, FindPrimedSeq, mc.cores = ncores)
  # Combine the results
  primed.index <- unlist(primed.index.list)
}

# Subset data frame based on primed reads
Primed.output <- fastq.files.sequences[primed.index, ]

# Print relevant information
message("------- PRIMED READS IDENTIFIED -------")
message("number of starting reads = ", nrow(fastq.files.sequences))
message("number of primed reads = ", nrow(Primed.output))
message("% of primed reads = ", round((nrow(Primed.output) / nrow(fastq.files.sequences) * 100), 2))

#str(Primed.output) # dataframe

##############################################################
#######################Genotyping#############################
##############################################################

# Genotype each read
# Define the function to process a chunk of data for Genotyping
GenotypeReads <- function(chunk) {
  chunk$WT <- vcountPattern(
    wt.sequence,
    substr(as.character(chunk$sequences), mutation.start, mutation.end),
    max.mismatch = wt.max.mismatch,
    with.indels = FALSE
  )
  chunk$MUT <- vcountPattern(
    mut.sequence,
    substr(as.character(chunk$sequences), mutation.start, mutation.end),
    max.mismatch = mut.max.mismatch,
    with.indels = FALSE
  )
  return(chunk)
}

if (chunk.size == 0) {
  # Process the entire data frame without parallel processing
  Genotyped.output <- GenotypeReads(Primed.output)
  str(Genotyped.output)
} else {
  # Split the data into chunks
  chunks <- split(Primed.output, (seq(nrow(Primed.output)) - 1) %/% chunk.size)
  # Process each chunk in parallel
  Genotyped.chunk.list <- mclapply(chunks, GenotypeReads, mc.cores = ncores)
  # Combine the results
  Genotyped.output <- rbindlist(Genotyped.chunk.list)
}

message("Reads genotyping done...")

# Search for genotyping information
Genotyped.output <- Genotyped.output %>%
  mutate(
    ReadGenotype = NA,
    ReadGenotype = ifelse(rowSums(cbind(WT == 1, MUT == 1)) == 2, "Ambiguous", ReadGenotype),
    ReadGenotype = ifelse(rowSums(cbind(WT == 0, MUT == 0)) == 2, "No information", ReadGenotype),
    ReadGenotype = ifelse(rowSums(cbind(WT == 1, MUT == 0)) == 2, "WT", ReadGenotype),
    ReadGenotype = ifelse(rowSums(cbind(WT == 0, MUT == 1)) == 2, "MUTANT", ReadGenotype)
  ) %>%
  filter(!is.na(ReadGenotype))

# Combine rows with the same ids
Genotyped.output <- as.data.frame(Genotyped.output)
Genotyped.output <- Genotyped.output %>%
group_by(ids) %>%
summarise(
    sequences = paste(sequences, collapse = "|"),
    WT = sum(WT),
    MUT = sum(MUT)
  ) %>%
  ungroup()

message("Merged the same cell barcode...")
#str(Genotyped.output) # dataframe
message(nrow(Genotyped.output)," cells have genotyping information...")

if(reverse.complement){
    Genotyped.output <- Genotyped.output %>%
    mutate(ids = as.character(reverseComplement(DNAStringSet(ids))))
    message("------- WARNING: Cell barcodes (CB) have been reverse complemented due to sequencer used -------")
    #message("------- WARNING: Now the ID column contains the reverse complemented CB of the input fastq.gz files -------")
}

write.csv(Genotyped.output, file = out.file.path, row.names = FALSE, quote = FALSE)
message("Data frame saved to ", out.file.path)
