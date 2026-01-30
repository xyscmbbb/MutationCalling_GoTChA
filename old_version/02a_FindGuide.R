suppressMessages(suppressWarnings({
  library(Biostrings)
  library(parallel)
  library(ShortRead)
  library(dplyr)
  library(data.table)
  library(optparse)
  library(stringdist)
}))

expressions <- 2.5e5

# Define command-line options
option_list <- list(
  make_option(c("--input.dir"), type = "character", default = NULL, help = "Input directory that has the filtered fastq.gz files", metavar = "character"),
  make_option(c("--reverse.complement"), type = "logical", default = F, help = "Flag for reverse complement", metavar = "logical"),
  make_option(c("--testing"), type = "logical", default = F, help = "Testing flag", metavar = "logical"),
  make_option(c("--which.read"), type = "character", default = "R1", help = "Which read to use", metavar = "character"),
  make_option(c("--atac.barcodes"), type = "logical", default = F, help = "ATAC barcodes flag", metavar = "logical"),
  make_option(c("--primer.sequence"), type = "character", default = NULL, help = "Primer sequence", metavar = "character"),
  make_option(c("--primed.max.mismatch"), type = "integer", default = 3, help = "Max mismatch for primed sequence", metavar = "integer"),
  make_option(c("--atac.barcodes.file.path"), type = "character", default = NA, help = "ATAC barcodes file path", metavar = "character"),
  make_option(c("--chunk.size"), type = "integer", default = 0, help = "Chunk size and chunk==0 means not using chunks", metavar = "integer"),
  make_option(c("--out.file.path"), type = "character", default = NULL, help = "Output file path", metavar = "character"),
  make_option(c("--ncores"), type = "integer", default = 1, help = "Number of cores", metavar = "integer"),
  make_option(c("--control.sequence"), type = "character", default = NULL, help = "Control guide sequence", metavar = "character"),
  make_option(c("--control.max.mismatch"), type = "integer", default = 3, help = "Max mismatch for control guide sequence", metavar = "integer")
)

# Parse command-line options
opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# Check for required arguments
required_args <- c("input.dir", 
                   "reverse.complement", "testing", "which.read", "atac.barcodes",
                   "primer.sequence", "primed.max.mismatch", "atac.barcodes.file.path",
                   "chunk.size", "out.file.path","ncores","control.sequence","control.max.mismatch")

missing_args <- setdiff(required_args, names(opt)[!sapply(opt, is.null)])

if (length(missing_args) > 0) {
  stop(paste("Missing required arguments:", paste(missing_args, collapse = ", ")))
}

# Convert the parsed options to a list
config <- list(
  input.dir = opt$input.dir,
  reverse.complement = opt$reverse.complement,
  testing = opt$testing,
  which.read = opt$which.read,
  atac.barcodes = opt$atac.barcodes,
  primer.sequence = opt$primer.sequence,
  primed.max.mismatch = opt$primed.max.mismatch,
  atac.barcodes.file.path = opt$atac.barcodes.file.path,
  chunk.size = opt$chunk.size,
  out.file.path = opt$out.file.path,
  ncores = opt$ncores,
  control.sequence = opt$control.sequence,
  control.max.mismatch = opt$control.max.mismatch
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

## Define the subdirectories to process
subdirs <- c("aa", "ab", "ac", "ad", "af", "ag")

## Initialize an empty data frame to store all sequences
fastq.files.sequences <- data.frame()

## Loop through each subdirectory
for (subdir in subdirs) {
    message(sprintf("Processing directory: %s", subdir))
    
    # Set the directory path for the current subdirectory
    subdir_path <- file.path(input.dir, subdir)
    
    # Load in fastq.gz files in the current subdirectory
    fastq.files <- as.list(dir(path = subdir_path, pattern = ".fastq.gz"))
    if (length(fastq.files) == 0) {
        message(sprintf("---> No fastq files detected in folder: %s <---", subdir))
        next  # Skip to the next subdirectory if no fastq files are found
    }
    
    # Filter fastq.files to include only those containing "R3"
    filtered_fastq_files <- grep(which.read, fastq.files, value = TRUE)
    
    # Ensure there is only one file
    if (length(filtered_fastq_files) != 1) {
        stop(sprintf("There should be exactly one file containing 'R3' in %s.", subdir))
    }
    
    # Process the single FASTQ file
    subdir_sequences <- tryCatch({
        process_fastq_file <- function(file) {
            temp <- readFastq(dirPath = subdir_path, pattern = file)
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
        
        process_fastq_file(filtered_fastq_files)
    }, error = function(e) {
        stop(sprintf("Error processing file %s: %s", filtered_fastq_files, e$message))
    })
    
    # Extract barcodes from ids (string after 'r' and before space)
    subdir_sequences$ids <- sub(".*:r([A-Z]+).*", "\\1", subdir_sequences$ids)
    
    # Subset fastq files for testing
    if (testing == TRUE) {
        if (nrow(subdir_sequences) > 1000) {
            subdir_sequences <- subdir_sequences[1:1000, ]
        }
        message("------- FASTQ FILES SUBSAMPLED TO 1K READS FOR TESTING -------")
    }
    
    # Concatenate the sequences from this subdirectory with the main data frame
    fastq.files.sequences <- rbind(fastq.files.sequences, subdir_sequences)
}

# Print a summary of the concatenated sequences
print(head(fastq.files.sequences))


#str(fastq.files.sequences) # dataframe

##############################################################
#######################Primed sequences#######################
##############################################################

# Convert fastq.files.sequences to data.table for faster processing
fastq.files.sequences <- as.data.table(fastq.files.sequences)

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


message("Subset guide after ",nchar(primer.sequence)," bp")
# Subset the sequences to be 20 bp long starting from (length(primer.sequence) + 1)
Guide.output <- data.frame(
  sequences = substr(Primed.output$sequences, nchar(primer.sequence) + 1, nchar(primer.sequence) + 20),
  ids = Primed.output$ids
)
print(head(Guide.output))


# Function to calculate mismatches and filter sequences while keeping ids
filter_guides <- function(guides, ids, control.sequence, max.mismatch) {
  # Calculate Hamming distance between each guide and the control sequence
  distances <- stringdist::stringdist(guides, control.sequence, method = "hamming")
  
  # Filter guides and ids that have smaller than max.mismatch
  filtered_guides <- guides[distances < max.mismatch]
  filtered_ids <- ids[distances < max.mismatch]
  
  # Return a data frame with filtered guides and their corresponding ids
  return(data.frame(sequences = filtered_guides, ids = filtered_ids))
}

# Use the function to filter out sequences in guides while keeping ids
Filtered.output <- filter_guides(Guide.output$sequences, Guide.output$ids, control.sequence, control.max.mismatch)
keep.ids <- unique(Filtered.output$ids)

message(length(keep.ids), " cells were found with that guide.")
write.csv(keep.ids, file = paste0(out.file.path,"/ids.csv"), row.names = FALSE, quote = FALSE)
message("Barcodes are saved to ", paste0(out.file.path,"/ids.csv"))

# Step 1: Identify the guides in Guide.output that are not in Filtered.output
guides_not_in_filtered <- Guide.output$sequences[!(Guide.output$sequences %in% Filtered.output$sequences)]

# Step 2: Calculate the frequency of each of these guides
guide_freq <- table(guides_not_in_filtered)

# Step 3: Sort the guides by frequency in descending order
sorted_guide_freq <- sort(guide_freq, decreasing = TRUE)
print(head(sorted_guide_freq))

# Step 4: Extract the top 3 guides with the highest frequency
top_3_guides <- paste(names(sorted_guide_freq)[1:3], collapse = " ")

# Print the top 3 guides
message("The top 3 guides that appeared most frequently: ",top_3_guides)
message(nrow(sorted_guide_freq)," other unique guides were found.")

write.csv(sorted_guide_freq, file = paste0(out.file.path,"/guides.csv"), row.names = FALSE, quote = FALSE)
message("Guides saved to ", paste0(out.file.path,"/guides.csv"))


