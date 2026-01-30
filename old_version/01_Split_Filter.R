library(Gotcha) 
library(optparse)
library(parallel)

# Define the list of options
option_list <- list(
  make_option("--fastq_path", type = "character", default = NULL, help = "path to input fastq files", metavar = "character"),
  make_option("--out_path", type = "character", default = NULL, help = "output file path", metavar = "character"),
  make_option("--read", type = "character", default = NULL, help = "R1 or R2", metavar = "character"),
  make_option("--ncores", type = "integer", default = 1, help = "number of cores running in parallel")
)

# Parse the options
opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

path_to_fastq = opt$fastq_path
# Path where to store split and filtered .fastq files:
path_out = opt$out_path
ncores = opt$ncores
read = opt$read
reverse = opt$reverse

# Print the arguments
cat("Input file path:", path_to_fastq, "\n")
cat("Output file path:", path_out, "\n")
cat("Read:", read, "\n")
cat("Number of cores:", ncores, "\n")

message("------- SPLITTING FASTQ FILES -------")

FastqSplit(path = path_to_fastq,
            out = path_out,
            reads = 10000000,
            ncores = ncores)

message("------- FILTERING SEQUENCES -------")

FastqFiltering(out = path_out,
               min.quality = 15,
               min.bases = 1,
               which.read = read,
               #read.region = c(31:34),
               ncores = ncores)

           ncores = ncores)

