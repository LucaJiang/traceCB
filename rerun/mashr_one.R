# Execute exactly the existing fit_one_file function on one independent replicate.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) >= 2)
source_path <- args[1]
simulation_file <- args[2]
lines <- readLines(source_path)
main_line <- grep('^opts <- parse_args', lines)
stopifnot(length(main_line)==1)
eval(parse(text=lines[seq_len(main_line-1)]),envir=.GlobalEnv)
suppressPackageStartupMessages(library(mashr))
opts <- parse_args(args[-c(1,2)])
fit_one_file(simulation_file,opts)
