# TOOL hyphen-replace.R: "Replace hyphens in FASTQ file names with underscores" (Given a tar package of FASTQ files, this tool replaces any hyphens in the FASTQ file names with underscores. The tool is meant to make file names suitable for the OTU and ASV workflows.)
# INPUT reads.tar: "Tar package containing the FASTQ files" TYPE GENERIC
# OUTPUT renamed.fastqs.tar
# OUTPUT samples.fastqs.txt
# RUNTIME R-4.4.3-asv
# SLOTS 1
# TOOLS_BIN ""

source(file.path(chipster.common.lib.path, "tool-utils.R"))
source(file.path(chipster.common.lib.path, "zip-utils.R"))

# check out if the file is compressed and if so unzip it
unzipIfGZipFile("reads.tar")

# Read the contents of the tar file into a list
system("tar tf reads.tar > tar.contents")
file.list <- scan("tar.contents", what = "", sep = "\n")

# Check that the input is a valid tar file
if (length(file.list) == 0) {
    stop(paste("CHIPSTER-NOTE: ", "It seems your input file is not a valid Tar package. Please check your input file."))
}
# Check if tar package contains folders
if (grepl("/", file.list[1])) {
    stop(paste(
        "CHIPSTER-NOTE: ",
        "It seems your Tar package contains folders. The FASTQ files need to be in the root of the package, not in subfolders."
    ))
}

# untar the tar package to input_folder and list the filenames
untar("reads.tar", exdir = "input_folder")

# list the full file names
filenames <- list.files("input_folder", full.names = TRUE)

# rename the fastq files in input_folder: replace any hyphens with underscores
new.filenames <- file.path(dirname(filenames), gsub("-", "_", basename(filenames)))
file.rename(filenames, new.filenames)

# make a output tar package named renamed:fastqs.tar and gzip
system("gzip input_folder/*.fq input_folder/*.fastq")

# list the renamed files, as they are in the output tar
writeLines(list.files("input_folder"), "samples.fastqs.txt")

system("cd input_folder && tar cf ../renamed.fastqs.tar -- *")
