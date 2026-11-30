# TOOL dada2-assign-taxonomy-silva144.R: "Assign taxonomy with Silva v.144" (Assign taxonomy to the sequence variants. This tool uses SILVA v.144 reference files for assignment and temporarily requires downloading and importing the reference files to Chipster. Please see the full manual page for instructions. The names of the ASV sequences are changed to ASV1, ASV2... just for visualisation. Check the manual for more information.)
# INPUT seqtab_nochim.Rda: "Seqtab object saved as .Rda file." TYPE GENERIC (File is produced with tool "Make contigs and remove chimeras" and named seqtab_nochim.Rda.)
# INPUT OPTIONAL taxa_reference.fasta: "Own reference training fasta for assignTaxonomy" TYPE GENERIC (Provide the Silva 144 genus-level reference file, or the species-level reference file when assigning taxonomy to species level.)
# INPUT OPTIONAL species_reference.fasta: "Own reference training fasta for assignSpecies" TYPE GENERIC (Provide the Silva 144 assignSpecies file for exact, 100% identity, species level assignment.)
# OUTPUT taxonomy-assignment-matrix.Rda
# OUTPUT OPTIONAL taxa_seqtab_combined.tsv
# OUTPUT OPTIONAL taxonomy_assignment.tsv
# PARAMETER boot: "The minimum bootstrap confidence for assigning a taxonomic level" TYPE INTEGER FROM 0 TO 100 DEFAULT 50 (The minimum bootstrap confidence score for assigning a taxonomic level)
# PARAMETER tryrc: "Try the reverse-complement of each sequence for classification if it is a better match to the reference sequences" TYPE [yes, no] DEFAULT no (If set to yes, use the reverse-complement of each sequences for classification if it is a better match to the reference sequences than the original sequence.)
# PARAMETER species: "Assign sequences to the species level" TYPE [yes, no] DEFAULT no (Do you want to assign the sequences to the species level if there is an exact match 100% identity between ASVs and sequenced reference strains?)
# PARAMETER combine_tables: "Combine the taxonomy and the sequence table" TYPE [yes,no] DEFAULT yes (If set to yes, it combines the taxonomy and the sequence/ASV table into one .tsv file, otherwise the tsv file consist only of the taxonomy table.)
# RUNTIME R-4.4.3-asv
# SLOTS 1

# ES 08.2022
# added slot 2 for unite/ITD databases

# HJ 30.11.2026 temporary tool to accomodate the additional taxonomic level (kingdom) in Silva 144. Accepts only user-provided reference files.
source(file.path(chipster.common.lib.path, "tool-utils.R"))
source(file.path(chipster.common.lib.path, "zip-utils.R"))

# load library dada2
library(dada2)
# packageVersion("dada2")

load("seqtab_nochim.Rda", verbose = TRUE)
# name seqtab.nochim

# paths to silva-reference files: path1 for assign_taxonomy and path2 for addSpecies

if (file.exists("taxa_reference.fasta")) {
    path1 <- "taxa_reference.fasta"
} else {
    stop(paste(
        "CHIPSTER-NOTE: ",
        "Please provide the Silva v.144 reference file (see the manual page for instructions). This is a temporary requirement while the Chipster tools are being adapted to Silva 144."
    ))
    #    path1 <- c(file.path(chipster.tools.path, "dada2-silva-reference", "silva_nr99_v144_toGenus_trainset.fa.gz"))
}
if (tryrc == "yes") {
    tryrc <- TRUE
} else {
    tryrc <- FALSE
}


set.seed(100) # Initialize random number generator for reproducibility
# run command assignTaxonomy verbose not important
taxa <- assignTaxonomy(
    seqtab.nochim,
    path1,
    minBoot = boot,
    multithread = as.integer(chipster.threads.max),
    tryRC = tryrc
)

# temporary fix for Silva 144 (Silva 144 has "domain" as the new highest taxonomic level but DADA2 doesn't output it yet)
# for now, removing the new level Kingdom, because including it breaks analysis tools
taxa <- subset(taxa, select = -Phylum)
colnames(taxa) <- c("Domain", "Phylum", "Class", "Order", "Family", "Genus")

# check if parameter species yes, otherwise skip species level assignment. Use reference file if selected otherwise Silva v.138.2
if (species == "yes") {
    if ((file.exists("species_reference.fasta"))) {
        path2 <- "species_reference.fasta"
    } else {
        if (file.exists("taxa_reference.fasta")) {
            stop(paste(
                "CHIPSTER-NOTE: ",
                "You didn't give a reference file for exact Species level assignment, but you wanted to use your own
            reference file for assignTaxonomy and selected the addSpecies parameter yes. Run the tool again by selecting addSpecies no."
            ))
        } else {
            stop(paste(
                "CHIPSTER-NOTE: ",
                "Please provide the Silva v.144 reference file for species addition (see the manual page for instructions). This is a temporary requirement while the Chipster tools are being adapted to Silva v.144."
            ))

            #    path2 <- c(file.path(chipster.tools.path, "dada2-silva-reference", "silva_v144_assignSpecies.fa.gz"))
        }
    }
    # run addSpecies()
    taxa <- addSpecies(taxa, path2, tryRC = tryrc)
}


# save the taxonomy table as taxonomy-assignment-matrix.Rda
save(taxa, file = "taxonomy-assignment-matrix.Rda")

# rename seqtab.nochim colnames to asv1, asv2 instead of long sequences...
colnames(seqtab.nochim) <- paste0("ASV", seq(length(colnames(seqtab.nochim))))
# rename taxa rownames to asv1, asv2...

rownames(taxa) <- paste0("ASV", seq(length(rownames(taxa))))
if (combine_tables == "yes") {
    # combine taxa and seqtab.nochim matrixes to one table
    df.combined <- cbind(taxa, t(seqtab.nochim))
    write.table(df.combined, file = "taxa_seqtab_combined.tsv", sep = "\t", row.names = TRUE, col.names = T, quote = F)
} else {
    # print out only the taxonomy table
    write.table(taxa, file = "taxonomy_assignment.tsv", sep = "\t", row.names = TRUE, col.names = T, quote = F)
}

# EOF
