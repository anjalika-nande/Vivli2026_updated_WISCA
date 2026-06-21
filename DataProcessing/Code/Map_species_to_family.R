library(AMR)

# Setting working directory and file paths
setwd("/Users/anjalikanande/Work_Oxford/Vivli_2026")
input_output_path <- "/Users/anjalikanande/Work_Oxford/Vivli_2026/DataProcessing/InputData"

# This .csv file was generated previously in python but it is just one column with all the unique bacterial species from the ATLAS data set
df_species <- read.csv(file.path(input_output_path,"Species_list_complete.csv"), stringsAsFactors = FALSE)

# Get rid of unnecessary white space before and after species name
df_species$Species <- trimws(df_species$Species)

# Add family
df_species$Family <- as.character(mo_family(df_species$Species))

# Check what did not map cleanly
df_species[is.na(df_species$Family), "Species"]

# Save
write.csv(df_species, file.path(input_output_path,"species_with_family.csv"), row.names = FALSE, na = "")

