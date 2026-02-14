# Author: Leticia Camargo Tavares 

#############################################################################################
# Taxonomic profilling (Metaphlan) - Output formatting
#############################################################################################

# Set up your enviroment path
ENV={~your-env-path~} 
conda activate $ENV/biobakery3/

### Set-up working directory
wkd={~your-working-dir-path~}
### Create directories and set env variables 
INPUT=$wkd/outputs/02_Metaphlan_Humann
OUTPUT=$wkd/outputs/03_Metaphlan_taxonomic_profiling_SGB
REFERENCES=$wkd/metagenomic_references/humann_biobakery_databases # Biobakery database directory
TOOLS=$wkd/metagenomic_tools
UTILS=$ENV/biobakery3/lib/python3.7/site-packages/metaphlan/utils # metaphlan utils
microba_IDs=$wkd/microba_IDs.txt  # List of sequenced sample IDs

##################################################################################################################################################################
### Merging abundance tables from all samples 
##################################################################################################################################################################
# using the script merge_metaphlan_tables.py

mkdir -p $OUTPUT/abundance_tables
cd $OUTPUT/abundance_tables

### generate a merged abundance table (all levels)
cat $microba_IDs| while read basename; do
cp $INPUT/${basename}/metaphlan/${basename}_abundance_table.tsv $OUTPUT/abundance_tables
done
merge_metaphlan_tables.py *.tsv > metaphlan_all-taxa_rel.txt

### remove copied _abundance_table.tsv 
rm -f *.tsv

### substitute sample names "_abundance_table" per ""
sed -i 's/_abundance_table//g' metaphlan_all-taxa_rel.txt

#### generate a species-only abundance table
# The initial grep command is isolating the header row, which matches SRS, or any species-resolved row containing s__; 
# the second grep command then excludes rows that are also resolved to the SGB level, matching t__; 
# the first sed command removes everything up to the s__ prefix from the species' taxonomies; 
# the second sed command simplifies the sample names.)
# | sed "s/clade_name/body_site/g" \
grep -E "s__|SRS" metaphlan_all-taxa_rel.txt \
| grep -v "t__" \
| sed "s/^.*|//g" \
| sed "s/SRS[0-9]*-//g" \
> metaphlan_species_rel.txt

# merge header (sample IDs) 
### get header
tail -n +2 metaphlan_all-taxa_rel.txt | head -n +1 > header.txt
cat metaphlan_species_rel.txt >> header.txt 
mv header.txt merged_abundance_table_species_header.txt
rm -f metaphlan_species_rel.txt
mv merged_abundance_table_species_header.txt metaphlan_species_rel.txt

### Final outputs
# metaphlan_all-taxa_rel.txt (--> all taxa levels)
# metaphlan_species_rel.txt (--> at species levels only)

########################################################################################################################################################################################################################################################################################################################################################################
########################################################################################################################################################################################################################################################################################################################################################################
########################################################################################################################################################################################################################################################################################################################################################################