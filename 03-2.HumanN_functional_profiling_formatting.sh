#3 June 2025
# Author: Leticia Camargo Tavares
########################################################################
### Metagenomic analyses - Scripts
########################################################################

################################################################################################################################################
# HumanN functional annotation
################################################################################################################################################


# Set up your enviroment path
ENV={~your-env-path~} 
conda activate $ENV/biobakery3/

### Set-up working directory
wkd={~your-working-dir-path~}
### Create directories and set env variables 
INPUT=$wkd/outputs/02_Metaphlan_Humann
OUTPUT=$wkd/outputs/04_Humann_functional_profiling_SGB
JOBS=$wkd/jobs/02_Metaphlan_Humann
REFERENCES=$wkd/metagenomic_references/humann_biobakery_databases # Biobakery database directory
TOOLS=$wkd/metagenomic_tools
UTILS=$ENV/biobakery3/lib/python3.7/site-packages/metaphlan/utils # metaphlan utils
microba_IDs=$wkd/microba_IDs.txt  # List of sequenced sample IDs

#################################################################################
# Functional annotation (gene families and pathways)
#################################################################################
# humann output tables (HUMAnN 3.9 version)
# HUMAnN natively normalizes gene family abundance by gene length.
# RPK units are more interpretable than raw read counts.

# 1) *_genefamilies.tsv
# This file contains the abundances of each gene family in the community in reads per kilobase (RPK) units. 
# Each gene family's total abundance is broken down into the contributions from individual organisms when possible (delineated by the pipe character):
# such as UniRef90_G1UL42|g__Bacteroides.s__Bacteroides_dorei
# Reads that map to gene families that lack UniRef90 (https://www.uniprot.org/uniprotkb/)identifiers are represented as UniRef90_unknown while unmapped reads are collected as UNMAPPED.
# The total coverage depth (RPK) of the sample is thus represented by summing either 
# A. UNMAPPED, UniRef90_unknown, and all UniRef IDs prior to organism-specific decomposition, or 
# B. UNMAPPED, UniRef90_unknown|<organism>, and all other UniRef_*|<organism> IDs
# The sum of either set of values can then be normalized to CPMs (Copies Per Million) or relative abundances.
#
# 2) *_pathabundance.tsv
# This file lists the abundances of each pathway in the community, also in RPK units as described for gene families.
# Like gene families, pathways are broken down into per-organism contributions when possible (again delineated by the | character), 
# with the total read abundance consisting of pathways assigned to organisms, 
# UNMAPPED reads and UNINTEGRATED reads that are attributable to specific gene families (typically also within specific organisms), but for gene families that are not annotated to any pathway in the corresponding database (e.g. MetaCyc).
# Pathway RPKs can also be normalized to copies per million or relative abundances.
# Stratified pathway abundance does not necessarily sum to yield the community total pathway abundance
#
# Manipulating humann output tables
# https://github.com/biobakery/biobakery/wiki/humann3#3-manipulating-humann-output-tables:~:text=a%20bad%20idea%3F-,3.%20Manipulating%20HUMAnN%20output%20tables,-3.1%20Normalizing%20RPKs

### Normalizing RPKs to relative abundance
# To facilitate comparisons between samples with different sequencing depths, it is important to normalize HUMAnN's default RPK (reads per kilobase) values prior to performing statistical analyses. 
# Sum-normalization to relative abundance (relab) or "copies per million" (CPM) units are common approaches for this; 
# these methods are implemented in the humann_renorm_table script (with special considerations for HUMAnN's output formats, e.g. feature stratification). 
# Let's normalize our gene abundances to CPM and relab units:
#
# By default, humann_renorm_table
# 1) forces the community total abundances to sum to 1 million and then
# 2) adjusts the stratifications, so that they continue to behave as fractions of community total abundances
#
# relative abundances (relab) divide the cpm value by a million (10^6).

####################################################################################################


#################################################################################################################################################################################################################################
#################################################################################################################################################################################################################################
### Normalizing RPKs to relative abundance
cd $OUTPUT
approach="with_unmapped_unintegrated"
mkdir -p humann_norm_outputs/$approach

###############
### Combine functional features from all basenames, and process merged table
# --> output: merged table (for all samples) in RPKs
# humann_join_tables
cd $OUTPUT
mkdir -p humann_norm_outputs/$approach/RPK_to_merge_genefamilies
mkdir -p humann_norm_outputs/$approach/RPK_to_merge_pathabundance

cat $microba_IDs | while read basename; do
cp $INPUT/$basename/humann/${basename}_paired.unmatched.combined_genefamilies.tsv humann_norm_outputs/$approach/RPK_to_merge_genefamilies
done

cat $microba_IDs | while read basename; do
cp $INPUT/$basename/humann/${basename}_paired.unmatched.combined_pathabundance.tsv humann_norm_outputs/$approach/RPK_to_merge_pathabundance
done

humann_join_tables --input humann_norm_outputs/$approach/RPK_to_merge_genefamilies --output humann_norm_outputs/$approach/humann_norm_genefamilies-RPK.tsv --file_name genefamilies
humann_join_tables --input humann_norm_outputs/$approach/RPK_to_merge_pathabundance --output humann_norm_outputs/$approach/humann_norm_pathabundance-RPK.tsv --file_name pathabundance

# remove temporary folders RPK_to_merge_genefamilies and RPK_to_merge_pathabundance
rm -fr humann_norm_outputs/$approach/RPK_to_merge_genefamilies
rm -fr humann_norm_outputs/$approach/RPK_to_merge_pathabundance


###############
### Normalizing RPKs to relative abundance
# --units cpm
# --units relab
cat $microba_IDs | while read basename; do
#gene families
humann_renorm_table --input $INPUT/$basename/humann/${basename}_paired.unmatched.combined_genefamilies.tsv \
    --output $OUTPUT/humann_norm_outputs/$approach/${basename}_paired.unmatched.combined_genefamilies-relab.tsv --units relab
#pathways
humann_renorm_table --input $INPUT/$basename/humann/${basename}_paired.unmatched.combined_pathabundance.tsv \
    --output $OUTPUT/humann_norm_outputs/$approach/${basename}_paired.unmatched.combined_pathabundance-relab.tsv --units relab
echo "$basename done"
done

### Combine functional features from all basenames, and process merged table
# humann_join_tables
cd $OUTPUT
humann_join_tables --input humann_norm_outputs/$approach --output humann_norm_outputs/$approach/humann_norm_genefamilies-relab.tsv --file_name genefamilies-relab
humann_join_tables --input humann_norm_outputs/$approach --output humann_norm_outputs/$approach/humann_norm_pathabundance-relab.tsv --file_name pathabundance-relab

### Rename the basenames (IDs) header (e.g., from "BBL6155_paired.unmatched.combined_Abundance-RPKs" to "BBL6155")
cd $OUTPUT/humann_norm_outputs/$approach
sed -i "s/_paired.unmatched.combined_Abundance-RPKs//g" humann_norm_genefamilies-relab.tsv
sed -i "s/_paired.unmatched.combined_Abundance//g" humann_norm_pathabundance-relab.tsv

# delete individual normalized files
cd $OUTPUT/humann_norm_outputs/$approach
cat $microba_IDs | while read basename; do
rm -f ./${basename}_paired.unmatched.combined_genefamilies-relab.tsv 
rm -f ./${basename}_paired.unmatched.combined_pathabundance-relab.tsv
done

### Add name to gene families
cd $OUTPUT/humann_norm_outputs/$approach
humann_rename_table -i humann_norm_genefamilies-relab.tsv \
-n uniref90 \
-o humann_norm_genefamilies-relab-named.tsv
# Loading mapping file from: /fs04/dw30/metagenomic_references/humann_biobakery_databases/utility_mapping/map_uniref90_name.txt.bz2
# Renamed 1293145 of 2175090 entries (59.45%)

### Add name to pathways
# --> pathway names are already added

#################################################################################################################################################################################################################################
#################################################################################################################################################################################################################################
### Regrouping genes to other functional categories
# https://github.com/biobakery/biobakery/wiki/humann3#33-attaching-names-to-features:~:text=3.2-,Regrouping%20genes%20to%20other%20functional%20categories,-HUMAnN%27s%20default%20%22units
# https://github.com/biobakery/humann/tree/master/humann/data/utility_DEMO
# HUMAnN's default "units" of microbial function are UniRef gene families (which we use internally to compute reaction abundances, and from there pathway abundances).
# However, starting from gene family abundance, it is possible to reconstruct the abundance of other functional categories in a microbiome.
#
# Mappings are available for both UniRef90 and UniRef50 gene families to the following systems:
# MetaCyc Reactions
# KEGG Orthogroups (KOs)
# Pfam domains
# Level-4 enzyme commission (EC) categories
# EggNOG (including COGs)
# Gene Ontology (GO)
# Informative GO
# --groups {uniref90_rxn,uniref50_rxn,uniref50_go,uniref90_go,uniref50_ko,uniref90_ko,uniref50_level4ec,uniref90_level4ec,uniref50_pfam,uniref90_pfam,uniref50_eggnog,uniref90_eggnog}
######################################################################################################
### !!! NOTES:
# HUMAnN's default "units" of microbial function are UniRef gene families (which we use internally to compute reaction abundances, and from there pathway abundances). 
# However, starting from gene family abundance, it is possible to reconstruct the abundance of other functional categories in a microbiome using the humann_regroup_table script
#
# When regrouping genes to RXNs (or ECs or KOs), we sum over the gene sequences belonging to a particular group. 
#
#If each UniRef90 gene family were regrouped into at most one RXN, the total community abundance of features in the regrouped file (including UNGROUPED and UNMAPPED) would still be 1 million.
#The actual sum here (1,024,360) is slightly higher than 1 million due to the 13 UniRef90 features whose abundances were counted in two (or more) different RXN features. You can verify this by modifying the summation command we used above:
#
#You could force the RXN abundances themselves to sum to 1 million by running humann_renorm_table on the above table, 
#or by regrouping UniRef90s to RXNs before renormalizing their abundances (and then normalizing at the RXN stage). 
#The results will be the same! (That said, in practice, we typically normalize only once at the gene family level to adjust for initial differences in sample sequencing depth.)
######################################################################################################


#################################
### Approach 1 ---> Do this for the merged and unfiltered (with "UNMAPPED" and/or "UNINTEGRATED" reads) outputs
approach="with_unmapped_unintegrated"
# $OUTPUT/humann_norm_outputs/$approach/humann_norm_genefamilies-relab.tsv
# $OUTPUT/humann_norm_outputs/$approach/humann_norm_pathabundance-relab.tsv
# input to re-group: relab

mkdir -p $JOBS/humann_regroup
cd $JOBS/humann_regroup
cat>humann_regroup.job<<EOF
#!/bin/bash
#SBATCH --job-name=humann_regroup
#SBATCH --output=humann_regroup.out
#SBATCH --error=humann_regroup.err
#SBATCH --nodes=1
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=12:00:00
source  /home/leticiac/miniconda3/bin/activate
conda activate /home/leticiac/miniconda3/envs/biobakery3/
cd $OUTPUT
#### Level-4 enzyme commission (EC) categories
humann_regroup_table -i humann_norm_outputs/$approach/humann_norm_genefamilies-relab.tsv \
-g uniref90_level4ec \
-o humann_norm_outputs/$approach/humann_norm_genefamilies-relab.uniref90_level4ec.tsv
### Eggnog
humann_regroup_table -i humann_norm_outputs/$approach/humann_norm_genefamilies-relab.tsv \
-g uniref90_eggnog \
-o humann_norm_outputs/$approach/humann_norm_genefamilies-relab.uniref90_eggnog.tsv
### KEGG (ko: KEGG orthologs)
humann_regroup_table -i humann_norm_outputs/$approach/humann_norm_genefamilies-relab.tsv \
-g uniref90_ko \
-o humann_norm_outputs/$approach/humann_norm_genefamilies-relab.uniref90_ko.tsv
EOF
sbatch humann_regroup.job

### Attaching names to features
#So far we've been looking at a bunch of UniRef90 codes. 
#it's typically helpful to attach some human-readable descriptions of these IDs to facilitate biological interpretation. 
#This can be accomplished with the humann_rename_table script. 
cd $JOBS/humann_regroup
cat>humann_rename.job<<EOF
#!/bin/bash
#SBATCH --job-name=humann_rename
#SBATCH --output=humann_rename.out
#SBATCH --error=humann_rename.err
#SBATCH --nodes=1
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=12:00:00
source  /home/leticiac/miniconda3/bin/activate
conda activate /home/leticiac/miniconda3/envs/biobakery3/
cd $OUTPUT/humann_norm_outputs/$approach
#### Level-4 enzyme commission (EC) categories
humann_rename_table -i humann_norm_genefamilies-relab.uniref90_level4ec.tsv \
-n ec \
-o humann_norm_genefamilies-relab.uniref90_level4ec-named.tsv
### Eggnog
humann_rename_table -i humann_norm_genefamilies-relab.uniref90_eggnog.tsv \
-c $REFERENCES/utility_mapping/map_eggnog_name.txt.gz \
-o humann_norm_genefamilies-relab.uniref90_eggnog-named.tsv
### KEGG
humann_rename_table -i humann_norm_genefamilies-relab.uniref90_ko.tsv \
-c $REFERENCES/utility_mapping/map_ko_name.txt.gz \
-o humann_norm_genefamilies-relab.uniref90_ko-named.tsv
EOF
sbatch humann_rename.job

### Normalizing RPKs to relative abundance
# --> not needed in this case, because the input is already in the "relab" format

########################################################################################################################################################################################################################################################################################################################################################################
########################################################################################################################################################################################################################################################################################################################################################################
########################################################################################################################################################################################################################################################################################################################################################################

