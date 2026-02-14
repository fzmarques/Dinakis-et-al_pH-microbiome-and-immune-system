# Author: Leticia Camargo Tavares 

#############################################################################################
# Read-based Metagenomic Pipeline (Metaphlan & HUMAnN)
# --> Taxonomic and functional profilling
#############################################################################################

### Set-up working directory
wkd={~your-working-dir-path~}
### Create directories and set env variables 
INPUT_rawreads=$wkd/outputs/01_Kneaddata
OUTPUT=$wkd/outputs/02_Metaphlan_Humann
JOBS=$wkd/jobs/02_Metaphlan_Humann
REFERENCES=$wkd/metagenomic_references/humann_biobakery_databases  # Biobakery database directory
microba_IDs=$wkd/microba_IDs.txt  # List of sequenced sample IDs


############################################################
### Metaphlan & HUMAnN - Set-up
############################################################
# MetaPhlAn is a computational tool for profiling the composition of microbial communities (Bacteria, Archaea, Eukaryotes - and now viruses) from metagenomic shotgun sequencing data (i.e. not 16S) with species-level. 
# With StrainPhlAn, it is possible to perform accurate strain-level microbial profiling. 
#
# MetaPhlAn 4 relies on ~5.1M unique clade-specific marker genes identified from ~1M microbial genomes (~236,600 references and 771,500 metagenomic assembled genomes),
# spanning 26,970 species-level genome bins (SGBs, http://segatalab.cibio.unitn.it/data/Pasolli_et_al.html), 
# 4,992 of them taxonomically unidentified at the species level
#
# MetaPhlAn 4.1 (the latest version), as of the database vJun23, relies on ~7.3M unique clade-specific marker genes identified from >1.1M microbial genomes (>150k isolate genomes and >950k metagenome-assembled genomes),
# spanning 36,822 species-level genome bins (SGBs, http://segatalab.cibio.unitn.it/data/Pasolli_et_al.html),
# 11,062 of them taxonomically unidentified at the species level (the full list of the species included in the latest database can be found here).
#
# MetaPhlAn 4.1 allows:
# unambiguous taxonomic assignments;
# accurate estimation of organismal relative abundance;
# SGB-level resolution for bacteria, archaea and eukaryotes;
# quantification of metagenomic reads matching viruses;
# metagenomic strain-level population genomics and strain tracking (with StrainPhlAn 4.1).

# HUMAnN is a pipeline for efficiently and accurately profiling the presence/absence 
# and abundance of microbial pathways in a community from metagenomic or metatranscriptomic
# sequencing data (typically millions of short DNA/RNA reads). This process, referred to as 
# functional profiling, aims to describe the metabolic potential of a microbial community 
# and its members. More generally, functional profiling answers the question 
# "What are the microbes in my community-of-interest doing (or capable of doing)?"

#########################################################################################################################################################
### Install Metaphlan (version - v4.1)
# https://github.com/biobakery/MetaPhlAn/wiki/MetaPhlAn-4.1
# It is recommended to create an isolated conda environment and install MetaPhlAn into it.
# conda-forge allows having the correct version of all the dependencies isolated from the system's python installation.
# before using MetaPhlAn, you should activate the created environment

### create a conda environment named biobakery3
conda create --name biobakery3 -c conda-forge -c bioconda python=3.7
conda activate biobakery3

### to update all packages in your environment (recommended)
conda update --all

### install metaphlan
conda install -c conda-forge -c bioconda metaphlan python=3.7

### check installed Metaphlan version
metaphlan --version
# MetaPhlAn version 4.1.1 (11 Mar 2024) - version used

### Install MetaPhlAn database
# If you have installed MetaPhlAn using Anaconda, it is advised to install the database in a folder outside the Conda environment.
# NOTE: If you install the database in a different location, remember to run MetaPhlAn using --bowtie2db <database folder>
# By default, the latest MetaPhlAn database is downloaded and built
# NOTE: You can download a specific version with the --index parameter
# metaphlan --install --index mpa_vJun23_CHOCOPhlAnSGB_202307 --bowtie2db $REFERENCES
metaphlan --install --bowtie2db $REFERENCES
# mpa_vJun23_CHOCOPhlAnSGB_202307_bt2.tar(vJun23) - version used
# Downloaded from http://cmprod1.cibio.unitn.it/biobakery4/metaphlan_databases/bowtie2_indexes/mpa_vJun23_CHOCOPhlAnSGB_202307_bt2.tar
# $REFERENCES/bowtie2_chochphlan_202307

#########################################################################################################################################################
###* Install HumanN (version - v3.9)
# https://forum.biobakery.org/t/announcing-humann-3-9/6674

### set conda channel priority:
conda config --add channels defaults
conda config --add channels bioconda
conda config --add channels conda-forge
conda config --add channels biobakery

### install HUMAnN 3.0 software with demo databases
# This will additionally install MetaPhlAn and utility dependencies
conda install -c biobakery humann

### check installed HUMAnN version
humann --version
# humann version 3.9 - version used (compatible with metaphlan 4.1)

### download required databases in Humann and connect them to your HUMAnN installation
# http://huttenhower.sph.harvard.edu/metaphlan_humann_data/chocophlan/full_chocophlan.v201901_v31.tar.gz
metaphlan_humann_databases --download chocophlan full $REFERENCES --update-config yes
metaphlan_humann_databases --download uniref uniref90_diamond $REFERENCES --update-config yes
metaphlan_humann_databases --download uniref uniref90_ec_filtered_diamond $REFERENCES --update-config yes
metaphlan_humann_databases --download utility_mapping full $REFERENCES --update-config yes

### attaching/updating already-downloaded databases to your HUMAnN installation
# (https://github.com/biobakery/humann#installation-update)
humann_config --update database_folders nucleotide $REFERENCES/chocophlan
humann_config --update database_folders protein $REFERENCES/uniref
humann_config --update database_folders utility_mapping $REFERENCES/utility_mapping

### check whether databases have been assigned properly in the metaphlan_humann_config
humann_config --print
#HUMAnN Configuration ( Section : Name = Value )
#database_folders : nucleotide = $REFERENCES/chocophlan
#database_folders : protein = $REFERENCES/uniref
#database_folders : utility_mapping = $REFERENCES/utility_mapping

# !Notes:
# HUMAnN  can quantify protein families at 90 or 50% identity, via mapping to UniRef90 and UniRef50 representatives, respectively.
# We are using UniRef90.
#
# HUMAnN typically searches metagenome/metatranscriptome reads against two databases: 
# first a nucleotide database using rapid mapping, then a broader protein database using more computationally expensive translated search. 
# --nucleotide-database $REFERENCES/chocophlan \
# --protein-database $REFERENCES/uniref


############################################################
### Run HumanN and Metaphlan
############################################################
### Submit batch jobs for HUMAnN
## Input file: merge the still-paired reads with both sets of orphaned reads

## Running Humann and Metaphlan:
# --metaphlan-options "--bowtie2db $REFERENCES/bowtie2_chochphlan_202307 -s $OUTPUT/${basename}/metaphlan/${basename}.sam.bz2 --bowtie2out $OUTPUT/${basename}/metaphlan/${basename}.bowtie2.bz2 -o $OUTPUT/${basename}/metaphlan/${basename}_profiled.tsv" \
# the metagenomic samples will be mapped against the MetaPhlAn marker database and then SAM files (*.sam.bz2) will produced
# each SAM file (in SAM format) contains the reads mapped against the marker database of MetaPhlAn
# other MetaPhlAn output files will be produced in the "metaphlan" folder (.bowtie2.bz2 and _profiled.tsv)

## Producing the consensus-marker files which are the input for StrainPhlAn:
# sample2markers.py -i $OUTPUT/${basename}/metaphlan/${basename}.sam.bz2 -o $OUTPUT/consensus_markers -n 16
# For each sample, this step will reconstruct all species strains found in it and store them in a json file (*.json). 
# Those strains are referred as sample-reconstructed strains.
# After this step, you will have a folder consensus_markers containing all sample-marker files (*.json).
# $OUTPUT/consensus_markers

#### check other metaphlan options
# virus profiling (https://github.com/biobakery/biobakery/wiki/MetaPhlAn-4.1#3-metaphlan-viral-module-tutorial)
# --profile_vsc --vsc_out $OUTPUT/${basename}/metaphlan/${basename}_profiled_virus.tsv
# running metaphlan in humann
# --metaphlan /home/leticiac/miniconda3/envs/biobakery3/bin/metaphlan \
# --metaphlan-options "--bowtie2db $REFERENCES/bowtie2_chochphlan_202212" \
#
# The obtained RPK can be optionally normalized by the total number of reads in the metagenome to guarantee fair comparisons of abundances across samples. 
# The number of reads in the metagenome needs to be passed with the '--nreads' argument
#
# If you already mapped your metagenome against the marker DB (using a previous MetaPhlAn run), you
# can obtain the results in few seconds by using the previously saved --bowtie2out file and
# specifying the input (--input_type bowtie2out):\n"
# metaphlan metagenome.bowtie2.bz2 --nproc 5 --input_type bowtie2out -o profiled_metagenome.txt
#
# Run Metaphlan viral module (profile_vsc)
#metaphlan $INPUT/${basename}/${basename}_paired.unmatched.combined.fastq.gz --bowtie2db $REFERENCES/bowtie2_chochphlan_202307 -x mpa_vJun23_CHOCOPhlAnSGB_202307 --input_type fastq --profile_vsc --vsc_out $OUTPUT/${basename}/metaphlan/${basename}_virus_table.tsv --nproc 16


########################
# 1): Combine forward and reverse reads (from both paired and unmatched sets)
cat $microba_IDs | while read basename; do
cat $INPUT/${basename}/${basename}_paired_1.fastq.gz $INPUT/${basename}/${basename}_paired_2.fastq.gz $INPUT/${basename}/${basename}_unmatched_1.fastq.gz $INPUT/${basename}/${basename}_unmatched_2.fastq.gz > $INPUT/${basename}/${basename}_paired.unmatched.combined.fastq.gz
done


########################
# 2): Run Humann and Metaphlan
cd $JOBS

# Set up your enviroment path
ENV={~your-env-path~}
# Example:
# ENV=/home/leticiac/miniconda3/envs/biobakery3

cat $microba_IDs | while read basename; do
nlines=$(zcat $INPUT/${basename}/${basename}_paired.unmatched.combined.fastq.gz | wc -l)
nreads=$(($nlines / 4))   # Number of reads per sample
#echo $basename $nreads
cat>metaphlan_humann_${basename}.job<<EOF
#!/bin/bash
#SBATCH --job-name=metaphlan_humann_${basename}
#SBATCH --output=metaphlan_humann_${basename}.out
#SBATCH --error=metaphlan_humann_${basename}.err
#SBATCH --nodes=1
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
conda activate $ENV/biobakery3/
#module load python/3.8.5-gcc8-static

# Run Metaphlan
mkdir -p $OUTPUT/${basename}/metaphlan &&
metaphlan \
$INPUT/${basename}/${basename}_paired.unmatched.combined.fastq.gz \
--input_type fastq \
--bowtie2db $REFERENCES/bowtie2_chochphlan_202307 \
-s $OUTPUT/${basename}/metaphlan/${basename}.sam.bz2 \
--bowtie2out $OUTPUT/${basename}/metaphlan/${basename}.bowtie2.bz2 \
-o $OUTPUT/${basename}/metaphlan/${basename}_abundance_table.tsv \
--nreads $nreads \
--nproc 16 &&

# Produce the consensus-marker files - the input for StrainPhlAn
mkdir -p $OUTPUT/consensus_markers &&
sample2markers.py \
-d $REFERENCES/bowtie2_chochphlan_202307/mpa_vJun23_CHOCOPhlAnSGB_202307.pkl \
-i $OUTPUT/${basename}/metaphlan/${basename}.sam.bz2 \
-f bz2 \
-o $OUTPUT/consensus_markers \
-n 16 &&

# Run HumanN
mkdir -p $OUTPUT/${basename}/humann &&
humann \
-i $INPUT/${basename}/${basename}_paired.unmatched.combined.fastq.gz \
-o $OUTPUT/${basename}/humann \
--taxonomic-profile $OUTPUT/${basename}/metaphlan/${basename}_abundance_table.tsv \
--metaphlan-options "--bowtie2db $REFERENCES/bowtie2_chochphlan_202307" \
--nucleotide-database $REFERENCES/chocophlan \
--protein-database $REFERENCES/uniref \
--search-mode uniref90 \
--threads 16 

EOF
#sbatch metaphlan_humann_${basename}.job
done

# Submit (sbatch) jobs
cat $microba_IDs | while read basename; do
sbatch metaphlan_humann_${basename}.job
done

########################
### Checking number of metaphlan abundance_table.tsv
cat $microba_IDs | while read basename; do
ls $OUTPUT/${basename}/metaphlan/${basename}_abundance_table.tsv
done | wc -l

### Checking number of humann *_genefamilies.tsv and *_pathabundance.tsv
cat $microba_IDs | while read basename; do
ls $OUTPUT/${basename}/humann/${basename}_paired.unmatched.combined_genefamilies.tsv
done | wc -l

cat $microba_IDs | while read basename; do
ls $OUTPUT/${basename}/humann/${basename}_paired.unmatched.combined_pathabundance.tsv
done | wc -l
########################

########################################################################################################################################################################################################################################################################################################################################################################
########################################################################################################################################################################################################################################################################################################################################################################
########################################################################################################################################################################################################################################################################################################################################################################