# Author: Leticia Camargo Tavares 

#############################################################################################
# Metagenomic sequencing analysis - Quality Control (KneadData)
#############################################################################################

############################################
### KneadData - Set-up
############################################
###### KneadData (https://github.com/biobakery/kneaddata) is a tool designed to perform quality control on metagenomic and metatranscriptomic sequencing data, 
# especially data from microbiome experiments, which integrate FastQC, Trimmomatic, Bowtie2 and TRF. 
# KneadData uses either Bowtie2 (default) or BMTagger to identify the contaminant reads.
# Kneaddata will use "NexteraPE" adapters provided by trimomatic to trim the adapter contents by default
# KneadData invokes Trimmomatic for its quality filtering/trimming, as well as Tandem Repeat Finder (TRF) and FastQC. 
# In essence, Trimmomatic is capable of throwing away reads or parts of reads that have low quality scores, as well as trimming adaptor sequences. 
# TRF finds tandem repeats and removes them, while FastQC generates a quality report for your data. 
# These are common problems that arise in almost all sequencing runs and should be handled appropriately.
#
# Requirements
# Trimmomatic (version == 0.33) (automatically installed)
# Bowtie2 (version >= 2.2) (automatically installed)
# Python (version >= 2.7)
# Java Runtime Environment
# TRF (optional)
# Fastqc (optional)
# SAMTools (only required if input file is in BAM format)
# Memory (>= 4 Gb if using Bowtie2, >= 8 Gb if using BMTagger)
# Operating system (Linux or Mac)
#
#!!!Sequencer source for trimming Adapter Contents
# Kneaddata will use "NexteraPE" adapters provided by trimomatic to trim the adapter contents by default.
# The other available options are: ["NexteraPE", "TruSeq2", "TruSeq3","none"]. 
# Based on the source of the sequencer and the FASTQC report, it is highly recommended to choose the correct sequencer source to ensure the removal of adapter contents by Kneaddata.

#########################################################################################################################################################
### Load dependencies
module load trimmomatic/0.38
module load bowtie2/2.3.5
module load python/3.8.5-gcc8-static
module load trf/4.09.1
module load fastqc/0.12.1
module load samtools/1.10
module load java/openjdk-1.8.0_242
module load jdk/14

#########################################################################################################################################################
### Install KneadData
cd ~/tools
git clone https://github.com/biobakery/kneaddata.git
cd kneaddata
python setup.py install --bypass-dependencies-install --user
### test kneaddata
kneaddata --help

#########################################################################################################################################################
### Download bowtie2 reference databases
#
# If you obtained your sample from a host, use that host's genome, or grab one from a closely related organism.
#
# If PhiX was added to your library, use the PhiX genome. 
# (PhiX, used in the previous section of this practical, is a small bacteriophage genome typically used as a calibration control in sequencing runs. 
# Most library preparations will use PhiX at low concentrations, however it can still appear in the sequencing run. If not filtered out, 
# PhiX can form small spurious contigs which could be incorrectly classified as diversity.)
#
# (not in our case) If you sequenced a RNA, you can use an rRNA database (such as SILVA) or other rRNA removal software, such as SortMeRNA.

# Check kneaddata available databases
kneaddata_database --available
#KneadData Databases ( database : build = location )
#human_genome : bmtagger = http://huttenhower.sph.harvard.edu/kneadData_databases/Homo_sapiens_BMTagger_v0.1.tar.gz
#human_genome : bowtie2 = http://huttenhower.sph.harvard.edu/kneadData_databases/Homo_sapiens_hg37_and_human_contamination_Bowtie2_v0.1.tar.gz
#mouse_C57BL : bowtie2 = http://huttenhower.sph.harvard.edu/kneadData_databases/mouse_C57BL_6NJ_Bowtie2_v0.1.tar.gz
#human_transcriptome : bowtie2 = http://huttenhower.sph.harvard.edu/kneadData_databases/Homo_sapiens_hg38_transcriptome_Bowtie2_v0.1.tar.gz
#ribosomal_RNA : bowtie2 = http://huttenhower.sph.harvard.edu/kneadData_databases/SILVA_128_LSUParc_SSUParc_ribosomal_RNA_v0.2.tar.gz

### Set-up references folder
REFERENCES={~your-reference-dir-path~}
# REFERENCES=/fs04/dw30/metagenomic_references

### References to be used in KneadData are already downloaded: /fs04/dw30/metagenomic_references
#--reference-db $REFERENCES/human_genome/hg37dec_v0.1 \
#--reference-db $REFERENCES/human_genome/GCF_000001405.39_GRCh38.p13_genomic.fna \
#--reference-db $REFERENCES/PhiX/PhiX \

# cd $REFERENCES
# 1) Get human_genome
## hg37
# kneaddata_database --download human_genome bowtie2 human_genome/
# tar xvzf Homo_sapiens_hg37_and_human_contamination_Bowtie2_v0.1.tar.gz
## hg38
##GCF_000001405.39_GRCh38.p13_genomic.fna

# 2) Get genome for PhiX (https://www.ncbi.nlm.nih.gov/nuccore/9626372#sequence_NC_001422.1)
# Creating a Bowtie2 Database
#    Usage: bowtie2-build [options]* <reference_in> <bt2_index_base>
#    reference_in            comma-separated list of files with ref sequences
#    bt2_index_base          write bt2 data to files with this dir/basename
# bowtie2-build NC_001422.1[1..5386].fa PhiX

########################################################################################
### Run KneadData
########################################################################################
# --bypass-trf          option to bypass the removal of tandem repeats
# --run-trim-repetitive option to trim repetitive/overrepresented sequences generated by FASTQC reports
# --trimmomatic-options options for trimmomatic[ DEFAULT : SLIDINGWINDOW:4:20 MINLEN:50 ]
#  MINLEN is set to 50 percent of total input read length. The user can alternatively specify a length (in bases) for MINLEN.
#  LEADING: This parameter specifies the minimum quality score threshold for trimming bases at the beginning (5' end) of a read. Bases with quality scores below this threshold will be removed from the read. For example, if you set LEADING:20, any bases with a quality score less than 20 at the beginning of a read will be trimmed.
#  TRAILING: Similarly, this parameter specifies the minimum quality score threshold for trimming bases at the end (3' end) of a read. Bases with quality scores below this threshold at the end of a read will be removed. For instance, if you set TRAILING:20, any bases with a quality score less than 20 at the end of a read will be trimmed.
# --trimmomatic-options "ILLUMINACLIP:/usr/local/trimmomatic/0.38/adapters/TruSeq3-PE-2.fa:2:40:15 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:50" \
# --sequencer-source TruSeq3 \
#--fastqc fastqc \

### Set-up working directory
wkd={~your-working-dir-path~}
### Create directories and set env variables 
INPUT_rawreads=$wkd/raw-data
OUTPUT=$wkd/outputs/01_Kneaddata
JOBS=$wkd/jobs/01_Kneaddata
microba_IDs=$wkd/microba_IDs.txt  #List of sequenced sample IDs


### Run kneaddata
# cat $microba_IDs | while read basename; do
head -1 $microba_IDs | while read basename; do
cd $INPUT_rawreads
filename1=$(ls $INPUT_rawreads | grep $basename | grep 'R1') # raw pair 1 - for input1
filename2=$(ls $INPUT_rawreads | grep $basename | grep 'R2') # raw pair 2 - for input2
cd $JOBS
cat>kneaddata_${basename}.job<<EOF


#!/bin/bash
#SBATCH --job-name=kneaddata_${basename}
#SBATCH --output=kneaddata_${basename}.out
#SBATCH --error=kneaddata_${basename}.err
#SBATCH --nodes=1
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00

module load trimmomatic/0.38
module load bowtie2/2.3.5
module load python/3.8.5-gcc8-static
module load fastqc/0.12.1
module load samtools/1.10
module load java/openjdk-1.8.0_242
module load jdk/14
module load trf/4.09.1

cd $OUTPUT
mkdir -p $OUTPUT/${basename}
mkdir -p $OUTPUT/${basename}/fastqc
cd $OUTPUT/${basename}

kneaddata \
--input1 $INPUT_rawreads/$filename1 \
--input2 $INPUT_rawreads/$filename2 \
--reference-db $REFERENCES/human_genome/hg37dec_v0.1 \
--reference-db $REFERENCES/human_genome/GCF_000001405.39_GRCh38.p13_genomic.fna \
--reference-db $REFERENCES/PhiX/PhiX \
--trimmomatic /usr/local/trimmomatic/0.38/ \
--max-memory 32g \
--trimmomatic-options "LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:50" \
--sequencer-source none \
--bowtie2-options "--very-sensitive -p 8" \
--output $OUTPUT/${basename} \
--output-prefix ${basename} \
--threads 8 \
--quality-scores phred33 \
--run-fastqc-start \
--run-fastqc-end \
--bypass-trf \
--remove-intermediate-output

kneaddata_read_count_table \
--input $OUTPUT/${basename} \
--output $OUTPUT/${basename}/${basename}.QC_statistics.txt

gzip $OUTPUT/${basename}/*.fastq

EOF
sbatch kneaddata_${basename}.job
done

### Combine statistics table for all sample
cd $OUTPUT
#Create an empty concatenated file
touch final_QC_statistics.txt
#Add header to file final_QC_statistics.txt
head -n +1 ./BBL6024/BBL6024.QC_statistics.txt >> final_QC_statistics.txt
#Concatenate
cat $microba_IDs | while read basename; do
file=$OUTPUT/${basename}/${basename}.QC_statistics.txt
tail -n +2 $file >> final_QC_statistics.txt
done

### Check QC multiple statistics in R
module load R
R --slave --vanilla --quiet --no-save  <<RSCRIPT
library(data.table)
df <- fread("final_QC_statistics.txt")
## add percentage of reads remaining after QC (final/initial)
df[, "final_pair1_percent" := (df$'final pair1' / df$'raw pair1')*100 ]
df[, "final_pair2_percent" := (df$'final pair2' / df$'raw pair2')*100 ]
df[, "final_orphan1_percent" := (df$'final orphan1' / df$'raw pair1')*100 ]
df[, "final_orphan2_percent" := (df$'final orphan2' / df$'raw pair2')*100 ]
fwrite(df, "percent_final_QC_statistics.txt", sep="\t")
## get the main info columns
df_info <- df[, c('Sample', 
'raw pair1', 'raw pair2', 
'final_pair1_percent', 'final_pair2_percent',
'final_orphan1_percent', 'final_orphan2_percent')]
## get the summary (n, min, max, mean, sd)
df_summary <- as.data.frame(summary(df_info))
fwrite(df_summary, "summary_final_QC_statistics.txt", sep="\t")
RSCRIPT
rm -f final_QC_statistics.txt

########################################################################################
### Use MultiQC to visualize the sequencing data QC results
########################################################################################
### install MultiQC
cd ~/tools
pip install multiqc --user
### test multiqc
multiqc --help
### run MultiQC
cd $OUTPUT
multiqc -d $OUTPUT -o $OUTPUT


### Remove intermediate files (fastq)
cat $microba_IDs | while read basename; do
rm -f $OUTPUT/${basename}/${basename}_hg37dec_*.fastq.gz
rm -f $OUTPUT/${basename}/${basename}_GCF_000001405.39_GRCh38.p13_genomic.fna*.fastq.gz
rm -f $OUTPUT/${basename}/${basename}_PhiX_*.fastq.gz
done

########################################################################################################################################################################################################################################################################################################################################################################
########################################################################################################################################################################################################################################################################################################################################################################
########################################################################################################################################################################################################################################################################################################################################################################