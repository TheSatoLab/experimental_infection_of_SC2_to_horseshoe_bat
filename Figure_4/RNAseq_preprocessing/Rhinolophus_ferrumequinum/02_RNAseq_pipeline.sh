#!/bin/sh
#$ -S /bin/bash
#$ -pe def_slot 8
#$ -l s_vmem=8G,mem_req=8G
#$ -l arm
#$ #-o /dev/null
#$ #-e /dev/null
#$ -t 1-30:1 #201　#← sample_list.txtの1行目から1行目を実行する
#$ -tc 30　#← １並列でjobを実行する

#path
base_path="/home/kao_ru/Bulk_RNAseq/PJ2_Bat_experimental_infection/Rhinolophus_ferrumequinum_data"
cd ${base_path}

db_path="/home/kao_ru/Bulk_RNAseq/PJ1_Bat_invivo_injection/reference_annotation"

#get run_Id
run_Id=$(cat script/sample_list.txt | awk -v i=$SGE_TASK_ID 'BEGIN{FS="\t"}NR==i{print $1}')
#run_Id='SRR6026875'

species="Rhinolophus_ferrumequinum"

#commands
star_cmd="/usr/local/package/star/2.7.11a/bin/STAR"
module use /usr/local/package/modulefiles
module load subread/2.0.6

#set permission at 600
#umask 006

##############trimming, mapping, read count##############
eval "$(/home/sugamai/ARM/miniconda3/bin/conda shell.bash hook)"

##<< COMMENTOUT
mkdir -p fastq
#trimming
fastp -w 8 \
             -i ${species}/fastq/${run_Id}_R1_001.fastq.gz \
             -I ${species}/fastq/${run_Id}_R2_001.fastq.gz \
             -o fastq/${run_Id}_R1.fastq.cleaned \
             -O fastq/${run_Id}_R2.fastq.cleaned
##COMMENTOUT

#STAR
mkdir -p bam/${run_Id}

${star_cmd} --runThreadN 8 \
     --genomeDir index/${species} \
     --readFilesIn fastq/${run_Id}_R1.fastq.cleaned \
                   fastq/${run_Id}_R2.fastq.cleaned \
     --outFileNamePrefix bam/${run_Id}/${run_Id}_ \
     --outFilterMultimapScoreRange 1 \
     --outFilterMultimapNmax 50 \
     --outFilterMismatchNmax 5 \
     --alignIntronMax 500000 \
     --alignMatesGapMax 1000000 \
     --sjdbScore 2 \
     --alignSJDBoverhangMin 1 \
     --genomeLoad NoSharedMemory \
     --limitBAMsortRAM 0 \
     --outFilterMatchNminOverLread 0.33 \
     --outFilterScoreMinOverLread 0.33 \
     --sjdbOverhang 100 \
     --outSAMstrandField intronMotif \
     --outSAMattributes NH HI NM MD AS XS \
     --outSAMunmapped Within \
     --outSAMtype BAM Unsorted \
     --outSAMheaderHD @HD VN:1.4


##COMMENTOUT

#featureCount

mkdir -p featureCount

featureCounts -p -t exon -g gene_id -T 8 --fracOverlap 0.25 \
              -a ${db_path}/${species}/genomic.gtf \
              -o featureCount/${run_Id}.txt \
              bam/${run_Id}/${run_Id}_Aligned.out.bam

conda deactivate
