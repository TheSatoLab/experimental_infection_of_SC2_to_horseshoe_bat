#!/bin/sh
#$ -S /bin/bash
#$ -pe def_slot 1
#$ -l s_vmem=8G,mem_req=8G
#$ -l arm
#$ #-o /dev/null
#$ #-e /dev/null

#path
base_path="/home/kao_ru/Bulk_RNAseq/PJ2_Bat_experimental_infection"
cd ${base_path}

db_path="/home/kao_ru/Bulk_RNAseq/PJ1_Bat_invivo_injection/reference_annotation"
species="Rhinolophus_ferrumequinum"

#commands load
module use /usr/local/package/modulefiles
module load subread/2.0.6

#featureCount
mkdir -p featureCount
featureCounts -p -t exon -g gene_id -T 8 --fracOverlap 0.25 \
                    -a ${db_path}/${species}/genomic.gtf \
                    -o featureCount/all_counts.txt \
                       bam/*/*_Aligned.out.bam
