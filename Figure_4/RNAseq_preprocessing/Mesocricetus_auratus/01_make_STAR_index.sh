#!/bin/sh
#$ -S /bin/bash
#$ -pe def_slot 8
#$ -l arm
#$ -l s_vmem=16G,mem_req=16G
#$ #-o /dev/null
#$ #-e /dev/null

#path
base_path="/home/kao_ru/Bulk_RNAseq/PJ2_Bat_experimental_infection/Mesocricetus_auratus_data"
cd ${base_path}

db_path="/home/kao_ru/data_base/Bulk_RNAseq/genome_annotation"

species="Mesocricetus_auratus_20251114"
genome="GCF_017639785.1_BCM_Maur_2.0_genomic.fna"
gtf="GCF_017639785.1_BCM_Maur_2.0_genomic.gtf"
#gff=""

star_cmd="/usr/local/package/star/2.7.11a/bin/STAR"


mkdir -p index/${species}

${star_cmd} --runMode genomeGenerate \
            --runThreadN 8 \
            --genomeDir index/${species} \
            --genomeFastaFiles ${db_path}/${species}/${genome} \
            --sjdbGTFfile ${db_path}/${species}/${gtf} 
