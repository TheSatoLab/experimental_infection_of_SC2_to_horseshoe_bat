#!/bin/sh
#$ -S /bin/bash
#$ -pe def_slot 8
#$ -l arm
#$ -l s_vmem=16G,mem_req=16G
#$ #-o /dev/null
#$ #-e /dev/null

#path
base_path="/home/kao_ru/Bulk_RNAseq/PJ1_Bat_invivo_injection"
cd ${base_path}

db_path="/home/kao_ru/Bulk_RNAseq/PJ1_Bat_invivo_injection/reference_annotation"

species="Rhinolophus_ferrumequinum"
genome="GCF_004115265.2_mRhiFer1_v1.p_genomic.fna"
gtf="genomic.gtf"
#gff=""

star_cmd="/usr/local/package/star/2.7.11a/bin/STAR"


mkdir -p index/${species}

${star_cmd} --runMode genomeGenerate \
            --runThreadN 8 \
            --genomeDir index/${species} \
            --genomeFastaFiles ${db_path}/${species}/${genome} \
            --sjdbGTFfile ${db_path}/${species}/${gtf} 
