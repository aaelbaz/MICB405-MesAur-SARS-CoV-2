#!/bin/bash

# CLI arguments:
#       arg1 = path to directory containing within it a directory for each sample which within each contains directories for each accession belonging
#               to that sample each of which contains the respective read file for that replicate of that sample (no trailing /).
#       arg2 = path to directory containing STAR index.
#       arg3 = path to directory in which to place the ALIGNMENT output (no trailing /).
#               Within this directory, a new output directory will be made for each sample and each accession belonging to that sample.
#       arg4 = path to directory in which to copy the GENE COUNTS output to (no trailing /).
#               Within this directory, a new output directory will be made for each sample, and each accession belonging to that sample will have a corresponding gene counts file named with the accession.

# Command to run: ./pe_align_reads.sh ./reads/80dpi_samples ./index ./alignments/80dpi_samples /work/downstream_analyses/gene_counts/80dpi_samples

for SAMPLE in $1/*
do
        if [ -d "$SAMPLE" ]; then
                SAM_NAME=$(basename "$SAMPLE")
                COUNTS_OUT_DIR=$4/$SAM_NAME
                mkdir $COUNTS_OUT_DIR
		SAMPLE_OUT_DIR=$3/$SAM_NAME
		mkdir $SAMPLE_OUT_DIR
                for REPLICATE in $SAMPLE/*
                do
                        if [ -d "$REPLICATE" ]; then
                                ACCESSION=$(basename "$REPLICATE")
                                ALIGN_OUT_DIR=$SAMPLE_OUT_DIR/$ACCESSION
                                mkdir $ALIGN_OUT_DIR
                                echo "$SAM_NAME - $ACCESSION: Starting alignment" >> $3/log.txt
                                READ1=$REPLICATE/*1.fastq.gz
				READ2=$REPLICATE/*2.fastq.gz
                                STAR --genomeDir $2 --readFilesIn $READ1 $READ2 --readFilesCommand zcat --outFileNamePrefix $ALIGN_OUT_DIR/  --outSAMtype BAM SortedByCoordinate --quantMode GeneCounts --runThreadN 10
                                echo "$SAM_NAME - $ACCESSION: Alignment completed" >> $3/log.txt
                                echo "$SAM_NAME - $ACCESSION: Copying read counts" >> $3/log.txt
                                cp $ALIGN_OUT_DIR/ReadsPerGene.out.tab $COUNTS_OUT_DIR/$ACCESSION.readcounts.out.tab
                                echo "$SAM_NAME - $ACCESSION: Read counts copied" >> $3/log.txt
                        fi
                done
        fi
done
