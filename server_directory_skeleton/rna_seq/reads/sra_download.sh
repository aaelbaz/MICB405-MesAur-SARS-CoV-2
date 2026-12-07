#!/bin/bash

# CLI arguments: arg1 = path to input file of accession numbers. arg2 = output directory name (do NOT include trailing /).

for ACCESSION in $(awk '{print}' $1)
do
	OUTPUT_DIR=$2/$ACCESSION
	mkdir $OUTPUT_DIR
	fasterq-dump $ACCESSION -O $OUTPUT_DIR -e 10
	echo $ACCESSION "download complete: zipping fastq files" >> $2/log.txt
	gzip $OUTPUT_DIR/*.fastq
	echo $ACCESSION "gzipping complete" >> $2/log.txt
done
