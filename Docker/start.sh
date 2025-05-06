#!/bin/bash

output_log="/media/data/logs/output/output.log"
error_log="/media/data/logs/error/error_log.txt"

/root/miniconda2/bin/python /home/chimerism_ngs/src/main.py > "$output_log" 2> "$error_log"

timestamp=$(date +"%Y%m%d_%H%M%S")

cp "$output_log" "/media/data/logs/output/output_$timestamp.log"
cp "$error_log" "/media/data/logs/error/error_log_$timestamp.txt"

