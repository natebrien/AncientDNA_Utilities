#!/usr/bin/env bash

## Copyright (C) 2026 by Natassja Brien, McMaster University, Canada

## This script is used to calculate the coverage of human genome sequencing data. 
## This script uses awk to summarize the coverage results in a .tsv format for easier interpretation.

## Usage: ./human_coverage.sh <input_bam_file> <output_directory>
set -euo pipefail # Sets up the script to exit on error, unset variables, and fail on pipe errors

## Check if the correct number of arguments is provided
if [ "$#" -lt 2 ] || [ "$#" -gt 3 ]; then
    echo "Usage: $0 <input_bam_file> <output_directory> [primary]" >&2
    echo "  If 'primary' is provided as the third argument, only primary chromosomes (chr1-22, chrX, chrY) are used."
    echo "  Otherwise, all chromosomes/contigs are used."
    exit 1
fi

## Define the default chromosome set if not provided
chromosome_set="all"  # Default to all chromosomes if not specified

## Assign input arguments to variables
input_bam=$1
output_dir=$2
chromosome_set=${3:-$chromosome_set}  # Use provided chromosome set or default to "all"

## Check if the input BAM file exists
if [ ! -f "$input_bam" ]; then
    echo "Error: input file '$input_bam' not found." >&2
    exit 1
fi

## Extract sample ID from the input BAM file name (assuming the format is sampleID.bam)
sampleID=$(basename "$input_bam" .bam)

## Define output file paths
output_file="${output_dir}/${sampleID}_human_genome_coverage.txt"
summary_file="${output_dir}/${sampleID}_human_genome_coverage_summary.txt"
all_summary="${output_dir}/all_human_genome_coverage_summary.tsv"
summary_file="$output_dir/"$sampleID"_human_genome_coverage_summary.txt"

## Samtools coverage outputs the following columns:
## 1. Reference sequence name (often chromosome name)
## 2. Start position of the reference sequence
## 3. End position of the reference sequence
## 4. Number of reads covering the reference sequence
## 5. Number of bases covered by at least one read 
## 6. Coverage percentage (bases covered / reference length * 100)
## 7. Mean depth of coverage
## 8. Mean base quality of covered bases
## 9. Mean mapping quality of covered bases

echo "Calculating coverage for BAM file: $input_bam"

samtools coverage "$input_bam" > "$output_file" # Run samtools coverage and save the output to the specified file

## Function for processing the coverage results for all chromosomes
process_full() { 
    awk -v sample="$sampleID" -v summary="$summary_file" -v tsv_line="${output_file}.tsvline" '
    !/^#/ {
        len     = $3 - $2 + 1
        covered += $5
        total   += len
        depth_x_len += $7 * len
    }
    END {
        if (total == 0) { print "Error: no contigs found" > "/dev/stderr"; exit 1 }
        cov_pct    = covered / total * 100
        mean_depth = depth_x_len / total
        printf "Total Covered Bases: %d\nTotal Bases: %d\nOverall Coverage Percentage: %.4f\nMean Depth: %.4f\n",
               covered, total, cov_pct, mean_depth > summary
        printf "%s\t%d\t%d\t%.4f\t%.4f\n", sample, covered, total, cov_pct, mean_depth > tsv_line
    }
' "$output_file" 
} 

## Function for processing the coverage results for primary chromosomes only (chr1-22, chrX, chrY)
process_primary() { 
    awk -v sample="$sampleID" -v summary="$summary_file" -v tsv_line="${output_file}.tsvline" '
    $1 ~ /^chr([1-9]|1[0-9]|2[0-2]|X|Y)$/ {
        len     = $3 - $2 + 1
        covered += $5
        total   += len
        depth_x_len += $7 * len
    }
    END {
        if (total == 0) { print "Error: no contigs found" > "/dev/stderr"; exit 1 }
        cov_pct    = covered / total * 100
        mean_depth = depth_x_len / total
        printf "Total Covered Bases: %d\nTotal Bases: %d\nOverall Coverage Percentage: %.4f\nMean Depth: %.4f\n",
               covered, total, cov_pct, mean_depth > summary
        printf "%s\t%d\t%d\t%.4f\t%.4f\n", sample, covered, total, cov_pct, mean_depth > tsv_line
    }
' "$output_file" 
} 

# Determine which chromosome set to process based on the third argument, if provided
if [[ "$chromosome_set" == "primary" ]]; then
    process_primary
else
    process_full
fi
(
    flock 9
    if [ ! -s "$all_summary" ]; then
        printf "Sample\tCovered Bases\tTotal Bases\tCoverage Percentage\tMean Depth\n" > "$all_summary"
    fi
    cat "${output_file}.tsvline" >> "$all_summary"
    rm -f "${output_file}.tsvline"
) 9>"${all_summary}.lock"

## Print completion message
echo "  - Per-chromosome coverage: $output_file"
echo "  - Sample summary: $summary_file"
echo "  - Aggregate summary: ${output_dir}/all_human_genome_coverage_summary.tsv"
