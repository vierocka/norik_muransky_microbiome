#!/bin/bash
# U8 — Helper: one Kraken2 setting from summary_table.csv and read counts from the FastQC reports.
# In: summary_table.csv (U6), FastQC reports
cd ${PROJECT_DIR}
awk ' { if ( $2 == 0.2 && $3 == 2 ) { print $0 } } ' summary_table.csv | sort -k1,1 -n > summary_table_c02_mhg2_reads01_readsMore4.csv

# step 2
cd ${PROJECT_DIR}/fastqc 
count=$(ls -1 | grep -c "_trimmed_fastqc.zip")
for ((i=1; i<195; i++))
do
ID=$(ls -1 | grep "_trimmed_fastqc.zip" | sed -n ''$i'p')
unzip $ID
done

# step 3
cd ${PROJECT_DIR}/fastqc
grep "Total Sequences" *_R1_001_trimmed_fastqc/fastqc_data.txt | awk ' split($1, Ar, sep="_") { print Ar[1]"_"Ar[2]"\t"$3}' | sed s/^fastqc\/// | sort -n -k1,1 > sample_totaleReadCount.csv
cd ..
sort -k1,1 -n BacteriaR2_filename_kraken2results_c02_mhg2_reads01_fullreadsupport5.csv | cut -f2

