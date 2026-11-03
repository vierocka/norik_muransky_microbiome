#!/bin/bash
# U6 — Summary of all Kraken2 reports: % unclassified reads and taxon counts per sample and setting.
# Out: summary_table.csv (input of U7 and U8)
cd ${PROJECT_DIR}/kraken2_reports
touch ${PROJECT_DIR}/summary_table.csv
count=$(ls -1 | grep -c ".report$" | cut -d" " -f1)

echo -e "ID\tconfidence\tMinimumHitGroups\tUnclassified\tOrders\tFamilies\tGenera" > ${PROJECT_DIR}/summary_table.csv
for ((i=1; i<$(($count+1)); i++))
do
myFile=$(ls -1 | grep ".report$" | sed -n ''$i'p')
ID=$( ls -1 | grep ".report$" | sed -n ''$i'p' | cut -d"_" -f1,2)
confidence=$(ls -1 | grep ".report$" | sed -n ''$i'p' | grep -oP "notTr[0-9]{1,3}\_" | sed s/notTr// | sed s/_// | sed s/0/0./ )
MHG=$(ls -1 | grep ".report$" | sed -n ''$i'p' | grep -oP "mhg[0-9]{1,3}\_" | sed s/mhg// | sed s/_// | tr -d '\n')
Nunclass=$(awk ' { if ($4 == "U") { print $1 }} ' $myFile)
Norders=$(awk ' { if ($1 >= 0.1 && $3 > 4 && $4 == "O") { print $0 }} ' $myFile | wc -l | cut -d" " -f1)
Nphylum=$(awk ' { if ($1 >= 0.1 && $3 > 4 && $4 == "P") { print $0 }} ' $myFile | wc -l | cut -d" " -f1)
Nfamilies=$(awk ' { if ($1 >= 0.1 && $3 > 4 && $4 == "F") { print $0 }} ' $myFile | wc -l | cut -d" " -f1)
Ngenera=$(awk ' { if ($1 >= 0.1 && $3 > 4 && $4 == "G") { print $0 }} ' $myFile | wc -l | cut -d" " -f1)
echo -e $ID"\t"$confidence"\t"${MHG:-2}"\t"$Nunclass"\t"$Nphylum"\t"$Norders"\t"$Nfamilies"\t"$Ngenera >> ${PROJECT_DIR}/summary_table.csv
done

cd ${PROJECT_DIR}/
head summary_table.csv

