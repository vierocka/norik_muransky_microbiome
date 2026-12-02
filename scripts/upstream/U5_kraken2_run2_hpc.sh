#!/bin/bash -l
# U5 — Kraken2 parameter sweep: confidence 0–0.33, minimum hit groups 2–100 (used: 0.1/2 and 0.33/5).
# Out: Kraken2 reports (summarised by U6)
#SBATCH --cpus-per-task=32
#SBATCH --mem=32gb
#SBATCH --time=4:00:00
#SBATCH --output=slurm_%j.out

module add bio/Kraken2/2.1.2-gompi-2022a

export homedir="${READS_DIR}"
export workdir=${SCRATCH_DIR}/${SLURM_JOB_ID}
mkdir $workdir
mkdir $workdir/reads
cp $homedir/* $workdir/reads/
cd $workdir
mkdir $workdir/fatsqc_raw
mkdir $workdir/fatsqc_trimmo
mkdir $workdir/trimmo
mkdir $workdir/kraken2

# Database: kraken2-build --standard --db <KRAKEN2_DB> (standard database built 3 June 2025)

# *_R1_001_trimmed.fastq.gz *_R2_001_trimmed.fastq.gz
count=$(ls -1 $workdir/reads | grep -c "R1_001_trimmed.fq.gz")

for ((i=1; i<$(($count+1)); i++))
do
ID=$(ls -1 $workdir/reads | grep "R1_001_trimmed.fq.gz" | sed -n ''$i'p' | cut -d"_" -f1,2)




# KRAKEN2
kraken2 --threads 32 --classified-out $workdir/kraken2/$ID"_notTr0_class#".fq --unclassified-out $workdir/kraken2/$ID"_notTr0_unclass#".fq --output $workdir/kraken2/$ID"_notTr0_kraken2".out --confidence 0 --minimum-base-quality 20 --report $workdir/kraken2/$ID"_notTr0_kraken2".report --memory-mapping --use-names --paired --minimum-hit-groups 2 $workdir/reads/$ID"_R1_001_trimmed.fq.gz" $workdir/reads/$ID"_R2_001_trimmed.fq.gz" --db ${SCRATCH_DIR}/Kraken2_DB/kraken2DB

kraken2 --threads 32 --classified-out $workdir/kraken2/$ID"_notTr01_class#".fq --unclassified-out $workdir/kraken2/$ID"_notTr01_unclass#".fq --output $workdir/kraken2/$ID"_notTr01_kraken2".out --confidence 0.1 --minimum-base-quality 20 --report $workdir/kraken2/$ID"_notTr01_kraken2".report --memory-mapping --use-names --paired --minimum-hit-groups 2 $workdir/reads/$ID"_R1_001_trimmed.fq.gz" $workdir/reads/$ID"_R2_001_trimmed.fq.gz" --db ${SCRATCH_DIR}/Kraken2_DB/kraken2DB

kraken2 --threads 32 --classified-out $workdir/kraken2/$ID"_notTr02_class#".fq --unclassified-out $workdir/kraken2/$ID"_notTr02_unclass#".fq --output $workdir/kraken2/$ID"_notTr02_kraken2".out --confidence 0.2 --minimum-base-quality 20 --report $workdir/kraken2/$ID"_notTr02_kraken2".report --memory-mapping --use-names --paired --minimum-hit-groups 2 $workdir/reads/$ID"_R1_001_trimmed.fq.gz" $workdir/reads/$ID"_R2_001_trimmed.fq.gz" --db ${SCRATCH_DIR}/Kraken2_DB/kraken2DB

kraken2 --threads 32 --classified-out $workdir/kraken2/$ID"_notTr0_mhg5_class#".fq --unclassified-out $workdir/kraken2/$ID"_notTr0_mhg5_unclass#".fq --output $workdir/kraken2/$ID"_notTr033_kraken2".out --confidence 0 --minimum-base-quality 20 --report $workdir/kraken2/$ID"_notTr0_mhg5_kraken2".report --memory-mapping --use-names --paired --minimum-hit-groups 5 $workdir/reads/$ID"_R1_001_trimmed.fq.gz" $workdir/reads/$ID"_R2_001_trimmed.fq.gz" --db ${SCRATCH_DIR}/Kraken2_DB/kraken2DB

kraken2 --threads 32 --classified-out $workdir/kraken2/$ID"_notTr033_mhg5_class#".fq --unclassified-out $workdir/kraken2/$ID"_notTr033_mhg5_unclass#".fq --output $workdir/kraken2/$ID"_notTr033_mhg5_kraken2".out --confidence 0.33 --minimum-base-quality 20 --report $workdir/kraken2/$ID"_notTr033_mhg5_kraken2".report --memory-mapping --use-names --paired --minimum-hit-groups 5 $workdir/reads/$ID"_R1_001_trimmed.fq.gz" $workdir/reads/$ID"_R2_001_trimmed.fq.gz" --db ${SCRATCH_DIR}/Kraken2_DB/kraken2DB

kraken2 --threads 32 --classified-out $workdir/kraken2/$ID"_notTr01_mhg5_class#".fq --unclassified-out $workdir/kraken2/$ID"_notTr01_mhg5_unclass#".fq --output $workdir/kraken2/$ID"_notTr01_mhg5_kraken2".out --confidence 0.1 --minimum-base-quality 20 --report $workdir/kraken2/$ID"_notTr01_mhg5_kraken2".report --memory-mapping --use-names --paired --minimum-hit-groups 5 $workdir/reads/$ID"_R1_001_trimmed.fq.gz" $workdir/reads/$ID"_R2_001_trimmed.fq.gz" --db ${SCRATCH_DIR}/Kraken2_DB/kraken2DB

kraken2 --threads 32 --classified-out $workdir/kraken2/$ID"_notTr02_mhg5_class#".fq --unclassified-out $workdir/kraken2/$ID"_notTr02_mhg5_unclass#".fq --output $workdir/kraken2/$ID"_notTr02_mhg5_kraken2".out --confidence 0.2 --minimum-base-quality 20 --report $workdir/kraken2/$ID"_notTr02_mhg5_kraken2".report --memory-mapping --use-names --paired --minimum-hit-groups 5 $workdir/reads/$ID"_R1_001_trimmed.fq.gz" $workdir/reads/$ID"_R2_001_trimmed.fq.gz" --db ${SCRATCH_DIR}/Kraken2_DB/kraken2DB

kraken2 --threads 32 --classified-out $workdir/kraken2/$ID"_notTr0_mhg10_class#".fq --unclassified-out $workdir/kraken2/$ID"_notTr0_mhg10_unclass#".fq --output $workdir/kraken2/$ID"_notTr0_mhg10_kraken2".out --confidence 0 --minimum-base-quality 20 --report $workdir/kraken2/$ID"_notTr0_mhg10_kraken2".report --memory-mapping --use-names --paired --minimum-hit-groups 10 $workdir/reads/$ID"_R1_001_trimmed.fq.gz" $workdir/reads/$ID"_R2_001_trimmed.fq.gz" --db ${SCRATCH_DIR}/Kraken2_DB/kraken2DB

kraken2 --threads 32 --classified-out $workdir/kraken2/$ID"_notTr0_mhg100_class#".fq --unclassified-out $workdir/kraken2/$ID"_notTr0_mhg100_unclass#".fq --output $workdir/kraken2/$ID"_notTr0_mhg100_kraken2".out --confidence 0 --minimum-base-quality 20 --report $workdir/kraken2/$ID"_notTr0_mhg100_kraken2".report --memory-mapping --use-names --paired --minimum-hit-groups 100 $workdir/reads/$ID"_R1_001_trimmed.fq.gz" $workdir/reads/$ID"_R2_001_trimmed.fq.gz" --db ${SCRATCH_DIR}/Kraken2_DB/kraken2DB

kraken2 --threads 32 --classified-out $workdir/kraken2/$ID"_notTr0_mhg50_class#".fq --unclassified-out $workdir/kraken2/$ID"_notTr0_mhg50_unclass#".fq --output $workdir/kraken2/$ID"_notTr0_mhg50_kraken2".out --confidence 0 --minimum-base-quality 20 --report $workdir/kraken2/$ID"_notTr0_mhg50_kraken2".report --memory-mapping --use-names --paired --minimum-hit-groups 50 $workdir/reads/$ID"_R1_001_trimmed.fq.gz" $workdir/reads/$ID"_R2_001_trimmed.fq.gz" --db ${SCRATCH_DIR}/Kraken2_DB/kraken2DB

done
cp ${SCRATCH_DIR}/${SLURM_JOB_ID}/kraken2/* ${RESULTS_DIR}/

exit 0


