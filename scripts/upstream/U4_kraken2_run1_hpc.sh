#!/bin/bash -l
# U4 — FastQC and Kraken2 2.1.2 (standard database) on the provider-trimmed reads; confidence 0.33–0.75.
# Out: Kraken2 reports (summarised by U6)
#SBATCH --cpus-per-task=32
#SBATCH --mem=128gb
#SBATCH --time=72:00:00
#SBATCH --output=slurm_%j.out

module add bio/Kraken2/2.1.2-gompi-2022a
module add bio/FastQC/0.12.1-Java-11
module add bio/Trimmomatic/0.39-Java-11 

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
# FASTQC
fastqc -q -t 32 -o $workdir/fatsqc_raw $workdir/reads/$ID"_R1_001_trimmed.fq.gz"
fastqc -q -t 32 -o $workdir/fatsqc_raw $workdir/reads/$ID"_R2_001_trimmed.fq.gz"

java -jar $EBROOTTRIMMOMATIC/trimmomatic-0.39.jar PE -threads 32 -trimlog $workdir/trimmo/$ID.log -summary $workdir/trimmo/$ID.summary -basein $workdir/reads/$ID"_R1_001_trimmed.fq.gz" $workdir/reads/$ID"_R2_001_trimmed.fq.gz" -baseout $workdir/trimmo/$ID"_1P.fq.gz" $workdir/trimmo/$ID"_1U.fq.gz" $workdir/trimmo/$ID"_2P.fq.gz" $workdir/trimmo/$ID"_2U.fq.gz" 

# FASTQC
fastqc -q -t 32 -o $workdir/fatsqc_trimmo $workdir/trimmo/$ID"_1P.fq.gz"
fastqc -q -t 32 -o $workdir/fatsqc_trimmo $workdir/trimmo/$ID"_1U.fq.gz"
fastqc -q -t 32 -o $workdir/fatsqc_trimmo $workdir/trimmo/$ID"_2P.fq.gz"
fastqc -q -t 32 -o $workdir/fatsqc_trimmo $workdir/trimmo/$ID"_2U.fq.gz"

# KRAKEN2
kraken2 --threads 32 --classified-out $workdir/kraken2/$ID"_class#".fq --unclassified-out $workdir/kraken2/$ID"_unclass#".fq --output $workdir/kraken2/$ID"_kraken2".out --confidence 0.5 --minimum-base-quality 20 --report $workdir/kraken2/$ID"_kraken2".report --memory-mapping --use-names --paired --minimum-hit-groups 2 $workdir/trimmo/$ID"_1P.fq.gz" $workdir/trimmo/$ID"_2P.fq.gz" --db ${SCRATCH_DIR}/Kraken2_DB/kraken2DB

kraken2 --threads 32 --classified-out $workdir/kraken2/$ID"_notTr033_class#".fq --unclassified-out $workdir/kraken2/$ID"_notTr033_unclass#".fq --output $workdir/kraken2/$ID"_notTr033_kraken2".out --confidence 0.33 --minimum-base-quality 20 --report $workdir/kraken2/$ID"_notTr033_kraken2".report --memory-mapping --use-names --paired --minimum-hit-groups 2 $workdir/reads/$ID"_R1_001_trimmed.fq.gz" $workdir/reads/$ID"_R2_001_trimmed.fq.gz" --db ${SCRATCH_DIR}/Kraken2_DB/kraken2DB

kraken2 --threads 32 --classified-out $workdir/kraken2/$ID"_notTr05_class#".fq --unclassified-out $workdir/kraken2/$ID"_notTr05_unclass#".fq --output $workdir/kraken2/$ID"_notTr05_kraken2".out --confidence 0.5 --minimum-base-quality 20 --report $workdir/kraken2/$ID"_notTr05_kraken2".report --memory-mapping --use-names --paired --minimum-hit-groups 2 $workdir/reads/$ID"_R1_001_trimmed.fq.gz" $workdir/reads/$ID"_R2_001_trimmed.fq.gz" --db ${SCRATCH_DIR}/Kraken2_DB/kraken2DB

kraken2 --threads 32 --classified-out $workdir/kraken2/$ID"_notTr06_class#".fq --unclassified-out $workdir/kraken2/$ID"_notTr06_unclass#".fq --output $workdir/kraken2/$ID"_notTr06_kraken2".out --confidence 0.6 --minimum-base-quality 20 --report $workdir/kraken2/$ID"_notTr06_kraken2".report --memory-mapping --use-names --paired --minimum-hit-groups 2 $workdir/reads/$ID"_R1_001_trimmed.fq.gz" $workdir/reads/$ID"_R2_001_trimmed.fq.gz" --db ${SCRATCH_DIR}/Kraken2_DB/kraken2DB

kraken2 --threads 32 --classified-out $workdir/kraken2/$ID"_notTr075_class#".fq --unclassified-out $workdir/kraken2/$ID"_notTr075_unclass#".fq --output $workdir/kraken2/$ID"_notTr075_kraken2".out --confidence 0.75 --minimum-base-quality 20 --report $workdir/kraken2/$ID"_notTr075_kraken2".report --memory-mapping --use-names --paired --minimum-hit-groups 2 $workdir/reads/$ID"_R1_001_trimmed.fq.gz" $workdir/reads/$ID"_R2_001_trimmed.fq.gz" --db ${SCRATCH_DIR}/Kraken2_DB/kraken2DB

done

cp -r ${SCRATCH_DIR}/${SLURM_JOB_ID}/fatsqc_raw/ ${RESULTS_DIR}/
cp -r ${SCRATCH_DIR}/${SLURM_JOB_ID}/fatsqc_trimmo/ ${RESULTS_DIR}/
cp -r ${SCRATCH_DIR}/${SLURM_JOB_ID}/trimmo/ ${RESULTS_DIR}/
cp -r ${SCRATCH_DIR}/${SLURM_JOB_ID}/kraken2/ ${RESULTS_DIR}/

exit 0


