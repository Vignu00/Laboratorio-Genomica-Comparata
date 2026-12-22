# Rep_Labgenomica

# kmer based survey

```bash
# Comando per fare il QC delle raw reads appena sequenziate
fastqc /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/00_data/00_reads/SRR11672503_1.fastq.gz /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/00_data/00_reads/SRR11672503_2.fastq.gz
```
```bash
# Comando per trimming delle sequenze a cui è stato fatto il QC
trimmomatic PE -threads 8 -phred33 SRR11672503_1.fastq.gz SRR11672503_2.fastq.gz SRR11672503_1_paired.fastq SRR11672503_1_unpaired.fastq SRR11672503_2_paired.fastq SRR11672503_2_unpaired.fastq ILLUMINACLIP:/opt/miniforge3/envs/assembly/share/trimmomatic-0.40-0/adapters/TruSeq3-PE.fa:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36 2> stats_trimmomatic.log
```
```bash
conda activate kat
# Comando per analizzare kmers
kat hist -t <THREADS> -m <MER LENGTH> -o <OUTPUT PREFIX> <paired_1> <paired_2>
kat hist -t 8 -m 27 -o anoste_27 SRR11672503_1_paired.fastq SRR11672503_2_paired.fastq  
```

# Assembly

tmux a -t genome_assembly
mkdir 03_GenomeAssembly
cd 03_GenomeAssembly

```bash
# Comando per layout
wtdbg2 -x rs -g <EXPECTED_GENOMESIZE> -t <NUMBERS_OF_CORES> -i <FASTQ> -fo <OUT_PREFIX> #Default parameters
wtdbg2 -x rs -g <EXPECTED_GENOMESIZE> -t 9 -i SRR11672506.fastq.gz -fo Anoste_raw.fasta
```

```bash
# Comando per consensus
wtpoa-cns -t <NUMBER_OF_CORES> -i <LAYOUT_FILE-.ctg.lay.gz> -fo <OUT_PREFIX>
wtpoa-cns -t 9 -i Anoste_raw.ctg.lay.gz> -fo Anoste_raw.fasta
```
mkdir 00_Assembly_raw
cd 00_Assembly_raw
mv * 00_Assembly_raw
coda activate sequence #Enviroment in cui c'è BUSCO
export NUMEXPR_MAX_THREADS=80

```bash
# Comando per BUSCO
busco -m <MODE> -l <LINEAGE> -c <CPU_NUMBER> -o <OUTPUT_NAME> -i <INPUT>
busco -m geno -l $BUSCO/diptera_odb12 -c 8 -o Anoste_raw -i Anoste_raw.fasta
```
tmux new -t mapping
cd Laboratorio-Genomica-Comparata/03_GenomeAssembly/
mkdir 01_polishing
cd 01_polishing/
nano mapping.sh # Creare e aprire file e incollare comandi (script)


# Mapping short and long reads on assembly

```bash
#!/bin/bash # Dentro file creato
CPU=$1
INPUT=$2
SR_1=$3
SR_2=$4
PREFIX=$5
LR=$6

# Mapping SHORT reads
# Mapping short on assembly
minimap2 -ax sr --MD -t "$CPU" "$INPUT" "$SR_1" "$SR_2" > "$PREFIX"_sr.sam

# Convertion SAM into BAM
samtools view -b "$PREFIX"_sr.sam > "$PREFIX"_sr.bam

# Rimuovere file SAM
rm "$PREFIX"_sr.sam

# Sorting and indexing of BAM file
samtools sort -@"$CPU" -o "$PREFIX"_sr_sorted.bam "$PREFIX"_sr.bam
samtools index "$PREFIX"_sr_sorted.bam

# Mapping LONG reads
# Mapping long on assembly
minimap2 -ax map-pb --MD -t "$CPU" "$INPUT" "$LR" > "$PREFIX"_lr.sam

# Convertion SAM into BAM
samtools view -b "$PREFIX"_lr.sam > "$PREFIX"_lr.bam

# Rimuovere file SAM
rm "$PREFIX"_lr.sam

# Sorting and indexing of BAM file
samtools sort -@"$CPU" -o "$PREFIX"_lr_sorted.bam "$PREFIX"_lr.bam
samtools index "$PREFIX"_lr_sorted.bam
```

ln -s ../00_Assembly_raw/Anoste_raw.fasta .
ln -s ../../02_kmersurvey/SRR11672503_1_paired.fastq . # Link short reads
ln -s ../../02_kmersurvey/SRR11672503_2_paired.fastq .
ln -s /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/00_data/00_reads/SRR11672506.fastq.gz . # Link long reads
conda activate assembly # Si trova qui SAM tool

```bash
# Attivare script
bash mapping.sh 8 Anoste_raw.fasta SRR11672503_1_paired.fastq SRR11672503_2_paired.fastq Anoste_pol SRR11672506.fastq.gz
```
ln -s /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/03_GenomeAssembly/01_polishing/Anoste_raw_pb_sorted.bam .
ln -s /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/03_GenomeAssembly/01_polishing/Anoste_raw_pb_sorted.bam.bai .
ln -s /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/03_GenomeAssembly/01_polishing/Anoste_raw_sr_sorted.bam .
ln -s /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/03_GenomeAssembly/01_polishing/Anoste_raw_sr_sorted.bam.bai .
rm Anoste_raw.fasta # Non copia link se c'è file con stesso nome
ln -s /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/03_GenomeAssembly/00_assembly_raw/Anoste_raw.fasta .

```bash
# Calcolo coverage sulle short reads
mosdepth -n --fast-mode --by 500 sr_coverage Anoste_raw_sr_sorted.bam
zcat sr_coverage.regions.bed.gz | awk '{sum += $4;count++} END {print sum / count}' > coverage_sr
```
nano polishing.sh # Creo nuovo script per polishing e controllo qualità

# Polishing

R1="/home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/02_KmerBased_GenomeSurvey/SRR11672503_1_paired.fastq"
R2="/home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/02_KmerBased_GenomeSurvey/SRR11672503_2_paired.fastq"
echo -e "$R1\n$R2" > reads.txt 

```bash # Dentro file creato (Alla fine non abbiamo usato script perchè QC lanciato successivamente)
hypo -d <DRAFT_Contigs> -r @<READS_PATH> -s <APPROXIMATE_GENOMESIZE> -c <SHORT_READSCOVERAGE> -b <SORTED_BAM_SR> -B <SORTED_BAM_PB> -t <NUMBER_THREADS>
hypo -d Anoste_raw.fasta -r @reads.txt -s 227054799 -c 136 -b Anoste_raw_sr_sorted.bam -B Anoste_raw_pb_sorted.bam -t 8
```
mv hypo_Anoste_raw.fasta Anoste_pol.fasta # Cambiare denominazione del risultato di hypo

```bash
# BUSCO dopo polishing 
conda activate sequence 
export NUMEXPR_MAX_THREADS=80
fold -w 80 Anoste_pol.fasta > Anoste_pol_multi.fasta # Per convertire file fasta in multi line di 80 (BUSCO non accetta single line)
rm Anoste_pol.fasta
mv Anoste_pol_multi.fasta Anoste_pol.fasta
busco -m geno -l $BUSCO/diptera_odb12 -c 9 -o Anoste_pol -i Anoste_pol.fasta
```
```bash
# Analisi QC kat
conda activate kat
kat comp -t 9 -o Anoste_pol_kat 'SRR11672503_1_paired.fastq SRR11672503_2_paired.fastq' Anoste_pol.fasta
```
cd..
mkdir 02_contaminants
cd 02_contaminants/
ln -s ../01_polishing/Anoste_pol.fasta .
ln -s /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/03_GenomeAssembly/02_contaminants/Anoste_pol_sorted.bam . # Link del re-mapping e annotazione tassonomica i quali non lanciamo 
ln -s /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/03_GenomeAssembly/02_contaminants/Anoste_pol_sorted.bam.bai .
ln -s /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/03_GenomeAssembly/02_contaminants/Anoste_blast.tsv .

# Re-mapping short-reads (completa con dati da solo) (non lanciato)

```bash
minimap2 --secondary=no --MD -ax sr -t <NUMBER_CORE> <ASSEMBLY> <FASTQ_R1> <FASTQ_R2> | samtools view -Sb - > <OUT_BAMFILE>.bam
samtools sort -@<n_cores> -o <OUT_SORTED_BAMFILE>_sorted.bam Anoste_pol.bam
rm Anoste_pol.bam
samtools index Anoste_pol_sorted.bam
```

# Taxonomic annotation of the contigs (non lanciato)

```bash
blastn -query <ASSEMBLY> -db <PATH/TO/nt/> -outfmt '6 qseqid staxids bitscore std sscinames sskingdoms stitle' -max_target_seqs 25 -max_hsps 1 -num_threads 25 -evalue 1e-25 -out <OUTFILE>
```

# Construction a BlobDB data structure and assembly visualisation

```bash
blobtools create -i Anoste_pol.fasta -b Anoste_pol_sorted.bam -t Anoste_blast.tsv -o Anoste_blob # Sequence enviroment
blobtools view -i <JSON_FILE> -o <OUTPUT_PREFIX>
blobtools plot -i <JSON_FILE> -o <OUTPUT_PREFIX>
blobtools view -i Anoste_blob.blobDB.json -o Anoste
blobtools plot -i Anoste_blob.blobDB.json -o Anoste
```
grep -v '^#' Anoste.Anoste_blob.blobDB.table.txt | awk '$6 != "Arthropoda" {print $1}' > contaminants_contigs.txt #Selezionare tutte le contigs contaminanti (non artropoda) e raccoglierle in un file che servirà come file patterns.txt nel comando successivo awk
awk '{ if ((NR>1)&&($0~/^>/)) { printf("\n%s", $0); } else if (NR==1) { printf("%s", $0); } else { printf("\t%s", $0); } }' in.fa | grep -w -v -Ff patterns.txt - | tr "\t" "\n" > out.fa
awk '{ if ((NR>1)&&($0~/^>/)) { printf("\n%s", $0); } else if (NR==1) { printf("%s", $0); } else { printf("\t%s", $0); } }' Anoste_pol.fasta | grep -w -v -Ff contaminants_contigs.txt - | tr "\t" "\n" > Anoste_pol_nocont.fa # Creato file fasta senza contaminanti

```bash
# BUSCO dopo decontaminazione  
conda activate sequence 
export NUMEXPR_MAX_THREADS=80
fold -w 80 Anoste_pol_nocont.fa > Anoste_pol_nocont_multi.fasta # Per convertire file fasta in multi line di 80 (BUSCO non accetta single line)
rm Anoste_pol_nocont.fa
mv Anoste_pol_nocont_multi.fasta Anoste_pol_nocont.fasta
busco -m geno -l $BUSCO/diptera_odb12 -c 15 -o Anoste_pol_nocont -i Anoste_pol_nocont.fasta
```
cd ..
mkdir 03_scaffolding (/Laboratorio-Genomica-Comparata/03_GenomeAssembly/03_scaffolding)
ln -s ../02_contaminants/Anoste_pol_nocont.fa
ln -s /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/00_data/01_Anoste_reference/GCF_013141755.1_UCI_ANSTEP_V1.0_genomic.fna
conda activate assembly # Qui c'è ragtag

# Reference-based scaffolding

```bash
ragtag.py correct -t 20 <REFERENCE_GENOME> <DRAFT_GENOME>
ragtag.py scaffold -C -t 20 -o <OUTPUT_DIR> <REFERENCE_GENOME> <CORRECTED_DRAFTGENOME>
ragtag.py correct -t 10 GCF_013141755.1_UCI_ANSTEP_V1.0_genomic.fna Anoste_pol_nocont.fa
ragtag.py scaffold -C -t 10 -o Anoste_chr GCF_013141755.1_UCI_ANSTEP_V1.0_genomic.fna ragtag_output/ragtag.correct.fasta
```
cd Anoste_chr/
grep ">" ragtag.scaffold.fasta | head # Selezionare le prime 3 righe (veri cromosomi)
cd ..
nano chromosome.txt # File di patterns dentro incollare le 3 righe >NC_050201.1_RagTag >NC_050202.1_RagTag >NC_050203.1_RagTag
grep -A1 -Ff chromosome.txt Anoste_chr/ragtag.scaffold.fasta > Anoste_chr.fasta

```bash
# BUSCO dopo scaffolding 
conda activate sequence 
export NUMEXPR_MAX_THREADS=80
fold -w 80 Anoste_chr.fasta > Anoste_chr_multi.fasta # Per convertire file fasta in multi line di 80 (BUSCO non accetta single line)
rm Anoste_chr.fasta
mv Anoste_chr_multi.fasta Anoste_chr.fasta
busco -m geno -l $BUSCO/diptera_odb12 -c 15 -o Anoste_chr_busco -i Anoste_chr.fasta
```

# Genome annotation

mkdir 04_GenomeAnnotation
cd 04_GenomeAnnotation/
mkdir 00_round1
mkdir 01_round2
mkdir 02_round3
cd 00_round1/
ln -s ../../03_GenomeAssembly/03_scaffolding/Anoste_chr.fasta
ln -s /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/00_data/02_Annotation/GCF_013141755.1_UCI_ANSTEP_V1.0_protein.faa Anoste.faa
ln -s /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/00_data/02_Annotation/GCF_943734735.2_idAnoGambNW_F1_1_protein.faa Anogam.faa
ln -s /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/00_data/02_Annotation/GCF_000001215.4_Release_6_plus_ISO1_MT_protein.faa Dromel.faa
ln -s /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/00_data/02_Annotation/Anoste_RepeatModeler_library.fa

# Annotazione basata sull'omologia proteica

conda activate assembly
maker -CTL # Configurazione di Maker
nano maker_opts.ctl # Dentro modificare: 

# maker_opts.ctl
```bash
#-----Genome (these are always required)
genome=Anoste_chr.fasta #genome sequence (fasta file or fasta embeded in GFF3 file)
organism_type=eukaryotic #eukaryotic or prokaryotic. Default is eukaryotic

#-----Re-annotation Using MAKER Derived GFF3
maker_gff= #MAKER derived GFF3 file
est_pass=0 #use ESTs in maker_gff: 1 = yes, 0 = no
altest_pass=0 #use alternate organism ESTs in maker_gff: 1 = yes, 0 = no
protein_pass=0 #use protein alignments in maker_gff: 1 = yes, 0 = no
rm_pass=0 #use repeats in maker_gff: 1 = yes, 0 = no
model_pass=0 #use gene models in maker_gff: 1 = yes, 0 = no
pred_pass=0 #use ab-initio predictions in maker_gff: 1 = yes, 0 = no
other_pass=0 #passthrough anyything else in maker_gff: 1 = yes, 0 = no

#-----EST Evidence (for best results provide a file for at least one)
est= #set of ESTs or assembled mRNA-seq in fasta format
altest= #EST/cDNA sequence file in fasta format from an alternate organism
est_gff= #aligned ESTs or mRNA-seq from an external GFF3 file
altest_gff= #aligned ESTs from a closly relate species in GFF3 format

#-----Protein Homology Evidence (for best results provide a file for at least one)
protein=Anogam.faa,Anoste.faa,Dromel.faa #protein sequence file in fasta format (i.e. from mutiple organisms)
protein_gff=  #aligned protein homology evidence from an external GFF3 file

#-----Repeat Masking (leave values blank to skip repeat masking)
model_org= #select a model organism for DFam masking in RepeatMasker
rmlib=Anoste_RepeatModeler_library.fa #provide an organism specific repeat library in fasta format for RepeatMasker #Fatto library da Mirko
repeat_protein= #provide a fasta file of transposable element proteins for RepeatRunner
rm_gff= #pre-identified repeat elements from an external GFF3 file
prok_rm=0 #forces MAKER to repeatmask prokaryotes (no reason to change this), 1 = yes, 0 = no
softmask=1 #use soft-masking rather than hard-masking in BLAST (i.e. seg and dust filtering)

#-----Gene Prediction
snaphmm= #SNAP HMM file
gmhmm= #GeneMark HMM file
augustus_species= #Augustus gene prediction species model
fgenesh_par_file= #FGENESH parameter file
pred_gff= #ab-initio predictions from an external GFF3 file
model_gff= #annotated gene models from an external GFF3 file (annotation pass-through)
run_evm=0 #run EvidenceModeler, 1 = yes, 0 = no
est2genome=0 #infer gene predictions directly from ESTs, 1 = yes, 0 = no
protein2genome=1 #infer predictions from protein homology, 1 = yes, 0 = no
trna=0 #find tRNAs with tRNAscan, 1 = yes, 0 = no
snoscan_rrna= #rRNA file to have Snoscan find snoRNAs
snoscan_meth= #-O-methylation site fileto have Snoscan find snoRNAs
unmask=0 #also run ab-initio prediction programs on unmasked sequence, 1 = yes, 0 = no
allow_overlap= #allowed gene overlap fraction (value from 0 to 1, blank for default)

#-----Other Annotation Feature Types (features MAKER doesn't recognize)
other_gff= #extra features to pass-through to final MAKER generated GFF3 file

#-----External Application Behavior Options
alt_peptide=C #amino acid used to replace non-standard amino acids in BLAST databases
cpus=9 #max number of cpus to use in BLAST and RepeatMasker (not for MPI, leave 1 when using MPI)

#-----MAKER Behavior Options
max_dna_len=100000 #length for dividing up contigs into chunks (increases/decreases memory usage)
min_contig=1 #skip genome contigs below this length (under 10kb are often useless)

pred_flank=200 #flank for extending evidence clusters sent to gene predictors
pred_stats=1 #report AED and QI statistics for all predictions as well as models
AED_threshold=1 #Maximum Annotation Edit Distance allowed (bound by 0 and 1)
min_protein=50 #require at least this many amino acids in predicted proteins
alt_splice=1 #Take extra steps to try and find alternative splicing, 1 = yes, 0 = no
always_complete=0 #extra steps to force start and stop codons, 1 = yes, 0 = no
map_forward=0 #map names and attributes forward from old GFF3 genes, 1 = yes, 0 = no
keep_preds=0 #Concordance threshold to add unsupported gene prediction (bound by 0 and 1)

split_hit=10000 #length for the splitting of hits (expected max intron size for evidence alignments)
min_intron=20 #minimum intron length (used for alignment polishing)
single_exon=0 #consider single exon EST evidence when generating annotations, 1 = yes, 0 = no
single_length=250 #min length required for single exon ESTs if 'single_exon is enabled'
correct_est_fusion=0 #limits use of ESTs in annotation to avoid fusion genes

tries=2 #number of times to try a contig if there is a failure for some reason
clean_try=0 #remove all data from previous run before retrying, 1 = yes, 0 = no
clean_up=0 #removes theVoid directory with individual analysis files, 1 = yes, 0 = no
TMP= #specify a directory other than the system default temporary directory for temporary files
```

```bash
maker -base <OUTPUT PREFIX> # Prima annotazione
maker -base Anoste_rnd1
```
cp /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/04_GenomeAnnotation/00_round1/Anoste_rnd1.maker.output/maker1.tar.gz .
tar -z -xf maker1.tar.gz # Unzippare archivio precedentemente linkato

```bash # Recupero dei risultati
fasta_merge -d Anoste_rnd1_master_datastore_index.log # To create a gff3 and a transcript/protein file
gff3_merge -d Anoste_rnd1_master_datastore_index.log
```

# Controllo qualità su annotato

```bash # GAAS enviroment
agat_sp_statistics.pl --gff file.gff -o <output_file>        #Summary statistics of gene models
agat_sq_repeats_analyzer.pl -i <input_file> -o <output_file> #Summary statistics of repeats
agat_sp_statistics.pl --gff Anoste_rnd1.all.gff -o Anoste_rnd1_model_stats.log
agat_sq_repeats_analyzer.pl -i Anoste_rnd1.all.gff -o Anoste_rnd1_repeats.log
```

```bash
# BUSCO su proteoma 
conda activate sequence 
export NUMEXPR_MAX_THREADS=80
busco -m prot -l $BUSCO/diptera_odb12 -c 15 -o Anoste_rnd1_prot_busco -i Anoste_rnd1.all.maker.proteins.fasta 
```
# Training di SNAP per creazione modello HMM specifico di Anoste

conda activate assembly
nano SNAP.sh # Creazione script dentro inserire:
```bash
maker2zff -c 0 -e 0 -l 80 -x 0.1 -d ../Anoste_rnd1_master_datastore_index.log #To extract gene models based on multiple filter criteria.>
fathom genome.ann genome.dna -gene-stats > Anoste_rnd1_fathom.stats #Print some summary statistics of the selected gene models
fathom genome.ann genome.dna -validate #Validate gene models and print summary statistics. Output is in stdout and cannot be redirect>
fathom genome.ann genome.dna -categorize 1000 #Extract gene models together with 1000 bp at both ends for training
fathom uni.ann uni.dna -export 1000 -plus #Export and convert unique genes to strand plus. Typically, only the unique genes are used >
mkdir forge
cd forge
forge ../export.ann ../export.dna #call the parameter estimation program, better in another directory
cd ..
hmm-assembler.pl Anoste_rnd1 forge > Anoste_rnd1.hmm
```
mkdir SNAP
cd SNAP/
mv ../SNAP.sh .
bash SNAP.sh

Augustus fatto da Mirko (Anoste_cu)

# Maker 2rnd con aggiunga dei modelli addestrati

cd 00_rnd1
awk '$2 == "protein2genome"{print $0}' Anoste_rnd1.all.gff > protein2genome.gff
awk '$2 == "repeatmasker"{print $0}' Anoste_rnd1.all.gff > RepeatMasker.gff
cd 01_rnd2
ln -s ../00_round1/protein2genome.gff .
ln -s ../00_round1/RepeatMasker.gff .
ln -s ../00_round1/SNAP/Anoste_rnd1.hmm .
ln -s ../../03_GenomeAssembly/03_scaffolding/Anoste_chr.fasta .
maker -CTL
nano maker_opts.ctl # Dentro scrivere:

```bash
#-----Genome (these are always required)
genome=Anoste_chr.fasta #genome sequence (fasta file or fasta embeded in GFF3 file)
organism_type=eukaryotic #eukaryotic or prokaryotic. Default is eukaryotic

#-----Re-annotation Using MAKER Derived GFF3
maker_gff= #MAKER derived GFF3 file
est_pass=0 #use ESTs in maker_gff: 1 = yes, 0 = no
altest_pass=0 #use alternate organism ESTs in maker_gff: 1 = yes, 0 = no
protein_pass=0 #use protein alignments in maker_gff: 1 = yes, 0 = no
rm_pass=0 #use repeats in maker_gff: 1 = yes, 0 = no
model_pass=0 #use gene models in maker_gff: 1 = yes, 0 = no
pred_pass=0 #use ab-initio predictions in maker_gff: 1 = yes, 0 = no
other_pass=0 #passthrough anyything else in maker_gff: 1 = yes, 0 = no

#-----EST Evidence (for best results provide a file for at least one)
est= #set of ESTs or assembled mRNA-seq in fasta format
altest= #EST/cDNA sequence file in fasta format from an alternate organism
est_gff= #aligned ESTs or mRNA-seq from an external GFF3 file
altest_gff= #aligned ESTs from a closly relate species in GFF3 format

#-----Protein Homology Evidence (for best results provide a file for at least one)
protein= #protein sequence file in fasta format (i.e. from mutiple organisms)
protein_gff=protein2genome.gff #aligned protein homology evidence from an external GFF3 file

#-----Repeat Masking (leave values blank to skip repeat masking)
model_org= #select a model organism for DFam masking in RepeatMasker
rmlib= #provide an organism specific repeat library in fasta format for RepeatMasker
repeat_protein= #provide a fasta file of transposable element proteins for RepeatRunner
rm_gff=RepeatMasker.gff #pre-identified repeat elements from an external GFF3 file
prok_rm=0 #forces MAKER to repeatmask prokaryotes (no reason to change this), 1 = yes, 0 = no
softmask=1 #use soft-masking rather than hard-masking in BLAST (i.e. seg and dust filtering)

#-----Gene Prediction
snaphmm=Anoste_rnd1.hmm #SNAP HMM file
gmhmm= #GeneMark HMM file
augustus_species=Anoste_cu #Augustus gene prediction species model
fgenesh_par_file= #FGENESH parameter file
pred_gff= #ab-initio predictions from an external GFF3 file
model_gff= #annotated gene models from an external GFF3 file (annotation pass-through)
run_evm=0 #run EvidenceModeler, 1 = yes, 0 = no
est2genome=0 #infer gene predictions directly from ESTs, 1 = yes, 0 = no
protein2genome=0 #infer predictions from protein homology, 1 = yes, 0 = no
trna=0 #find tRNAs with tRNAscan, 1 = yes, 0 = no
snoscan_rrna= #rRNA file to have Snoscan find snoRNAs
snoscan_meth= #-O-methylation site fileto have Snoscan find snoRNAs
unmask=1 #also run ab-initio prediction programs on unmasked sequence, 1 = yes, 0 = no
allow_overlap= #allowed gene overlap fraction (value from 0 to 1, blank for default)

#-----Other Annotation Feature Types (features MAKER doesn't recognize)
other_gff= #extra features to pass-through to final MAKER generated GFF3 file

#-----External Application Behavior Options
alt_peptide=C #amino acid used to replace non-standard amino acids in BLAST databases
cpus=9 #max number of cpus to use in BLAST and RepeatMasker (not for MPI, leave 1 when using MPI)

#-----MAKER Behavior Options
max_dna_len=100000 #length for dividing up contigs into chunks (increases/decreases memory usage)
min_contig=1 #skip genome contigs below this length (under 10kb are often useless)

pred_flank=200 #flank for extending evidence clusters sent to gene predictors
pred_stats=1 #report AED and QI statistics for all predictions as well as models
AED_threshold=1 #Maximum Annotation Edit Distance allowed (bound by 0 and 1)
min_protein=50 #require at least this many amino acids in predicted proteins
alt_splice=1 #Take extra steps to try and find alternative splicing, 1 = yes, 0 = no
always_complete=0 #extra steps to force start and stop codons, 1 = yes, 0 = no
map_forward=0 #map names and attributes forward from old GFF3 genes, 1 = yes, 0 = no
keep_preds=1 #Concordance threshold to add unsupported gene prediction (bound by 0 and 1)

split_hit=10000 #length for the splitting of hits (expected max intron size for evidence alignments)
min_intron=20 #minimum intron length (used for alignment polishing)
single_exon=0 #consider single exon EST evidence when generating annotations, 1 = yes, 0 = no
single_length=250 #min length required for single exon ESTs if 'single_exon is enabled'
correct_est_fusion=0 #limits use of ESTs in annotation to avoid fusion genes

tries=2 #number of times to try a contig if there is a failure for some reason
clean_try=0 #remove all data from previous run before retrying, 1 = yes, 0 = no
clean_up=0 #removes theVoid directory with individual analysis files, 1 = yes, 0 = no
TMP= #specify a directory other than the system default temporary directory for temporary files
```
maker -base Anoste_rnd2 # Seconda annotazione

# Controllo qualità agat e BUSCO su seconda e terza annotazione (da fare a casa, metti .log su Github)

```bash 
agat_sp_statistics.pl --gff maker2_annotation.gff -o Anoste_rnd2_model_stats.log # GAAS enviroment
agat_sq_repeats_analyzer.pl -i maker2_annotation.gff -o Anoste_rnd2_repeats.log
agat_sp_statistics.pl --gff maker3_annotation.gff -o Anoste_rnd3_model_stats.log 
agat_sq_repeats_analyzer.pl -i maker3_annotation.gff -o Anoste_rnd3_repeats.log
conda activate sequence 
export NUMEXPR_MAX_THREADS=80
busco -m prot -l $BUSCO/diptera_odb12 -c 15 -o Anoste_rnd2_prot_busco -i maker2_annotation.proteins.fasta
busco -m prot -l $BUSCO/diptera_odb12 -c 15 -o Anoste_rnd3_prot_busco -i maker3_annotation.proteins.fasta
```
# Download dataset comparativo

cd Laboratorio-Genomica-Comparata
mkdir 00_data
cd 00_data/
mkdir 03_dataset
cd 03_dataset/
nano dataset_new.tsv # Dentro inserire dati d'interesse:
GCF_943734735.2	Anopheles gambiae	Anogam
GCF_002204515.2	Aedes aegypti	Aedaeg
GCF_015732765.1	Culex quinquefasciatus	Culqui
GCF_029784135.1	Toxorhynchites rutilus septentrionalis	Toxrut
GCF_943734655.1	Sabethes cyaneus	Sabcya

ln -s /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/99_scripts/download_dataset.sh . # Script per download dataset inserito

```bash
#!/bin/bash

#This script downloads genomes and relative gff from NCBI datasets creating ready to use folders

AN2name=$1

mkdir 00_genome
mkdir 01_gff
while IFS=$'\t' read -r AN sname ID; do
        echo $AN
        #download specifying the name of the folder
        datasets download genome accession "$AN" --filename "$ID".zip --include genome,gff3
        #unzip specifying the name of the folder
        unzip "$ID".zip -d "$ID"
        #rename the two file of interest
        mv "$ID"/ncbi_dataset/data/"$AN"/*.fna 00_genome/"$ID".fna
        mv "$ID"/ncbi_dataset/data/"$AN"/*.gff 01_gff/"$ID".gff
        #delete the folder
        rm -r "$ID"/
done < "$AN2name"
```
```bash
bash download_dataset.sh dataset_new.tsv # Esecuzione script 
```
cd 01_gff
conda activate GAAS
cd 00_data/03_dataset
mkdir 02_proteoms
cd 03_dataset/01_gff

```bash
for gff in *; do agat_sp_keep_longest_isoform.pl --gff "$gff" -o ${gff/.gff/_longest.gff}; done # Filtrare isoforme mantenendo le più lunghe
for gff in *_longest.gff; do agat_sp_extract_sequences.pl -g "$gff" -f ../00_genome/${gff/_longest.gff/.fna} -t cds -p --cfs --output ../02_proteoms/${gff/_longest.gff/.faa}; done # Estrarre i proteomi
```
cd 04_GenomeAnnotation
cp /home/PERSONALE/mirko.martini3/Lab_CompGeno/maker_annotations.tar.gz .
tar -z -xf maker_annotations.tar.gz # Estratto zip e ha creato cartella annotations
cd annotations
cp maker2_annotation.proteins.fasta ../../00_data/03_dataset/02_proteoms/Anoste.faa # Copiato proteoma di Mirko di Anoste (del round 2) in 02_proteoms (dove prima abbiamo estratto con agat i proteomi scaricati) e rinominato Anoste.faa
cd 02_proteoms
mv Anoste.faa ..

```bash # Rinominare tutti gli header dei file tranne Anoste che abbiamo creato noi
for geno in *; do sed -E "s/>rna-.[^ ]+ gene=gene-.[^ ]+ name=(.[^ ]+) .+$/>${geno/.faa/}\|\1/" "$geno" > ${geno/.faa/_renamed.faa}; done
```
mv ../Anoste.faa .
awk '/^>/ {printf ">Anoste|protein%d\n", ++count; next} {print}' Anoste.faa > Anoste_renamed.faa # Per fare la stessa cosa con Anoste
ln -s /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/99_scripts/pseudogene_find_eliminate.sh . Dentro:

```bash # Script per identificare ed eliminare gli pseudogeni
#!/bin/bash/

# list each plausible pseudogene present.

mkdir raw_proteomes
mv *.faa raw_proteomes/

#make proteome one line
cd raw_proteomes
for proteome in *.faa; do
        awk '{if(NR==1) {print $0} else {if($0 ~ /^>/) {print "\n"$0} else {printf $0}}}' "$proteome" > ../${proteome/.faa}".faa"
done
cd ..

#Extract all pseudogene names
mkdir 00_pseudogene_name

for proteome in *.faa; do
        species=$(basename -s .faa "$proteome")
        grep -B1 '*' "$proteome" | grep ">" >> 00_pseudogene_name/"$species"_pseudogenes_name.txt
done

#removes sequences identified as pseudogenes

for pseudo_file in 00_pseudogene_name/*_pseudogenes_name.txt; do
        species=$(basename -s _pseudogenes_name.txt "$pseudo_file")
        while IFS=$'\t' read -r header; do
                sed -i "/${header}/{N;d;}" "$species".faa # N option loads the next line found after the pattern and put it into pattern space too; d delete the pattern space
        done < "$pseudo_file"
done

mv 00_pseudogene_name ../00_genome
```

for i in *_renamed.faa; do mv $i ${i/_renamed/}; done # Rinominare tutti i file e sovrascriverli con quelli originali che non ci servono più

```bash
bash pseudogene_find_eliminate.sh # Eseguire script
```
rm -r raw_proteomes/ # Se andato a buon fine (file .faa pieni)
rm pseudogene_find_eliminate.sh

# Ricerca ortogruppi

~/Laboratorio-Genomica-Comparata
mkdir 05_OG.Inference_Phylogenomic
cd 05_OG.Inference_Phylogenomic/
conda activate orthofinder

```bash
orthofinder -f ../00_data/03_dataset/02_proteoms -t 10 -a 10 -o ./00_orthofinder # Ricerca ortologhi confrontando i proteomi scelti presenti nella cartella 02_proteoms
```
# Paralog filtering

mkdir 01_DISCO
cd 00_orthofinder/Results_Dec14/Resolved_Gene_Trees/
# VEDI!!!!
```bash # Paralogs pruning-remove in-paralogs before rooting/scoring tree
while IFS=' ' read -r OG tree; do python3 /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/99_scripts/disco.py -i <(echo "$tree") -o ../../../01_DISCO/${OG/:/}.nwk -d "|" -m 4 --remove_in_paralogs --keep-labels --verbose >> ../../../01_DISCO/disco.log; done < <(sed -E 's/[A-Z][a-z]{5}_//g; s/\)n[0-9]*+/\)/g' Resolved_Gene_Trees.txt)
```
cd 01_DISCO 
find . -size 0 -delete # Cancella file .nwk vuoti perchè DISCO non riesce a mantenere tutti gli ortogruppi
cd 05_OG.Inference_Phylogenomic
ln -s /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/99_scripts/split_disco_output.sh .
cd 01_DISCO 
# VEDI!!!!
```bash # Splittare i sotto-alberi dato che un file ne può contenere di più
bash ../split_disco_output.sh ../00_orthofinder/Results_Dec14/Orthogroup_Sequences/
```
cd ..
mv disco_OG 02_disco_OG

# Allineare e trimming degli ortologhi

05_OG.Inference_Phylogenomic
mkdir 05_tree
cd 05_tree/
mkdir 00_species
cd 00_species/
mkdir 00_orthogroups
cd 00_orthogroups/
ls ../../../00_orthofinder/Results_Dec14/Single_Copy_Orthologue_Sequences/*.fa | shuf -n200 > OG_for_speciestree.txt # Comando per selezionare casualmente 200 ortogruppi single copy e scrive solo i nomi in un file
sed -i 's|../../../00_orthofinder/Results_Dec14/Single_Copy_Orthologue_Sequences/||; s/.fa//' OG_for_speciestree.txt # Comando per cancellare la stringa davanti
mkdir 00_alignments
conda activate sequence

```bash # Single-gene alignments 
for OG in $(cat OG_for_speciestree.txt); do mafft --auto --anysymbol ../../../02_disco_OG/"$OG"_00.faa > 00_alignments/"$OG"_aligned.faa; done
```
mkdir 01_trimmed
conda deactivate #Uscire da tutti gli enviroment (bmge non si trova in nessun enviroment)
cd 00_alignments

```bash # Trimming
for aln in *; do bmge -i "$aln" -t AA -m BLOSUM62 -e 0.5 -g 0.4 -of ../01_trimmed/${aln/_aligned.faa/_trimmed.faa}; done
```

# Albero filogenetico

cd 00_species
conda activate tree

```bash
iqtree -m TESTNEW -b 100 -s 00_orthogroups/01_trimmed --prefix species_tree -nt 10 -msub nuclear
```
cd /Laboratorio-Genomica-Comparata/05_OG.Inference_Phylogenomic/05_tree/00_species/00_orthogroups/01_trimmed
for i in $(ls | shuf -n100); do rm $i; done # Rimuovere casualmente 100 ortogruppi trimmati
iqtree -m TESTNEW -b 100 -s 00_orthogroups/01_trimmed --prefix species_tree -nt 10 -mset LG -redo # Rifare analisi perchè durava troppo, accorciare i tempi prendendo meno ortogruppi e selezionare modello di sostituzione


cut -f1,2,3,4,5,6,7 Orthogroups.GeneCount.tsv | sed -E 's/^/NONE\t/' > ../../../family_count.tsv # Comando per rendere leggibile la tabella Orthogroups.GeneCount.tsv da cafe
cd Laboratorio-Genomica-Comparata
mkdir 07_GeneFamilies_Evolution
mv 05_OG.Inference_Phylogenomic/family_count.tsv 07_GeneFamilies_Evolution/

nano Calibrazione_nodi.txt # Dentro inserire dati della calibrazione dei nodi ottenuti dal sito timetree.org, allegando il file species.txt (lista specie dataset_new.tsv con anche Anoste):
Anogam,Anoste	-43.5
Culqui,Aedaeg	-108.2

/Laboratorio-Genomica-Comparata/05_OG.Inference_Phylogenomic/02_disco_OG
ln -s /home/PERSONALE/mirko.martini3/Lab_CompGeno/00_practice/99_scripts/longest_protein_OG.sh .
bash longest_protein_OG.sh
