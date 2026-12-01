#!/usr/bin/env bash

set -euo pipefail


# use getopts
METADATA_FILE=""
MIN_READS=5000000
GENE_COUNTS_FILTER="1,3"
MAIN_EFFECTS=""
CONTRASTS=""
ORG_NAME=""
LFC_THRESH=0.0
FDR_THRESH=0.05
HISAT2_OPTS=""
RM_DUPS=keepdups
IDX_BAM=noindexbam
ERCC=noercc
DO_ALN=true
DO_COUNT=true
DO_DIFFEXPR=true
DO_ENRICHMENT=true
MSIG_CATS_STR="C2,C5,H"
XLSX_COUNTS_FILE=""
USER_GENE_LISTS_FILE=""
# XLSX_COUNTS_FILE should be formatted "f:<xlsx-file-path>|g:<gene-metadata-sheet-name>|s:<sample-sheet-name>|c:<counts-sheet-name>" pipe-sep with f:/g:/s:/c: prefix, in any order
PRINT_HELP=""
# for ERCC, assume an 'ercc' column in metadata containing 1 or 2; assume (dilution * spike_ul) / rna_ug proportion is 0.04
while getopts ":m:R:G:E:C:o:f:F:H:M:X:U:reiacdnh" opt; do
    case $opt in
        m)
            METADATA_FILE=$OPTARG
            ;;
        R)
            MIN_READS=$OPTARG
            ;;
        G)
            GENE_COUNTS_FILTER=$OPTARG
            ;;
        E)
            MAIN_EFFECTS=$OPTARG
            ;;
        C)
            CONTRASTS=$OPTARG
            ;;
        o)
            ORG_NAME=$OPTARG
            ;;
        f)
            LFC_THRESH=$OPTARG
            ;;
        F)
            FDR_THRESH=$OPTARG
            ;;
        H)
            HISAT2_OPTS=$OPTARG
            ;;
        r)
            RM_DUPS=rmdup
            ;;
        i)
            IDX_BAM=indexbam
            ;;
        e)
            ERCC=ercc
            ;;
        a)
            DO_ALN=false
            ;;
        c)
            DO_COUNT=false
            ;;
        d)
            DO_DIFFEXPR=false
            ;;
        n)
            DO_ENRICHMENT=false
            ;;
        M)
            MSIG_CATS_STR=$OPTARG
            ;;
        X)
            XLSX_COUNTS_FILE=$OPTARG
            ;;
        U)
            USER_GENE_LISTS_FILE=$OPTARG
            ;;
        h)
            PRINT_HELP="true"
            ;;
        *)
            echo "ERROR: unrecognised option $opt"
            PRINT_HELP="true"
            ;;
    esac
done



# if counts file present, get its characteristics; do this before determining whether to generate help to give user feedback before submitting
XLSX_COUNTS_INVALID="false"
XLSX_REC_SORTED=""
if [[ -n "$XLSX_COUNTS_FILE" ]]; then
    XLSX_REC_SORTED=$(echo $XLSX_COUNTS_FILE | perl -ne 'chomp; @rec = split /\|/,$_; @rec = sort {$a cmp $b} @rec; print join("\|", @rec)') # sorting puts elements in c: f: g: s: order
    XLSX_COUNTS_FILENAME=$(echo $XLSX_REC_SORTED | perl -ne 'chomp; @rec = split /\|/,$_; if ($rec[1] !~ /^f\:/) {print "invalid"} else {$rec[1] =~ s/^f\://; print $rec[1]}')
    [[ -f "$XLSX_COUNTS_FILENAME" ]] && XLSX_COUNTS_FILENAME=$(realpath "$XLSX_COUNTS_FILENAME")
    [[ ! -f "$XLSX_COUNTS_FILENAME" ]] && XLSX_COUNTS_FILENAME="invalid"
    XLSX_COUNTS_SHEET=$(echo $XLSX_REC_SORTED | perl -ne 'chomp; @rec = split /\|/,$_; if ($rec[0] !~ /^c\:/) {print "invalid"} else {$rec[0] =~ s/^c\://; print $rec[0]}')
    XLSX_GENE_SHEET=$(echo $XLSX_REC_SORTED | perl -ne 'chomp; @rec = split /\|/,$_; if ($rec[2] !~ /^g\:/) {print "invalid"} else {$rec[2] =~ s/^g\://; print $rec[2]}')
    XLSX_SAMPLE_SHEET=$(echo $XLSX_REC_SORTED | perl -ne 'chomp; @rec = split /\|/,$_; if ($rec[3] !~ /^s\:/) {print "invalid"} else {$rec[3] =~ s/^s\://; print $rec[3]}')
    [[ $XLSX_COUNTS_FILENAME == "invalid" || $XLSX_COUNTS_SHEET == "invalid" || $XLSX_GENE_SHEET == "invalid" || $XLSX_SAMPLE_SHEET == "invalid" ]] && XLSX_COUNTS_INVALID="true"
fi



if [[ -n $PRINT_HELP ||
      ( -z $METADATA_FILE || ! -f $METADATA_FILE ) &&
      ( -z $XLSX_COUNTS_FILE || $XLSX_COUNTS_INVALID == "true" ) ||
      -z $MAIN_EFFECTS ||
      -z $CONTRASTS ||
      -z $ORG_NAME ]]; then
    # note operator precedence ! > && > ||; AND is interpreted before OR, so tests of METADATA_FILE, XLSX_COUNTS_* are treated as one test.
    echo "usage: rnaseq_ppln.sh -m <METADATA_FILE> -R <MIN_READS> -G <GENE_COUNTS_FILTER> \\"
    echo "      -E <MAIN_EFFECTS> -C <CONTRASTS> -o <ORG_NAME> -f <LFC_THRESH> -F <FDR_THRESH> \\"
    echo "      -H <HISAT2_OPTS> -M <MSIG_CATS_STR> -X <XLSX_COUNTS> -U <USER_GENE_LISTS_FILE> -r -i -e -a -c -d -n -h"
    echo "---"
    echo "-m  path to a comma-sep metadata file; first column is first element"
    echo "    of read filename after stripping file extension from filenames."
    echo "    [obligatory]"
    echo "-R  Numeric minimum number of reads required in a sample."
    echo "    [default: 5,000,000]"
    echo "-G  Gene filtering parameters: a comma-sep pair of numeric values indicating"
    echo "    counts per million (CPM) and number of samples across which this is required."
    echo "    [default: \"1,3\", i.e. 1 CPM in at least 3 samples]"
    echo "-E  Main effects. Comma-separated string of colnames (variables)"
    echo "    from metadata file. First name should be the experimental"
    echo "    variable to be tested, whose contrasts you will specify in"
    echo "    CONTRASTS (-C). To analyse interaction of two variables, combine"
    echo "    variables, combine these into one group variable. Additional varnames"
    echo "    should be technical or batch effects, if there are any."
    echo "    [obligatory]"
    echo "-C  Contrasts. Pipe (|) separated string of contrasts to be addressed."
    echo "    NOTE, surround this string with quotes."
    echo "    Contrasts may be specified in one of three ways."
    echo "    1. a comma-separated string of levels of the experimental variable"
    echo "       to be tested. To ensure individual differential expression"
    echo "       analyses are oriented more-severe vs less-severe, this list"
    echo "       should be ordered from 'least to most'. For example:"
    echo "         EXPT vs CTRL should be CTRL,EXPT"
    echo "         day 0, 3, 5, 7, 9 and 11 should be d0,d3,d5,d7,d9,d11"
    echo "       You can also use a subset of levels, such as d0,d9,d11"
    echo "       All pairs of the specified treatments will be examined,"
    echo "    2. you can supply named contrasts in the form name=level2-level1"
    echo "       For example, from the examples above:"
    echo "         ExptVCtrl=EXPT-CTRL"
    echo "         Day11VsDay0=d11-d0|LateVsEarly=(d11+d9)/2-(d3+d0)/2"
    echo "       Interactions between two factors may be specified by combining"
    echo "       the interacting factors into one group variable. For example,"
    echo "       interaction of mutant vs wildtype genotype with drug vs vehicle"
    echo "       treatment might be specified in a group variable with four"
    echo "       levels: WtVeh, WtDrug, MutVeh, MutDrug. Interaction contrast"
    echo "       can be specified as follows:"
    echo "         MutDrugInt=(MutDrug-MutVeh)-(WtDrug-WtVeh)"
    echo "    3. you can supply un-named contrasts in the form:"
    echo "         level2-level1."
    echo "    [obligatory]"
    echo "-o  Organism name: one of human, mouse, Xlaevis, Xtropicalis, Calbicans, rice."
    echo "    This sets various variables/libraries. Ask for others."
    echo "    [obligatory]"
    echo "-f  Log fold change threshold. Numeric threshold for size of expression"
    echo "    change in expression analysis."
    echo "    [default: 0.0]"
    echo "-F  FDR threshold. Numeric significance threshold for differential "
    echo "    expression analysis and enrichment analysis. If FDR threshold"
    echo "    threshold is 1, DE and enrichment analyses will not be performed."
    echo "    [default: 0.05]"
    echo "-H  extra hisat2 options. For example '--upto 100000' to align only"
    echo "    the first 100k reads from each file"
    echo "    [default: '']"
    echo "-M  Comma-separated specifiers of collections within the Molecular Signatures Database to use in"
    echo "    enrichment analyses (see https://www.gsea-msigdb.org/gsea/msigdb):"
    echo "    [default: \"C2,C5,H\"]"
    echo "-X  Pipe (|) separated string describing a .xlsx file with gene and sample metadata such as that"
    echo "    produced by this pipeline. Relevant effects and contrasts should be specified using options"
    echo "    above. The value is formatted as follows:"
    echo "    \"f:<xlsx-file-path>|g:<gene-metadata-sheet-name>|s:<sample-sheet-name>|c:<counts-sheet-name>\""
    echo "    Specifying this option implies no alignments, no counting, etc."
    echo "    [default: \"\"]"
    echo "-U  optional path to a user-supplied gene-list file for enrichment."
    echo "    [default: empty]"
    echo "-r  remove duplicates from alignments [default: not done]"
    echo "-i  index bams, if desired [default: not done]"
    echo "-e  perform ERCC analysis, assuming a reasonable RNA ratio. [default: not done]"
    echo "-a  skip alignment steps. [default: do alignment]"
    echo "-c  skip counting steps. [default: do counting]"
    echo "-d  skip differential gene expression analysis. [default: do DGE analysis]"
    echo "-n  skip follow-up enrichment analysis. [default: do enrichment analysis]"
    echo "-h  print this help message."
    [[ $XLSX_COUNTS_INVALID == "true" ]] && echo "ERROR: malformed option -X (XLSX_COUNTS): $XLSX_COUNTS_FILE"
    [[ ! $METADATA_FILE ]] && echo "ERROR: obligatory metadata file argument (-m) missing"
    [[ ! -f $METADATA_FILE && ! -f $XLSX_COUNTS_FILE ]] && echo "ERROR: obligatory metadata file $METADATA_FILE not found"
    [[ ! $MAIN_EFFECTS ]] && echo "ERROR: obligatory main effects (-E) not specified"
    [[ ! $CONTRASTS ]] && echo "ERROR: obligatory contrast(s) (-C) not specified"
    [[ ! $ORG_NAME ]] && echo "ERROR: obligatory organism name (-o) not specified"
    exit 0
fi

validate_number() {
    local value=$1 name=$2
    [[ $value =~ ^[0-9]+([.][0-9]+)?$ ]] || {
        echo "ERROR: $name must be a non-negative number; received '$value'." >&2
        exit 65
    }
}
validate_number "$MIN_READS" "MIN_READS"
validate_number "$LFC_THRESH" "LFC_THRESH"
validate_number "$FDR_THRESH" "FDR_THRESH"

# dir containing this pipeline, an 'images' dir, and the 'enrichment_children' dir
PPLN_SCRIPT_DIR=$(realpath "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")")
PPLN_PARENT_DIR=$(realpath "$PPLN_SCRIPT_DIR/../..")
IMAGE_PATH=$PPLN_PARENT_DIR/images/louievdl_rstudio_450l.sif # apptainer/singularity image this pipeline is to use
R_LIBPATHS=$PPLN_PARENT_DIR/R4.5s # path to R libraries not found in the image - these should be in a dir in PPLN_PARENT_DIR

# paths to directory from which the pipeline was run and location of the config file
PROJ_SCRIPT_DIR=$(pwd -P) # full path, resolving symbolic links, of dir from which this script is invoked

ALN_PIDS=""
ALN_PID=""
ALN_COUNT=0
ERCCALN_PIDS=""
ERCCALN_PID=""
RESULT_DIR0="../results"
mkdir -p -- "$RESULT_DIR0"
RESULT_DIR=$(realpath "$RESULT_DIR0")
echo "trying to create $RESULT_DIR0, of which realpath is $RESULT_DIR"
if [ ! -w $(dirname $RESULT_DIR) ]; then # parent of RESULT_DIR not writeable
    echo "ERROR: parent dir "$(dirname $RESULT_DIR)" not writable. Cannot create results directory. Exiting..."
    exit 0
else
    mkdir -p $RESULT_DIR
fi
COUNT_DIR=$RESULT_DIR/hisat2 #$1 # all results from fq_dirs have been put into this one
OUT_NAME=$(echo $MAIN_EFFECTS | perl -ne 'chomp; s/\,//g; print')
OUT_PDF=$RESULT_DIR/out_$OUT_NAME.pdf
OUT_HTML=$RESULT_DIR/run_edgeR.html
ENR_PDF=$RESULT_DIR/enrichment/enr_$OUT_NAME.pdf

# extract dirs, paired/single, and file extensions from metadata
# if we get here with METADATA_FILE null, it is because we are processing a counts spreadsheet.
if [[ -n $METADATA_FILE ]]; then
    # DO SOMETHING HERE FOR UNPRINTABLE CHARACTERS ON FIRST LINE OF CSV FILE? e.g. cat metadata4.csv | perl -ne 's/\r//; s/^\W+//; print' > metadata4_nocr.csv
    METADATA_FILE_CLEAN=$(echo $METADATA_FILE | perl -ne 'chomp; s/\.csv$/_clean.csv/; s/\.txt$/-clean.txt/; print')
    cat $METADATA_FILE | perl -ne 's/\r//; s/^\W+//; print' > $METADATA_FILE_CLEAN 
    ENDS=$(cat $METADATA_FILE_CLEAN | grep -v ^sample | grep -v "^#" | cut -d, -f 3 | head -n 1 | perl -ne 'if (length($_)<3) {print "single"} else {print "paired"};'); echo $ENDS
    FASTQ_DIRS=$(cat $METADATA_FILE_CLEAN | grep -v ^sample | grep -v "^#" | cut -d, -f 2-3 | perl -ne 'chomp; s/\,$//; @rec=split /\,/; for ($i=0; $i<=$#rec; $i++) {$rec[$i]=~s/(^.+)\/([^\/]+$)/$1/; print "$rec[$i]\n"}' | sort | uniq | perl -ne 'BEGIN {$rslt = ""}; chomp; $rslt.="$_,"; END {$rslt=~s/\,$//; print "$rslt"}'); echo $FASTQ_DIRS
    F1EXT=$(cat $METADATA_FILE_CLEAN | grep -v ^sample | grep -v "^#" | cut -d, -f 1,2 | head -n 1 | perl -F"," -ane '$F[1]=~s/(^.+)\/$F[0]//; print "$F[1]";'); echo $F1EXT
    F2EXT=$(cat $METADATA_FILE_CLEAN | grep -v ^sample | grep -v "^#" | cut -d, -f 1,3 | head -n 1 | perl -F"," -ane 'if (length($F[1])<3) {print ""} else {$F[1]=~s/(^.+)\/$F[0]//; print "$F[1]"};'); echo $F2EXT
else
    METADATA_FILE_CLEAN=""
    ENDS=""
    FASTQ_DIRS=""
    F1EXT=""
    F2EXT=""
    DO_ALN=false
    DO_COUNT=false
    DO_DIFFEXPR=true
    COUNT_DIR=""
    # are these last ones necessary?
    RM_DUPS=keepdups
    IDX_BAM=noindexbam
    ERCC=noercc
fi

CONFIG_OUT_FILE=$RESULT_DIR/config_variables_$(date +"%Y%m%d_%H%M%S").txt
echo -e "PROJ_SCRIPT_DIR=$PROJ_SCRIPT_DIR\nPPLN_SCRIPT_DIR=$PPLN_SCRIPT_DIR\nIMAGE_PATH=$IMAGE_PATH\nR_LIBPATHS=$R_LIBPATHS" >> $CONFIG_OUT_FILE
echo -e "RESULT_DIR=$RESULT_DIR\nMETADATA_FILE=$METADATA_FILE\nMIN_READS=$MIN_READS\nGENE_COUNTS_FILTER=$GENE_COUNTS_FILTER\nMAIN_EFFECTS=$MAIN_EFFECTS" >> $CONFIG_OUT_FILE
echo -e "CONTRASTS=$CONTRASTS\nORG_NAME=$ORG_NAME\nLFC_THRESH=$LFC_THRESH\nFDR_THRESH=$FDR_THRESH\nHISAT2_OPTS=$HISAT2_OPTS" >> $CONFIG_OUT_FILE
echo -e "RM_DUPS=$RM_DUPS\nIDX_BAM=$IDX_BAM\nERCC=$ERCC\nFASTQ_DIRS=$FASTQ_DIRS\nENDS=$ENDS\nF1EXT=$F1EXT\nF2EXT=$F2EXT" >> $CONFIG_OUT_FILE
printf "XLSX_COUNTS_FILE=%s\nUSER_GENE_LISTS_FILE=%s\n" "$XLSX_COUNTS_FILE" "$USER_GENE_LISTS_FILE" >> "$CONFIG_OUT_FILE"
tail -n 22 $CONFIG_OUT_FILE



### STEP X - FROM ORG_NAME SPECIFY GENOME TO ALIGN TO AND ALL ANNOTATION FILES FOR READ COUNTING, ENRICHMENT, ETC. 

case "$ORG_NAME" in
    human)
        GENOME_INDEX=$PPLN_SCRIPT_DIR/genomes/GRCh38_ensembl/genome # main chromosomes only
        GFF_FILE=$PPLN_SCRIPT_DIR/genomes/GRCh38_ensembl/genome.gff
        GFF_FEAT=exon
        GFF_META=gene_name # added using script in GRCh38_ensembl dir, ensures gene symbols put out by featureCounts
        ORG_DB=org.Hs.eg.db
        ORG_DB_KEYTYPE=SYMBOL # featureCounts puts out symbols as Geneid
        ORG_DB_NCBIKEY=ENTREZID # colname for NCBI gene ids in org_db is ENTREZID
        MSIG_ORG_STR=human
        KEGG_ORG_STR=hsa
        ;;
    mouse)
        GENOME_INDEX=$PPLN_SCRIPT_DIR/genomes/GRCm38/grcm38_snp_tran/genome_snp_tran
        GFF_FILE=$PPLN_SCRIPT_DIR/genomes/GRCm38/genome.gtf.gz
        GFF_FEAT=exon
        GFF_META=gene_name
        ORG_DB=org.Mm.eg.db
        ORG_DB_KEYTYPE=SYMBOL
        ORG_DB_NCBIKEY=ENTREZID
        MSIG_ORG_STR=mouse
        KEGG_ORG_STR=mmu
        ;;
    Xlaevis)
        GENOME_INDEX=$PPLN_SCRIPT_DIR/genomes/Xenopus_laevis_v10.1/genome
        GFF_FILE=$PPLN_SCRIPT_DIR/genomes/Xenopus_laevis_v10.1/genome_genecheck.gff # problem: some (very few) exons don't have a gene tag.
        GFF_FEAT=exon
        GFF_META=gene
        ORG_DB=org.Xl.eg.db
        ORG_DB_KEYTYPE=SYMBOL
        ORG_DB_NCBIKEY=ENTREZID
        MSIG_ORG_STR=x #"Xenopus tropicalis" # to do MSigDb analysis, manual conversion of IDs is required, followed by running enrichments on MSigDb
        KEGG_ORG_STR=xla
        ;;
    Xtropicalis)
        GENOME_INDEX=$PPLN_SCRIPT_DIR/genomes/Xenopus_tropicalis_v10/genome
        GFF_FILE=$PPLN_SCRIPT_DIR/genomes/Xenopus_tropicalis_v10/genome_genecheck.gff # problem: some (very few) exons don't have a gene tag. These records removed in this gff
        GFF_FEAT=exon
        GFF_META=gene
        ORG_DB=org.Xtropicalis.eg.db
        ORG_DB_KEYTYPE=SYMBOL
        ORG_DB_NCBIKEY=GID # correct in a homebrew ORG_DB
        MSIG_ORG_STR="Xenopus tropicalis" # will need extra quotes when this is passed to run_enrichment
        KEGG_ORG_STR=xtr # see 
        ;;
    Calbicans)
        GENOME_INDEX=$PPLN_SCRIPT_DIR/genomes/Calbicans_SC5314_ASM18296v3/genome
        GFF_FILE=$PPLN_SCRIPT_DIR/genomes/Calbicans_SC5314_ASM18296v3/genome_gid_only.gff # processed to retain only NCBI IDs in Dbxref attribute; see Calbicans_SC5314_ASM18296v3/00_command
        GFF_FEAT=exon
        GFF_META=Dbxref
        ORG_DB=org.Calbicans.eg.db
        ORG_DB_KEYTYPE=GID # featureCounts Geneid is NCBI ID
        ORG_DB_NCBIKEY=GID
        MSIG_ORG_STR=x # not available for yeast
        KEGG_ORG_STR=cal
        ;;
    rice)
        GENOME_INDEX=$PPLN_SCRIPT_DIR/genomes/IRGSP-1.0/genome
        GFF_FILE=$PPLN_SCRIPT_DIR/genomes/IRGSP-1.0/genome_genecheck.gff  # problem: some (very few) exons don't have a gene tag, and these caused featureCount to fail, and so we filtered these out.
        GFF_FEAT=exon
        GFF_META=gene
        ORG_DB=org.Osativa.eg.db
        ORG_DB_KEYTYPE=SYMBOL
        ORG_DB_NCBIKEY=GID
        MSIG_ORG_STR=x # not available for rice
        KEGG_ORG_STR=osa
        ;;
    *)
        echo "currently, organisms are limited to human, mouse, Xlaevis, Calbicans, and rice"
        exit 0
esac
echo -e "ORG_DB=$ORG_DB\nORG_DB_KEYTYPE=$ORG_DB_KEYTYPE\nORG_DB_NCBIKEY=$ORG_DB_NCBIKEY" >> $CONFIG_OUT_FILE
echo -e "MSIG_ORG_STR=$MSIG_ORG_STR\nMSIG_CATS_STR=$MSIG_CATS_STR\nKEGG_ORG_STR=$KEGG_ORG_STR" >> $CONFIG_OUT_FILE
echo -e "OUT_PDF=$OUT_PDF\nOUT_HTML=$OUT_HTML\nENR_PDF=$ENR_PDF" >> $CONFIG_OUT_FILE
mkdir -p run_outputs
tail -n 9 $CONFIG_OUT_FILE



### STEP 1: ALIGN READS

for fq_dir in $(echo $FASTQ_DIRS | perl -ne 'chomp; s/\,/ /g; print'); do
    echo -e $fq_dir

    fq_r1s=($fq_dir/*$F1EXT)
    fq_r2s=()
    if [[ $ENDS == "paired" ]]; then
        fq_r2s=($fq_dir/*$F2EXT)
    fi
    echo -e "${#fq_r1s[@]} read1s and ${#fq_r2s[@]} read2s"

    if [ "$DO_ALN" = true ]; then
        ALN_PID=$(sbatch --parsable \
            --error=run_outputs/geno1aln_err%A_%a \
            --output=run_outputs/geno1aln_out%A_%a \
            --partition=uoa-compute-priority \
            --array=1-${#fq_r1s[@]}%20 \
            --ntasks=1 --cpus-per-task=4 --mem-per-cpu=13G --time=20:00:00 \
            $PPLN_SCRIPT_DIR/align_hisat2.sh $fq_dir $ENDS $GENOME_INDEX $F1EXT $RESULT_DIR/hisat2 "$HISAT2_OPTS" $RM_DUPS $IDX_BAM)
    fi
    # 'keepdups' is default vs 'rmdup', noindexbam is default vs indexbam

    # align to ERCC, if requested
    if [ $ERCC == "ercc" ]; then
        ERCCALN_PID=$(sbatch --parsable \
            --error=run_outputs/ercc1aln_err%A_%a \
            --output=run_outputs/ercc1aln_out%A_%a \
            --partition=uoa-compute \
            --array=1-${#fq_r1s[@]}%20 \
            --ntasks=1 --cpus-per-task=4 --mem-per-cpu=8G --time=00:20:00 \
            $PPLN_SCRIPT_DIR/align_hisat2.sh $fq_dir $ENDS $PPLN_SCRIPT_DIR/genomes/ERCC/ERCC $F1EXT $RESULT_DIR/ercc "" keepdups noindexbam)
    fi

    ALN_COUNT=$(( $ALN_COUNT + ${#fq_r1s[@]} ))

    # collect alignment PID values and check we're done before starting featurecounts
    ALN_PIDS="$ALN_PIDS:$ALN_PID"
    echo "ALN_PIDS=$ALN_PIDS" >> $CONFIG_OUT_FILE
    tail -n 1 $CONFIG_OUT_FILE

    ERCCALN_PIDS="$ERCCALN_PIDS:$ERCCALN_PID"
    echo "alignments (pid $ALN_PID) submitted for $fq_dir. ALN_PIDS=$ALN_PIDS"
    if [ $ERCC == "ercc" ]; then
        echo "ERCC alignments (pid $ERCCALN_PID) submitted for $fq_dir. ERCCALN_PIDS=$ERCCALN_PIDS"
        echo "ERCCALN_PIDS=$ERCCALN_PIDS" >> $CONFIG_OUT_FILE
        tail -n 1 $CONFIG_OUT_FILE
    fi
done

# if doing alignments, ensure alignment was successful, otherwise ignore aln pid
SBATCH_ALN_DEP=""
if [ "$DO_ALN" = true ]; then
    SBATCH_ALN_DEP="--dependency=afterok$ALN_PIDS"
    echo "SBATCH_ALN_DEP=$SBATCH_ALN_DEP" >> $CONFIG_OUT_FILE
    tail -n 1 $CONFIG_OUT_FILE
fi



### STEP 2: FEATURECOUNTS

FC_PID=-1
SBATCH_COUNT_DEP=""
if [ "$DO_COUNT" = true ]; then
    FC_PID=$(sbatch $SBATCH_ALN_DEP --parsable \
        --error=run_outputs/geno2fC_err%A_%a \
        --output=run_outputs/geno2fC_out%A_%a \
        --partition=uoa-compute-priority \
        --array=1-$ALN_COUNT \
        --ntasks=1 --cpus-per-task=2 --mem-per-cpu=2G --time=00:20:00 \
        $PPLN_SCRIPT_DIR/featureCounts.sh $RESULT_DIR/hisat2 $RESULT_DIR/hisat2 $GFF_FILE genome $GFF_FEAT $GFF_META $ENDS)
    echo "featureCounts (pid $FC_PID) submitted for $ALN_COUNT bam files."

    # if doing counting, ensure it was successful, otherwise ignore counting pid
    SBATCH_COUNT_DEP="--dependency=afterok:$FC_PID"

    echo -e "FC_PID=$FC_PID\nSBATCH_COUNT_DEP=$SBATCH_COUNT_DEP" >> $CONFIG_OUT_FILE
fi

if [ $ERCC == "ercc" ]; then
    ERCCFC_PID=$(sbatch --dependency=afterok$ERCCALN_PIDS --parsable \
        --error=run_outputs/ercc2fC_err%A_%a \
        --output=run_outputs/ercc2fC_out%A_%a \
        --partition=uoa-compute-priority \
        --array=1-$ALN_COUNT \
        --ntasks=1 --cpus-per-task=1 --mem-per-cpu=2G --time=00:20:00 \
        $PPLN_SCRIPT_DIR/featureCounts.sh $RESULT_DIR/ercc $RESULT_DIR/ercc \
        $PPLN_SCRIPT_DIR/genomes/ERCC/ERCC92.gtf ERCC exon gene_id $ENDS)
    ERCC_PID=$(sbatch --dependency=afterok:$ERCCFC_PID --parsable \
        --error=run_outputs/ercc3dash_err%j \
        --output=run_outputs/ercc3dash_out_%j \
        --partition=uoa-compute \
        --time=00:10:00 --mem-per-cpu=8G \
        $PPLN_SCRIPT_DIR/run_ercc.sh $RESULT_DIR/ercc $METADATA_FILE_CLEAN 0.001 4 0.1 0.05 \
        $RESULT_DIR/ercc/plots.pdf $PPLN_SCRIPT_DIR $PROJ_SCRIPT_DIR)
    # note we set ercc params for a normal-ish ercc:rna ratio.
    # this may differ from true ratio, but all samples differ from this specified ratio by the same factor.
    echo "ERCC featureCounts (pid $ERCCFC_PID) and downstream analysis (pid $ERCC_PID) submitted for $ALN_COUNT bam files."

    echo -e "ERCCFC_PID=$ERCCFC_PID\nERCC_PID=$ERCC_PID" >> $CONFIG_OUT_FILE
fi



### STEP 3: MDS & DE

DE_PID=-1
SBATCH_DE_DEP=""
if [ "$DO_DIFFEXPR" = true ]; then
    if [[ -f "$OUT_HTML" ]]; then
        echo "ERROR: $OUT_HTML exists! Exiting..."
        exit 1
    fi
    # was uoa-compute-priority
    DE_PID=$(sbatch $SBATCH_COUNT_DEP --parsable \
        --error=run_outputs/geno3edger_err_%j \
        --output=run_outputs/geno3edger_out_%j \
        --partition=uoa-compute-priority \
        --time=24:00:00 --mem-per-cpu=80G \
        "$PPLN_SCRIPT_DIR/run_edgeR.sh" "$COUNT_DIR" "$METADATA_FILE_CLEAN" "$XLSX_COUNTS_FILE" "$MIN_READS" "$GENE_COUNTS_FILTER" \
        "$MAIN_EFFECTS" "$CONTRASTS" "$ORG_DB" "$ORG_DB_KEYTYPE" "$DO_ENRICHMENT" "$ORG_DB_NCBIKEY" \
        "$KEGG_ORG_STR" "$MSIG_ORG_STR" "$MSIG_CATS_STR" "$LFC_THRESH" "$FDR_THRESH" "$OUT_PDF" \
        "$PPLN_SCRIPT_DIR" "$PROJ_SCRIPT_DIR" "$R_LIBPATHS" "$IMAGE_PATH" "$USER_GENE_LISTS_FILE")
    echo "differential expression (pid $DE_PID) submitted."
    # edgeR by itself was 10min, 8G

    # if doing DE, ensure it was successful, otherwise ignore DE pid
    SBATCH_DE_DEP="--dependency=afterok:$DE_PID"

    echo -e "DE_PID=$DE_PID\nSBATCH_DE_DEP=$SBATCH_DE_DEP" >> $CONFIG_OUT_FILE
fi


### STEP 4: ENRICHMENT NOW ADDED TO EDGER ANALYSIS

## FDR == 1 indicates we want to run MDS, but not DE or enrichment analysis
#if [ 1 -eq $(echo "$FDR_THRESH >= 1" | bc) ]; then
#    echo "FDR_THRESH == $FDR_THRESH, doing MDS only"
#    exit 0
#fi
#
#ENR_PID=-1
#if [ "$DO_ENRICHMENT" = true ]; then
#    # if enrichment results exist, back up
#    # double-bracketed syntax, see https://unix.stackexchange.com/questions/47584/in-a-bash-script-using-the-conditional-or-in-an-if-statement
#    if [[ -d $RESULT_DIR/enrichment && $(ls -1 $RESULT_DIR/enrichment | wc -l) -gt 0 ]]; then
#        echo "ERROR: enrichment exists! Exiting..."
#        exit 1
#    fi
#    ENR_PID=$(sbatch $SBATCH_DE_DEP --parsable \
#        --error=run_outputs/geno4enr_err_%j \
#        --output=run_outputs/geno4enr_out_%j \
#        --partition=uoa-compute-priority \
#        --time=24:00:00 --mem-per-cpu=80G \
#        $PPLN_SCRIPT_DIR/run_enrichments.sh $TT_XLSX symbol sign_lr pval padj \
#        "$MSIG_ORG_STR" $KEGG_ORG_STR $ORG_DB $ORG_DB_NCBIKEY 3 $FDR_THRESH 50 \
#        $ENR_PDF $PPLN_SCRIPT_DIR $PROJ_SCRIPT_DIR)
#    # note, retain categories with min 3 genes overlap, plot max 50 GSEA hill plots
#    echo "enrichment analysis (pid $ENR_PID) submitted."
#fi


