import glob, os, sys, re, time, gzip
import GenomixHelper

VERSION=0.323
# Changelog:
# See CHANGELOG.md for all changes

# current_basedir returns the path of this snakemake script
# bin/ and resources/ are in sibling directories; refer to them relative to ROOT
ROOT=os.path.abspath(  os.path.join(workflow.current_basedir, ".."))

# defaults
configfile: os.path.join(ROOT, "configs", "config_v_2_standard_degraded.yaml")
configpath=os.path.join(ROOT, "configs", "config_v_2_standard_degraded.yaml")
i=0


# They python variable `configpath` is equivalent to the snakemake variable `configfile`
# (though this script cannot access `configfile` directly)
if '--configfile' in sys.argv:
    i = sys.argv.index('--configfile')

if i:
    if i < len(sys.argv)-1:
        configpath=sys.argv[i+1]
    else: # I do not think it's possible to enter this Else statement, but just in case.
        print("--configfile argument is misspecified (?)", file=sys.stderr)
        exit(1) # 
    
GX= GenomixHelper.GenomixHelper(workflow.current_basedir, config)

### Let's grab some resources/binaries that we'll need a lot
#
# All GX.get methods return an absolute path
# paths are 

# reference genome
hg38=GX.getResources("Reference")

# bcftools binary:
bcftools=GX.getParam("bcftools", "binary")

sampleName=config["Samplename"]
# non-empty suffix; can either be 'la.md.bqsr'
# (left-align, mark duplicates, base quality score recalibration; aka, bqsr)
# OR
# la.md
# (Not using BQSR doesn't make a lot of sense though)
suffix=config["Suffix"]

treatment=config["Treatment"]

# samtools binary
samtools=GX.getParam("samtools", "binary")

# be default, it assumes you're in the directory of some sample within some experiment
# in which case, the samplename is the name of the directory
if sampleName=="":
    sampleName=os.path.basename( os.getcwd() )


  
bams=glob.glob(f"*/Bams/*{suffix}.bam")
if len(bams)==0:
    print("No bam files detected?!", "Are you sure you're in right directory?", sep="\n", file=sys.stderr)
    exit(1)



def bamGenerator(wildcards):
    """
    Convenience function; lists all of the final merged/markdup bams needed
    """
    # the BAM itself
    bams = expand("{samplename}.{suffix}.{treat}.bam", samplename=sampleName, suffix=suffix, treat=treatment)
    # additional summaries of the BAM file
    bams.extend( \
        expand("Final_Reports/{samplename}.{suffix}.{treat}.demix.detect", samplename=sampleName, suffix=suffix, treat=treatment) )
    bams.extend( \
        expand("Final_Reports/{samplename}.{suffix}.{treat}.samstats.cov", samplename=sampleName, suffix=suffix, treat=treatment) )
    bams.extend( \   
         expand("Final_Reports/{samplename}.{suffix}.{treat}.flagstat", samplename=sampleName, suffix=suffix, treat=treatment) )
    bams.extend( \   
         expand("Final_Reports/{samplename}.{suffix}.merged.md.sylph_summary", samplename=sampleName, suffix=suffix, treat=treatment) )
    return bams


def listBams(wildcards):
    """
    Lists the bams (in directory subtree)
    that are to be used for merging
    TODO: mark/signal BAMs that "fail"
    """
    return bams



print("Processing: ", sampleName, suffix)



print("Path: ", ROOT)


wildcard_constraints:
    suffix=suffix,
    treat=treatment

# equivalent to call_glimpse2 and call_bcftools
rule call_glimpse2_and_bcftools:
    input:
        bamGenerator,
        expand("Uploads/{caller}/{samplename}.{suffix}.{treat}.{caller}.hg19.{outtype}.tsv.gz", samplename=sampleName, suffix=suffix, treat=treatment, caller=['glimpse2', 'bcftools'], outtype=["23andme", "23andme.snps"])

rule call_glimpse2:
    input:
        bamGenerator,
        expand("Uploads/{caller}/{samplename}.{suffix}.{treat}.{caller}.hg19.{outtype}.tsv.gz", samplename=sampleName, suffix=suffix, treat=treatment, caller=['glimpse2'], outtype=["23andme", "23andme.snps"])

rule call_bcftools:
    input:
        bamGenerator,
        expand("Uploads/{caller}/{samplename}.{suffix}.{treat}.{caller}.hg19.{outtype}.tsv.gz", samplename=sampleName, suffix=suffix, treat=treatment, caller=['bcftools'], outtype=["23andme", "23andme.snps"])

# Note; does not create 23andme files...
rule call_deepvariant:
    input:
        bamGenerator,
        expand("VCFs/deepvariant/{samplename}.{suffix}.{treat}.deepvariant.vcf.gz", samplename=sampleName, suffix=suffix, treat=treatment)
        
rule call_all:
    input:
        bamGenerator,
        expand("VCFs/deepvariant/{samplename}.{suffix}.deepvariant.vcf.gz", samplename=sampleName, suffix=suffix),
        expand("Uploads/{caller}/{samplename}.{suffix}.{caller}.hg19.{outtype}.tsv.gz", samplename=sampleName, suffix=suffix, caller=['glimpse2', 'bcftools'], outtype=["23andme", "23andme.snps"])

# This takes in 1+ bams, all of the same sample (but possibly different libraries)
# and creates a merged bam file of them (note; no index)
# optimized for the common-case; this creates symlinks iff there is 1 bam to "merge"        
rule merge_bams:
    input:
        listBams
    output:
        temp("{samplename}.{suffix}.merged.bam")
    params:
        binary=GX.getBinary("gatk"),
    log:
        "Logs/{samplename}.{suffix}.merged.log"        
    run:
        inputs_all= " ".join([" I=" + repr(i) for i in input])
        if len(input)>1:
            shell( # note: sambamba generates .bais by default
            """
            {params.binary} --java-options {config[gatkParams][javaoptions]} MergeSamFiles CREATE_INDEX=false O={output} {inputs_all} &> {log}
            """)
        else: # common case; a trivial "merge" of a single bam
            shell("ln -s {input} {output} &> {log}")



# takes in a merged file (merge_bams) and marks duplicates
# note that this happens w/in a sample, within a library (LB tag in the bam file)
# optimized for the common case (the merged file is a symlink; aka, it comes from a single sample/library/run, 
# in which case the file has already been marked.
rule remark_duplicates:
    input:
        "{samplename}.{suffix}.merged.bam"
    output:
        bam="{samplename}.{suffix}.merged.md.bam",
        bai="{samplename}.{suffix}.merged.md.bam.bai"
    threads: 
        config["sambambaParams"]["threads"]
    params:
        tmpprefix=config["tmpdirprefix"],
        binary=GX.getBinary("sambamba") #config["sambambaParams"]["binary"]
    log:
        "Logs/{samplename}.{suffix}.markdup.log"   
    run: # todo: check bais..
        if os.path.islink( str({input}.pop()) ): # only true if no data were merged; as such, duplicates have already been marked
            shell("ln -sL `readlink {input}` {output.bam} &> {log} && ln -sL `readlink {input}`.bai {output.bai} &>> {log}")
        else:
            shell("{params.binary} markdup  --tmpdir={params.tmpprefix} -l 9 -t {threads} {input} {output.bam} &> {log}")
      
# optional bam filtering.
# by default, envokes samtools view -e (though other flags/options may be used)
# requires a relatively modern samtools to work (works on 1.13 and higher; may work on older versions too?)
rule filter_bam:
    input:
        bam="{samplename}.{suffix}.merged.md.bam"
    output:
        bam="{samplename}.{suffix}.merged.md.sfilt.bam"
    log:
        "Logs/{samplename}.{suffix}.merged.md.sfilt.log"
    threads: 
        config["samtoolsParams"]["samtoolsThreads"]
    params:
        binary=GX.getParam("samtools", "binary"),
        filt=config["samtoolsParams"]["filter"]
    shell:
        """
        {params.binary} view -@ {threads} {params.filt} -b -o {output.bam} {input.bam} &> {log}
        {params.binary} index -@ {threads} {output.bam} &>> {log}
        """
        
# calls genotypes using bcftools.
# only weakly parallelized ; supports per-chromosome level parallelism
rule bcftools_genotype_a:
    input:
        bam="{samplename}.{suffix}.{treat}.bam"
    output:
        "VCFs/bcftools/{samplename}.{suffix}.{treat}.autos.bcftools.vcf.gz"
    log:
        "Logs/{samplename}.{suffix}.{treat}.autos.bcftools.log"
    threads: 
        config["bcftoolsParams"]["callthreads"]
    params:
        ref=hg38,
        binary=bcftools,
        panel=GX.getParam("bcftools", "panel"),
        mpileopt=config["bcftoolsParams"]["mpileup_options"]
    shell:
        """
        if ! outdir=`mktemp -d --tmpdir={config[tmpdirprefix]} XXXXXXbcftools_call`; then
            echo "Failed to make tempdir!"
            exit 1
        fi
        for chrom in {config[chroms]}; do
          echo "{params.binary} mpileup {params.mpileopt} --fasta-ref {params.ref} -r chr$chrom {input.bam} |\
            {params.binary} call -Am -P 0. -C alleles -T {params.panel}$chrom.tsv.gz -Ob1 -o $outdir/chr$chrom.bcf"
        done | parallel -j {threads} 2>> {log}
        
        {params.binary} concat -Oz9 -o {output} --threads {threads} $outdir/chr?.bcf $outdir/chr??.bcf 2>> {log}
        {params.binary} index --threads {threads} {output} 2>> {log}
        rm -rf $outdir
        """
        #"""
        #({params.binary} mpileup {params.mpileopt} --fasta-ref {params.ref} -T {params.panel} {input.bam} |\
        #{params.binary} call -Am -P 0. -C alleles -T {params.panel} -Oz9 --threads {threads} -o {output}) 2> {log} &&\
        #{params.binary} index --threads {threads} {output} 2>> {log}
        #"""


rule combine_genotypes_xa:
    input:
        autos="VCFs/{caller}/{samplename}.{suffix}.{treat}.autos.{caller}.vcf.gz",
        xchrom="VCFs/{caller}/{samplename}.{suffix}.{treat}.chrX.{caller}.vcf.gz"
    output:
        "VCFs/{caller}/{samplename}.{suffix}.{treat}.{caller}.vcf.gz"
    log:
        "Logs/{samplename}.{suffix}.{treat}.{caller}.log"
    threads: 
        config["bcftoolsParams"]["threads"]
    params:
        binary=bcftools
    shell:
        """
        {params.binary} concat -Oz9 -o {output} {input.autos} {input.xchrom} 2> {log}
        {params.binary} index --threads {threads} {output} 2>> {log}
        """

rule glimpse2:
    input: 
        bam="{samplename}.{suffix}.{treat}.bam",
    output:
        "VCFs/glimpse2/{samplename}.{suffix}.{treat}.autos.glimpse2.vcf.gz"
    log:
        phase="Logs/{samplename}.{suffix}.{treat}.autos.glimpsephase.log",
        ligate="Logs/{samplename}.{suffix}.{treat}.autos.glimpseligate.log"
    threads:
        config["glimpse2Params"]["threads"]
    params:
        phasebinary= GX.getParam("glimpse2Params","phase_binary"),
        phaseopt=config["glimpse2Params"]["phase_options"],
        ligatebinary= GX.getParam("glimpse2Params","ligate_binary"),
        panelprefix=GX.getParam("glimpse2Params", "reference_database_prefix"),
        bcftoolsbinary= bcftools        
    shell: 
        """
        if ! outdir=`mktemp -d --tmpdir={config[tmpdirprefix]} XXXXXXglimpse2`; then
            echo "Failed to make tempdir!"
            exit 1
        fi
        
        for reference in {params.panelprefix}.chr*bin; do
            bn=`basename $reference`
            chrom=`echo $bn | cut -f2 -d '_'`
            start=`echo $bn | cut -f3 -d '_'`
            stop=`echo $bn | cut -f4 -d '_'`
            echo "{params.phasebinary} {params.phaseopt} --bam-file {input.bam} --reference $reference --output $outdir/$chrom.$start.$stop.bcf "
        done | parallel -j {threads} &> {log.phase}
        mkdir -p $outdir/ligate
        # note that curly braces are a total pain. hence the 1..22 (explicitly) below
        for chrom in {config[chroms]}; do
            echo "{params.ligatebinary} --input <(ls -1v $outdir/chr$chrom.*bcf) --output $outdir/ligate/chr$chrom.bcf"
        done | parallel -j {threads} &> {log.ligate}
        # and concatenate to make an autosomal vcf
        {params.bcftoolsbinary} concat -Oz9 --threads {threads} -o {output} $outdir/ligate/chr?.bcf $outdir/ligate/chr??.bcf &>> {log.ligate}
        {params.bcftoolsbinary} index --threads {config[bcftoolsParams][threads]} {output} &>> {log.ligate}
        rm -rf $outdir  
        """

rule glimpse2_x:
    input: 
        bam="{samplename}.{suffix}.{treat}.bam",
        xploidy="VCFs/{samplename}.{suffix}.{treat}.xploidy.txt"
    output:
        vcf="VCFs/glimpse2/{samplename}.{suffix}.{treat}.chrX.glimpse2.vcf.gz",
        samplefile="VCFs/glimpse2/{samplename}.{suffix}.{treat}.chrX.samplesfile.tsv"
    log:
        phase="Logs/{samplename}.{suffix}.{treat}.chrX.glimpsephase.log",
        ligate="Logs/{samplename}.{suffix}.{treat}.chrX.glimpseligate.log"
    threads:
        config["glimpse2Params"]["threads"]
    params:
        phasebinary= GX.getParam("glimpse2Params","phase_binary"),
        phaseopt=config["glimpse2Params"]["phase_options"],
        ligatebinary= GX.getParam("glimpse2Params","ligate_binary"),
        panelprefix=GX.getParam("glimpse2Params", "reference_database_prefix_chrX"),
        bcftoolsbinary= bcftools        
    shell: 
        """
        if ! outdir=`mktemp -d --tmpdir={config[tmpdirprefix]} XXXXXXglimpse2chr`; then
            echo "Failed to make tempdir!"
            exit 1
        fi
        
        samplename=`basename {input.bam} .bam`
        ploidy=`cut -f4 {input.xploidy}`
        echo "$samplename $ploidy" | tr ' ' '\t' > {output.samplefile}
        
        for reference in {params.panelprefix}.chrX*bin; do
            bn=`basename $reference`
            chrom=`echo $bn | cut -f2 -d '_'`
            start=`echo $bn | cut -f3 -d '_'`
            stop=`echo $bn | cut -f4 -d '_'`
            echo "{params.phasebinary} {params.phaseopt} --samples-file {output.samplefile} --bam-file {input.bam} --reference $reference --output $outdir/$chrom.$start.$stop.bcf "
        done | parallel -j {threads} &> {log.phase}
        
        # note that GLIMPSE_ligate fails on haploid samples. We use bcftools concat --ligate instead
        {params.bcftoolsbinary} concat --ligate -o {output.vcf} -Oz9 `ls -1v $outdir/chrX*bcf` &> {log.ligate}
        #{params.ligatebinary} --input <(ls -1v $outdir/chrX*bcf) --output {output.vcf}
        {params.bcftoolsbinary} index --threads {config[bcftoolsParams][threads]} {output.vcf} &>> {log.ligate}
        rm -rf $outdir  
        """


rule get_x_ploidy:
    input: 
        "{samplename}.{suffix}.{treat}.bam",
    output:
        "VCFs/{samplename}.{suffix}.{treat}.xploidy.txt"
    log:
        "Logs/{samplename}.{suffix}.{treat}.xploidy.txt"
    params:
        samtoolsbinary=GX.getParam("samtools", "binary"),
        aregion=GX.getParam("sexchromosomeParams", "aregion"),
        xregion=GX.getParam("sexchromosomeParams", "xregion"),
        binary=GX.getParam("sexchromosomeParams", "xestimator"),
        mq=GX.getParam("sexchromosomeParams", "mapq"),
        xtra=GX.getParam("sexchromosomeParams", "xestimator_extra"), # added to let us sidestep assuming equal sequencing efficiency between the X and the A
        flags=GX.getParam("sexchromosomeParams", "samflags") # removes duplicates, read 2 (if it exists), secondary maps and fails QC
    shell: 
        """
        xreg=`cat {params.xregion}`
        areg=`cat {params.aregion}`
        
        {params.binary} `{params.samtoolsbinary} view -q {params.mq} -c -F {params.flags} {input} $areg` `{params.samtoolsbinary} view -q {params.mq} -c -F {params.flags} {input} $xreg` {params.xtra} > {output} 2> {log}
        """    


# calls genotypes using bcftools.
# only weakly parallelized (but it's fast enough, so let's not bother)
rule bcftools_genotype_x:
    input:
        bam="{samplename}.{suffix}.{treat}.bam",
        ploidy="VCFs/{samplename}.{suffix}.{treat}.xploidy.txt"
    log:
        "Logs/{samplename}.{suffix}.{treat}.chrX.bcftools.log"
    output:
        "VCFs/bcftools/{samplename}.{suffix}.{treat}.chrX.bcftools.vcf.gz"
    threads: 
        config["bcftoolsParams"]["threads"]
    params:
        ref=hg38,
        binary=bcftools,
        panel=GX.getParam("bcftools", "xpanel"),
        mpileopt=config["bcftoolsParams"]["mpileup_options"]
    shell: # 
        """
        ploidy=`cut -f4 {input.ploidy}`
        ({params.binary} mpileup {params.mpileopt} --fasta-ref {params.ref} -r chrX {input.bam} |\
        {params.binary} call --ploidy $ploidy -Am -P 0. -C alleles -T {params.panel} -Oz9 --threads {threads} -o {output}) 2> {log} &&\
        {params.binary} index --threads {config[bcftoolsParams][threads]} {output} 2>> {log}
        """

# This rule is NOT implemented; future versions may debug and implement "matchiness" filtering
# (what this does), but for now using Bayes factors appears to do well enough.
rule generate_sharing:
    input:
        "VCFs/glimpse2/{samplename}.{suffix}.{treat}.glimpse2.vcf.gz"    
    output:
        seg="VCFs/glimpse2/{samplename}.{suffix}.{treat}.ibisseg.tsv.gz",
        coef="VCFs/glimpse2/{samplename}.{suffix}.{treat}.ibiscoef.tsv.gz",
    log:
        phase="Logs/{samplename}.{suffix}.{treat}.matchiness.log"
    threads:
        config["matchinessParams"]["ibis_threads"]
    params:       
        ibis_binary= GX.getParam("matchinessParams","ibis_binary"),
        ibis_script= GX.getParam("matchinessParams", "ibis_script"),
        plink_binary= GX.getParam("matchinessParams","plink_binary"), # plink version 1.9 (NOT 2.x)!
        make_filters= GX.getParam("matchinessParams","filterer"),
        panel=GX.getParam("matchinessParams", "panel"),
        gmap=GX.getParam("matchinessParams", "gmap"),
        gsa_vcf=GX.getParam("matchinessParams", "gsavcf"),
        bcftoolsbinary= bcftools  
    shell: 
        """
        set +o pipefail
        if ! outdir=`mktemp -d --tmpdir={config[tmpdirprefix]} XXXXXXibis`; then
            echo "Failed to make tempdir!"
            exit 1
        fi
        # apply a barrage of filters; restrict to the GSA (autosomes)
        {params.bcftoolsbinary} view -V indels,mnps -R {params.gsa_vcf} {input} | {params.make_filters} | {params.bcftoolsbinary} norm -m+ | {params.bcftoolsbinary} view -M 2 -Oz1 -o ${outdir}/mfilt.vcf.gz
               
        # convert to plink file format
        {params.plink_binary} --vcf ${outdir}/mfilt.vcf.gz --set-missing-var-ids '@:#[b38]\$1,\$2' --make-bed --out $outdir/plink
            
        # TODO FIX (remove {} and/or replace AWK with something else)
        awk '{print $1,$1":"$4,$3,$4,$5,$6}' $outdir/plink.bim> $outdir/foo && mv $oudir/foo $outdir/plink.bim      
        {params.plink_binary} --bfile $outdir/plink --extract {params.panel}.bim --make-bed --out $outdir/plink_overlappedGSA

        # we have multiallelic variants. Let's deal with those.
        # generates merging failures. exit code 3 (from multiallelics)
        {params.plink_binary} --bfile $outdir/plink --bmerge {params.panel} --make-bed --out $outdir/merged_plink
        # remove merging failures
        {params.plink_binary} --bfile $outdir/plink_overlappedGSA --exclude $outdir/merged_plink.missnp --make-bed --out $outdir/plink_nomiss_overlappedGSA
        # from both files...
        {params.plink_binary} --bfile {params.panel} --exclude $outdir/merged_plink.missnp --make-bed --out $outdir/1kg
 
        {params.plink_binary} --bfile $outdir/1kg --bmerge $outdir/plink_nomiss_overlappedGSA --make-bed --out $outdir/
        
        # add the cM positions 
        {params.ibis_script} -cm $outdir/merged.bim {params.gmap} > $outdir/foo && mv foo $outdir/merged.bim
        
        {params.ibis_binary} -bfile $outdir/merged -printCoef -t {threads} -o $outdir/ibis
        
        cat $outdir/ibis.coef | gzip -9 > {output.coef}&
        cat $outdir/ibis.seg | gzip -9 > {output.seg}
        wait
        
        rm -rf $outdir
        """
        
# Note these are *variant* calls; consult the gvcf file if you wish
# to recover sites that are homozygous reference. 
rule deepvar:
    input:
        "{samplename}.{suffix}.{treat}.bam"
    output:
        vcf = "VCFs/deepvariant/{samplename}.{suffix}.{treat}.deepvariant.vcf.gz",
        gvcf = "VCFs/deepvariant/{samplename}.{suffix}.{treat}.deepvariant.g.vcf.gz"
    log:
        "Logs/{samplename}.{suffix}.{treat}.deepvariant.log"
    threads: config["deepvarParams"]["dvthreads"]
    params:
        singularityimage=GX.getParam("deepvar", "image"),
        binary=GX.getParam("deepvar", "binary"), # note that this is a path WITHIN the singularity image
        path=os.path.abspath( os.path.join(GX.ROOT, "..")),
        ref=hg38,
        tmppath=config["tmpdirprefix"]
    run:
        shell(
            """
	    if ! outdir=`mktemp -d --tmpdir={params.tmppath} XXXXXXdv`; then
               echo "Failed to make tempdir for deepvariant!"
               exit 1
            fi
	    
            singularity run -B /usr/lib/locale,{params.path},{params.tmppath} {params.singularityimage} \
            {params.binary} --model_type=WGS \
            --ref={params.ref} \
            --reads={input} \
            --output_vcf={output.vcf} \
            --output_gvcf={output.gvcf} \
            --num_shards={threads} --intermediate_results_dir $outdir &> {log}           
            rm -rf $outdir
            """
        )


    """
    Our workflow is in hg38; gedmatch is in hg19...
    this fixes that problem :)
    IE, this runs GATK/Picard's liftovervcf tool
    by default, snps associated strand flips (A in hg38, T in hg19) are retained
    """
rule liftover2hg19:
    input:
        "VCFs/{caller}/{samplename}.{suffix}.{treat}.{caller}.vcf.gz"
    output:
        vcf="VCFs/{caller}/{samplename}.{suffix}.{treat}.{caller}.hg19.vcf.gz",
        fail="VCFs/{caller}/{samplename}.{suffix}.{treat}.{caller}.liftover_fail.vcf.gz"
    params:
        binary=GX.getBinary("gatk"),
        options=config["gatkParams"]["liftoverOptions"],
        hg19=GX.getResources("Hg19"),
        chain=GX.getParam("gatk", "liftoverChain")
    log:
        "Logs/{samplename}.{suffix}.{treat}.{caller}.liftover.log"
    shell:
        "{params.binary} --java-options {config[gatkParams][javaoptions]} LiftoverVcf {params.options} -C {params.chain} -I {input} -O {output.vcf} -R {params.hg19} --REJECT {output.fail} 2> {log}"

def getVcfFilters(wildcards):
    return config["bcf223andmeParams"][wildcards.caller]
        

rule hg19_to_23andme:
    input:
        "VCFs/{caller}/{samplename}.{suffix}.{treat}.{caller}.hg19.vcf.gz"    
    output:
        "Uploads/{caller}/{samplename}.{suffix}.{treat}.{caller}.hg19.23andme.tsv.gz"
    log:
        "Logs/{samplename}.{suffix}.{treat}.{caller}.23andme.log"
    params:
        bcftools=bcftools,
        binary=GX.getBinary("bcf223andme"),
        filt=getVcfFilters
    shell: # in words; remove no-calls (-U), and places where the original and lifted chromosome do not match are excluded (-e ...)
           # merge (normalize) to reinstate multiallelic sites
           # filter the genotypes (depending on the caller; GQ20 equivalent by default)
           # and create a "23andme" file (using bcf223andme.py)
        """
        ({params.bcftools} view -Ou -U -e "INFO/OriginalContig!=CHROM" {input} | {params.bcftools} norm -Ov -m+  | \
        {params.binary} {params.filt} -o | gzip -9 > {output} )  2> {log}
        """

# note, final reproducibility files are written here too.
rule hg19_to_23andme_snps:
    input:
        "VCFs/{caller}/{samplename}.{suffix}.{treat}.{caller}.hg19.vcf.gz"    
    output:
        snps="Uploads/{caller}/{samplename}.{suffix}.{treat}.{caller}.hg19.23andme.snps.tsv.gz",
        args="Final_Reports/args.{samplename}.{suffix}.{treat}.{caller}.txt",
        snpsum="Final_Reports/{samplename}.{suffix}.{treat}.{caller}.hg19.23andme.snpsummary.tsv",
        cfile="Final_Reports/config.{samplename}.{suffix}.{treat}.{caller}.csv"       
    log:
        "Logs/{samplename}.{suffix}.{treat}.{caller}.23andme.snps.log"
    params:
        bcftools=bcftools,
        binary=GX.getBinary("bcf223andme"),
        bcftoolsargs=GX.getParam("bcf223andmeParams", "bcffilt"),
        snpfile=GX.getParam("bcf223andmeParams","snpfile"),
        filt=getVcfFilters,
        annoFile=GX.getParam("bcf223andmeParams","annotationsfile"),
        annos=GX.getParam("bcf223andmeParams","annotations"),
        configFile=configpath,
        versionNumber=VERSION,
        arguments=" ".join(sys.argv)
    shell: # in words; remove no-calls (-U), and places where the original and lifted chromosome do not match are excluded (-e ...)
           # in addition, only emit sites listed in the VCF file (snpfile)
           # merge (normalize) to reinstate multiallelic sites
           # filter the genotypes (depending on the caller; GQ20 equivalent by default)
           # and create a "23andme" file (using bcf223andme.py)
        """
        ({params.bcftools} annotate -Ou -a {params.annoFile} -c {params.annos}  {input} | \
        {params.bcftools} view -Ou -U {params.bcftoolsargs} -T {params.snpfile} -e "INFO/OriginalContig!=CHROM" | {params.bcftools} norm -Ov -m+  | \
        {params.binary} {params.filt} -d {output.snpsum} -o | gzip -9 > {output.snps} )  2> {log}
        echo {params.arguments} > {output.args}
        echo BCL2BAMs Version: {params.versionNumber} >> {output.args}
        cp -L {params.configFile} {output.cfile}
        """

# Taken from bcl2bam; IO is modified.
# Consider using modules in future releases...
rule make_bam_samstats:
    input:
        "{samplename}.{suffix}.{treat}.bam"
    output:
        "Final_Reports/{samplename}.{suffix}.{treat}.samstats"
    log:
        "Logs/{samplename}.{suffix}.{treat}.samstats.log"
    params:
        binary=GX.getBinary("samstats"),
        xtra=GX.getParam("samstats", "xtra"),
        panel=GX.getParam("samstats", "panel")
    shell:
        "{params.binary} {params.xtra} {input} {params.panel} > {output} 2> {log}"

rule make_bam_cov:
    input:
        "Final_Reports/{samplename}.{suffix}.{treat}.samstats"
    output:
        "Final_Reports/{samplename}.{suffix}.{treat}.samstats.cov"
    log:
        "Logs/{samplename}.{suffix}.{treat}.samstatscov.log"
    params:
        binary=GX.getSummarizer("samstats")
    shell:
        "{params.binary} {input}  > {output} 2> {log}"

rule bam_estimate_mix:
    input:
        "{samplename}.{suffix}.{treat}.bam"
    output:
        "Final_Reports/{samplename}.{suffix}.{treat}.demix.detect",
        "Final_Reports/{samplename}.{suffix}.{treat}.demix.mf" # back-compatible output (needed for deconvolution)
    log:
        "Logs/{samplename}.{suffix}.{treat}.demix.log"
    params: # v.15 writes two files; takes in an output prefix.
        prefix="Final_Reports/{samplename}.{suffix}.{treat}.demix",
        xtra=GX.getParam("demixtify", "xtra"),
        binary=GX.getBinary("demixtify"),
        panel=GX.getParam("demixtify", "panel")
    shell:
        "touch {output}; {params.binary} DESCRIBE,DETECT {params.xtra} -b {input} -v {params.panel} -S {params.prefix} 2> {log}"
    
# rule mix_summary:
    # input:
        # "Final_Reports/{samplename}.{suffix}.{treat}.demix"
    # output:
        # "Final_Reports/{samplename}.{suffix}.{treat}.demix.summary"
    # log:
        # "Logs/{samplename}.{suffix}.{treat}.mf.summary.log"
    # params:
        # binary=GX.getSummarizer("demixtify")
    # shell:
        # "{params.binary} {input} > {output} 2> {log}"
        
rule make_bam_flagstats:
    input:
        "{samplename}.{suffix}.{treat}.bam"
    output:
        "Final_Reports/{samplename}.{suffix}.{treat}.flagstat"
    threads: 
        config["samtoolsParams"]["samtoolsThreads"]
    params:
        binary=GX.getParam("samtools", "binary"),
    log:
        "Logs/{samplename}.{suffix}.{treat}.flagstat.log"
    shell:
        "{params.binary} flagstat -@ {threads}  {input} > {output} 2> {log}"
        

# See https://sylph-docs.github.io/pre%E2%80%90built-databases/#database-descriptions
# This is run in a way that is morally equivalent to using just read1 of the FASTQs.
# using the BAM is handy in that the fastqs are already merged AND
# you can remove certain nasties first.
rule metagenomic_profile_sylph:
    input:
        "{samplename}.merged.md.bam",
    output: 
        profile="Final_Reports/{samplename}.merged.md.sylph_profile",
        assessed="Final_Reports/{samplename}.merged.md.sylph_assessed",
        viable="Final_Reports/{samplename}.merged.md.sylph_viable"
    params:
        binary=GX.getParam("sylph", "binary"),
        sylphdb=GX.getParam("sylph", "db"),
        sylphdb2=GX.getParam("sylph", "db2"),
        sylphviablefilter=GX.getArgument("sylph", "filter_viable"),
        sylphusedfilter=GX.getArgument("sylph", "filter_assessed"),
        samtools=samtools
    log:
        "Logs/{samplename}.sylph_profile.log"  
# Okay, this is a beast
# The short of it; sylph scales poorly with the number of reads
# General advice is to map things against the human genome, and don't both showing sylph those things that map well
# This does just that, but it reads/decompresses the bam once. To make things simple, I just give it read1
# It first removes just bad reads (sylphviablefilter)
# and we keep a tally of how many "good" reads we have (viable)
# we then take reads that either don't map, or don't map well
# and we count how many we have (assessed; subset of viable)
# and we pass these same reads to sylph.
# sylph then estimates the percent of various taxa (note -u flag; percents do not sum to 1.0 on purpose)
    shell:
        """
        {params.samtools} view {params.sylphviablefilter} -u {input} \
        | tee >({params.samtools} view -c - > {output.viable}) \
        | tee >({params.samtools} view -c {params.sylphusedfilter} - > {output.assessed}) \
        | {params.samtools} view -u {params.sylphusedfilter} - \
        | {params.samtools} fasta -o /dev/stdout - \
        | {params.binary} profile {params.sylphdb} {params.sylphdb2} -u -r /dev/stdin > {output} 2> {log}
        wait
        """


rule summarize_sylph:
    input:
        profile="Final_Reports/{samplename}.merged.md.sylph_profile",
        assessed="Final_Reports/{samplename}.merged.md.sylph_assessed",
        viable="Final_Reports/{samplename}.merged.md.sylph_viable"
        
    output: "Final_Reports/{samplename}.merged.md.sylph_summary"
    log:
        "Logs/{samplename}.sylph_summary.log"  
# reduces things to three numbers; how many "good reads" (assessed, count, R1)
# how many reads that may be microbial (viable, these are good and don't map or map poorly, R2)
# and what fraction of the viable reads are microbial (F)
# IMO, take F*(R1/R2) as the microbial fraction of the sample
    shell:
        """
        echo -ne "UnnormalizedPercentMicrobial\t" > {output} 2> {log}
        cut -f4 {input.profile} | awk '{{sum += $1}} END {{print sum}}' >> {output} 2> {log}
        echo -ne "AssessedReadCount\t" >> {output} 2> {log}
        cat {input.assessed} >> {output} 2> {log}
        echo -ne "ViableReadCount\t" >> {output} 2> {log}
        cat {input.viable} >> {output} 2> {log}
        """
