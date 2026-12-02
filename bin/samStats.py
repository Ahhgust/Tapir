#!/usr/bin/env python3

import pysam
import sys
import os
import argparse
import gzip

MAX_DEPTH=512
MAX_READLEN=351
MAX_TLEN=1023




def countAlignedBases(cigar):
    '''
    This takes in a cigar string and counts the number of aligned bases
    Taken as the number of Ms and Is
    '''

    nchar = len(cigar)
    num=0
    mtag=0

    for i in range(nchar):
        if cigar[i] >= '0' and cigar[i] <= '9':
            num *= 10
            num += int(cigar[i])
        elif cigar[i] == 'M' or cigar[i]=='I':
            mtag += num
            num=0
        else:
            num=0

    return mtag



def main(args):

    parser = argparse.ArgumentParser(description="Let's summarize bams!")
    parser.add_argument('-v', '--verbose', dest='V', help="Verbose option; prints raw stats, not marginals", action='store_true')
    parser.add_argument('-r', '--reference', dest='R', help="The reference sequence (fasta). Necessary for CRAM files", default="")
    parser.add_argument('-V', '--very_verbose', dest='VV', help="Very Verbose option; prints raw stats, not marginals; includes duplicates", action='store_true')
    parser.add_argument('-m', '--mapping_quality', dest='M', help="Only retains reads with a minimum mapping quality of Q in the final output", type=int, default=20)
    parser.add_argument('-s', '--softclipping_maximum', dest='S', help="Removes reads with more than sclen/qlen soft clipping", type=float, default=0.20)
    parser.add_argument('-l', '--minimum_length', dest='L', help="Removes reads shorter than X (removes qlen<X)", type=int, default=40)


    results = parser.parse_known_args(args[1:])[0]
    argv = parser.parse_known_args(args)[1]


    if results.VV:
        results.V=True
    
    if len(argv) < 2:
        print("I need a bam file and an optional bed file, yo!")
        return 1
    
    bam = argv[1]

    if len(argv) > 2:
        bed = argv[2]
        if bed.upper() == "GSA":
            bed = os.path.join( os.path.dirname(os.path.realpath(__file__)), "hg38.gsa_autos_filtered.bed") # shortcut for the GSA
    else:
        bed = os.path.join( os.path.dirname(os.path.realpath(__file__)), "hg38.10ksamp.bed") # default bed file-- keep this in my src/
    

    regions = list()
    # 11/13/2026
    # supports reading BED or VCF or VCF.gz
    
    if bed.endswith(".gz"):
        fh=gzip.open(bed, "rt")
    else:
        fh=open(bed, "r")
    
    first=True
    vcf=False
    for line in fh:
        if first:
            if line.startswith("##fileformat=VCF"):
                vcf=True
                
                # scroll past the rest of the header...
                while True:
                    line=fh.readline()
                    if line.startswith("#CHROM"):
                        break
                
            first=False
            if vcf:
                continue
            
        sp = line.rstrip().split("\t")
        if len(sp) < 3:
            if len(sp):
                print("Unexpected line: ", line, file=sys.stderr)
            continue
            
        # assumes all records and 1-base (snps only, yo) 
        if vcf:
            regions.append( (sp[0], int(sp[1])-1, int(sp[1])) )
        else:
            regions.append( (sp[0], int(sp[1]), int(sp[2])))
        
    fh.close()
    
    if bam.endswith(".cram"):
        if results.R == "":
            print("CRAM detected; I need a reference filename to work!", file=sys.stderr)
            exit(1)
            
        bammy = pysam.AlignmentFile(bam, "rc", reference_filename=results.R)
    else:
        bammy = pysam.AlignmentFile(bam, "rb")

    pileDepths = [0] * (MAX_DEPTH+1)
    pileDepthsWithDups = [0] * (MAX_DEPTH+1)
    readLens = [0] * (MAX_READLEN+1)
    templateLengths = [0] * (MAX_TLEN+1)
    
    # in the sample, the maxima
    maxReadLen=0
    maxDepth=0
    maxDepthWithDups=0
    maxTLen=0
    if results.V:
        print("Chrom\tStop\tRefStart\tReadLen\tTlen\tIsDuplicate")
    for locus in regions:
        it = bammy.fetch( locus[0], locus[1], locus[2])
        
        nreads=0
        nreadsWithDups=0
        readnames = set()
        for c in it:


            if c.mapping_quality<results.M:
                continue
            
            if c.cigarstring is None:
                continue
            
            if c.query_name in readnames:
                continue
                
            # 11/13/2026
            # sclen (samtools view speak; soft clip length)
            sclen= sum(length for op, length in (c.cigartuples or []) if op == 4)
            # qlen (samtools view speak)
            qlen=max(c.query_length, 1) 
            #print(sclen, qlen, c)
            
            if qlen < results.L or sclen/qlen >= results.S:
                continue
            
            readnames.add(c.query_name) #ignore overlapping reads

            if (c.is_paired and not c.is_proper_pair) or c.is_qcfail or c.query_name is None: # bugfix AW 1/14/2026. now works w/ single-end reads
                continue
            
            nreadsWithDups +=1
            

            if not c.is_duplicate:
                nreads += 1
               
                nbases = countAlignedBases(c.cigarstring)
                
                if nbases > MAX_READLEN:
                    maxReadLen= nbases = MAX_READLEN
                elif nbases > maxReadLen:
                    maxReadLen=nbases

                readLens[nbases]+=1

                tlen = abs( c.template_length )
                # 11/11/2026; additional bugfix. assume single-end reads are merged.
                if (tlen==0):
                    tlen=nbases
                    
                if tlen > MAX_TLEN:
                    maxTLen= tlen = MAX_TLEN
                elif tlen > maxTLen:
                    maxTLen=tlen

                templateLengths[tlen]+=1

                
            if results.V:
                if c.is_duplicate:
                    if not results.VV:
                        continue
                    
                    tlen = abs( c.template_length )
                    nbases = countAlignedBases(c.cigarstring)
                
                print(locus[0], locus[2], c.reference_start, nbases, tlen, c.is_duplicate, sep="\t")

        
        if nreads > MAX_DEPTH:
            nreads = maxDepth = MAX_DEPTH
        elif nreads > maxDepth:
            maxDepth=nreads

        pileDepths[ nreads ] += 1
        
        if nreadsWithDups > MAX_DEPTH:
            nreadsWithDups = maxDepthWithDups = MAX_DEPTH
        elif nreadsWithDups > maxDepthWithDups:
            maxDepthWithDups=nreadsWithDups

        pileDepthsWithDups[ nreadsWithDups ] += 1


    if results.V:
        return 1
    
    print("Index\tCount\tLabel")
    print("0", len(regions), "Nsites", sep="\t")
    
    for i in range(maxReadLen+1):
        print(i , readLens[i], "ReadLength", sep="\t")

    for i in range(maxDepth+1):
        print(i , pileDepths[i], "Depth", sep="\t")

    for i in range(maxDepthWithDups+1):
        print(i , pileDepthsWithDups[i], "DepthWithDups", sep="\t")

    for i in range(maxTLen+1):
        print(i , templateLengths[i], "TemplateLengths", sep="\t")

    return 1
    
if __name__ == "__main__":
    main(sys.argv)

    
    
    
    


