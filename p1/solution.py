import pandas as pd
import pysam as ps

# create whatever functions you need

CONTIG_NAME = "chr1:1000000-2000000"

if __name__=="__main__":
    bam = ps.AlignmentFile("out_sort.bam", "rb")
    ref = ps.FastaFile("chr1_1e6_2e6.fasta")
    snps = pd.read_csv("putative_snps.tsv", sep="\t")

    read_name = []
    position = []
    observation = []
    phred = []

    # build df
    for row in snps.itertuples():
        chr, pos, ref, alt, maf = row.chr, row.pos, row.ref, row.alt, row.maf
        for read in bam.fetch(CONTIG_NAME, pos - 1, pos):
            read_name.append(read.query_name)
            position.append(pos)
            ref_pos = read.get_reference_positions(full_length=True)
            i = ref_pos.index(pos - 1)
            observation.append(read.query_sequence[i])
            phred.append(read.query_qualities[i])
    
    final_df = pd.DataFrame({
        "read_name": read_name,
        "position": position,
        "observation": observation,
        "phred": phred,
    })
    
    final_df.to_csv("result.csv", index=False)
