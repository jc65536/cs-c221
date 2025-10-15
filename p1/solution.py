import pandas as pd
import pysam as ps
from math import log10

# create whatever functions you need

CONTIG_NAME = "chr1:1000000-2000000"

def part1(bam: ps.AlignmentFile, snps: pd.DataFrame) -> pd.DataFrame:
    read_name = []
    position = []
    observation = []
    phred = []

    # build df
    for row in snps.itertuples():
        pos: int = row.pos # type: ignore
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

    return final_df


def lse(*xs: float) -> float:
    x_star = max(xs)
    return x_star + log10(sum(10 ** (x - x_star) for x in xs))


def logp_obs_given_prior(obs: str, prior: str, phred: float) -> float:
    logp_err = phred / -10
    logp_noerr = log10(1 - 10 ** logp_err)

    # Actual is prior[0]
    case1 = log10(0.5) + (logp_noerr if obs == prior[0] else logp_err - log10(3))

    # Actual is prior[1]
    case2 = log10(0.5) + (logp_noerr if obs == prior[1] else logp_err - log10(3))

    return lse(case1, case2)


def part2(bam: ps.AlignmentFile, snps: pd.DataFrame) -> pd.DataFrame:
    chrom = []
    position = []
    AA = []
    AB = []
    BB = []

    for row in snps.itertuples():
        chr: str = row.chr # type: ignore
        pos: int = row.pos # type: ignore
        ref: str = row.ref # type: ignore
        alt: str = row.alt # type: ignore
        maf: float = row.maf # type: ignore
        logp_AA = log10(1 - maf) * 2
        logp_AB = log10(2) + log10(maf) + log10(1 - maf)
        logp_BB = log10(maf) * 2

        logp_obs_given_AA = 0
        logp_obs_given_AB = 0
        logp_obs_given_BB = 0

        for read in bam.fetch(CONTIG_NAME, pos - 1, pos):
            ref_pos = read.get_reference_positions(full_length=True)
            i = ref_pos.index(pos - 1)
            obs = read.query_sequence[i]
            phred = read.query_qualities[i]

            logp_obs_given_AA += logp_obs_given_prior(obs, ref + ref, phred)
            logp_obs_given_AB += logp_obs_given_prior(obs, ref + alt, phred)
            logp_obs_given_BB += logp_obs_given_prior(obs, alt + alt, phred)
    
        logp_obs = lse(logp_obs_given_AA + logp_AA,
                       logp_obs_given_AB + logp_AB,
                       logp_obs_given_BB + logp_BB)
        
        logp_AA_given_obs = logp_obs_given_AA + logp_AA - logp_obs
        logp_AB_given_obs = logp_obs_given_AB + logp_AB - logp_obs
        logp_BB_given_obs = logp_obs_given_BB + logp_BB - logp_obs

        chrom.append(chr)
        position.append(pos)
        AA.append(10 ** logp_AA_given_obs)
        AB.append(10 ** logp_AB_given_obs)
        BB.append(10 ** logp_BB_given_obs)
    
    return pd.DataFrame({
        "chrom": chrom,
        "position": position,
        "AA": AA,
        "AB": AB,
        "BB": BB
    })



if __name__=="__main__":
    bam = ps.AlignmentFile("out_sort.bam", "rb")
    ref = ps.FastaFile("chr1_1e6_2e6.fasta")
    snps = pd.read_csv("putative_snps.tsv", sep="\t")

    final_df = part2(bam, snps)
    
    final_df.to_csv("result.csv", index=False)
