# Project 1 Part 2 Writeup

## Architecture

I reused my code from part 1 to iterate through each row in `putative_snps.tsv`
and each read in the BAM file.

For each SNP, I use all the reads that overlap that SNP to calculate the
posterior probabilities $P(AA \mid \text{reads})$, $P(AB \mid \text{reads})$,
and $P(BB \mid \text{reads})$.

The posterior probability $P(AA \mid \text{reads})$ is given by the prior and
Baye's theorem:
$$ P(AA \mid \text{reads}) = \frac{P(\text{reads} \mid AA) P(AA)}{P(\text{reads})} $$
where
$$ P(\text{reads} \mid AA) = \prod_i P(\text{read}_i[\text{pos}] \mid AA) $$

The prior probabilities are given by the Hardy-Weinberg equilibrium frequencies,
calculated from the minor-allele frequencies given in `putative_snps.tsv`:
$$ P(AA) = (1 - \text{maf})^2, \quad P(AB) = 2\text{maf}(1 - \text{maf}), \quad P(BB) = \text{maf}^2$$

The implementation details for the rest are mostly the same as in lecture.

## Issues

Initially, I assumed $P(O_i = A \mid S_i = G, \varepsilon_i = 1) = 1$, as in the
lecture slides. However, this does not account for the fact that there are three
possible error reads. I.e. there is a subtle distinction between the above
probability and $P(O_i \ne S_i \mid \varepsilon_i = 1)$. I fixed this issue by
dividing the probability by 3 if the observed base is not equal to the true
base.
