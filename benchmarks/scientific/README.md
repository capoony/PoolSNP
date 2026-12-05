# Scientific comparison: original v1.05 vs PoolSNP 1.1 (section 15)

## Dataset
One simulated dataset, generated with `benchmarks/make_mpileup.py`:
20,000 positions on 2 contigs, 10 libraries, mean coverage 30 (CV 0.3), SNP density 0.02,
error rate 0.005, missing rate 0.02, indel frequency 0.01, seed 21. The truth file is
`sim_20k_truth.tsv` (393 planted variants). Each is carried by libraries 1, 3, 5, 7 and 9
(1-based, as listed in the file; the generator's 0-based even-numbered libraries).

Generate it again with:

    python3 benchmarks/make_mpileup.py --out sim.mpileup --truth sim.truth --positions 20000 \
        --libraries 10 --contigs 2 --snp-density 0.02 --mean-coverage 30 --seed 21

## Commands
    PoolSNP.sh mpileup=sim.mpileup reference=ref.fa names=L1,...,L10 max-cov=0.95 \
        min-cov=4 min-count=4 min-freq=0.01 miss-frac=0.5 jobs=2 allsites=0 output=new
    python3 benchmarks/scientific/compare_calls.py --a orig.vcf.gz --b new.vcf.gz \
        --mpileup sim.mpileup --libraries 10 --truth sim.truth

## Limits of this result
- One simulated dataset with one error model. It does not show how the corrected algorithm
  behaves on real pooled data.
- Every planted variant is detectable under the definition used (alt reads >= 4 summed over
  the carrier libraries), so sensitivity is 1.0 here. A harder design would plant weaker alleles.
- No multiallelic records were produced (one alternative allele per site), so the multiallelic
  comparison is not measured.
