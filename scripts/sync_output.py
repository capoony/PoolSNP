"""Unfiltered allele-count ("sync") output for PoolSNP.

One line per MPILEUP position, tab-delimited and without a header, in the
PoPoolation2 sync layout:

    CHROM  POS  REF  library1  library2  ...

Each library column is A:T:C:G:N:DEL, where
  A, T, C, G  high-quality counts of the four canonical bases
  N           high-quality ambiguous observations (N, plus reference matches
              when the reference base is not A, C, G or T)
  DEL         deletion placeholders ('*' or '#') in the MPILEUP

A library without coverage is written as 0:0:0:0:0:0.
The counts are not filtered by coverage, count or frequency; see DEVELOPMENT.md
for the list of filters that have and have not been applied.
"""


def population_field(obs):
    """Return the A:T:C:G:N:DEL field for one parsed library observation."""
    a, t, c, g = (obs.counts[base] for base in ("A", "T", "C", "G"))
    return "%d:%d:%d:%d:%d:%d" % (a, t, c, g, obs.other, obs.deletions)


def sync_row(chrom, pos, ref, libobs):
    """Return one sync line for a position, given its parsed libraries in order."""
    return "\t".join([chrom, pos, ref] + [population_field(o) for o in libobs])
