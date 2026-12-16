# EM Transcript Quantification

> A read that fits three isoforms is not a problem with your data. It is the only evidence you have about which of those three is expressed.

## Demo Output

![Demo](figures/demo.png)

Produced from a simulated transcriptome by `demo.py`: estimated against true abundance for two methods, median error split by how ambiguous each gene's reads are, and the EM run converging.

## Why This Exists

Isoforms of the same gene share most of their sequence, so a large share of RNA-seq reads are compatible with several transcripts. Three things can be done with them: throw them away, split them evenly, or work out how to split them from the data. Only the third is correct, and it is a twelve-line fixed-point iteration — the core of RSEM, kallisto and salmon. This repo implements all three and measures them against a known answer.

## How It Works

| Function | What it does |
|----------|--------------|
| `simulate_transcriptome` | Isoforms with known TPM, known lengths and a per-gene ambiguity rate; reads become equivalence classes |
| `unique_only` | Counts only reads compatible with exactly one transcript |
| `rescue_uniform` | Splits each multimapping read equally among its compatible transcripts |
| `em_quantify` | E step: split each class in proportion to current abundance. M step: re-estimate abundance. Repeat |

Reads are grouped into equivalence classes — the sets of transcripts a read is compatible with — rather than tracked individually. That is why pseudoalignment is fast: EM runs over a few hundred classes, not a few hundred million reads.

## Results

148 transcripts across 60 genes, 400,000 reads, 5 replicates:

| Method | Pearson (log TPM) | Spearman | Median error | Median error, ambiguous genes |
|--------|-------------------|----------|--------------|-------------------------------|
| EM             | 0.998 | 0.999 | 2.9%  | 4.5%  |
| uniform rescue | 0.795 | 0.784 | 25.1% | 46.9% |
| unique-only    | 0.934 | 0.926 | 42.4% | 49.2% |

Split by how ambiguous each gene's reads are (one replicate):

| Ambiguous share | unique-only | uniform rescue | EM |
|-----------------|-------------|----------------|-----|
| 0% (single isoform) | 43.6% | 6.2%  | 4.2% |
| 0-30%   | 18.8% | 12.6% | 3.1% |
| 30-60%  | 24.5% | 32.5% | 5.3% |
| 60-90%  | 60.0% | 46.2% | 3.8% |

EM is the only method whose error does not grow with ambiguity — 3 to 5% across the board.

The first row is the one worth staring at. Single-isoform transcripts have no multimapping reads at all, and unique-only still gets them 43.6% wrong. TPM is a share of a total, so discarding reads from the ambiguous genes inflates everything that survives. Dropping multimappers does not quarantine the problem to the transcripts you dropped them from; it moves the bias into every number in the table.

Note also that unique-only has a *higher* correlation than uniform rescue (0.934 vs 0.795) while having a worse median error. Correlation sees the overall ranking; relative error sees each transcript. Reporting only the first is how a badly calibrated pipeline passes review.

The EM run converged in 90 iterations, and its log-likelihood never fell beyond floating-point noise (worst step -0.23 on 1,751,308), which is the guarantee EM comes with.

## When NOT to Use This

- **Real quantification.** Use salmon, kallisto or RSEM. They add bias models for GC content, positional coverage and fragment length, all of which matter more than the EM itself.
- **Differential expression at the gene level.** If you are summing isoforms back to genes anyway, multimapping within a gene cancels out and simple counting is fine.
- **Low-expression isoforms.** EM happily reports a precise-looking TPM for a transcript supported entirely by shared reads. The number is an inference, not a measurement; bootstrap it (salmon and kallisto both will).
- **Unannotated transcripts.** EM distributes reads among the isoforms you gave it. A missing isoform does not come out as an error — its reads get handed to its neighbours.

## The Uncomfortable Truth

"We removed multimapping reads to be conservative" is one of the most common sentences in RNA-seq methods sections, and it is not conservative. It is a biased filter: it removes reads non-randomly, in proportion to how similar a transcript is to its relatives, and the renormalisation then pushes that bias into transcripts that had no ambiguous reads at all. Being cautious would mean modelling the ambiguity. Discarding it just hides where the uncertainty was.

## Further Reading

- Dempster A. P., Laird N. M. & Rubin D. B. "Maximum likelihood from incomplete data via the EM algorithm." Journal of the Royal Statistical Society B (1977).
- Li B. & Dewey C. N. "RSEM: accurate transcript quantification from RNA-Seq data with or without a reference genome." BMC Bioinformatics (2011).
- Bray N. L., Pimentel H., Melsted P. & Pachter L. "Near-optimal probabilistic RNA-seq quantification." Nature Biotechnology (2016).
- Patro R., Duggal G., Love M. I., Irizarry R. A. & Kingsford C. "Salmon provides fast and bias-aware quantification of transcript expression." Nature Methods (2017).
