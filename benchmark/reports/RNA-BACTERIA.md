# RNA of bacteria

## Rule, written on 1 January 2027 at 18:49, before any of the 12 test runs was looked at

**Runs.** From all bacterial paired RNA-Seq runs of machines that Mimik has a model for, 24 were drawn by chance: one for each study, laboratory and species
([rna-bacteria.json](../records/rna-bacteria.json)). 12 teach and 12 test. Of each run a million pairs from its middle were fetched. Runs count as bacterial RNA-Seq by what their
authors wrote. Left out were those whose description names small RNA, capture, single cells, several species at once, or another method than plain RNA-Seq.

**What is frozen.** The bacterial library (fragment lengths, end letters, GC, place, lumps, steps), the chance that neighbouring genes share an RNA, and how far RNA reaches
beyond its genes, all from the teaching runs alone. Wrong letters near primers are those learned from human and mouse runs.

The program is that of commit `9ff6bea`, frozen at 18:59, when five of the test runs were on the disk, unread.

**Steps.** Adapters off (fastp), pairs onto the genome (minimap2), expression of genes by Salmon on the genes of the annotation. Mimik gets the genome, the annotation of NCBI, this expression,
the read length, the strandedness and the model of the same machine, and nothing else of the run. Its pairs go through the same steps. Ribosomal, transfer and other stable RNA is left out on both sides.

**Measures**, each a distance from the real run (0 = equal). The first five are those of [RNA.md](RNA.md), from fragments within one gene:

1. fragment length
2. letters at read starts
3. place along the gene
4. evenness of depth
5. GC of fragments, as the difference to the GC of the gene, as species differ
6. halves: share of genes whose two halves differ by more than a factor of 2 in fragments
7. genes: share of fragments within one gene, over the edge of a gene, and on two genes or more, half the sum of the differences, in points

**Pass** for each measure: Mimik lies closer to the run than another real run does (the median distance to the other 11 test runs), in at least 8 of 12 runs. All seven are reported, together with the same
numbers for Mimik without `--bacteria`. Nothing is changed after the test runs were compared, except faults that make a result invalid, which are named.
