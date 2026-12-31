# Rule for RNA mode, written on 31 December 2026 before any simulated RNA read was compared with a real one

Runs: 29 public runs of 29 studies, drawn by chance ([rna.json](../records/rna.json)). 17 teach, 12 test. The library file (fragment lengths, letters at the ends, GC,
place along the transcript, lumps) is learned from the teaching runs alone and then frozen. Nothing is changed after the test runs were compared, except
faults that make a result invalid, which are named.

For every test run: Salmon tells the expression of the real run. Mimik writes as many pairs from it, with the same read length and strandedness, by the model
of the same machine. Real and simulated reads go through the same steps.

**Measures**, each a distance between two sets of reads (0 = equal):
1. fragment length: mean absolute difference of the quantiles (5 to 95%), in bases, over the median of the real run
2. letters at read starts: mean absolute difference of the share of each letter over the first 15 cycles, both mates, in points
3. place along the transcript: mean absolute difference of the share of fragments in 20 equal parts, over the main transcripts
4. evenness: median over transcripts of the variation (CV) of depth, absolute log ratio
5. GC of fragments: mean absolute difference of the quantiles, in points
6. expression: how far Salmon's TPM from simulated reads lies from the table that went in (Spearman and share of transcripts off by a factor of 2)

**Pass** for measures 1 to 5: Mimik lies closer to the test run than another real run does (the median distance to the other test runs of the same species), in
at least two thirds of the test runs. The usual library cannot match one run's own habits, so nothing closer is asked.

**Correctness**, all needed: every origin in the names is right, both routes give the same reads, counts in the table equal the reads in the files,
count per transcript follows TPM times what it offers, strand as asked, same reads at any number of threads, `mimik dna` unchanged byte for byte.

**Expression** (6) has no real counterpart: it is reported, and must be at least as good for Mimik as the same Salmon on Polyester reads, if there is time.

**Reads themselves:** the error rate of simulated reads on transcripts lies as near to the real run as on DNA (within the spread of DNA test runs).
A classifier is reported and does not decide, as it has no earlier RNA result to be held against.

## Second round, written on 31 December 2026 at 23:50 before its runs were fetched

The first test failed in evenness (4 of 12, needed 8) and passed in the other four measures. The cause was found on runs that were already used: the lumps were
set by the mean unevenness over transcripts, which a few extreme transcripts decide in real runs. The typical real transcript is about half as uneven.

- The measure of what is left is now the **median over transcripts**, and the lumps are set by it.
- The 12 runs of the first test have served as a test and now teach as well, so 29 runs teach.
- **12 new runs** test, the next ones in the order that was drawn before any read was seen (6 human, 6 mouse. For mouse on NextSeq 2000 none was left).
- Measures, rule and correctness checks stay as they are. Both rounds are reported, and there is no third one.
