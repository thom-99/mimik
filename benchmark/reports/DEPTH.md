# Is uneven depth why Illumina reads are too easy for variant callers?

State: 31 December 2026. In [TRAPS.md](TRAPS.md) bcftools missed 1.4 to 2.4 times as many planted differences with real reads as with Mimik's, and uneven depth was the suspect. Nothing in Mimik was changed for this check.

## Method

The same 40 open validation runs, all microbes, and the same planted differences, at about 10 reads deep, copies removed, one draw of the real reads. Mimik's fragments are chosen from a set 40 deep, so that their number, lengths or places become those of the real run, one after the other. In `exact`, the real reads stay at their places and get the letters of the genome, so they hold no error at all.

**Rule, written before the results.** Yes, if `exact` closes at least half of the gap in missed letters between `even` and real reads, and the 95% interval of the change of the distance lies below 0. No, if it closes less than a quarter. Otherwise open. The rule first named `places`. A trial on one run showed that Mimik's nearest fragment lies 94 letters off, so `exact` was added and took its place before any other run was seen. A fault in `exact` (reads ran past the end of short fragments, and the caller ignored them) was mended on that same run.

## Result

| Reads | missed letters | missed insertions and deletions |
|---|---|---|
| Mimik as compared in TRAPS.md | 0.92% | 1.19% |
| `even`: Mimik with as many fragments as the real run | 1.23% | 1.53% |
| + fragment lengths of the real run | 1.25% | 1.51% |
| + its depth by GC | 1.37% | 1.68% |
| or its depth in windows of 10,000 letters | 1.54% | 1.94% |
| `places`: nearest fragment to each real one | 1.62% | 1.85% |
| `exact`: real places, no errors | 1.74% | 1.92% |
| real | 1.80% | 2.04% |

1. **Errors hardly matter.** Real reads without any error miss nearly as much as they do with their errors (0.06 points less, 0.02 to 0.10). Of the missed places nearly all have three reads or fewer.
2. **A third of the old gap was unfair.** Real runs had fewer fragments left after copies were removed. With equal numbers the gap is 0.57 points (0.13 to 1.02) and no longer 0.88.
3. **The rest is depth.** `exact` closes 89% of it, and over all 40 runs the distance falls by 0.69 points (0.28 to 1.09).
4. **By the rule: yes for `novaseq-6000`** (78%, -0.43, -0.83 to -0.04). Open for `novaseq-x`, `nextseq-2000` and `nextseq-2000-q40`: 90 to 102% closed, but intervals of 4 to 8 runs reach beyond 0. `novaseq-x-q9` has no gap left (1.11% and 1.12%).
5. **Few runs carry it.** 29 of 40 runs lie within 0.5 points of `even`, none is easier than that, and 6 runs make 89% of the gap. Without them it is 0.08 points. Their depth is uneven for several reasons: GC in one, long stretches in another, sharp dips in others.

So Mimik is about right for a usual run and too easy next to an unusually uneven one. More uneven depth for every simulation would make the usual run worse.

## The human test is another matter

NovaSeq 6000, HG003, of [FINAL.md](FINAL.md), 15 deep. Looked at afterwards, without a rule. Mimik's reads there are those of the final test, written before traps and copies were added.

- Depth is as uneven in Mimik's reads as in real ones (0.30 and 0.29), and yet real reads miss more (3.9 to 4.0% against 2.9 to 3.1%). Uneven depth is not the reason there. **The reason is not known.**
- Of the 122 and 128 wrong single letters from real reads, 87 and 95% are seen in two or more reads of the other half, which holds other molecules. About 60% are there on both strands, with high quality, in a quarter of the reads or more. Such letters are most likely in the DNA itself (changes of the cell line, or other copies of the sequence) and no errors of the machine. No simulator of reads can make them from the known variants, so the verdict "too easy" was harsher than fair for wrong letters, for Mimik and for ART. A gap remains without them: about 50 wrong letters against 5 to 8.

## Not shown

Microbes with one copy of the genome, about 10 deep, bcftools only, one draw. Development on open runs and no sealed test.
