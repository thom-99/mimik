# Finding sequencing runs that Mimik can learn from

Written for whoever searches next, human or language model, without knowledge of this project. State: 29 December 2026.

**In one sentence:** the archives hold more than enough reads, but most runs lack one of the few facts that make them usable, and for nanopore that fact is nearly always *which basecaller model wrote the reads*.

Read sections 1, 2 and 6 before you download anything.

## 1. What the data are for

Mimik learns how the reads of one sequencing platform look: their quality values, their errors, and how both go together. It learns by comparing real reads with the true sequence of the DNA they came from. Every difference that is not a sequencing error, such as a wrong genome or a second strain in the tube, would be learned as one.

Runs from **many independent laboratories** are needed. A model of one laboratory imitates that laboratory. The unit that counts is the laboratory, not the run and not the read: ten runs of one laboratory count as one.

## 2. What must be known about a run

A run is usable only if **all** required rows can be answered.

| # | Fact | Required | Why | Where to look | If it is missing |
|---|---|---|---|---|---|
| 1 | Instrument and chemistry | yes | Each has errors of its own | `instrument_model` in the archive; for nanopore the pore (R10.4.1) in the description or in the name of the basecaller model | Not usable |
| 2 | **Nanopore: exact basecaller model**, such as `dna_r10.4.1_e8.2_400bps_sup@v5.0.0` | yes | The same signal gives other errors and other quality values with another model. `fast`, `hac` and `sup` differ, and so do 4.3, 5.0 and 5.2 | Section 4 | Not usable. Do not guess it from the reads (section 7) |
| 3 | True genome of the sample | yes | Without it, errors and variants look alike | Assembly of the same **BioSample**, else a complete genome of the species that the reads then correct | Not usable |
| 4 | Genome small enough | yes | A run must cover it about 15 times, 25 times if the reads correct a relative | Size in the assembly record. Up to 45 million letters are practical | Plants: use the chloroplast (155,000 letters, many copies in each cell). Large animals: not usable this way |
| 5 | Laboratory | yes | Independence, see section 1 | `center_name` (ENA), `Organization/Name` (NCBI). ENA often writes `Name;ABBREVIATION` | Treat runs without it as one laboratory per day of release |
| 6 | One organism, whole genome, not enriched | yes | Mixtures and selected regions distort coverage and errors | `library_source` = GENOMIC, `library_strategy` = WGS, `library_selection` | Refuse metagenomes, amplicons, Cas9, adaptive sampling |
| 7 | Reads as the machine gave them | yes | Corrected, trimmed, duplex or filtered reads teach what somebody did later | Words such as duplex, herro, corrected, trimmed, polished, **also in the file name** | Not usable |
| 8 | Quality values of the machine | yes | They are half of what is learned | The file. Some deposits hold one constant value | Not usable |
| 9 | Date of release | yes | Rules out models that did not exist yet, and helps to tell laboratories apart | `first_public` | Look at other fields |
| 10 | Original file of the laboratory | helps | It keeps the read names, which name the basecaller and the machine | `submitted_ftp` (ENA), `SRAFile supertype="Original"` (NCBI) | Rely on the description, then check it (section 5) |

**The error rate is never a reason to refuse a run.** Choosing accurate runs makes a model that is too good. Note it, and keep the run.

## 3. What goes wrong, in numbers

Nanopore, whole genomes released since 1 June 2024 (the model version 5.0 came out in May 2024):

| Step | Left |
|---|---:|
| Runs listed at ENA | 116,685 in 6,673 studies |
| Studies with original files, not only copies made by the archive | 1,210 |
| ... in a readable format and with enough bases | 1,057 |
| ... whose server answered (141 say "403 Forbidden", leave them alone) | 759 |
| ... with the basecaller in the file | 153 |
| ... with SUP 5.0 | 50 |
| ... with a small genome of the sample or of its species, one per laboratory | 14 |

The archives rewrite reads into their own format. **This drops the read names, and with them the basecaller.** Letters and quality values survive.

Searching the *descriptions* of experiments instead gave 11,891 runs of 621 studies that mention a basecaller at all. In 207 of them the model can be told. In about 180 others the text says SUP or HAC and leaves the version open, which is the most common gap.

What became of the SUP 5.0 runs opened on 29 December: 10 of 15 usable. Three did not cover their genome, two were not what their description says.

Other platforms fail for other reasons:

| Platform | Main reason for refusal |
|---|---|
| Revio | Genome hardly covered, as many samples share one cell |
| Sequel II | Deposit holds a constant quality value, or reads below 99% that are no HiFi reads |
| MiSeq | Half of the reads run into the adapter; failed cycles |
| NextSeq 2000, NovaSeq X | Quality values of two generations of software, which need a model each |
| All | Reads belong to another organism, or the genome to another strain |

## 4. How to learn the nanopore basecaller

Best proof first. Write down which one you had.

1. **Named in the file.** The first 64 KB are enough (HTTP range request). In FASTQ headers look for `basecall_model_version_id=` or `RG:Z:<run>_<model>`, in BAM files for the `@RG` line or the `RG` tag of the reads. Proof.
2. **Told in the description** with a version: `sup@v5.0.0`, "SUP v5.0", or a file name such as `x_dorado0.8.1_sup5.0.0.bam` or `PAW78174_barcode10.dorado0.8.2.bm5.0.0.hac.sim.fastq.gz`. A claim. Check it (section 5).
3. **Inferred from the version of Dorado**, if the mode is told. Weakest.

**Look at the file names of every run, not at one run of each study.** A study may hold the same reads by several basecallers. PRJEB85558 of Aalborg University has fast, HAC and SUP of versions 5.0 and 5.2 side by side. One run was looked at, it was another set-up, and the best HAC data in the archive stayed unseen.

| Dorado | Newest DNA model for R10.4.1 | Released |
|---|---|---|
| 0.7.0 to 0.9.6 | 5.0 | 21 May 2024 to April 2025 |
| 1.x | 5.2 | from 21 May 2025 |
| 2.x | HAC 6.0; the release notes name no new SUP model for DNA | from 20 May 2026 |

Source: [change log](https://github.com/nanoporetech/dorado/blob/master/CHANGELOG.md) and README of Dorado, read on 29 December 2026.

Traps:

- **Versions counted from 7, such as "Dorado 7.9.8", are the basecall server inside the machine (MinKNOW).** They have nothing to do with the table above. The next table tells what they stand for.
- "Bream 7.9.8" is another part of the same software and tells nothing. Only the number right after "Dorado" counts.
- A kit of an older chemistry (`SQK-RBK004`, `SQK-LSK110`) with a model of R10.4.1 is a contradiction. Such runs stay out.
- Dorado chooses the model by the data. **Data sampled at 4 kHz get model 4.1 at most**, even with Dorado 0.9. As far as known, machines changed to 5 kHz in 2023. The date of release does not tell this, the date of sequencing may.
- "Guppy", R9.4.1, LSK109, LSK110 and MIN106 mean an older chemistry or program.
- "Super accurate" alone names no version.
- A laboratory may run the simple `fast` model on the machine and deposit that, but describe the later SUP run.

| Dorado inside the machine | Model | Known from |
|---|---|---|
| 7.2 | 4.2 | records that name both |
| 7.3 to 7.8 | 4.3 | records that name both |
| 7.9 (MinKNOW 25.05) | 5.0 | records of six studies that name both, 4 SUP and 2 HAC |
| 7.11 and later | 5.2 | records that name both |

This table was read on 30 December 2026 from the descriptions of all runs. Oxford Nanopore publishes none that was found. It counts as `inferred`.

`gather.written()` holds these rules as code, with tests in `test_gather.py`.

## 5. Checks after opening a run

`gather.py` makes them, in `look()` and `refuse()`. A run is refused if

- less than 80% of the reads belong to the genome,
- it differs from its genome more than 300 times in a million letters, or shows a second strain at more than 1,000,
- more than 60% of the genome is hardly covered; chloroplasts must be covered 10 times by reads that lie in them from end to end,
- reads are cut, run into the adapter, or hold quality values that this machine cannot write,
- **nanopore, basecaller only described: less than 20% of the bases have quality 40 or more.** Two runs had 0% and 5% (SRR32219012, SRR35372072). All other SUP runs had 38% or more, however many errors they made, HAC runs 27% or more. What wrote the two is not known.

## 6. What must not be touched

- **Sealed runs.** In `gathered.json`, runs with `"part": "sealed"` and no `"why"` have never been opened. They are the only unbiased test left: 11 for ONT SUP, 2 for ONT HAC, more for other platforms. Do not download, map or look at them. They may be opened once, after a new freeze (`PROTOCOL.md`, `freeze.py`), and only when the owner agrees.
- **SAMN02199429** (SEQC RNA) stays closed for good. HG002 and HG004 are for final scoring only.
- Runs that judged a model do not teach the same comparison. `many.parts()` says which ones teach and which ones judge. Adding runs can move that border: check that no run a present model learned from becomes a judge.
- Settle the order of a draw at random, one run per laboratory, and seal two fifths **before** any read is seen. Commit, then open.
- Never send names, mail addresses or project details to an archive. Use a neutral client name.

## 7. What was tried and did not work

| Idea | Outcome |
|---|---|
| Reading the basecaller from the archive's own FASTQ or SRA files | Gone in all 12 of 12 samples |
| NCBI `runinfo` tables | Slow, and without the descriptions. Use `efetch` with XML |
| Guessing the model from the pattern of quality values | Rejected: it picks runs that look like the known ones, so new laboratories would teach nothing new |
| NCBI's web page of a run | Asks for a captcha. Do not bypass it |
| Allowing one run per day of release | Refused laboratories that had nothing in common but the day. The laboratory is what counts |
| Chloroplast reads with the usual filter for unclear places | Lost the 26,000 letters that a chloroplast holds twice. Fixed in `gather.corrected` |
| The middle of a sorted BAM file | Covers one spot only. Check whether the file is sorted |
| One run as a stand-in for its study | Misses studies with several basecallers, among them the best HAC data. `gather.py scan` now reads one file of every set-up, and `describe()` the names of all runs |
| Taking a laboratory by its name alone | One may go by several: "The University of Adelaide" and "Adelaide University". Two others describe their work word by word alike. `gather.SAME` lists them |
| Files that a laboratory sent to NCBI | Only their names can be read. The files need an account |
| More laboratories as the cure for nanopore | 13 instead of 4 brought 0.1 to 0.2. The model itself is the larger limit now, see [NANOPORE.md](NANOPORE.md) |

## 8. Where and how to search

| What | Address | Manners |
|---|---|---|
| List of runs | `https://www.ebi.ac.uk/ena/portal/api/search`, `result=read_run`, query `instrument_platform="OXFORD_NANOPORE" AND library_strategy="WGS" AND library_source="GENOMIC" AND first_public>=2024-06-01` | One request |
| Original files | `https://` + `submitted_ftp`, with a range request | One connection at a time |
| Descriptions | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils`: `esearch` in `sra`, then `efetch` with `retmode=xml`, 200 at a time. All 114,000 experiments took 10 minutes | At most 3 requests a second |
| Genome of a sample | `https://api.ncbi.nlm.nih.gov/datasets/v2/genome/biosample/SAMPLE/dataset_report` | About 4 a second |
| Genomes of a species | `.../genome/taxon/SPECIES/dataset_report?filters.assembly_level=complete_genome` | Same |
| Part of a run | `fastq-dump -N FIRST -X LAST RUN`, from the middle | A few at a time |

```bash
python benchmark/gather.py scan            # basecaller from original files        -> data/gather/ont.jsonl, ont-more.jsonl
python benchmark/gather.py told PROFILE    # draw by descriptions, seals two fifths -> data/gather/names/, gathered.json
python benchmark/gather.py told PROFILE again   # one more draw, laboratories drawn before are left out
python benchmark/gather.py open PROFILE N  # fetch and check the open ones in order
python benchmark/gather.py list            # writes nanopore-runs.json
```

**Size:** reads cost about 1 byte per base, so 35 to 200 MB for a bacterium and 0.4 GB for a mould of 41 million letters. About 54.5 GB were downloaded in all. The owner raised the limit on 29 December 2026 without naming a number. Until they do, stay **below 150 GB in total and leave 100 GB of the disk free** (274 of 937 GB were free that day). Say beforehand how much a step will take.

## 9. What is known already: `nanopore-runs.json`

One run of each of 568 studies whose basecaller model is known, usable or not. Look here before you search again.

| Field | Meaning |
|---|---|
| `study`, `run`, `species`, `lab`, `date`, `reads`, `bases` | From the archive |
| `model` | Basecaller model. The last digit is assumed if only told, so `sup@v3.5.0` may be 3.5.2 |
| `proof` | `named` in the file, `told` by the laboratory, or `inferred` from Dorado's version (section 4) |
| `said` | The words it was read from |
| `url` | Original file at ENA, where there is one |
| `plain` | `false`: duplex, corrected, enriched or of many organisms |
| `state` | Absent: never drawn. Otherwise `of use`, `refused: ...` or `sealed, never open` |

| Model | Studies | Laboratories |
|---|---:|---:|
| **SUP 5.2** | **177** | **61** |
| SUP 4.3 | 144 | 65 |
| SUP 5.0 | 138 | 99 |
| SUP 4.2 | 59 | 30 |
| HAC 5.0 | 19 | 18 |
| HAC 5.2 | 18 | 17 |
| HAC 4.2 | 12 | 9 |
| HAC 4.3 | 12 | 11 |

`gathered.json` holds every run that was drawn, with the facts found (`seen`) and every reason against it (`why`).

## 10. What to write down for a new run

So that nobody has to look twice:

```json
{"run": "SRR...", "study": "PRJ...", "sample": "SAM...", "species": "...", "lab": "...", "date": "YYYY-MM-DD",
 "instrument": "...", "model": "dna_r10.4.1_e8.2_400bps_sup@v5.0.0", "proof": "named | told | inferred", "said": "the exact words",
 "reads": 0, "bases": 0, "genome": "GCA_... of the same sample, or the relatives that the reads correct", "size": 0,
 "part": "open | sealed", "why": ["every reason against it, empty if of use"]}
```

## 11. Worth doing next

1. **Two moulds** drawn but not opened because of the old download limit: SRR31967339 (*Ascochyta rabiei*) and ERR16958198 (*Trichoderma afroharzianum*), about 0.4 GB each. Remove their `data/gather/runs/RUN/seen.json`, then `gather.py open ont-r10-sup 99`.
2. **SUP 5.2 as a model of its own.** It has as many studies as 5.0 and is what laboratories use now.
3. **HAC** needs laboratories most: six usable ones since 30 December. The 36 studies that say HAC without a version could be asked for it by a person.
4. **Large genomes.** Original BAM files with an index (`.bai`) allow reading one region at full depth. Not built yet. Places where the two copies of a chromosome differ must be left out.
