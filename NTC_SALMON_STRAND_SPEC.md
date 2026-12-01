# NTC salmon-based strand inference — specification

**Status:** draft for review · **Scope:** design spec only (no implementation yet)
**Context:** replacement for the `check_strandedness` (kallisto + RSeQC) engine used by
NTC's `hawsh.sh`. See "Background" for why.

---

## 1. Purpose

Infer the **library strandedness** of RNA-seq / TT-seq data **from FASTQ, before
mapping**, so the call can set downstream strand parameters (STAR-adjacent counting,
`featureCounts -s`, HTSeq `--stranded`, strand-split bedGraph generation). Primary
driver: **data received with poor provenance** where the strand protocol is unknown.

Non-goal (dropped): inferring **poly-A-selected vs total/ribo-depleted** library type —
see §12. No lightweight, alignment-free tool implements it; the only signals (intron/exon
ratio, intronic coverage shape, 3′ bias) require a genome alignment, which breaks the
"upstream of mapping" requirement.

## 2. Background & rationale

`check_strandedness` is glue: **kallisto** pseudoaligns reads and `--genomebam` projects
them to the genome to make a BAM, then **RSeQC `infer_experiment.py`** does the actual
inference against a gene-model BED. kallisto cannot report strandedness itself, so the
BED, the gtf2bed/gff32gtf converters, the fuzzy ID-matching, and the fragile pandas parse
all exist only to feed RSeQC. The package is unmaintained (last commit 2022), and its one
load-bearing bug (`pd.read_csv(sep="\r\n")`) has an unmerged 3-year-old fix.

**salmon** quasi-maps to the transcriptome and, with `--libType A`, **auto-detects the
library type natively** (tallying fragment orientation vs transcripts into
`lib_format_counts.json`). That removes kallisto, RSeQC, the BED, both converters, pandas,
and numpy — the entire detour — while staying alignment-free and upstream of mapping.

## 3. Scope

**In scope**
- Paired-end and single-end RNA-seq / TT-seq.
- A per-genome, one-time salmon index (built from the transcripts FASTA NTC already hosts).
- A per-sample CLI that subsamples reads, runs `salmon quant -l A`, parses the result, and
  emits a strandedness call with confidence and the downstream parameter mapping.

**Out of scope**
- poly-A vs total inference (§12).
- Quantification / DE (salmon is used only as a strand detector; abundances are discarded).
- Any genome alignment (STAR etc.) — this tool runs before that.

## 4. Inputs

| input | required | notes |
|---|---|---|
| `-1 / --read1` | yes | R1 FASTQ (`.gz` or plain) |
| `-2 / --read2` | no | R2 FASTQ; omit → single-end mode |
| `-g / --genome` | yes* | supported build (`hg38`, `mm10`, …) → resolves the NTC-hosted salmon index |
| `-i / --index` | yes* | explicit salmon index dir (custom genomes); mutually exclusive with a *supported* `-g` |
| `-n / --nreads` | no | reads (fragments) to subsample; default **1,000,000** |
| `-o / --outdir` | no | output location (default CWD) |
| `-p / --threads` | no | salmon threads; default 4 |
| `--seed` | no | subsample seed (default fixed, for reproducibility) |

\* exactly one of (supported `-g`) or (`-i` + custom `-g` name), mirroring `hawsh.sh`'s
supported-vs-custom split.

## 5. Outputs

A human-readable report saved as `<read1-basename>_strandedness.log` (same naming as
`hawsh.sh`), plus an optional machine-readable `<...>_strandedness.json` for pipeline
consumption. The report states:

- **Call:** `forward` / `reverse` / `unstranded` / `ambiguous` / `undetermined`.
- **salmon library type** (`ISF`/`ISR`/`IU`/`SF`/`SR`/`U`) and NTC label (`fr-secondstrand`
  / `fr-firststrand` / `unstranded`).
- **Downstream parameters** (see §10 table): `featureCounts -s`, HTSeq `--stranded`.
- **Evidence:** forward fraction, reverse fraction, `num_assigned_fragments`,
  salmon **mapping rate** (quality signal), and the confidence flag.

Exit status: `0` on a confident call; non-zero only on hard failure (salmon error, no
index, zero usable reads). A low-confidence / ambiguous / low-mapping-rate result is
reported with a warning but **does not hard-fail** (QC is advisory) — the JSON carries a
`confident: true|false` field so pipelines can decide.

## 6. Method / algorithm

1. **Resolve index** from `-g` (supported) or `-i` (custom). Fail fast if missing.
2. **Subsample** the first/or random `n` fragments from R1 (and R2) to a temp dir
   (`seqtk sample -s <seed>` if available for unbiased sampling, else `zcat | head`).
   Sampling keeps runtime to seconds and the call is stable well below 1M fragments.
3. **Run salmon** in auto-detect mode, discarding quantification:
   ```
   salmon quant -i <index> -l A -p <threads> -o <tmp>/salmon \
       {-1 R1 -2 R2 | -r R1} --skipQuant        # --skipQuant: map + detect, skip EM
   ```
   (`--skipQuant` is a speed optimization — confirm it still writes
   `lib_format_counts.json`; if not, run without it. salmon ≥1.0 uses selective alignment
   by default.)
4. **Parse** `<tmp>/salmon/lib_format_counts.json`:
   - `expected_format` = salmon's auto call (e.g. `ISR`).
   - Compute `fwd = ISF+SF+(MSF+OSF)`, `rev = ISR+SR+(MSR+OSR)` consistent counts (keys
     present depend on PE/SE), then `fwd_frac = fwd/(fwd+rev)`, `rev_frac = rev/(fwd+rev)`.
   - Record `num_assigned_fragments` and overall mapping rate (from `salmon` logs /
     `meta_info.json`).
5. **Classify** (thresholds mirror `check_strandedness` for continuity):
   - `fwd_frac ≥ 0.90` → **forward** (`ISF`/`SF`, fr-secondstrand).
   - `rev_frac ≥ 0.90` → **reverse** (`ISR`/`SR`, fr-firststrand).
   - `max(fwd_frac, rev_frac) < 0.60` → **unstranded** (`IU`/`U`).
   - otherwise → **ambiguous** (report fractions; recommend manual inspection).
   - `num_assigned_fragments` below a floor (e.g. `< 10,000`) or mapping rate very low →
     **undetermined** (likely wrong reference / contamination / degradation), warn.
6. **Emit** report + JSON; clean the temp dir on success, preserve on failure (as `hawsh.sh`).

## 7. CLI (sketch)

```
nts-strand -g hg38 -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz [-n 1000000] [-o DIR]
nts-strand -g myGenome -i /path/salmon_idx -1 R1.fq.gz            # custom, single-end
```
(Final name TBD — could keep the `hawsh.sh` front-end name with salmon as the engine; see §13.)

## 8. Reference / index management

- **One salmon index per supported genome**, built once from the **same transcripts FASTA**
  the current kallisto indexes use, stored analogously, e.g.
  `/n/data1/cores/ntc/scripts/salmon-indexes/<genome>/`.
- **Build recipe (one-time, per genome):**
  ```
  salmon index -t <transcripts.fa.gz> -i salmon-indexes/<genome> -k 31
  ```
- **Decoy-aware index is optional and NOT required** for a strand call: a plain
  transcriptome index is lighter/faster and sufficient here. (Decoys = the genome FASTA;
  they improve mapping specificity for quantification, which we don't do.) Decision in §13.
- Custom genomes: user supplies `-i` (prebuilt) or we build on the fly from a transcripts
  FASTA (optional, like `hawsh.sh`'s `-d`).

## 9. Dependencies & environment

- **salmon** (pin an exact version, e.g. ≥ 1.10; record it) — the only heavyweight dep.
- `seqtk` (optional, for unbiased subsampling) **or** coreutils `zcat`/`head`.
- `jq` **or** `python3 -I` for JSON parsing (no pandas, no numpy).
- Bash. Runs anywhere salmon runs (O2 compute node; does **not** need a transfer node).
- Ship as an `ntc_extra` (or dedicated) conda env with salmon + seqtk + jq pinned.

## 10. Library-type → parameter mapping

| call | salmon (PE / SE) | NTC label | `featureCounts -s` | HTSeq `--stranded` |
|---|---|---|---|---|
| forward | `ISF` / `SF` | fr-secondstrand | `1` | `yes` |
| reverse | `ISR` / `SR` | fr-firststrand | `2` | `reverse` |
| unstranded | `IU` / `U` | unstranded | `0` | `no` |

(STAR alignment itself is strand-agnostic; the call feeds counting and strand-split track
generation, not the STAR map step.)

## 11. Validation plan

1. **Known-truth panel:** run on NTC libraries of known protocol — a clear TruSeq
   stranded (fr-firststrand), an unstranded, and a TT-seq library — confirm correct calls.
2. **Parity with current hawsh:** run both on the same libraries; accept documented
   differences only on borderline/ambiguous cases (salmon transcriptome vs RSeQC genomic
   inference can differ on degraded libraries).
3. **Subsample stability:** confirm the call is stable across `-n` (e.g. 200k vs 1M) and
   across seeds.
4. **Robustness:** wrong-genome and low-quality inputs produce `undetermined`, not a
   confident wrong call.

## 12. Investigated & deferred: poly-A vs total RNA

Requested as a bonus. **No lightweight, alignment-free tool implements it.** The real
signal is **intron/exon read ratio** (ribo-depleted/total captures nascent transcription →
more intronic reads; poly-A → almost all exonic), plus intronic coverage shape and 3′
bias — all requiring a **genome alignment**, which contradicts "upstream of mapping."
salmon maps mature transcripts only, so it cannot measure intronic content. Per the
requirement ("if no lightweight tool implements it, ignore"), this is **out of scope.**

*Optional future heuristic (not recommended as a call, not in this spec):* salmon's
transcriptome **mapping rate** plus a tiny panel of non-poly-A marker transcripts
(histone genes, snoRNAs) could weakly hint at total vs poly-A, but it is confounded by
degradation, contamination, and cell type. A reliable determination would use RSeQC
`read_distribution.py` / Qualimap on a genome alignment — i.e. a **post-mapping** QC step,
better folded into RNAseqMapping than into this upstream tool.

## 13. Open decisions

1. **Home & name:** repurpose this fork (`ntc-agnt/how_are_we_stranded_here`, replacing the
   kallisto/RSeQC engine), a new tool in `utilities`, or keep the `hawsh.sh` front-end name
   with salmon as the engine. (Recommend: keep the `hawsh` user-facing name; swap the engine.)
2. **Index type:** plain transcriptome (recommended) vs decoy-aware.
3. **Default `-n`** (1,000,000 proposed) and the `num_assigned_fragments` confidence floor.
4. **Sampling:** deterministic `head` (fast, biased to file order) vs `seqtk` random (needs
   the extra dep). Recommend `seqtk` when available, `head` fallback.
5. **Emit machine-readable JSON by default?** (Recommend yes — pipelines consume the call.)

---

### Sources (background for this spec)
- salmon fragment library types / `-l A` auto-detection — https://salmon.readthedocs.io/en/latest/library_type.html
- nf-core/rnaseq salmon-vs-RSeQC strandedness discussion — https://github.com/nf-core/rnaseq/issues/1185
- polyA vs total RNA is not computationally separable without alignment (intron/exon
  heuristic) — https://www.biostars.org/p/9607129 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC7671406
