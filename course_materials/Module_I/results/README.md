# Module I — Selected differential expression results

## Dataset and comparison

These files contain selected results for the mouse hippocampus RNA-seq dataset
[GSE83931](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE83931). The
comparison is 4 months (4mo) versus 1 month (1mo), using six selected samples:

| Condition | SRA accessions | Sex |
|---|---|---|
| 1mo | `SRR3734796`, `SRR3734797`, `SRR3734798` | 3 female |
| 4mo | `SRR3734820`, `SRR3734824`, `SRR3734825` | 1 female, 2 male |

The 1mo group has no male samples, so age and sex are unbalanced. A positive
fold change denotes higher estimated expression at 4mo.

## Verified summary

| Analysis | Tested genes | Significant genes |
|---|---:|---:|
| Cuffdiff2 | 14,214 | 261 |
| DESeq2 unadjusted | 14,214 | 249 |
| DESeq2 sex-adjusted | 14,214 | 124 |

Cuffdiff2 significance requires `status == "OK"` and `significant == "yes"`.
The 20,989 isoform records include 207 significant isoforms representing 205
distinct genes. DESeq2 significance is a non-missing `padj <= 0.05`.

Cuffdiff2 and DESeq2 use different statistical procedures; their significance
counts and p-values are not interchangeable. The DESeq2 models also differ:
the unadjusted model is `~ condition`, while the sex-adjusted model is
`~ sex + condition`. The latter includes an additive sex covariate but cannot
fully separate age and sex effects in this unbalanced, small-sample design.
These results are descriptive and exploratory, not evidence of causal effects.

## Included files

### Cuffdiff2

The selected files in `cuffdiff2/` are:

- `gene_exp.diff` — complete gene-level table (14,214 records).
- `isoform_exp.diff` — complete isoform-level table (20,989 records).
- `run.info` — records Cuffdiff2 2.2.1 and the command; an execution date was
  not recorded.

### DESeq2 unadjusted

The selected files in `deseq2_unadjusted/` are:

- `results_1mo_4mo.psiclass.csv` — complete gene-level results.
- `results_1mo_4mo.pval05.psiclass.csv` — nominal p-value-filtered results.
- `results_1mo_4mo.qval05.psiclass.csv` — FDR-filtered results.
- `analysis_summary.txt`, `analysis_provenance.txt`, and `sessionInfo.txt`.
- `PCA_1mo_4mo_byCondition.png` and `volcano_1mo_4mo.psiclass.png`.

### DESeq2 sex-adjusted

The selected files in `deseq2_sex_adjusted/` are:

- `results_1mo_4mo.A.psiclass.csv` — complete gene-level results.
- `results_1mo_4mo.pval05.A.psiclass.csv` — nominal p-value-filtered results.
- `results_1mo_4mo.qval05.A.psiclass.csv` — FDR-filtered results.
- `analysis_summary.txt`, `analysis_provenance.txt`, and `sessionInfo.txt`.
- `PCA_1mo_4mo_byCondition.A.png` and `volcano_1mo_4mo.A.psiclass.png`.

Both DESeq2 session files record R 4.5.2 and DESeq2 1.50.2. The unadjusted run
was recorded at 2026-12-30 14:45:25 CET; the sex-adjusted run at
2026-12-30 13:36:18 UTC. These execution times come from the result summaries
and provenance files.

## Counts, models, and external files

The same raw gene-count matrix was used for both DESeq2 models. It was generated
by the sex-adjusted workflow and then read by the unadjusted workflow; the
counts themselves are not adjusted for sex. The sex covariate is applied in
the statistical design formula. The two external raw-count exports are
byte-identical and each is 508,022 bytes. The two external normalized-count
exports are each 1,626,594 bytes. Raw and normalized count matrices remain
outside this repository pending a separate decision about publishing one
shared copy.

Other Cuffdiff2 outputs, including logs, tracking tables, and intermediate
files, also remain external. No FASTQ, BAM, SRA, reference genome, index, or
intermediate analysis directory is included.

## Sanitization and integrity

Text files that contained machine-specific paths were sanitized in these
repository copies; the original external files were left untouched:

- `cuffdiff2/run.info`: absolute data-directory prefixes in the command were
  replaced with `$BASEDIR`.
- Each DESeq2 `analysis_summary.txt`: the absolute results-directory prefix
  was replaced with `$BASEDIR`.
- Each DESeq2 `analysis_provenance.txt`: absolute data paths were replaced
  with `$BASEDIR`; the sex-adjusted provenance script path was changed to a
  `$REPOSITORY_ROOT`-relative path.
- Each DESeq2 `sessionInfo.txt`: the machine-specific BLAS library path was
  omitted; software versions and other session details were retained.

These sanitized text copies are not byte-identical to their external
originals. The tables and figures were copied without modification. SHA-256
checksums for the selected files and this README are recorded in
[`SHA256SUMS.txt`](SHA256SUMS.txt).

No course-provided instructional files are included; these are outputs of
local analyses of the public GEO dataset. The repository has no `LICENSE`
file, so no repository-wide license is asserted here.
