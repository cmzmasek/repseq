# repseq

**Pick a small, clean, representative set of sequences out of a big messy FASTA file.**

You downloaded 80,000 influenza sequences from NCBI. You need 200 good ones that
still cover the real diversity — for a tree, a figure, a training set, or to seed
a curated reference database. Doing that by hand is miserable. `repseq` does it
for you: it cleans up the data, looks up what each sequence actually is, groups
similar sequences together, and keeps one good example from each group.

It works on protein **or** nucleotide FASTA files, from UniProt, NCBI, or NCBI
Virus, with a strong focus on viral sequences (including segmented viruses like
influenza).

---

## What "representative selection" means here

If you have 5,000 nearly-identical H3N2 sequences and 3 unusual ones, a random
sample of 200 will be 200 H3N2 sequences and you'll lose the unusual ones.
`repseq` instead:

1. **Cleans** — drops duplicates, truncated junk, sequences full of `N`s, and
   records labelled "hypothetical", "synthetic", "partial", etc.
2. **Identifies** — looks up each sequence's organism, host, country, and
   collection date from NCBI/UniProt (results are cached, so it's only slow once).
3. **Groups** — buckets the sequences (by similarity, or by genus, host, year,
   country… your choice).
4. **Keeps the best example from each group** — preferring curated records
   (RefSeq, reviewed UniProt) over random ones, and longer over shorter.

The result is a FASTA file small enough to work with but still spanning the
diversity that was in the original.

---

## Installation

You need **Python 3.10 or newer**. Then:

```bash
git clone https://github.com/cmzmasek/repseq.git
cd repseq
pip install -e .
```

That's it for most uses. The optional tools below are found on your `PATH`
automatically. Missing HMMER, tree or trimming tools never abort a run: the
step that needs them is skipped with a clear message.

| Tool | Needed for | Package |
| --- | --- | --- |
| **MMseqs2** (default) or **cd-hit** | Similarity-based selection. Not needed for `global -n`, or when every group is already small. For cd-hit set `clustering.backend: cdhit`; it is slower on big inputs and has identity floors of 0.40 (protein) / 0.80 (nucleotide). | `mmseqs2` or `cd-hit` |
| **HMMER** (`hmmscan`) | [HMM-based identity QC](#hmm-based-identity-qc), per-marker FASTAs and trees, polyprotein slicing. The profile databases ship with repseq. | `hmmer` |
| **MAFFT**, **IQ-TREE**, **FastTree** | `--phylo` and the other tree steps. IQ-TREE is used for protein alignments, FastTree for nucleotide; `phylo.tool` pins one. | `mafft iqtree fasttree` |
| **trimAl** | Optional [alignment trimming](#alignment-trimming-trimal-optional-off-by-default). | `trimal` |

Install any of them with `brew install <package>` (macOS) or
`conda install -c bioconda <package>` (Linux).

Plots and tree figures need matplotlib:

```bash
pip install -e '.[viz]'        # clustering plot (--plot) and tree PDFs/PNGs
pip install -e '.[viz-umap]'   # optional: UMAP for the plot (else classical MDS)
```

---

## Quickstart

**Step 1 — make a config file** (cleaning thresholds, your NCBI email, etc.). A
short wizard asks a few questions, then writes a **complete, fully-commented**
config — every setting present at its default with an inline explanation, your
answers pre-filled:

```bash
repseq init-config -o my_config.yaml
```

**Step 2 — run a mode.** Point it at your FASTA and pick how to select:

```bash
# Keep one sequence per cluster of 90%-identical sequences
repseq global -c my_config.yaml -i seqs.fasta -T 0.90

# Keep up to 5 sequences per genus
repseq taxonomic1 -c my_config.yaml -i seqs.fasta -r genus -n 5

# Keep up to 10 sequences per host species
repseq host -c my_config.yaml -i seqs.fasta -n 10
```

When it finishes you'll see a one-line summary — how many sequences passed
cleaning and how many representatives were selected. If *nothing* came out, it
tells you the most likely reason (see [Troubleshooting](#troubleshooting)).

> **Tip:** add `--no-resolve` while experimenting. It skips the NCBI/UniProt
> lookups, so runs are fast — at the cost of not knowing each sequence's
> organism/host/country. Drop it for the real run.

---

## Choosing a mode

A "mode" is just *how you want the sequences grouped before one is picked from
each group*. All modes take `-i` (input), `-c` (config), and most take `-n`
(how many to keep per group).

| Command | What it does | Use it when… |
| --- | --- | --- |
| `global` | One big pass over everything. Either cluster at a similarity threshold `-T` (e.g. `-T 0.95` = group sequences ≥95% identical), or just ask for `-n` maximally-different sequences. | You want a flat, even sampling of the whole dataset. |
| `taxonomic1` | About `-n` sequences per taxonomic rank — `--rank genus`, `family`, `species`, etc. | You want even coverage across the tree of life (or of viruses). |
| `taxonomic2` | Like `taxonomic1` but **nested**: e.g. 20 per family, then 5 per genus within each. | One rank isn't enough — you want a hierarchy. |
| `host` | About `-n` sequences per host organism. | You care which host the virus came from. |
| `time` | About `-n` per time window — `--window year`, `decade`, or a number like `5` for 5-year bins. | You want even coverage across collection dates. |
| `geographic` | About `-n` per country. | You want even geographic coverage. |
| `custom` | About `-n` per *any* field — a sequence attribute, a taxonomy rank, or a column in a metadata spreadsheet you provide (e.g. an influenza clade or genotype — see [Selecting per clade or genotype](#selecting-per-clade-or-genotype-metadata-tables)). | Your grouping isn't one of the built-ins. |
| `hybrid` | About `-n` per *combination* of fields, e.g. `--fields genus,host,decade`. | You want a balanced grid across several variables at once. |

**Within each group**, `-n` or fewer sequences are all kept; a bigger group is
clustered down to about `-n`. Cluster count moves in steps as the identity
threshold changes, so an exact `-n` is not always on offer (a group can jump
from 1 cluster straight to 7):

- `--overflow keep` (default) keeps whichever reachable count is closer to
  `-n`: 1 → 7 for `-n 5` gives 7, while 4 → 200 gives 4.
- `--overflow trim` takes the count above `-n` and pares it down to exactly
  `-n`.
- If only one side of the target is reachable, that side is used however far
  away it is: a clonal clade that never splits returns 1, and a group whose
  count never drops to `-n` returns more (`trim` cannot help there). Each such
  group is reported on the console and under **PER-GROUP THRESHOLD SEARCH** in
  `{prefix}_run.log`.

Every group's achieved count and identity are in `{prefix}_group_counts.tsv`.

The search assumes that a higher identity never gives *fewer* clusters.
MMseqs2's fast `easy-linclust` mode can break that on long sequences. repseq
checks every group, and when a count falls by at least 2 clusters and 5 % it
prints a `WARNING` and marks the group `UNRELIABLE` in the run log. The default
`clustering.mmseqs2_mode: easy-cluster` avoids the problem; use `easy-linclust`
only for datasets too large for it.

`global -n` and the `--overflow trim` step pick maximally different sequences
(MaxMin over k-mer distance) on the same representation clustering uses: the
marker protein under `--alphabet-for-clustering protein` (the default), the
genome under `nucleotide`. Nucleotide k-mers separate highly diverged families
poorly, so protein is recommended when `-n` should track real divergence.

Every mode also accepts: `--input/-i`, `--output-dir/-o`, `--config/-c`,
`--threads`, `--seed`, `--segmented`, `--dry-run`, `--no-resolve`,
`--source {auto,uniprot,ncbi,ncbi_virus}`, `--overflow {keep,trim}`, `--plot`,
`--phylo`, `--per-protein-phylo`, `--per-segment-phylo` (segmented only),
`--codon-phylo/--no-codon-phylo` (non-segmented; needs `--phylo`),
`--pre-cluster-tree`, `--fast`, `--newick/--no-newick`, `--pdf/--no-pdf`,
`--verbose`, `--alphabet-for-clustering {protein,nucleotide}`,
`--concatenate-markers/--no-concatenate-markers`,
`--protect-ids FILE` (force-keep a list through QC), `--pin-ids FILE`
(force-select a list as representatives), `--exclude-ids FILE` (blocklist a list
out of the input) — see
[Sequences of special importance](#sequences-of-special-importance--overrides).

### Selecting per clade or genotype (metadata tables)

`custom` and `hybrid` can group by a column of a table you supply with
`--metadata-table`. The typical use is choosing representatives per influenza
clade or genotype. repseq does not assign clades itself, so classify your
sequences first and pass the classifier's output:

```bash
# H5 HA clades from Nextclade, 5 representatives per clade
repseq custom -c cfg.yaml -i flu.fasta --segmented \
    --field clade --metadata-table nextclade.tsv -n 5

# a clade x host grid
repseq hybrid -c cfg.yaml -i flu.fasta --segmented \
    --fields clade,host --metadata-table nextclade.tsv -n 3
```

**The table.** Tab-, comma- or semicolon-separated (detected from the header
line), so Nextclade's `.tsv` and `.csv` both work, as does an Excel CSV
export. It needs one column saying which sequence or isolate a row
describes — `accession`, `id`, `isolate`, `isolate_id`, `strain` or
Nextclade's `seqName` (the whole FASTA header; only its leading identifier is
used) — plus the column you group by. Column names are matched ignoring
upper / lower case.

**How rows are matched.** Identifiers are compared ignoring case, whitespace
vs. underscores, and accession version (`PQ123456` matches `PQ123456.1`). In
a segmented run, an isolate is matched through its isolate name, its strain
and **every one of its segments' accessions** — so a Nextclade table keyed by
HA accession and a GenoFLU table keyed by isolate name both work.

**Isolates without a label** (not in the table, or a blank cell) fall back to a
sequence attribute or taxonomy rank of the same name if there is one, then to
`--field-regex` if you passed one (a regex read against the FASTA header — in a
segmented run against each original per-segment header, not the synthetic
concatenated one), and otherwise form an `Unknown` group. **Isolates whose rows disagree** (e.g. the
table gives their HA and NA accessions different clades) form a `Conflict`
group, with a warning. Both groups are sampled like any other, so nothing
disappears silently. The run prints how many isolates took their label from the
table, and **stops with an error if no row matches at all** — that almost always
means the key column holds something other than your accessions or isolate
names. Each isolate's label and how it was matched are listed in
[`{prefix}_group_assignments.tsv`](#prefix_group_assignmentstsv--custom--hybrid-modes),
and per-clade counts (pre-QC, post-QC pool, representatives) in
[`{prefix}_clade_report.txt`](#prefix_label_reporttxt--tsv--clade--genotype-distribution).

Things to know:

- **Classifier scope.** GenoFLU genotypes cover North American H5N1 clade
  2.3.4.4b; on a global H5 dataset most isolates would land in `Unknown`. HA
  clades cover all H5 viruses.
- **Clade depth.** H5 clades are hierarchical (2.3.4.4b sits inside 2.3.4.4).
  To group at a coarser level, put the coarser label in its own column and
  name that column in `--field`.
- **Checking a table first.** `--dry-run` loads the table and checks the
  column names, without running the pipeline.

### Carrying a clade into the output of *any* run (`--annotate-table`)

`--annotate-table` attaches one or more columns of the same kind of table to
every sequence, in any mode, **without** affecting which sequences are
selected:

```bash
# a global panel that still carries the clade of each representative
repseq global -c cfg.yaml -i flu.fasta --segmented -T 0.97 \
    --annotate-table nextclade.tsv --annotate-field clade --phylo
```

```yaml
annotate:
  table: nextclade.tsv
  fields: [clade]            # column names, matched ignoring case
```

Each label is written to:

- **Protein FASTA headers**, as a `[clade=2.3.4.4b]` tag (all-protein,
  per-protein and `extra_protein` files). Nucleotide FASTA headers are left
  exactly as they are.
- **Every tree**, as a `repseq:clade` `<property>` on each phyloXML leaf. Leaf
  labels are unchanged.
- **The monophyly report and the segment-status matrix**, if you also name the
  field in
  [`phylo.monophyly.extra_keys`](#per-taxon-monophyly--prefix_monophylytsv).
  `HA clade`, `ha_clade` and `HA.clade` all refer to the same label.
- **A label report**, `{prefix}_clade_report.txt` / `.tsv`
  ([details](#prefix_label_reporttxt--tsv--clade--genotype-distribution)).

Rows are matched exactly as under `--field` above. Three differences from the
grouping path:

- **No fallback.** An unmatched sequence is labelled `Unknown`, and one whose
  rows disagree `Conflict`.
- **Reserved names are refused at startup:** a column named after metadata
  repseq already writes (`species`, `host`, `strain`, `subtype`, `isolate`,
  `length`, …), or two columns differing only in case or punctuation
  (`HA clade` and `HA-clade`). Rename the column.
- **A table that matches nothing warns** instead of stopping the run. (A
  mis-keyed *grouping* table is an error, because it would change the
  selection.)

A `custom --field clade` run needs no second table: its grouping value is
emitted the same way. `--dry-run` checks the path and column names in seconds.

### Other commands

| Command | What it does |
| --- | --- |
| `repseq init-config -o my.yaml` | Write a complete, commented config (see [Quickstart](#quickstart)). |
| `repseq stats -i x.fasta` | Inspect an input FASTA: count, source breakdown, length distribution, metadata coverage, RefSeq/reviewed counts, top taxa per rank. No clustering, no output files. Offline by default; `--resolve` fetches taxonomy. |
| `repseq replay <lockfile.json> -o <out>` | Re-create the representative FASTAs from a `{prefix}_lockfile.json` without re-running QC or selection. Trees only with `--rebuild-trees`. |
| `repseq doctor` | Check the install: dependencies, external tools, network, config. |
| `repseq cache …` | Inspect or clear [the local cache](#the-local-cache). |

---

## What happens during a run

```
your FASTA file(s)
   │  read, detect the format (UniProt / NCBI / NCBI Virus), drop blocklisted ids
   ▼
look up organism, host, country, date            (NCBI & UniProt, cached locally)
   ▼
basic cleaning: duplicates → length → ambiguous characters → bad keywords
   ▼
(segmented) read /isolate and /segment from GenBank; check strain collisions
   ▼
optional protein checks: number of CDSs; unusable translations
(segmented) drop isolates whose segments disagree on species
   ▼
HMM identity QC                                   (when any marker has hmms:)
   scan every CDS; drop records lacking an expected marker
   (segmented: one failing segment drops the isolate)
   ▼
marker quality                 (length_aa ranges and/or require_met_start)
   drop records whose marker is out of range or 5'-partial
   ▼
(segmented) keep isolates with ALL expected segments, apply per-segment
            length bounds, concatenate each isolate
   ▼
attach external labels                            (only with --annotate-table)
   ▼
group by your mode, cluster each group down to ~N,
pick the best representative per cluster (RefSeq > reviewed UniProt > longest)
   ▼
write FASTAs, spreadsheets, reports, a Methods starter, a run log and a
config snapshot; optionally a clustering plot and trees
```

`{prefix}_run.log` records the settings used and what was dropped at each
step. Keep it with your results.

---

## Output files

Everything is written to a single output directory (`./repseq_output/` by
default; set via `output.dir` or `-o/--output-dir`). `repseq` **refuses to write
into a non-empty directory** so a run can never silently overwrite or mix into a
previous one — empty it, delete it, or point somewhere new.

The exact set depends on whether you ran in **segmented** mode and which optional
flags you passed. At a glance:

| File family | Always written? | What it is |
| --- | --- | --- |
| `{prefix}_run.log` | yes | Settings used and per-step counts. |
| `{prefix}_qc_removed.tsv` | yes | Every dropped sequence and the reason. |
| `{prefix}_overrides.tsv` | when any sequence was force-kept | Force-keep audit: each sequence `overrides.protect_qc` rescued from a QC stage, with the reason it would otherwise have been dropped. |
| `{prefix}_force_selected.tsv` | when any sequence was force-selected | Force-select audit: each `overrides.force_select` / `--pin-ids` pin and the action taken. |
| `{prefix}_excluded.tsv` | when any sequence was blocklisted | Input-blocklist audit: each `overrides.exclude` / `--exclude-ids` record dropped on load, plus any exclude id that matched nothing. |
| `{prefix}_partial_records.tsv` | when any partial-gene record was listed | Partial-record audit: one row per `overrides.partial_records` / `--partial-ids` id — whether it was found, whether it became a representative, which trees it reached, the QC step that removed it (if one did), and its status. |
| `{prefix}_msa_backbone.fasta` | with partial-gene records | The full-length alignment as it stood before the fragments were fitted onto it — the row-for-row equal of a run that never listed them. |
| `{prefix}_fragments.fasta` | with partial-gene records | The unaligned fragment sequences handed to `mafft --addfragments`. |
| `{prefix}_lookup_failures.tsv` | when a database lookup failed | Every NCBI / UniProt lookup that still failed after 3 attempts (rate limit, timeout, server error), or that NCBI answered without the record asked for, with the reason. The run continues, but those records were handled without that information. |
| `{prefix}_group_counts.tsv` | yes | One row per stratum: in / out / clustered / cutoff (+ `clusters_before_trim` after a trim). |
| `{prefix}_group_assignments.tsv` | `custom` / `hybrid` modes | Each isolate's (or sequence's) group label, where it came from (metadata table, attribute, taxonomy, header regex), and whether it became a representative. |
| `{prefix}_clusters.tsv` | yes | Which sequences ended up grouped, who represents whom. |
| `{prefix}_representatives.fasta` | non-segmented | Selected representative sequences. |
| `{prefix}_representative_sequences.tsv` | non-segmented | Per-representative metadata spreadsheet. |
| `{prefix}_concatenated.fasta` | segmented | Per-isolate head-to-tail concat of all segments. |
| `{prefix}_segment_<NAME>.fasta` | segmented | One file per expected segment, just the representative isolates. |
| `{prefix}_representative_isolates.tsv` | segmented | Per-representative-isolate metadata spreadsheet. |
| `{prefix}_isolate_proteins.tsv` | segmented + GenBank | Every protein of every isolate that survived QC, with a `representative` TRUE/FALSE column. |
| `{prefix}_representative_isolate_proteins.tsv` | segmented + GenBank | Same schema, row-filtered to representatives. |
| `{prefix}_sequence_proteins.tsv` | non-segmented + GenBank | Per-CDS counterpart of `_isolate_proteins.tsv`. |
| `{prefix}_representative_sequence_proteins.tsv` | non-segmented + GenBank | Reps-only filtered view of the above. |
| `{prefix}_representative_isolate_proteins.fasta` | segmented + GenBank | AA FASTA of every protein of every representative isolate. |
| `{prefix}_representative_sequence_proteins.fasta` | non-segmented + GenBank | AA FASTA of every protein of every representative sequence. |
| `{prefix}_per_protein_fasta/{prefix}_<family>.fasta` | any run with `cluster_protein` / `segment_markers` declared | Unaligned per-marker protein FASTA, one CDS per rep carrying that marker. |
| `{prefix}_extra_protein_fasta/{prefix}_<name>.fasta` | any run with `extra_protein:` declared | Same shape, for accessory proteins not required everywhere. |
| `{prefix}_polyprotein/{prefix}_<spec>_<peptide>.fasta` + `{prefix}_<spec>_peptides.tsv` | `polyprotein:` declared + HMM tier active | Mature peptides sliced from each rep's polyprotein CDS, one FASTA per peptide, plus an audit TSV. |
| `{prefix}_polyprotein/{prefix}_<spec>_polyprotein.fasta` | `polyprotein:` declared + HMM tier active | Unaligned **whole-polyprotein** FASTA — the entire parent CDS per rep. |
| `{prefix}_polyprotein/{prefix}_<spec>_polyprotein_tree.{xml,pdf,png}` (+ `_msa.fasta`, `_tree_id_map.tsv`) | `--per-protein-phylo` + `phylo.per_protein.whole_polyprotein_tree` | Whole-polyprotein tree; its phyloXML `<domain_architecture>` shows every HMM domain end-to-end. Off by default. |
| `{prefix}_representatives_protein.fasta` | when `alphabet_for_clustering: protein` (default) | The AA strings actually fed into the clusterer. |
| `{prefix}_taxonomic_report.txt` | every run | Per-rank diversity table across three stages: **pre-QC**, pre-clustering, representatives — so a whole genus/family wiped out by QC is visible. |
| `{prefix}_protein_taxonomic_report.txt` | any run with `cluster_protein` / `segment_markers` / `extra_protein` declared | Per-rank protein coverage + AA length statistics. |
| `{prefix}_nucleotide_taxonomic_report.txt` | every run | Per-rank NT length statistics: per-segment + `total` (segmented) or single `genome` column. |
| `{prefix}_polyprotein_taxonomic_report.txt` | `polyprotein:` declared + HMM tier active | Per-rank peptide coverage + AA length statistics. |
| `{prefix}_subtype_report.txt` / `.tsv` | only when the representatives span >1 viral subtype | Per-serotype distribution (e.g. influenza H5N1) before vs after clustering. |
| `{prefix}_<label>_report.txt` / `.tsv` (e.g. `_clade_report.txt`) | any run carrying an external label (`--annotate-field`, or the `custom` / `hybrid` selection field) | Every value of the label (each clade, each genotype) counted **pre-QC**, in the post-QC pool and among the representatives — so a clade removed entirely by QC is visible. |
| `{prefix}_*_taxonomic_report.tsv` | parallel to the matching `.txt` reports | Machine-readable tidy long-format companions (8-column schema). |
| `{prefix}_clustering.png` | only with `--plot` | Diagnostic scatter of the clustering. |
| `{prefix}_msa.fasta`, `_tree.xml`, `_tree_id_map.tsv` | only with `--phylo` | Alignment + annotated tree (phyloXML) + short-id↔accession map. |
| `{prefix}_tree.pdf`, `_tree.png` | `--phylo` (default; `phylo.pdf: true`) | Graphical tree figure (ladderized phylogram, taxonomy-coloured). On by default; `--no-pdf` disables. Emitted for *every* tree (`*_tree.pdf` / `*_tree.png`). Needs matplotlib (`[viz]`). |
| `{prefix}_tree.nwk` | `--phylo` **and** `phylo.newick: true` (or `--newick`) | Plain-text Newick. **Off by default** — the phyloXML is a topological superset. Same for every tree. |
| `{prefix}_partition.nex`, `_msa_<family>.fasta` | `--phylo`, protein + IQ-TREE | NEXUS partition file + per-family alignments (partitioned supermatrix). |
| `{prefix}_msa_untrimmed.fasta` | `--phylo` + `phylo.trimal.enabled` | Raw MAFFT alignment retained when trimAl trimming ran. |
| `{prefix}_taxonomy_review.tsv` | `--phylo` + `phylo.taxonomy_review.enabled` | Phylogeny-based taxonomy verdicts: blank ranks imputed, disagreeing ranks flagged. |
| `{prefix}_representative_*_corrected.tsv`, `_representative_*_proteins_corrected.fasta` | above + `write_corrected` | Copies with high-confidence imputed blanks filled (originals kept). |
| `{prefix}_iqtree_summary.txt` | `--phylo` + IQ-TREE | IQ-TREE ModelFinder report. |
| `{prefix}_iqtree_model.txt` | `--phylo` + IQ-TREE | Grep-friendly `<label>: <model>` sidecar, one line per partition. |
| `{prefix}_per_protein/` | only with `--per-protein-phylo` | One tree (MSA + phyloXML + id map + PDF/PNG; Newick opt-in) per marker; plus `_incongruence.tsv` of pairwise Robinson-Foulds distances. |
| `{prefix}_pre_cluster_tree.xml`, `_id_map.tsv` (+ `.pdf`/`.png`) | `--pre-cluster-tree` | Rough overview tree of every post-QC sequence; `[repr] ` prefix + `repseq:is_representative` boolean `<property>` on the leaves. |
| `{prefix}_extra_protein/` | `--per-protein-phylo` + `extra_protein:` declared | Accessory-protein trees (kept out of the incongruence table by design). |
| `{prefix}_per_segment/` | `--per-segment-phylo` (segmented only) | One **nucleotide** tree per declared segment, from the reps' raw per-segment NT. |
| `{prefix}_codon_tree.xml`, `_codon_tree_id_map.tsv`, `_codon_msa.fasta` (+ `.pdf`/`.png`; Newick opt-in) | `--codon-phylo` (non-segmented) | Codon-aware **nucleotide** tree: the protein alignment back-translated one codon per aligned residue, so its columns match the amino-acid tree's. |
| `{prefix}_codon_backtranslation.tsv` | `--codon-phylo` | One row per representative: frame, CDS coordinates, amino-acid identity, ambiguous and partial codons — or why no reading frame explained it. |
| `{prefix}_cds_nt.fasta`, `_codon_source_protein.fasta` | `--codon-phylo` | The located coding sequences (unaligned), and the protein-alignment rows that were back-translated. |
| `{prefix}_codon_partitions.nex` | `--codon-phylo` + `codon_tree.partition: codon_position` | NEXUS charsets for codon positions 1/2/3, so IQ-TREE fits one model per position. |
| `{prefix}_peptide_incongruence.tsv` | `--per-protein-phylo` + `per_protein.peptide_incongruence: true` | Pairwise Robinson-Foulds across the polyprotein peptide trees (plus the genome and codon trees), in `{prefix}_polyprotein/`. **Nested specs are not independent** — see below. |
| `{prefix}_msa_conservation.tsv` | any phylo step that wrote an MSA (default on) | One conservation number per alignment (JSD-to-background, Henikoff-weighted, gap-penalised). |
| `{prefix}_monophyly.tsv` | any phylo step that built a tree (always on) | Per-taxon monophyly status off every annotated `*_tree.xml`. |
| `{prefix}_segment_status_matrix.tsv` | whenever `_monophyly.tsv` is written | Cross-tree pivot of the monophyly report; `single_marker_break` localises which taxon breaks on which one marker tree (reassortment). |
| `{prefix}_flags.txt` | when any conflict table exists **or** a genus+ taxon or a label value (a clade) was eliminated by QC **or** a polyprotein-coverage wall is detected | Plain-English synthesis: taxa and clades eliminated by QC + polyprotein peptide-coverage walls + the conflict tables, one skimmable list. |
| `{prefix}_report.html` | any run with figures or a conflict table | Single-file HTML report: flags + embedded tree-figure gallery + output-file index. |
| `{prefix}_hmm_diagnostic.tsv` | HMM tier ran AND a spec declares `hmms:` | One row per (rep, marker spec, HMM profile): hit / best-E / coverage / cutoff / passing. |
| `{prefix}_summary.md` | every run | Auto-generated Methods-section starter (prose + numbers + tool citations), led by an "Analysis at a glance" table. |
| `{prefix}_config_repseq<ver>.yaml` | every run | Sanitized effective-config snapshot (every setting resolved, comments stripped, credentials blanked). Re-runnable as-is. |
| `{prefix}_lockfile.json` | every run | Machine-readable reproducibility record (rep IDs, accessions, post-run config, tool versions, input + HMM-DB sha256). Replayable via `repseq replay`. |

"Segmented + GenBank" means: segmented mode is on **and** the GenBank source
features are reachable (cached or fetched) so the per-isolate CDS list could be
built — true by default; falls away under `--no-resolve` or when
`segmented.use_genbank_metadata: false` and no protein QC ran.

The detailed sections below tell you what's in each file, what columns you'll
see, and what each is good for downstream.

### Sequence files (FASTA)

#### `{prefix}_representatives.fasta` — non-segmented mode

The main result for a non-segmented run: the selected representatives in
whatever alphabet you fed in. Header format matches the auto-detected input
format (NCBI, UniProt, or NCBI Virus). One record per representative. Use for:
the curated set, BLAST/DIAMOND database, downstream alignment.

#### `{prefix}_concatenated.fasta` — segmented mode

One record per **representative isolate**, with each isolate's segments joined
head-to-tail in the declared canonical order (`segmented.viruses.<v>.segments`,
e.g. `[L, M, S]`). Header is `>CONCAT|<isolate_id>|<acc1>|<acc2>|<acc3>`. Use
for: whole-isolate phylogenetics, gene-content overviews — anywhere you want
each isolate as a single entity.

#### `{prefix}_segment_<NAME>.fasta` — segmented mode

One file per expected segment (`_segment_L.fasta`, …). Each holds **only the
representative isolates' copies of that one segment**, with original headers
preserved. The per-isolate accessions are also listed in
`{prefix}_representative_isolates.tsv` under `accessions`, in segment order. Use
for: per-segment BLAST databases, one tree per segment (reassortment), per-segment
HMM builds.

#### `{prefix}_representative_isolate_proteins.fasta` *(segmented)* / `{prefix}_representative_sequence_proteins.fasta` *(non-segmented)*

Amino-acid FASTA covering **every annotated protein of every representative**,
reconstructed from the cached GenBank records (no extra network calls). Headers
carry NCBI-style bracket tags so each protein stays self-describing:

```
>NP_123456.1 [organism=Hantaan orthohantavirus] [ncbi_taxon_id=11599] \
   [species=Orthohantavirus hantanense] [genus=Orthohantavirus] \
   [family=Hantaviridae] [order=Elliovirales] [class=Bunyaviricetes] \
   [isolate=76-118] [segment=L] [host=Apodemus agrarius] \
   [country=South Korea] [collection_date=1976] [length=2151] \
   [parent=NC_005222.1]
```

Empty fields are omitted; bracket characters in values are scrubbed so
organism names like `Foo virus [strain X]` can't break the tag syntax. A
`[subtype=H5N1]` tag is added after `[host=...]` when the GenBank `/serotype`
qualifier is present, and a `[clade=2.3.4.4b]`-style tag after it for each
external label from
[`annotate.fields`](#carrying-a-clade-into-the-output-of-any-run---annotate-table)
(a label whose name collides with metadata the header already carries, such
as `host` from a `custom --field host` run, is dropped rather than
duplicated — and `annotate.fields` refuses such a column outright). **This is usually "the" output file for protein-centric
workflows** — pre-curated and pre-annotated, ready for BLAST/DIAMOND/HMMER/MMseqs2.

#### `{prefix}_per_protein_fasta/{prefix}_<family>.fasta` — one file per declared marker

Unaligned protein FASTA, one file per marker spec under
`clustering.cluster_protein` (non-segmented) or `segment_markers` /
`cluster_protein` (segmented). Each holds **one record per representative
carrying that marker** — the CDS that satisfied the marker's HMM (or the alias
chain if no `hmms:` is declared). When the marker declares a `length_aa`
range, only a CDS inside it qualifies, exactly as for clustering, so each record
is the protein that was actually clustered. `<family>` is the spec's `name:`
(e.g. `Spike`), else the single token (`Bunya_nucleocap`), else the first token
+ `_altN`; segment-prefixed in segmented mode (`M_Spike`).

Headers are **byte-identical** to the all-protein FASTA above, so a Spike record
in either file is the same string. Written on every run (independent of
`--per-protein-phylo`) so you always have the per-marker input FASTAs. Specs no
representative satisfies are skipped (no empty file); an HMM-off run against
HMM-only specs emits one stderr note.

#### `{prefix}_extra_protein_fasta/{prefix}_<name>.fasta` — when `extra_protein:` declares entries

The **accessory-protein** analogue of the per-protein FASTA: same bracket-tag
headers and the same HMM-then-alias selection. Two extra rules apply: alias-only
specs never take a CDS an HMM spec already selected, and an optional
`length_aa` range filters candidates. Every CDS left out by either rule is
listed on the console. Driven by `clustering.extra_protein:`
(non-segmented) or `virus.extra_protein:` (segmented). Filename uses the spec's
`name:` verbatim (no segment prefix; names must be unique). Sparse coverage is
expected, so unsatisfied specs are silently skipped. See
[Accessory proteins](#accessory-proteins-extra_protein).

#### `{prefix}_representatives_protein.fasta` — when `alphabet_for_clustering: protein` fired

The **AA strings fed into the clusterer** — the per-isolate marker concat
(segmented) or per-rep marker (non-segmented; the multi-marker concat when
`clustering.concatenate_markers: true`). A *diagnostic* for reproducing/auditing
the clustering input; not written for `alphabet_for_clustering: nucleotide`. For
a clean per-protein set use `_representative_*_proteins.fasta` or
`_per_protein_fasta/`.

### Spreadsheets (TSV)

All TSVs use a harmonised vocabulary: the canonical identifier column is always
`accession`; booleans are `TRUE`/`FALSE`; length columns carry their alphabet
(`length_nt`, `length_aa`, `segment_length_nt`, `total_length_nt`); taxonomic
ranks always appear in the same nine-rank ladder (`species`, `subgenus`, `genus`,
`subfamily`, `family`, `suborder`, `order`, `subclass`, `class`). Sub-ranks come
from the NCBI lineage and are commonly blank for viruses.

#### `{prefix}_representative_sequences.tsv` — non-segmented mode

One row per representative sequence. **Schema-identical to
`_representative_isolates.tsv`** so the same script reads both modes. Columns:

`isolate_id`, `isolate_id_source`, `organism`, `strain`, `host`, `subtype`,
`collection_date`, `country`, `n_segments`, `segments`, `accessions`,
`total_length_nt`, `is_refseq`, `is_reviewed`, `ncbi_taxon_id`, then the
nine-rank taxonomic ladder. (`subtype` is the viral serotype, e.g. `H5N1`, from
the GenBank `/serotype` qualifier.)

In non-segmented mode the isolate-only cells are blanked (`isolate_id`,
`isolate_id_source`, `n_segments`, `segments`) or remapped: `accessions` is the
single accession, `total_length_nt` is the sequence's NT length. Use
`_sequence_proteins.tsv` for per-CDS detail.

#### `{prefix}_representative_isolates.tsv` — segmented mode

One row per representative **isolate**. Columns:

`isolate_id`, `isolate_id_source`, `organism`, `strain`, `host`, `subtype`,
`collection_date`, `country`, `n_segments`, `segments` (comma-joined names in
concat order), `accessions` (comma-joined per-segment accessions in concat
order), `total_length_nt`, `is_refseq`, `is_reviewed`, `ncbi_taxon_id`, then the
nine-rank ladder.

`isolate_id_source` records where the `isolate_id` came from: `isolate` (GenBank
`/isolate` qualifier), `strain` (`/isolate` absent, `/strain` used as a fallback
grouping key — see [Strain-as-isolate fallback](#strain-as-isolate-fallback-and-collision-detection)),
or `regex` (header-regex fallback — typically `--no-resolve`, UniProt input, or
no accession). The per-sequence columns (`accession`, `segment`, `description`,
`molecule_type`, `length_nt`) are absent — they have no isolate-level meaning;
use `_isolate_proteins.tsv` for per-segment detail.

#### `{prefix}_isolate_proteins.tsv` — segmented mode (when proteins are reachable)

One row per **CDS** of every isolate that survived QC, whether or not it was
picked. Columns: `protein_id`, `product`, `length_aa`, `isolate_id`,
`isolate_id_source`, `segment`, `segment_length_nt`, `accession`,
`representative` (`TRUE` if the isolate made the final set), `hmmscan`, then the
nine-rank ladder. Use for: a full per-protein QC audit, and to join a downstream
hit back to its isolate.

#### `{prefix}_representative_isolate_proteins.tsv` — segmented mode (when proteins are reachable)

Same schema as `_isolate_proteins.tsv`, filtered to representative isolates only
(every row `representative=TRUE`).

#### `{prefix}_sequence_proteins.tsv` — non-segmented mode (when proteins are reachable)

The non-segmented counterpart of `_isolate_proteins.tsv`: one row per **CDS** of
every sequence that survived QC, **same column schema** so one script reads both
modes. The isolate-only columns are blanked; `segment_length_nt` holds the
parent sequence's NT length and `accession` is the parent accession.
`representative` is `TRUE` when the parent sequence ended up a representative.

#### `{prefix}_representative_sequence_proteins.tsv` — non-segmented mode (when proteins are reachable)

Row-filtered companion to `_sequence_proteins.tsv` (reps only). The
non-segmented analogue of `_representative_isolate_proteins.tsv`.

#### `{prefix}_clusters.tsv` — always

One row per cluster (the row shows the cluster's representative). Columns:

| Column | What it is |
| --- | --- |
| `cluster_id` | Stable cluster identifier. |
| `accession` | Accession of the representative. |
| `organism` | Representative's organism. |
| `cluster_size` | Total members (representative + others). |
| `is_refseq` / `is_reviewed` | Representative's quality flags. |
| `species_purity` / `species_distinct` | Fraction of populated species labels matching the most common one (1.000 = pure) and the count of distinct labels. |
| `genus_purity` / `genus_distinct` | Same at genus. **`genus_distinct > 1` is the actionable "threshold too lax for this stratum" signal.** |
| `host_purity` / `host_distinct` | Same against `/host` — flags cross-host contamination / mis-annotation. |
| `member_length_min` / `_max` / `_median` | NT-length distribution across members; a wide range can flag a length-outlier inclusion. |

Purity is computed over populated values only (a member with no resolved genus
doesn't count against genus purity). Blank purity (with `_distinct = 0`) means no
member carries a value at that rank. Use for: tracing which sequences clustered
together, or re-running selection with a different priority without re-clustering.

#### `{prefix}_group_counts.tsv` — always

One row per stratum. Columns: `stratified_by`, `stratum`,
`stratum_size_before`, `stratum_size_after`, `clustered` (did the
binary-search clusterer run?), `cutoff` (the identity threshold it settled on).
Clustering a stratum at its own `cutoff` reproduces `stratum_size_after`
clusters — except on an `--overflow trim` run, which adds a
`clusters_before_trim` column: clustering reproduces that many, and the
diversity sampler then pares them to `stratum_size_after`.

Every count in this file is **before any `force_select` pins**, which are
applied after clustering, so these rows can sum to fewer than the final
representative count; see `{prefix}_force_selected.tsv` for the difference.

When `clustering.diversity_curve_cutoffs` is non-empty (default
`[0.99, 0.95, 0.9, 0.8, 0.7]`), every clustered stratum also carries trailing
`n_clusters_<c>` columns — the cluster count at that fixed threshold. This is a
**diagnostic only** (selection is unaffected): it lets you read off how
conserved a group is. Cells are `NA` for cutoffs below the backend's identity
floor and empty for unclustered strata. **The fastest way to see where the
reduction happened.**

#### `{prefix}_qc_removed.tsv` — always

Every sequence dropped during cleaning, with the reason. Columns: `accession`,
`reason`. Typical reasons:

- `duplicate` — exact duplicate of another record
- `length:<n><[<>]<m>` — failed the whole-pool length filter (non-segmented)
- `segment_length:<seg>:<n><[<>]<m>` — failed per-segment length bounds (whole isolate dropped, so all its segments appear)
- `ambiguous_fraction:<f>>0.05` — too many `N`/`X`/ambiguous characters
- `annotation_keyword:<word>` — description contains a blacklisted keyword
- `protein_count:<n><[<>]<m>` — wrong number of annotated CDS
- `segmented_filter:could_not_identify_isolate_or_segment` — GenBank lookup and `isolate_regex` both failed
- `incomplete_isolate:missing_segments:<list>` — missing one or more expected segments
- `taxonomy_mismatch:<rank>` — segments of one isolate disagreed at the configured rank
- `strain_collision:<segment>` — distinct accessions shared a strain-derived isolate id (when `strain_collision_action: drop`)
- `hmm_failed:<seg>:<token>` — no CDS satisfied the marker's tokens (HMM-QC)
- `hmm_failed:record_not_retrieved` / `protein_count_record_not_retrieved` —
  the GenBank record was not retrieved on this run (see
  `_lookup_failures.tsv`). Says nothing about the record's annotation.
- `hmm_failed:no_annotated_proteins` (segmented: `hmm_failed:<seg>:no_annotated_proteins`)
  — the record annotates no proteins, so there was nothing to test. Not a
  marker failure.
- `marker_length:<seg>:<n>aa_below_<min>` (or `_above_<max>`) — the marker is
  outside its `length_aa` range, usually a partial record; the isolate's other
  segments appear as `marker_length_sibling:...`
- `marker_completeness:<seg>:no_met_start` — the marker's translation does not
  begin with methionine (5'-partial); siblings appear as
  `marker_completeness_sibling:...`. When an isolate fails both checks, its
  siblings name the length miss.

**Check this file first when more was dropped than expected.** Sort by `reason`
to see which filter did the damage; the same info is summarised in `_run.log`.

#### `{prefix}_overrides.tsv` — when a sequence was kept despite failing QC

The flip side of `_qc_removed.tsv`: every sequence rescued from a QC removal
stage. Columns: `id`, `stage`, `would_be_reason`, `kept_by`. `kept_by` is
`protect_qc` (the **force-keep** list) or `partial_records` (the checks that
listing a [partial-gene record](#keeping-partial-gene-records) waives). Only
written when at least one sequence was kept this way. See
[Sequences of special importance](#sequences-of-special-importance--overrides).

#### `{prefix}_force_selected.tsv` — when a sequence was force-selected

The selection-side audit for `overrides.force_select` / `--pin-ids`. Columns:
`id`, `action`, `detail`. `action` ∈ `elected_representative` (won its cluster),
`split_singleton` (split out because another pin won the same cluster),
`added_representative` (clustering had deselected it), `already_representative`,
or `unavailable` (no surviving sequence matched). Only written when at least one
sequence was pinned.

#### `{prefix}_excluded.tsv` — when a sequence was blocklisted

The input-blocklist audit for `overrides.exclude` / `--exclude-ids`. Columns:
`id`, `action`, `detail`. `action` ∈ `excluded` (a record dropped on load, with
`detail` naming the field it matched on) or `unavailable` (an exclude id that
matched no input sequence — a typo-catcher). Only written when at least one
record was excluded. See
[Excluding bad sequences](#excluding-bad-sequences).

#### `{prefix}_partial_records.tsv` — when a partial-gene record was listed

The audit for `overrides.partial_records` / `--partial-ids`. One row per
**listed** id, including the ones that never reached a tree — relaxed gating
admits a record, it does not promise a placement, and that difference must be
visible rather than inferred from a leaf count. Columns: `id`,
`found_in_input`, `selected_as_representative`, `n_trees`, `trees`
(`;`-separated), `min_coverage`, `allow_partial_architecture`, `qc_reason`,
`status`. In a segmented run the listed id is a segment's; its row reports
the trees that hold its isolate as a fragment.

| `status` | Meaning | What to do |
|---|---|---|
| `placed` | a leaf in at least one tree (see `trees`) | nothing |
| `no_tree` | a representative, but no tree's gene was covered by the fragment (or the tree for it failed) | check `{prefix}_hmm_diagnostic.tsv` for the fragment's `best_coverage` and lower `min_coverage` if the match is real |
| `no_tree_built` | a representative, in a run that built no tree | add `--phylo` / `--per-protein-phylo` |
| `not_representative` | survived QC but lost its cluster's representative slot | add the id to `overrides.force_select` (`--pin-ids`) — also reported as a stderr warning |
| `removed_by_qc` | a QC step removed it; `qc_reason` names the step | listing waives only the length, annotation-keyword, marker and HMM-coverage checks. To keep it regardless, add the id to `overrides.protect_qc` (`--protect-ids`). A pin does not help |
| `not_in_pool` | gone before clustering, with no QC reason recorded | usually an exact duplicate of another record |
| `not_in_input` | no input record matched the id | check the accession, and that the record is in the FASTA |

See [Keeping partial-gene records](#keeping-partial-gene-records).

#### `{prefix}_lookup_failures.tsv` — when a database lookup failed

Columns: `stage`, `id`, `error`. Lists every NCBI / UniProt lookup that did not
deliver:

- a **network failure** (rate limit, timeout, server error) that persisted
  through 3 attempts with a growing wait;
- a record NCBI **did not return**, or answered with a **different record** —
  usually a mistyped or withdrawn accession.

| `stage` | What was not retrieved | What happens to the record on this run |
|---|---|---|
| `metadata` | organism, taxonomy, host, date, country (`id` = accession) | no database taxonomy: it falls into an `Unknown` group in taxonomy-based modes |
| `taxonomy` | the record's ranked lineage (`id` = accession; the taxon id is in `error`) | organism known, but no ranks: also lands in `Unknown` |
| `genbank_record` | the GenBank record with its annotated proteins (`id` = accession) | no proteins to check, so protein-based QC removes it — with the reason `protein_count_record_not_retrieved` or `hmm_failed:record_not_retrieved`, never as "un-annotated" |
| `sequence` | the sequence itself (`repseq replay` only) | also listed in `_replay_missing.tsv` |

**If this file exists, the selection may differ from a clean run.** The same
warning is printed at the end of the run and written into `_summary.md`. These
lookups are not cached, so the fix is to run the same command again into a new
output directory; everything else comes from the cache. If a record is listed
again, check its accession. An identifier the metadata search does not
recognise at all is an answer ("not found"), not a failure, and is not listed.

After 5 requests in a row that cannot reach the service, repseq stops retrying
so an offline run fails fast. To work offline on purpose, use `--no-resolve`.

A FASTA header written `ACCESSION|description` (no space) is read as
`ACCESSION`. If that would give two records of one file the same id
(`MN908947.3|S` and `MN908947.3|N`), those records keep the whole text as
their id and are treated as having no accession; repseq says so on loading.

#### `{prefix}_group_assignments.tsv` — custom / hybrid modes

One row per isolate (segmented) or sequence (non-segmented) in the pool that
was grouped — one row per field for `hybrid`. Columns: `isolate_id` (blank in
non-segmented runs), `strain`, `accessions` (comma-joined segment accessions
for an isolate), `stratified_by` (the field), `value` (its label),
`matched_by`, `detail`, `stratum` (the same string as in `_group_counts.tsv`,
so the two files join), and `representative` (`TRUE`/`FALSE`, including
force-selected representatives).

`matched_by` says where the label came from: `table:accession`, `table:id`,
`table:isolate` or `table:strain` (the identifier that reached a
`--metadata-table` row), `attribute`, `taxonomy`, `header_regex`, `conflict`
(rows with different values — `detail` lists each one), or `none` (no label,
grouped as `Unknown`). For a table match `detail` names the identifier, e.g.
`PQ123456.1 (segment 4)`. Rows are sorted by stratum, representatives first.
See [Selecting per clade or genotype](#selecting-per-clade-or-genotype-metadata-tables).

#### `{prefix}_hmm_diagnostic.tsv` — when the HMM tier ran

One row per (representative, marker spec, individual HMM profile). Multidomain
tokens like `"CoV_S1--CoV_S2"` expand to one row per component HMM. Columns:

| Column | What it is |
| --- | --- |
| `isolate_id` / `accession` / `segment` | Identity of the rep (segment blank in non-segmented mode). |
| `spec_name` | The marker spec's `name:` (or its single token). |
| `profile` | One declared HMM profile from any token in the spec. |
| `hit` | `TRUE` if any CDS in scope hit this profile. |
| `best_dom_evalue` / `best_dom_score` / `best_coverage` | The lowest-E hit's stats (blank when `hit=FALSE`). |
| `ga_cutoff` | The profile's Pfam GA threshold (blank when none). |
| `cutoff_used` | `GA=<value>` when available, else `default_evalue=<value>`. |
| `passing` | `TRUE` if the best hit cleared BOTH the similarity and coverage gates. |

The **diagnostic that surfaces near-misses the binary gate hides** ("65 isolates
barely missed RdRP_4 at E=2e-5"). Sort by `passing`; group by `profile` to see
whether an HMM is too strict for your dataset.

### Run record

#### `{prefix}_run.log`

Plain-text record: version, date, exact command line, every active config
setting, per-step QC counts, the mode's results, and the output file list. Save
it with your data. The "QC SUMMARY" block also shows the per-segment
length-filter breakdown (`L too short : N`, …), so you can tell *which* segment
caused isolates to fall out. On a grouped run, a "PER-GROUP THRESHOLD SEARCH"
block lists every stratum whose representative count could not land on `-n`,
with the step it got stuck on — the same lines the console prints while the
run works, kept for after the scrollback is gone.

#### `{prefix}_config_repseq<ver>.yaml` — sanitized effective-config snapshot

A clean, shareable copy of the configuration the run actually used — written on
every run. Because repseq deep-merges your YAML over its built-in `DEFAULTS`,
this shows **every setting at the value it ran with**. Sanitized three ways:
comments stripped; credentials (`taxonomy.ncbi_email` / `ncbi_api_key`) blanked
to `null` (keys kept, so it's still valid); runtime state (any `_`-prefixed key)
dropped. The filename embeds the version (`cov_config_repseq0_82_2.yaml`), so a
directory of runs self-documents which version produced each. Re-loadable
verbatim: `repseq <mode> -c <this-file> -i <input>`.

#### `{prefix}_lockfile.json` — structured reproducibility record

Where `_summary.md` records *what was done* in prose, the lockfile records
*what came out* in JSON. Always written, with sorted keys.

```jsonc
{
  "schema_version": 1,
  "repseq_version": "0.82.2",
  "created_utc": "2026-06-07T12:00:00Z",
  "mode": "taxonomic1",
  "command": "repseq taxonomic1 ...",
  "python_version": "3.11.6",
  "config": { ... },                       // post-run config, credentials blanked
  "inputs": [{"path": "in.fasta", "sha256": "…", "size_bytes": 12345}],
  "tools": {"mafft": "v7.520", "iqtree2": "2.3.2", ...},
  "hmm_db": {"path": "...", "sha256": "...", "bundled": true, "n_profiles": 59},
  "representatives": [
    {"id": "AB1234", "kind": "sequence", "accession": "AB1234", "organism": "Virus X"},
    {"id": "CONCAT|iso1", "kind": "isolate", "isolate_id": "iso1",
     "organism": "Virus Y", "segment_accessions": {"L": "AB1", "M": "AB2", "S": "AB3"}}
  ]
}
```

Sequences are not embedded (`repseq replay` re-fetches them), and cluster
membership is not recorded (see `{prefix}_clusters.tsv`).

**Two identical runs give identical files.** Run the same command twice on the
same input and every output file is byte-for-byte the same, apart from the date
and time in the run log, `_summary.md` and the lockfile's `created_utc`.
Clusters and members are put into a fixed order (by sequence id) before use, so
thread count does not change record order, cluster numbering or tie-breaks.
Trees are not covered by this guarantee.

#### `repseq replay <lockfile.json>` — re-materialise the representatives

Reads a lockfile and re-emits the representative FASTAs into a fresh directory,
without re-running QC, clustering, or selection:

```bash
repseq replay run1/run1_lockfile.json -o replay_of_run1/
repseq replay run1/run1_lockfile.json -o replay_of_run1/ --rebuild-trees   # slower
```

It validates `schema_version` / `repseq_version` (major mismatch is a hard
error, minor a stderr note), verifies the HMM-DB sha256 if the original used the
HMM tier, re-fetches each accession from NCBI via the cache (source
`ncbi_nuc_seq`; for segmented reps fetches all segments and rebuilds the CONCAT),
re-emits the representative FASTAs, optionally rebuilds trees, and writes a short
`{prefix}_replay.md`. When NCBI can't return an accession, it **warns loudly and
continues with survivors** — the dropped accessions land in
`{prefix}_replay_missing.tsv`.

### Taxonomic reports

Plain-text reports that turn "what kind of diversity did I select?" into a
one-glance answer. Each `_*_taxonomic_report.txt` begins with a `#`-commented
provenance line (version, mode, dataset type, clustering substrate + tool, rep
count), so an isolated report is self-describing. The TSV companions carry the
same facts as rows.

#### `{prefix}_taxonomic_report.txt` — diversity across three stages

Per-rank counts of **distinct taxa** at three stages: **pre-QC** (the input),
**pre-clustering** (the post-QC pool) and **representatives**. A taxon wiped
out by QC shows a non-zero pre-QC cell and `0` in the other two.

- **Section 1:** the 9-rank ladder with the three columns.
- **Section 2:** per rank, the per-taxon breakdown sorted by pre-QC count,
  truncated to the top `output.protein_report.max_breakdown` (default 20). A
  genus-or-higher taxon that QC eliminated entirely is always listed, even past
  the cap. Blank rank values are excluded.

The pre-clustering and representatives columns count **isolates** (segmented)
or **sequences**. In segmented mode the pre-QC column counts raw input
**segments**, so across that boundary compare presence, not numbers. Under
`--no-resolve` there is no taxonomy, and the report has only the last two
columns.

A genus-or-higher taxon with zero post-QC survivors is also printed as a
console `WARNING` and listed in `{prefix}_flags.txt`.

#### `{prefix}_subtype_report.txt` / `.tsv` — serotype distribution

The same idea for the viral **serotype** (e.g. influenza `H5N1`, from the
GenBank `/serotype` qualifier). **Written only when the representatives carry
more than one subtype.** A coverage line says how many of the pool and of the
representatives carry a serotype at all; then a per-subtype table (count
before and after clustering, sorted by the before-count, truncated to the top
`output.protein_report.max_breakdown`). Counts are isolates (segmented) or
sequences. The `.tsv` uses the tidy schema below with `report=subtype`.

#### `{prefix}_<label>_report.txt` / `.tsv` — clade / genotype distribution

One report per **external label** — a column attached with `--annotate-field`
(see [Carrying a clade into the output of any run](#carrying-a-clade-into-the-output-of-any-run---annotate-table))
or the `custom` / `hybrid` selection field — named after the label:
`--field clade` writes `{prefix}_clade_report.txt` and `.tsv`. A label named
after a report repseq already writes (e.g. a column called `taxonomic`) gets a
`label_` prefix instead, so it can never overwrite that report. A field named
after metadata repseq already reports (`--field host`, `--field genus`) gets no
label report; that metadata has its own.

```
Label report: clade
Source: h5n1_HA_nextclade.tsv
Counting unit: isolates (pool = post-QC pool fed to selection, 17,206; reps = representatives, 160)
...
  clade         pre-QC      pool      reps
  ----------------------------------------
  2.3.4.4b       20826     15512         4
  2.3.2.1a         788       355         5
  ...
  2.1.3.2a          36         0         0   removed by QC (incomplete_isolate:missing_segments 32, marker_length 3, ...)
  2.3.3             28         0         0   removed by QC (segmented_filter:could_not_identify_isolate_or_segment 28)
  ----------------------------------------
  Unknown            -        37         5   no table row matched
```

- **Three columns.** *pre-QC* counts the rows of the label's table matched by
  at least one input record before any QC removal; *pool* is the post-QC pool;
  *reps* the representatives. *pool* and *reps* count isolates (segmented) or
  sequences, while *pre-QC* counts **table rows**, so compare presence across
  that boundary, not magnitudes.
- **Every value is listed** (no cap), sorted by pool count. `Unknown` (no table
  row matched) and `Conflict` (rows disagreed) sit below a rule.
- **"removed by QC"** marks a value that was in the input, has no post-QC
  member, and whose every matched input record is in the QC removal log; the
  most common removal reasons are shown beside it. It is also flagged in
  `{prefix}_flags.txt` and printed as a console `WARNING`.
- **"not in pool, not removed by QC"** marks a value that vanished although its
  records were not all removed: its isolates survived under another label
  (`Conflict`, or the isolate kept a different duplicate record of the segment
  than the one the table lists). No alarm is raised.
- **No pre-QC column.** Before QC, records are matched to the table by
  accession or id only. A table keyed by isolate name or strain cannot be
  matched that early; repseq detects this and withholds the column with a note
  rather than print undercounts. A label that does not come from a table has
  no pre-QC column either.

The `.tsv` uses the tidy schema below (`report=label`, `rank=<label>`,
`spec=_label`); `pool=pre_qc` rows appear only when the pre-QC column was
shown, and a value absent from the pool also carries `records_matched` /
`records_removed_by_qc`. The file name uses the label in lower case with
spaces and punctuation as `_` (`HA clade` → `{prefix}_ha_clade_report.txt`).

#### `{prefix}_protein_taxonomic_report.txt` — per-marker coverage + length

Per-rank tables for **each declared protein** (every `cluster_protein` /
`segment_markers` / `extra_protein` spec). For each rank from `subgenus` to
`class` (skipping `species`, dominated by annotation noise), four sub-tables:

1. **Coverage (post-QC pool)** — cells `<count> <pct>%`: how many in that taxon had a CDS satisfying the marker.
2. **Coverage (representatives)** — same, on the final set.
3. **Length statistics (post-QC pool)** — cells `min, max, median, Q3-Q1, n` (amino acids; Q3-Q1 = IQR; n = items contributing the length).
4. **Length statistics (representatives)** — same on the reps.

Marker columns are headed by the spec's `name:`; **cluster-driving markers carry
a trailing `*`** so you can tell load-bearing proteins from accessory ones. A
`== HMM marker architectures ==` block lists each HMM spec's token alternatives
(joined with `OR`) and the cutoff policy that gated it. Taxa are truncated by
member count (top `max_breakdown`) then sorted alphabetically. Use for: "is my
rep set still covering polymerase / glycoprotein / nucleocapsid across the
families I started with, and is the length distribution still sensible?"

#### `{prefix}_nucleotide_taxonomic_report.txt` — per-rank NT length

The nucleotide analogue: per-rank length-statistics tables on the input
nucleotide sequences. Two sub-tables per rank (post-QC pool, representatives) in
the same `min, max, median, Q3-Q1, n` format. Columns: **segmented** = one per
segment in configured order + a trailing **`total`** (sum per isolate);
**non-segmented** = a single **`genome`** column. Same rank scope and truncation
as the protein report. **No coverage tables** — every passing entity carries
every required nucleotide unit by construction (completeness QC guarantees it).
Use for: catching a rep set that's lost length distribution against the pool.

#### `{prefix}_polyprotein_taxonomic_report.txt` — per-peptide coverage + length

The **sliced-peptide analogue** of the protein report — emitted only when a
`polyprotein:` spec is declared and the HMM tier is active. One H2 section per
spec; columns are the spec's declared peptides in N→C order (a declared peptide
stays a column even at 0% coverage — itself an audit signal). Four sub-tables per
rank (same ladder, same truncation): coverage pool / coverage reps / peptide
length pool / peptide length reps. A `== Peptide architectures ==` block lists
each peptide's token alternatives and `cleavage_motif`. "Covered" counts peptides
with `status` `ok` or `overlap` (the same statuses that produce per-peptide FASTA
records). Use for: spotting genus-specific peptide loss (e.g. coronavirus NSP1
silently dropping out of one subgenus).

#### `{prefix}_*_taxonomic_report.tsv` — tidy long-format companions

Each of the four `.txt` reports has a **machine-readable tidy long-format TSV**
companion — one row per observation, no banners — designed for Excel pivot
tables, R (`readr` + `tidyr`), or pandas. All four share one 8-column schema, so
they concatenate and key on `report`:

| column | values |
| --- | --- |
| `report` | `diversity`, `protein`, `nucleotide`, `polyprotein`; also `subtype` and `label` for the subtype and label reports |
| `rank` | the 9 `_TAX_RANKS` (`subtype` / the label name in those two reports) |
| `pool` | `post_qc` or `reps`; `pre_qc` in the diversity report (when metadata was resolved) and in label reports that show the pre-QC column |
| `taxon` | taxon name at that rank (a subtype, a clade); `*ALL*` for rank-level diversity rows |
| `taxon_count` | items in that (rank, pool, taxon) cell — the denominator of coverage_pct |
| `spec` | marker / extra-protein name (cluster-driving carry `*`); `<polyprotein>:<peptide>`; `genome` / `<segment>` / `total`; `_diversity`; `_subtype`; `_label` |
| `metric` | `distinct_taxa`, `member_count`, `coverage_count`, `coverage_pct`, `length_min`, `length_max`, `length_median`, `length_iqr`, `length_n`; label reports add `records_matched` / `records_removed_by_qc` |
| `value` | numeric (integers as integers; percentages up to 4 decimals, trailing zeros trimmed) |

```r
library(tidyverse)
df <- read_tsv("coronavirus_protein_taxonomic_report.tsv")
df %>% filter(rank == "genus", pool == "reps", metric == "coverage_pct")
```
```python
import pandas as pd
df = pd.read_csv("coronavirus_polyprotein_taxonomic_report.tsv", sep="\t")
df.query("metric == 'length_median' and pool == 'reps'")
```

**Zero-coverage handling.** When a marker/peptide/segment is absent from a taxon
the row emits `coverage_count=0, coverage_pct=0, length_n=0` and **no other
length metrics** — empty distributions aren't fabricated. Filter on
`length_n > 0` before computing across-taxon length summaries. The architecture /
banner sections of the `.txt` reports are humans-only and have no TSV equivalent.

### Diagnostic plot

#### `{prefix}_clustering.png` — only if `--plot` is passed

Two-panel scatter of the clustered sequences (k-mer Jaccard distance):

- **Left** — every (sub)sampled sequence as a dot, coloured by genus.
- **Right** — the same dots, coloured by cluster, sized by cluster population,
  with faint lines from each member to its representative.

The embedding uses **UMAP** when `umap-learn` imports cleanly, else a numpy-only
**classical MDS** (PCoA) on the same distance matrix; the figure labels its axes
with whichever ran. Only `matplotlib` is required (`'.[viz]'`); the UMAP upgrade
is `'.[viz-umap]'`. Bounded by a default 2000-point subsample (representatives
always kept); skipped when the run produced no clusters (`global -n`).

### Phylogeny outputs

Written only with `--phylo`. The pipeline: short ids → MAFFT (`--auto`) →
*(optional)* trimAl → tree builder → rooting → LCA labels on internal nodes →
phyloXML. With `phylo.tool: auto`, **IQ-TREE** builds protein trees
(ModelFinder + UFBoot) and **FastTree** nucleotide trees (`-nt -gtr`); pin one
with `iqtree` or `fasttree`.

Options that apply to **every** tree of a run:

| Setting | Default | Effect |
| --- | --- | --- |
| `--verbose` | off | Stream the tools' live output (`[mafft]`, `[iqtree]`, `[fasttree]`). Otherwise each prints one start and one finish line. |
| `phylo.newick` / `--newick` | off | Keep the plain-text `*_tree.nwk` (short-id leaves). The phyloXML holds the same topology plus all annotation. |
| `phylo.pdf` / `--no-pdf` | on | Draw `*_tree.pdf` (vector) and `*_tree.png` (150 dpi) beside each `*_tree.xml`: a ladderized phylogram with taxonomy-coloured leaf labels and a legend, genus→family node labels, support values ≥ 50 and a provenance caption. Drawn from the phyloXML, so the colours match. Needs matplotlib (`[viz]`); skipped with a note if missing. |
| `--fast` | off | For preliminary runs: FastTree for every tree, MAFFT `--retree 1`, no trimAl, no partitioned supermatrix, midpoint rooting. Overrides the `phylo:` block in memory; `_summary.md` describes what ran. **Switch it off for the final run**, because these choices change topology. |

> **Fail-soft:** if MAFFT or the tree builder is missing, or fewer than 3
> representatives survived, the step is skipped with a stderr message and the
> rest of the run's outputs are still written. With fewer than 4 sequences
> IQ-TREE cannot bootstrap, so the tree is built without UFBoot.

##### Alignment trimming (trimAl, optional, off by default)

Set `phylo.trimal.enabled: true` to trim poorly aligned or gap-rich columns
with [trimAl](http://trimal.cgenomics.org/) before tree inference. `mode` is
the trimAl method (default `automated1`; also `gappyout`, `strict`,
`strictplus`, `nogaps`, `noallgaps`); `extra_args` is passed through for
threshold trimming (`["-gt", "0.8"]`). Per-protein trees have their own
`phylo.per_protein.trimal`.

When trimming runs, `{prefix}_msa.fasta` is the trimmed alignment and the raw
MAFFT output is kept as `{prefix}_msa_untrimmed.fasta`. In partitioned mode
each family is trimmed before concatenation. If trimAl is missing or removes
every column, repseq warns and builds on the untrimmed alignment. The trimAl
version and mode are recorded in the phyloXML `<description>`.

##### Partitioned supermatrix (default for protein + IQ-TREE)

For protein + IQ-TREE runs with at least two marker families, the genome tree
is built as a **partitioned supermatrix**: each marker family (one per `hmms:`
spec) is aligned separately, the alignments are joined column-wise, and
IQ-TREE fits one substitution model per partition. Unrelated proteins are
never aligned against each other and do not share a model. Otherwise the run
uses the single-alignment path. Settings under `phylo.partition`:

- `enabled` — default `true`.
- `linkage` — branch-length linkage: `proportional` (`-p`, default), `equal`
  (`-q`) or `unlinked` (`-Q`).
- `models` — optional model per family, keyed by family label
  (`{L_RdRP_4: "LG+G4", S_Bunya_nucleocap: "WAG+G4"}`). **All or nothing:** pin
  every family, or none. A partial list falls back to ModelFinder with a
  warning.

Extra outputs: `{prefix}_msa_<family>.fasta` per family and
`{prefix}_partition.nex`. `{prefix}_msa.fasta` is then the supermatrix.

#### `{prefix}_msa.fasta`

The alignment (the supermatrix in partitioned mode). Headers are
`>S0001 <label>`: the short id is the first token, safe for any phylogeny
tool, and the readable label (from `phylo.labeling.format` /
`segmented_format`) follows for alignment viewers.

#### `{prefix}_tree.xml` — the tree you'll usually open

phyloXML, ladderized, with:

- **Leaves:** a formatted `<name>`, a `<taxonomy>` block with the NCBI taxon
  id, a `<sequence>` block with accession and title, and one `repseq:`
  `<property>` per populated attribute (host, subtype, collection_date,
  country, strain, isolate_id, year, the 9-rank ladder, and each external
  label from
  [`annotate.fields`](#carrying-a-clade-into-the-output-of-any-run---annotate-table)).
- **Colours:** leaf labels are coloured by taxonomy (by genus by default) via
  `<property ref="style:font_color">`. One palette is shared by every tree of
  the run, so a genus has the same colour everywhere. Configure under
  `phylo.coloring`: `enabled`; one rank, or two (`[genus, subgenus]` shades
  each subgenus within its genus colour); `missing_color` for unresolved taxa;
  `saturation` / `value` (0–1, defaults `0.65` / `0.90`).
- **Internal nodes:** each annotated clade has a `<name>` and `<taxonomy>` with
  the LCA's name and rank (`min_rank=genus` by default). A taxon split across
  several clades is labelled on each.
- **Tree-level description:** a plain-English sentence saying what the tree is
  based on, then tool versions, the selected model, bootstrap settings and the
  rooting method used. The same facts are machine-readable as `<property>`
  elements: `repseq:tree_basis`, `repseq:analysis_mode`, `repseq:substrate`,
  `repseq:alphabet`, `repseq:leaf_unit`.
- **Support:** 0–100 integers (`ufboot` for IQ-TREE, `sh_like` for FastTree).

Opens in [Archaeopteryx](https://sites.google.com/view/aptxjs)
([source](https://github.com/cmzmasek/forester)), which uses all of this
annotation, and in any other phyloXML-aware viewer.

#### Other files

- `{prefix}_tree.pdf` / `.png` — the figure (see `phylo.pdf` above).
- `{prefix}_tree.nwk` — only with `phylo.newick`.
- `{prefix}_tree_id_map.tsv` — `short_id` ↔ `accession`.
- `{prefix}_iqtree_summary.txt` — IQ-TREE's ModelFinder report (model,
  log-likelihood, bootstrap settings). Only when IQ-TREE ran.
- `{prefix}_iqtree_model.txt` — the chosen model as one `<label>: <model>`
  line per partition (`GENOME: <model>` when unpartitioned). Also in the
  phyloXML description and `_summary.md`.

### Per-protein trees — `--per-protein-phylo`

Builds **one tree per declared HMM marker** (one per `hmms:` spec) with the
same pipeline as `--phylo`. A spec's tokens are alternatives (see
[Token notation](#token-notation)), so coronavirus Spike declared as
`["CoV_S1--CoV_S2", "bCoV_S1_N--bCoV_S1_RBD--CoV_S2"]` gives one tree spanning
every representative whose Spike matches either architecture. Comparing marker
trees reveals **incongruence**: an L-segment polymerase tree that disagrees
with an M-segment glycoprotein tree is the signature of **reassortment**,
which a concatenated genome tree hides.

MAFFT runs with `--auto`. For a publication run set
`phylo.per_protein.mafft.extra_args: ["--maxiterate", "1000", "--localpair"]`
(L-INS-i; slower).

Outputs go to `{prefix}_per_protein/`, one set per family. `<family>` is the
spec's `name:`, else its single token, else the first token + `_altN`, with a
segment prefix in segmented mode:

```
{prefix}_per_protein/
  Spike_msa.fasta
  Spike_tree.xml
  Spike_tree.pdf / .png
  Spike_tree_id_map.tsv
  S_Bunya_nucleocap_msa.fasta
  …
  {prefix}_incongruence.tsv
```

Differences from the genome tree's phyloXML:

- A leaf shows **only the CDS that fed that tree** as
  `<sequence type="protein">`. The `repseq:nuc_acc`, `repseq:protein_acc` and
  `repseq:protein_names` properties still describe the leaf's full gene
  content.
- That protein carries its **HMM domain architecture**, one `<domain>` per
  hit, with coordinates and the hit's E-value as `confidence`:

  ```xml
  <sequence type="protein">
    <accession source="ncbi">QHD43416</accession>
    <name>spike glycoprotein</name>
    <domain_architecture length="1273">
      <domain from="13" to="305" confidence="2e-40">CoV_S1</domain>
      <domain from="334" to="1273" confidence="1e-120">CoV_S2</domain>
    </domain_architecture>
  </sequence>
  ```

  Archaeopteryx draws these as domain boxes with an E-value slider, so *all*
  hits are written, not only those that passed repseq's cutoffs. Turn it off
  with `phylo.per_protein.domain_architecture: false`.

**Accessory-protein trees.** With
[`extra_protein:`](#accessory-proteins-extra_protein) declared, the same kind
of tree is written per accessory protein into `{prefix}_extra_protein/`. They
are sparse, so they are kept out of `_incongruence.tsv`.

> **Requirements:** the HMM tier must have run, and `mafft` plus a tree builder
> must be on `PATH`. A family carried by fewer than
> `phylo.per_protein.min_taxa` (default 3) representatives is skipped with a
> note.

#### `{prefix}_incongruence.tsv` — incongruence as a number

The **pairwise unrooted Robinson-Foulds (RF) distance** between every pair of
marker trees, plus the genome tree as `GENOME` when `--phylo` also ran:

| tree_a | tree_b | rf | norm_rf | n_common_taxa |
|--------|--------|----|---------|---------------|
| Spike  | N      | 4  | 0.3333  | 18            |
| Spike  | GENOME | 0  | 0.0000  | 21            |
| N      | GENOME | 4  | 0.2857  | 18            |

- **`rf`** — bipartitions that differ, scored on the **shared** taxa only.
  `0` = identical unrooted topology.
- **`norm_rf`** — `rf / 2·(n−3)`, comparable across pairs. `NA` with fewer
  than 4 shared taxa.
- **`n_common_taxa`** — representatives the pair has in common.

Turn it off with `phylo.per_protein.incongruence: false`.

### Per-segment NT trees — `--per-segment-phylo` (segmented only)

One **nucleotide** tree per declared segment, from each representative
isolate's raw segment sequence, written to `{prefix}_per_segment/`
(`<segment>_msa.fasta`, `<segment>_tree.xml`, `<segment>_tree_id_map.tsv`,
figures). Reassortment can show at the segment level without appearing in any
single marker tree, since a marker is one CDS within a segment. Uses the same
settings, rooting, colours and `min_taxa` as the other trees. On a
non-segmented run it prints a note and does nothing.

### Codon-aware NT tree — `--codon-phylo` (non-segmented)

A run that clusters on protein builds its trees from amino acids, so
synonymous change never reaches a tree. `--codon-phylo` adds a nucleotide
tree, `{prefix}_codon_tree.xml`, built from the coding sequence.

It does **not** align nucleotides. It **back-translates** the protein
alignment `--phylo` already built, one codon per aligned residue, so the
nucleotide tree rests on the protein alignment and not on a second one. A
disagreement between the two trees is then a result, not an artefact of two
alignments.

It needs a `--phylo` alignment of **one protein per representative**. It is
skipped, with a message saying why, when `--phylo` built a partitioned
supermatrix of several markers (set `phylo.partition.enabled: false`, or
declare one marker) and when the run clusters on nucleotides.

```yaml
phylo:
  tool: auto          # keep auto or iqtree (see below)
  trimal: {enabled: true}
  codon_tree:
    enabled: true     # or pass --codon-phylo
    partition: codon_position   # one model per codon position
    min_aa_identity: 1.0
```

- **Trimming.** With `phylo.trimal.enabled`, trimAl trims the protein
  alignment and carries the same columns to the codons (`trimal -backtrans`).
  If trimAl cannot be used for that step, repseq back-translates in Python,
  which keeps **every** column, so the codon tree is then *not* column-matched
  to the trimmed protein tree. trimAl also chooses its columns from the rows
  it is given: when a representative has no located coding sequence, the
  columns are not guaranteed to be the protein tree's, and repseq says so
  instead of claiming a match. The run log, the phyloXML `<description>` and
  `_summary.md` all name the path that actually ran.
- **Partition.** `partition: codon_position` writes three NEXUS charsets and
  IQ-TREE fits a model to each. The fitted models are in
  `{prefix}_codon_iqtree_model.txt`; the `Partition-specific rates:` line in
  `{prefix}_codon_iqtree_summary.txt` is a cheap saturation check. If the
  third position runs far faster than the first two with almost no invariant
  sites, synonymous sites are saturated at this depth: read the codon tree
  within species only. This depends on how wide the panel is, so check it on
  every run.
- **`phylo.tool`.** A partitioned model needs IQ-TREE, so under `tool: auto`
  the codon tree uses IQ-TREE (and says so) although nucleotide trees normally
  use FastTree. With `tool: fasttree` pinned, the tree is built without the
  partition and a warning says so.
- **Where the coding sequence comes from.** The cached GenBank records hold
  translations but no coordinates, so repseq translates each genome in all
  three frames and matches the deposited translation back onto it. Each
  representative's outcome is in `{prefix}_codon_backtranslation.tsv` (frame,
  coordinates, identity, ambiguous residues, partial final codon). With
  `min_aa_identity: 1.0` (default) a record no frame explains exactly is
  reported there and left out of the tree. Positions where either side is
  `X`/`B`/`Z`/`J` are not compared. Only the deposited strand is searched; a
  marker encoded on the complementary strand (ambisense genomes) is named as
  such in the table, and `allow_reverse_complement: true` includes it.
- **Not a marker tree.** The codon tree is the genome tree's own gene read as
  nucleotides, so `{prefix}_segment_status_matrix.tsv` and the reassortment
  flags leave it out; its rows are still in `{prefix}_monophyly.tsv`.

Needs `--phylo` and at least 3 representatives with a locatable CDS.
Non-segmented only (segmented runs have `--per-segment-phylo`), and skipped
under `clustering.concatenate_markers`, where there is no single coding
sequence. Soft-fails like the other tree steps.

#### Outgroup rooting

Set `phylo.rooting.method: outgroup` and name the outgroup by accession or taxon:

```yaml
phylo:
  rooting:
    method: outgroup
    outgroup: "AB123456"
    # …or a list (rooted at the MRCA of all matching leaves):
    # outgroup: ["AB123456", "CD789012"]
    # …or a whole clade by taxonomy rank:
    # outgroup_rank: {family: "Hantaviridae"}
```

Matching is case-insensitive against each representative's `accession`, `id`
or `isolate_id`. `outgroup` and `outgroup_rank` are combined. If nothing
matches, the tree is rooted at its midpoint with a stderr note.

The default is `method: auto` (taxonomy → MAD → midpoint); the other values are
`taxonomy`, `mad`, `midpoint` and `none`.

### Pre-cluster overview tree — `--pre-cluster-tree`

A rough tree over **every post-QC sequence**, to show where the
representatives sit within the whole pool. Representative leaves have a
`[repr] ` name prefix, and every leaf carries a `repseq:is_representative`
`<property>` (`true` / `false`) that a viewer can filter or colour by. Enable
with `--pre-cluster-tree` or `phylo.pre_cluster_tree.enabled: true`.

Built for speed: MAFFT `--retree 1`, FastTree, midpoint rooting, no LCA labels,
trimming or bootstrap. The alphabet follows
`clustering.alphabet_for_clustering`; in segmented mode the leaves are whole
isolates.

- **`max_leaves`** (default 5000): above it, all representatives are kept and
  the rest is randomly subsampled. FastTree memory grows roughly linearly
  with leaf count (about 1.7 GB at 1,000 protein leaves), so the cap keeps a
  large run near 7 GB. `0` removes the cap.
- **`parttree_threshold`** (default 10000): at or above this many leaves,
  which only happens uncapped, MAFFT switches to `--retree 2 --parttree`.

Outputs: `{prefix}_pre_cluster_tree.xml`, `.pdf` / `.png`,
`{prefix}_pre_cluster_tree_id_map.tsv` (`short_id`, `accession`, `is_rep`),
and `.nwk` with `phylo.newick`. The alignment is not kept.

### One conservation number per MSA — `{prefix}_msa_conservation.tsv`

After the tree steps, repseq scores every `*_msa*.fasta` in the output
directory, one row per alignment. On by default
(`phylo.conservation.enabled`); it cannot affect a tree, and nothing is written
if no alignment exists.

**The metric** is the mean per-column **Jensen-Shannon divergence to a residue
background** (Capra & Singh 2007), with **Henikoff position-based sequence
weights** (so a clade of near-identical sequences does not read as conserved)
and a **gap penalty** (each column's score is multiplied by
`1 − weighted_gap_fraction`).

Reading it: `~0` looks like background; `~0.6–0.8` is typical for a real
protein family. **The ceiling is not 1:** a perfectly conserved column scores
about 0.85–0.95 for protein and about 0.55 for nucleotide, depending on how
rare the conserved residue is. Compare scores only within one alphabet.

**Columns:** `msa` (path relative to the output dir), `role` (`genome` /
`codon` / `partition_family` / `marker` / `extra_protein` / `peptide` /
`segment_nt`), `label`, `alphabet` (`protein` / `nucleotide`), `trimmed`
(`TRUE` only when trimAl trimmed *this* alignment), `n_seqs`, `n_sites`, `mean_conservation`
(all columns), `mean_conservation_core` (columns ≥ 50 % non-gap, without the
gap penalty).

References: Capra & Singh (2007) *Bioinformatics* 23:1875,
doi:[10.1093/bioinformatics/btm270](https://doi.org/10.1093/bioinformatics/btm270);
Henikoff & Henikoff (1994) *J Mol Biol* 243:574,
doi:[10.1016/0022-2836(94)90032-9](https://doi.org/10.1016/0022-2836(94)90032-9);
Valdar (2002) *Proteins* 48:227,
doi:[10.1002/prot.10146](https://doi.org/10.1002/prot.10146).

### Per-taxon monophyly — `{prefix}_monophyly.tsv`

For **every tree a run builds**, repseq classifies how each taxon at each rank
sits on the rooted tree. Always on; written when at least one tree exists.

| Status | Meaning |
| --- | --- |
| `monophyletic` | the members form exactly one clade |
| `paraphyletic` | not monophyletic, and the foreign leaves inside the members' MRCA form **one** clade |
| `polyphyletic` | not monophyletic, and the foreign leaves form **two or more** clades |

- **Only classified leaves count.** A leaf with no genus is neither member nor
  intruder when genus is assessed. Taxa with fewer than two classified leaves
  are omitted.
- **Support-aware.** Branches with support below `phylo.monophyly.min_support`
  (default 70) are collapsed first, so only well-supported non-monophyly is
  reported. `0` trusts every branch.
- **Ranks:** subgenus → class. Species labels are noisy, so species rows are
  opt-in (`phylo.monophyly.include_species: true`); that is the rank where
  intra-genus reassortment and most misannotation show.
- **The para/poly split is a convention**, keyed on `intruder_clusters` (1 →
  paraphyletic, ≥ 2 → polyphyletic). The monophyletic-or-not call is exact.

A taxon monophyletic on the genome tree but **not** on a marker tree is the
per-marker reassortment / recombination signal.

**Non-rank groupings — `phylo.monophyly.extra_keys`.** Rank rows say nothing
when the taxonomy is flat. A global influenza A run is **one species**, so
every rank row is trivially monophyletic, yet influenza reassorts between
**subtypes** and **HA clades**. Name those groupings and each is assessed like
a rank (listed above the real ranks):

```yaml
phylo:
  monophyly:
    extra_keys: [subtype]      # any serotyped virus; needs no extra input
    # extra_keys: [clade]      # with annotate.fields: [clade]
```

A key is any `repseq:<name>` leaf property: a label from
[`annotate.fields`](#carrying-a-clade-into-the-output-of-any-run---annotate-table)
or metadata repseq always writes (`subtype`, `host`, `country`). A key that
matches no leaf is reported by name, with a suggestion. **An empty
segment-status matrix does not mean "no reassortment"**: check the distinct
taxa per rank, and set this key.

**Columns:** `tree` (path relative to the output dir), `rank`, `taxon`,
`n_leaves` (classified members), `status`, `n_clusters` (separate in-group
blocks), `n_intruders` (foreign classified leaves in the MRCA span),
`intruder_clusters`, `intruder_taxa` (`;`-joined), `min_support`.

### Segment-status matrix — `{prefix}_segment_status_matrix.tsv`

A pivot of `_monophyly.tsv` with one row per (rank, taxon), answering *which
taxon breaks on which tree*.

The key column is **`single_marker_break`**: the one marker tree a taxon
breaks on, filled **only** when the taxon is monophyletic on the genome tree
and broken on exactly that one tree. Rows with a value sort first. Other
columns: `n_leaves`, `n_trees` (trees that assessed the taxon), `n_nonmono`,
`genome_status` (blank without a genome tree), `nonmono_trees` (`;`-joined).

### Plain-English flags — `{prefix}_flags.txt`

One skimmable list of what the other tables found, so you need not join TSVs
by hand:

- **Taxa eliminated by QC** — a genus-or-higher taxon in the input with zero
  survivors. Usually a QC gate (often an HMM marker) does not cover it; see
  `_qc_removed.tsv`. Also a console `WARNING`.
- **Labelled groups removed by QC** — the same for an external label (a clade,
  a genotype) whose every matched input record was removed. Also a console
  `WARNING`.
- **Polyprotein peptide-coverage walls** — a clade whose peptides are almost
  all at **exactly 0 %** coverage under its best-matching spec, meaning the
  peptide profiles do not cover that clade. Also a console `WARNING`.
  Thresholds: `output.polyprotein_report.wall_warning` (`enabled`, `rank` =
  genus, `wall_fraction` = 0.6, `min_reps` = 3). Sparse but non-zero coverage
  is not flagged; read `coverage_pct` in the report for that.
- **Reassortment / recombination signals** — taxa monophyletic on the genome
  tree but broken on a marker tree, and marker-tree pairs with normalised RF
  ≥ 0.2.
- **Taxonomy ↔ tree conflicts** — taxa para- or polyphyletic on the genome
  tree.
- **Per-isolate taxonomy conflicts** — from the taxonomy review, when it ran.

The first three need no tree, so they fire on a plain clustering run too. A
clean run that has conflict tables gets a `No flags raised ✓` file. The flags
are heuristics; the source tables are authoritative.

### One-page HTML report — `{prefix}_report.html`

One self-contained HTML file: the flags, a gallery of every tree figure, and
an index of all output files. No extra dependency.

---

## Cleaning (QC) — what gets dropped and how to control it

Cleaning settings live under `qc:`. Every drop is logged in
`{prefix}_qc_removed.tsv` with its reason.

```yaml
qc:
  remove_duplicates: true        # drop byte-identical sequences (keeps the curated copy)

  length_filter:
    mode: median_percent         # judge length relative to the dataset's median…
    min_percent: 50              #   …drop anything shorter than 50% of the median
    # max_percent: 200           #   …optionally also drop anything over 200%
    # ── or ──
    # mode: min_max              # judge length against fixed numbers instead
    # min_length: 1000
    # max_length: 20000

  ambiguous_threshold: 0.05      # drop sequences that are >5% N / X / other ambiguous letters

  annotation_filter:
    enabled: true
    keywords: ["MAG:", synthetic, partial, hypothetical, fragment, uncultured, ...]
    # any sequence whose description contains one of these words is dropped

  protein_annotation:            # optional, see below
    enabled: false
  protein_quality:               # optional, see below
    enabled: false
  marker_completeness:
    require_met_start: false     # see "Marker 5'-completeness"
```

- **`median_percent` is wrong for a mixed file** (several genes, or genomes
  plus single genes): the median is meaningless there. Use `min_max`.
- **Segmented mode skips the whole-file length filter** and uses per-segment
  bounds (`segmented.viruses.<v>.segment_lengths`). The QC summary breaks the
  drops down per segment.
- **Segmented mode adds a taxonomy-consistency check:** an isolate whose
  segments resolve to different taxa at `segmented.taxonomy_consistency.rank`
  (default `species`) is dropped. Blank labels are ignored. `enabled: false`
  turns it off.
- **Segmented mode flags strain-as-isolate collisions;** see
  [Strain-as-isolate fallback](#strain-as-isolate-fallback-and-collision-detection).

### Optional protein checks

Both need the GenBank records (fetched in batches, cached) and are skipped
under `--no-resolve`.

**Protein-annotation QC** drops records with the wrong **number** of annotated
CDSs:

```yaml
qc:
  protein_annotation:
    enabled: true
    min_proteins: 1     # drop any record with fewer annotated proteins than this

segmented:
  viruses:
    influenza_a:
      expected_proteins_per_segment:
        HA: 1
        M:  2           # M1 + M2
        PB1: [1, 2]     # a list means "any of these"
```

**Protein-quality QC** drops records with an unusable **translation**: a CDS
counts as bad when more than `max_bad_fraction` of it is `X`/`B`/`Z`/`J`. One
bad CDS drops the record, or the whole isolate in segmented mode.

```yaml
qc:
  protein_quality:
    enabled: true
    max_bad_fraction: 0.05
```

---

## Sequences of special importance — `overrides`

Some records must be handled specially: a type strain, a vaccine reference, a
genome reviewers will look for by name. `overrides` offers four tools:

| Tool | Config | Command line | Effect |
| --- | --- | --- | --- |
| **Force-keep** | `protect_qc` | `--protect-ids FILE` | Listed sequences pass the QC stages they would fail. |
| **Force-select** | `force_select` | `--pin-ids FILE` | Listed sequences appear among the representatives. |
| **Exclude** | `exclude` | `--exclude-ids FILE` | Listed sequences are removed from the input. |
| **Partial records** | `partial_records` | `--partial-ids FILE` | Listed gene fragments are admitted to the HMM tier. |

Force-keep and force-select share one id list; `exclude` and
`partial_records` each have their own. Every file has one id per line (`#`
comments and blank lines ignored) and is combined with the ids in the config.

```yaml
overrides:
  ids: ["NC_045512.2", "MN908947"]   # accessions (or isolate_ids, segmented)
  ids_file: vip.txt                  # and/or a file, one id per line
  protect_qc: true                   # survive QC
  protect_stages: all                # or a subset (see below)
  force_select: true                 # appear in the representatives
```

```bash
repseq global -c my_config.yaml -i seqs.fasta -T 0.9 \
    --protect-ids vip.txt --pin-ids vip.txt
```

- **Matching** is by `accession` (non-segmented) or `isolate_id` (segmented),
  ignoring case and version: `NC_045512` matches `NC_045512.2`. The early QC
  stages (`ambiguous`, `annotation`) run before `isolate_id` is known, so they
  match on accession only.
- **`protect_stages`** is `all` or a list from: `duplicates`, `length`,
  `ambiguous`, `annotation`, `protein_count`, `taxonomy_consistency`,
  `protein_quality`, `hmm`, `marker_quality`. `length` is the nucleotide
  length filter. `marker_quality` covers both marker checks, the
  [length range](#marker-protein-length-ranges-length_aa) and the
  [5'-completeness requirement](#marker-5-completeness-require_met_start); a
  record protected from it keeps its real protein in clustering, FASTAs and
  trees. A record protected from `hmm` whose marker the profile does not
  recognise is clustered on its longest protein (under `concatenate_markers`,
  on the markers that are recognised).
- **A missing segment cannot be protected.** A protected isolate lacking a
  segment is still dropped, with a message saying so.
- **Force-select needs force-keep for a hard guarantee.** `force_select` can
  only promote a sequence that survived QC, so enable both for a record QC
  would drop.
- **Audited.** Force-kept records (and why each would have been removed) go to
  `{prefix}_overrides.tsv`, force-select actions to
  `{prefix}_force_selected.tsv`; both are summarised in `{prefix}_summary.md`.

### How force-select decides (the hybrid policy)

After clustering, each pinned sequence enters the representatives by the rule
that disturbs the rest of the selection least:

- **Wins its cluster** — it replaces that cluster's representative, which
  becomes an ordinary member.
- **Splits on collision** — if several pins share a cluster, the best one
  takes the slot and the others become singleton clusters.
- **Added as a singleton** — a pin that clustering left out entirely (the
  `global -n` path) is appended.
- **Unavailable** — a pin no surviving sequence matched is reported with a
  warning.

Force-select runs after clustering, so `{prefix}_group_counts.tsv` can sum to
fewer than the final representative count.

### Excluding bad sequences

A **blocklist** for records you know are bad (chimeric, mislabelled,
contaminated). They are dropped as the FASTA is read, before any lookup, as if
deleted from the input file, and appear in no QC counter.

```yaml
overrides:
  exclude:
    enabled: true
    ids: ["KJ642623.1"]
    ids_file: bad.txt
```

```bash
repseq global -c my_config.yaml -i seqs.fasta -T 0.9 --exclude-ids bad.txt
```

- **Matching** is by `accession` or `id` only (ignoring case and version), not
  `isolate_id`, which is not yet known at that point.
- Listing an id under both `exclude` and `protect_qc` / `force_select` is a
  **hard error**.
- Every dropped record goes to `{prefix}_excluded.tsv`; an id that matched
  nothing is listed there as `unavailable`, with a warning.

### Keeping partial-gene records

Sometimes the only sequence for an important case is a **fragment of one
gene**: an N-gene amplicon, an nsp12 fragment from an outbreak report. The HMM
tier rejects such a record because it is short: its score is usually well
above the cutoff, but it covers less of the profile than
`hmm.relative_length_cutoff` (default `0.5`) requires, and a fragment of a
multidomain marker reaches only some of the token's domains.

`overrides.partial_records` relaxes those two things **for the listed records
only**. Every other record is gated exactly as before. Selection can still
shift slightly: the listed records join the pool that is clustered, and
that can move a borderline sequence into or out of a cluster (adding 7
fragments to an 803-genome run at identity 1.0 turned one cluster member into
a representative of its own).

```yaml
overrides:
  partial_records:
    ids: ["PZ019078.1", "QB437777.1"]
    ids_file: fragments.txt
    min_coverage: 0.15                  # fraction of the HMM model a hit must span
    allow_partial_architecture: true    # a subset of a multidomain token is enough
    min_peptides_hit: 1                 # relaxed polyprotein parent-CDS floor
```

```bash
repseq global -c my_config.yaml -i seqs.fasta -T 0.9 --partial-ids fragments.txt
```

- **Only shortness is forgiven.** The score gate (the profile's `GA` cutoff,
  else `hmm.default_evalue`) is unchanged. Choose `min_coverage` from the
  data: set it just below the `best_coverage` the fragments reach in
  `{prefix}_hmm_diagnostic.tsv`.
- **Order is still enforced.** With `allow_partial_architecture`, a token
  `A--B--C` is satisfied by a subset of its HMMs, but the domains present must
  still be in N→C order.
- **Listing also waives** the length filters (genome, and per segment), the
  annotation-keyword filter (a GenBank title saying "partial cds" would
  otherwise remove the record) and both marker-quality checks for that
  record, since a fragment fails them by construction. The same goes for the
  `length_aa` and Met-start restrictions on its `extra_protein` picks. Every
  other QC step still applies; `{prefix}_overrides.tsv` lists what was waived
  (`kept_by` = `partial_records`).
- **Segmented runs: per segment.** An isolate with one partial segment is
  treated as a fragment only in the trees built from that segment (and in the
  whole-isolate tree). In the other segments' trees it is an ordinary leaf.
- **Fitted onto the alignment, not mixed into it.** Full-length members are
  aligned (and trimmed, if trimming is on) first; the fragments are then
  added with `mafft --addfragments --keeplength`. The full-length rows are
  therefore identical to those of a run without the fragments, and that
  alignment is kept as `{prefix}_msa_backbone.fasta`. Tree inference is not
  constrained. One cost: an insertion that only a fragment carries gets no
  column and is dropped from that fragment's row. To check, compare a
  fragment's ungapped length in `{prefix}_msa.fasta` with its length in
  `{prefix}_fragments.fasta`.
- **Marked.** The leaf name is prefixed `[partial] `, the leaf carries a
  `repseq:partial_match` property, and its protein FASTA header carries
  `[partial_match=true]`. The `--pre-cluster-tree` overview marks them the
  same way, but aligns them together with everything else (it is a rough
  single-pass tree with no alignment to protect).
- **Left out of three analyses.** Partial rows are excluded from
  `{prefix}_msa_conservation.tsv` (a mostly-gap row would read as
  variability) and from `{prefix}_monophyly.tsv` (a record present in one
  tree only would fake a `single_marker_break`), and `--codon-phylo` skips
  them. `{prefix}_incongruence.tsv` compares shared taxa only and needs no
  special handling.
- **A token naming one profile twice** (`Rhv--Rhv`) is satisfied by a
  fragment carrying one copy.
- **Admission is not selection.** If a full-length sequence wins the
  fragment's cluster, the fragment reaches no output; repseq warns and records
  `not_representative`. To guarantee its presence, also list the id under
  `force_select` (`--pin-ids`).
- **Audited.** `{prefix}_partial_records.tsv` has one row per listed id.
  Listing an id under both `partial_records` and `exclude` is a hard error.

---

## Segmented viruses (influenza, etc.)

NCBI gives one FASTA record per genome segment, so an isolate is spread over
several records. `repseq` puts them back together:

1. **Group records by isolate**, from the `/isolate` (or `/strain`) qualifier
   of each GenBank record.
2. **Identify each record's segment**, from the `/segment` qualifier, or by
   name, number or an alias you define (`hemagglutinin` → `HA`).
3. **Keep only complete isolates.**
4. **(Optional) length-check each segment.**
5. **Concatenate** each isolate's segments, so selection runs on whole
   isolates.

Turn it on with `--segmented` (or `enabled: true`):

```yaml
segmented:
  enabled: false
  virus: influenza_a              # which entry below to use
  use_genbank_metadata: true      # false: rely on isolate_regex for every record
  viruses:
    influenza_a:
      expected_segments: 8
      segments: [PB2, PB1, PA, HA, NP, NA, M, NS]   # canonical order
      isolate_regex: "(?P<isolate>[AB]/[^/(\\s]+/[^/(\\s]+/[^/(\\s]+/\\d{4})"
      segment_aliases:            # optional: words in headers that mean a segment
        HA: [hemagglutinin]
        NA: [neuraminidase]
        NP: [nucleoprotein, "nucleocapsid protein"]
      segment_lengths:            # optional: drop an isolate if a segment is out of range
        HA: {min: 1600, max: 1800}
        NS: {min: 800,  max: 1000}
```

`config/examples/influenza_a.yaml` is a complete, commented example.

`isolate_regex` is the **fallback** for sequences without an NCBI accession
(e.g. UniProt) or whose record lacks the qualifier. It must capture the
isolate as a group named `isolate`, or as the first group.

### Strain-as-isolate fallback and collision detection

When a record has `/strain` but no `/isolate`, repseq groups on the strain
value; otherwise strain-only records would drop out of segmented mode. The
`isolate_id_source` column of `_representative_isolates.tsv` and
`_isolate_proteins.tsv` says where each id came from: `isolate`, `strain` or
`regex`.

**The risk is over-merging:** independent samples deposited under one strain
name would be grouped as one isolate. repseq therefore reports every
`(isolate_id, segment)` pair where two or more accessions share a
strain-derived id:

```
  Strain-collision check: found 2 (isolate, segment) pair(s) where /strain is shared across distinct accessions.
    isolate 'L99' segment 'S': 3 accessions (ACC1, ACC2, ACC3)
    isolate 'M77' segment 'L': 2 accessions (ACC4, ACC5)
    Action: warn (no records dropped). Set segmented.strain_collision_action: drop to remove them.
```

With the default `warn`, the longest accession per segment is kept. With
`segmented.strain_collision_action: drop`, every accession involved is
removed (reason `strain_collision:<segment>` in `_qc_removed.tsv`).

---

## Phylogeny-based taxonomy review (`phylo.taxonomy_review`)

Many viral records have **missing** taxonomy (a blank genus) or a **stale**
label. Once `--phylo` has built a well-supported tree, a representative nested
inside a strongly supported, taxonomically pure clade very likely belongs to
its neighbours' taxon. Off by default:

```yaml
phylo:
  taxonomy_review:
    enabled: true
    ranks: [family, genus, subgenus]   # coarse→fine; species omitted on purpose
    min_support: 90        # enclosing-clade branch support (0-100)
    min_purity: 0.9        # fraction of labelled neighbours agreeing
    min_agreeing: 3        # min labelled neighbours backing the call
    require_refseq_anchor: true
    write_corrected: true
```

For each representative and rank, it finds the smallest enclosing clade that
clears those gates, then **imputes** a blank rank from the clade's majority
value, or **flags** a populated rank that disagrees (never changed
automatically). Imputations are kept consistent across ranks, and confidence
is tiered (high / medium).

- `{prefix}_taxonomy_review.tsv` lists every verdict with its evidence.
- With `write_corrected: true`, high-confidence imputations are filled into
  `{prefix}_representative_*_corrected.tsv` and the corrected protein FASTA.
  Originals are untouched, and conflicts are never written.

The tree itself (topology, colours, labels) is not modified. Skipped with a
note if `--phylo` built no tree.

---

## The config file

`repseq init-config` writes a **complete, commented** config: every option at
its default with an explanation, so the generated file is the reference. The
same content ships as `repseq/data/default_config.yaml`. The most-changed
settings:

```yaml
qc:
  remove_duplicates: true
  ambiguous_threshold: 0.05
  # non-segmented only, off by default:
  # genome_length_filter: {enabled: true, min: 1000, max: 50000}

taxonomy:
  ncbi_email: you@institute.org   # NCBI asks for this; without it you'll be rate-limited
  ncbi_api_key: null              # optional — faster lookups

clustering:
  backend: mmseqs2                # or "cdhit" (options under clustering.cdhit)
  alphabet_for_clustering: protein  # or nucleotide
  mmseqs2_mode: easy-cluster      # easy-linclust: faster, approximate, very large datasets only
  coverage: 0.8

annotate:                         # external labels; see "Carrying a clade into the output of any run"
  table: null
  fields: []

representative:
  # Ordered preference for each cluster's representative. The first criterion
  # wins, later ones break ties. `longest` is required.
  priority: [refseq, reviewed_uniprot, longest]
```

The NCBI email and key can also come from the environment variables
`REPSEQ_NCBI_EMAIL` and `REPSEQ_NCBI_API_KEY`.

### Unknown keys are rejected

repseq validates the config before doing any work and stops with a
`[config error]` on any key it does not recognise: a typo, a removed key, or a
setting in the wrong section. The message gives the key's full path and the
closest match. To keep a note of your own in the file, prefix the key with an
underscore (`_my_note: ...`). To check a config without running it:
`repseq <mode> --dry-run -c your.yaml`.

### About `clustering.alphabet_for_clustering`

This setting changes only what the clustering program sees. GenBank CDS
download and the protein checks run either way.

| Value | Clustering input | When to pick it |
|---|---|---|
| `protein` *(default)* | Non-segmented: each sequence's marker protein (the longest CDS unless `cluster_protein` says otherwise). Segmented: each isolate's per-segment markers, concatenated. Fetches CDSs from GenBank if not cached. | Diverged viral families: protein homology stays reliable down to ~25–30 % identity, against ~50–60 % for nucleotide. |
| `nucleotide` | Non-segmented: the input as-is. Segmented: all segments concatenated in `segments` order. | Tight species-level sets, non-coding input, or offline runs (`--no-resolve` requires it). |

#### Clustering on more than one marker (`clustering.concatenate_markers`)

By default a non-segmented protein run clusters on **one** marker, the CDS of
the first `cluster_protein` spec a record satisfies. With
`clustering.concatenate_markers: true` it clusters on the concatenation of the
markers from **every** `cluster_protein` spec, in declared order (e.g.
`Spike+Nucleocapsid`). A record missing a required marker is dropped;
`extra_protein` specs are never concatenated.

This changes **only the clustering input** (and
`{prefix}_representatives_protein.fasta`), not the genome tree. For a
multi-gene tree use the
[partitioned supermatrix](#partitioned-supermatrix-default-for-protein--iq-tree).

Both settings have command-line overrides:

```bash
repseq global -c my.yaml -i x.fasta -T 0.95 --alphabet-for-clustering nucleotide
repseq global -c my.yaml -i x.fasta -T 0.95 --concatenate-markers      # or --no-concatenate-markers
```

---

## HMM-based identity QC

GenBank product names are inconsistent ("RNA-dependent RNA polymerase",
"polymerase", "L protein"), and misannotated records can carry plausible ones.
repseq therefore uses **HMMER hmmscan** to check that each segment or sequence
really carries the expected proteins, by profile match rather than by name,
and drops what fails.

The check applies only to markers that declare an `hmms:` list, so you can add
profiles one marker at a time. It runs **whatever the clustering alphabet**.

### Token notation

Each element of `hmms:` is a **token**:

| Form | Meaning |
| --- | --- |
| `"Name"`    | One HMM. Satisfied by a CDS with a passing hit to `Name`. |
| `"A--B"`    | Multidomain. One CDS must have passing hits to **both**, with `A` N-terminal to `B`. |
| `"A--B--C"` | The same with three domains, N→C. |

- **N→C order.** A token reads like the architecture you would draw:
  coronavirus Spike is `"CoV_S1--CoV_S2"`.
- **Overlap tolerance.** Profile boundaries rarely match a real cleavage site,
  so adjacent domains may overlap by up to `hmm.multidomain_overlap_tolerance`
  residues (default 30; `0` = none). One domain fully inside another is always
  rejected.
- **Extra domains are fine.** A CDS with `A--B--X` still satisfies `"A--B"`.
- **Several tokens in one list are alternatives (OR).** This lets one marker
  span divergent forms of a protein:

  ```yaml
  - {name: Spike, aliases: ["spike", "surface glycoprotein"],
     hmms: ["CoV_S1--CoV_S2", "bCoV_S1_N--bCoV_S1_RBD--CoV_S2"]}
  ```

- **Separate markers are AND:** each must be present.

### How the gate works

1. Every CDS is scanned once against the HMM database (one batched hmmscan
   call; hits are cached by amino-acid sequence).
2. A hit **passes** when it clears both gates: **similarity** — the profile's
   Pfam `GA` threshold when it has one, else `hmm.default_evalue` (default
   `1e-5`); and **coverage** — the alignment spans at least
   `hmm.relative_length_cutoff` (default `0.5`) of the model.
3. A segment or sequence **passes a marker** when at least one CDS satisfies
   one of its tokens.
4. A sequence failing a marker is dropped. In segmented mode one failing
   segment drops the whole isolate. When an isolate has two records for a
   segment, only the one repseq keeps (the longer nucleotide sequence) is
   judged.
5. For protein clustering, a survivor's marker is the **longest** CDS
   satisfying the spec.

Markers without `hmms:` are chosen by alias, else the longest CDS, and are not
gated.

**In segmented runs** the gate runs before isolates are assembled, so some
removed isolates were already missing a segment. The console summary and
`{prefix}_summary.md` therefore report `−<removed> isolates (<n> with all 8
segments)`; the second number is what the gate actually cost. The
marker-quality check reports the same figure.

### Bundled vs user-supplied database

`hmm.database: null` (default) uses the bundled core set,
`repseq/data/hmms/repseq_viral_core.hmm`: 59 Pfam-A profiles for the most
common viral marker proteins across the main families. `hmm.database` also
accepts:

- **a `.hmm` file**;
- **a directory of `.hmm` files**, combined into one database;
- **the name of a bundled set**, a subdirectory of `repseq/data/hmms/`
  (`hmm.database: Filoviridae`).

Bundled clade sets, each built against the full RefSeq proteome of its clade
and each with a `README.md` listing its profiles and architectures:

| Set | Covers |
| --- | --- |
| `Amarillovirales` | the order (Flaviviridae, Hepaciviridae, Pestiviridae), with per-clade polyprotein peptide profiles |
| `Betainfluenzavirus` | influenza B (**segment numbering is reversed vs. A:** segment 1 is PB1) |
| `Orthomyxoviridae` | influenza A |
| `Elliovirales` | the order (Peribunyaviridae, Hantaviridae, Tospoviridae, Phasmaviridae, …) |
| `Hareavirales` | the order (Phenuiviridae, Nairoviridae, **Arenaviridae**, …) |
| `Phenuiviridae` | the family alone, with the `Phlebovirus_*` glycoprotein profiles |
| `Picornaviridae` | the family, with polyprotein peptide slicing |
| `Filoviridae` | the family |
| `Coronaviridae` | the family: every coronavirus profile of the core set plus `CoV_S1_C`, `CoV_S2_C` and `Hema_esterase` |
| `Orthoherpesviridae` | herpesviruses (NCBI's name for *Herpesviridae*): the 30 proteins common to the whole family |

Two cautions:

- **A profile that sounds pan-clade may not be.** `Flavi_NS5` matches only
  *Orthoflavivirus* and `Bunya_G1` / `G2` only *Orthobunyavirus*; gating a
  whole order on one silently drops every other genus.
- **Database size changes E-values but not bit scores.** `GA`-gated decisions
  are the same in any database; `default_evalue`-gated ones are not.

Indexes (`.h3*`) are built on first use. `repseq doctor` reports the database
in use: path, profile count, index status and `GA` coverage. For the hit
cache, see [The local cache](#the-local-cache).

### Building your own profiles: which cutoff repseq uses

A profile's `GA` line holds **two** numbers:

```
GA    25.00 22.00;
      ^     ^
      |     per-DOMAIN cutoff   <- the one repseq uses
      whole-sequence cutoff
```

repseq compares the **second** number with the score of **each domain hit**
(the `dom_score` column of `_hmm_diagnostic.tsv`). For Pfam profiles the two
numbers are almost always equal. When you write a `GA` line yourself:

- **Calibrate on the best single-domain score.** Score known-good proteins with
  `hmmsearch --domtblout` and set the cutoff below the lowest best-domain
  score, and above the best score of anything that should not match.
- **Repeat-rich proteins are the trap.** A protein whose alleles differ in
  repeat number aligns in several pieces, so its whole-sequence score can far
  exceed any single piece's (about 2,300 vs 1,390 bits for EBV EBNA3C).
- **Check before you run:** every sequence a profile was built from should
  pass it.

A profile with no `GA` line is judged by `hmm.default_evalue`, also per
domain. Coverage is per domain too, so a protein split into many short pieces
can fail on coverage with a good score; lower `hmm.relative_length_cutoff` if
`_hmm_diagnostic.tsv` shows strong hits that do not pass.

### Configuration examples

Non-segmented (`clustering.cluster_protein`). An entry is an alias string, or
a dict with `name` and optional `aliases`, `hmms`, `length_aa`:

```yaml
clustering:
  cluster_protein:
    - "polymerase"                                                          # alias only
    - {name: "RdRp",  aliases: ["polymerase"], hmms: ["RdRP_4"]}            # one HMM
    - {name: "Spike", aliases: ["spike"],      hmms: ["CoV_S1--CoV_S2"]}    # multidomain
```

Segmented (`segment_markers`, per virus):

```yaml
segmented:
  enabled: true
  virus: peribunyaviridae
  viruses:
    peribunyaviridae:
      expected_segments: 3
      segments: [S, M, L]
      isolate_regex: "..."
      segment_markers:
        S: {hmms: ["Bunya_nucleocap"]}
        # Either domain on any CDS of the M segment:
        M: {hmms: ["Bunya_G1", "Bunya_G2"]}
        # Or: one CDS must carry both domains in N→C order.
        # M: {hmms: ["Bunya_G2--Bunya_G1"]}
        L: {hmms: ["RdRP_4"]}
```

If both `segment_markers` and a per-segment `cluster_protein` define a marker
for a segment, `segment_markers` wins.

> **With the HMM tier active, `aliases:` on a spec that has `hmms:` are
> ignored.** A protein sharing its marker's Pfam family (influenza PA-X next
> to PA) would be picked as the marker again, so declare such proteins by
> alias only, without `hmms:`. Aliases match as case-insensitive substrings
> of the GenBank `/product`, so make them specific: `"N protein"` also
> matches "fusio**n protein**".

### Marker-protein length ranges (`length_aa`)

The HMM gate says a protein **is** NP, not that it is **complete**. A partial
481-residue NP among 498-residue ones adds a gap block to every alignment. A
marker can therefore carry an allowed length range in amino acids:

```yaml
segment_markers:
  '3': {hmms: ["Flu_PA"],  length_aa: [705, 740]}
  '5': {hmms: ["Flu_NP"],  length_aa: [485, 510]}
  '6': {hmms: ["Neur"],    length_aa: [435, 480]}
```

Non-segmented runs put the same key on a `clustering.cluster_protein` entry,
e.g. `{name: N, hmms: ["CoV_nucleocap"], length_aa: [350, 450]}`. Either end
may be `null`.

- **A record whose marker is outside its range is dropped,** right after the
  HMM gate; one such segment drops the isolate. The reason names the segment,
  the length and the limit (`marker_length:5:481aa_below_485`). A record with
  no NP at all is reported by the HMM gate instead.
- **Only the record repseq keeps is judged,** as for the HMM gate.
- **The same range decides which protein is used everywhere:** clustering, the
  per-protein FASTAs and trees, the supermatrix and the protein report all
  take the longest matching CDS inside the range.
- **Counting.** Summaries count each removed isolate once; the per-marker
  breakdown counts every failing marker, so its rows can add up to more. They
  also say how many removed isolates still had every segment, because many
  partial records come from submissions that were incomplete anyway.
- **An alias-only marker with a range never falls back** to the longest
  protein on the record. If its aliases match only out-of-range proteins the
  record is dropped; if they match nothing the marker counts as missing.
- **To keep a reference strain anyway,** protect it from `marker_quality` (see
  [overrides](#sequences-of-special-importance--overrides)).

**Choose ranges from your data, not from a rule of thumb.** Look at the
`length_aa` column of `{prefix}_isolate_proteins.tsv` (or
`_sequence_proteins.tsv`) from an earlier run. A floor at 95 % of the median
is not safe: influenza NS1 has common, genuine 217- and 219-residue forms
beside the 230-residue one. Real length variants appear in many independent
submissions; partial records tend to come as one batch of consecutive
accessions.

On an `extra_protein` entry, `length_aa` is softer: an out-of-range accessory
protein is simply absent for that record.

### Marker 5'-completeness (`require_met_start`)

A length range cannot see a truncation at the **start** of a coding sequence:
a 517-residue HA missing its first twenty residues is still inside any
sensible range. But a complete coding sequence starts at its start codon, so
its translation starts with methionine.

```yaml
qc:
  marker_completeness:
    require_met_start: true        # default false
```

One switch for every marker and `extra_protein` spec; there is no per-spec
version. In a **segmented** run every segment's marker is checked. In a
**non-segmented** run only markers the run already requires are checked:
`cluster_protein` specs with `hmms:` or `length_aa:`.

- **A record whose marker does not start with Met is dropped,** by the same
  check as the length ranges, with reason
  `marker_completeness:<seg>:no_met_start`.
- **Length is reported first.** A marker both out of range and 5'-partial
  counts as a length miss; the summaries also say how many length misses were
  5'-partial as well.
- **The same requirement decides which protein is used everywhere.**
- **Accessory proteins:** a 5'-partial `extra_protein` CDS is absent for that
  record; nothing is dropped.
- **Polyprotein peptides are exempt:** an internal cleavage product never
  starts with methionine.
- **Under `--no-resolve` it is skipped,** and `{prefix}_summary.md` says the
  requirement was not applied.
- **To keep a reference strain anyway,** protect it from `marker_quality`.

**Off by default: measure before you turn it on.** It removes records, and a
few real coding sequences start at a non-AUG codon. In repseq runs across nine
virus groups, 0–11.5 % of representative marker proteins lacked a Met start
(8.1 % for influenza A), and the first residues were spread over all 20 amino
acids, which indicates truncation rather than alternative start codons.

### HMM-related config keys

```yaml
hmm:
  enabled: true                       # master switch
  database: null                      # null → bundled core; .hmm file, dir of .hmm files, or bundled-set name
  default_evalue: 1.0e-5              # used when a profile has no curated GA
  use_ga_when_available: true         # prefer curated GA over default_evalue
  relative_length_cutoff: 0.5         # ali_span / hmm_len ≥ this
  multidomain_overlap_tolerance: 30   # max aa overlap at a multidomain seam (0 = strict)
  threads: null                       # null → falls through to cfg.threads
```

### Soft-fail posture

The HMM tier never aborts a run. If `hmmscan` is missing, the database is
unreadable or hmmscan fails, repseq prints one warning and uses the alias /
longest-CDS choice instead. `repseq doctor` checks the setup.

---

## Accessory proteins (`extra_protein`)

`cluster_protein` and `segment_markers` declare **required** markers: every
record must carry them. That is wrong for proteins present in only some
isolates (coronavirus ORF7a, ORF8, the betacoronavirus-only HE), because every
representative lacking one would be dropped.

`extra_protein:` takes the same spec shape (`{name, aliases?, hmms?,
length_aa?}`), but extras are **not** used for clustering, **not** required
by HMM-QC, and **not** part of the genome tree. They produce:

- a protein FASTA per extra in `{prefix}_extra_protein_fasta/` (always);
- a tree per extra in `{prefix}_extra_protein/` with `--per-protein-phylo`
  (not part of `{prefix}_incongruence.tsv`, where sparse coverage would only
  add noise);
- coverage and length columns in `{prefix}_protein_taxonomic_report.txt`,
  without the trailing `*`.

```yaml
segmented:
  viruses:
    sarbecovirus:
      expected_segments: 1
      segments: [genome]
      isolate_regex: "..."
      segment_markers:
        genome:
          - {name: Spike, hmms: ["CoV_S1--CoV_S2",
                                 "bCoV_S1_N--bCoV_S1_RBD--CoV_S2"]}
          - {name: N,     hmms: ["CoV_nucleocap"]}
      extra_protein:
        genome:
          - {name: ORF7a, hmms: ["Corona_7"]}
          - {name: ORF3a, hmms: ["Corona_NS3b"]}
          - {name: HE,    aliases: ["hemagglutinin-esterase"]}
```

The non-segmented form is a top-level `clustering.extra_protein: [...]` list.
Names must be unique within a virus.

### How an accessory protein's CDS is chosen

A spec with `hmms:` takes the longest CDS matching its profiles. An
**alias-only** spec takes the longest CDS whose GenBank `/product` contains
one of its aliases (case-insensitive). Product labels can be wrong (one
tospovirus record labels its 1,129-aa glycoprotein precursor `NSm`), so two
rules apply:

- **HMM specs choose first.** On the same segment (or sequence), a CDS already
  selected by a spec with `hmms:`, whether a marker or an extra, is off-limits
  to alias-only specs. A shorter protein sharing a domain with the marker
  (influenza PA-X next to PA) stays available. Needs the HMM step.
- **`length_aa: [min, max]`** (optional; either end may be `null`) removes
  out-of-range CDSs *before* the pick, so a longer mislabelled protein cannot
  hide the right one:

  ```yaml
  extra_protein:
    M:
      - {name: M_NSm_tospo,
         aliases: ["NSm", "movement protein", "nonstructural protein"],
         length_aa: [250, 400]}
  ```

Every CDS set aside by either rule is listed on the console with its
accession, length, label, isolate and reason. The rules and bounds are also
listed at the end of `{prefix}_protein_taxonomic_report.txt`.

---

## Polyprotein cutting (`polyprotein`)

Some viruses express one large precursor that is cleaved into mature peptides:
picornavirus P1/P2/P3, coronavirus ORF1ab (NSP1–NSP16), the flavivirus
polyprotein. Alignments and trees are far more informative on the **mature
peptides**.

`polyprotein:` declares each polyprotein and its peptides. After
representatives are chosen, repseq finds each one's polyprotein CDS (the CDS
satisfying the most peptide tokens), slices it, and writes the peptides as
additional outputs. **Clustering and the genome tree are not affected.**

### Config shape

Non-segmented:

```yaml
clustering:
  polyprotein:
    - name: ORF1ab                       # required, unique; used in file names
      peptides:                          # required, ordered N→C, ≥2 entries
        # NSP1 differs between alpha- and beta-CoV: list alternatives with hmms:
        - {name: NSP1,  hmms: [aCoV_NSP1, bCoV_NSP1],  cleavage_motif: "LQ"}
        - {name: NSP8,  hmm: CoV_NSP8,                 cleavage_motif: "LQ"}
        - {name: NSP9,  hmm: CoV_NSP9,                 cleavage_motif: "LQ"}
        - {name: NSP12, hmm: "CoV_RPol_N--RdRP_1",     cleavage_motif: "LQ"}
      cut_strategy: motif                # boundary | bisect | motif (see below)
      motif_window_aa: 10                # ±aa around the bisect point to search for the motif
      min_peptides_hit: 2                # peptides that must hit a CDS to call it the parent
```

Segmented mode uses a per-segment dict, like `extra_protein`:

```yaml
segmented:
  viruses:
    flavivirus:
      ...
      polyprotein:
        genome:
          - name: polyprotein
            peptides:
              - {name: C, hmm: Flavi_C}
              - {name: E, hmm: Flavi_E}
              ...
```

- **`hmm:`** is one token: a profile name, or a multidomain N→C token
  (`A--B`), which spans from the first domain's start to the last domain's
  end.
- **`hmms:`** is a list of alternative tokens. The peptide is located when any
  one is satisfied; if several are, the one with the best worst-domain
  E-value is used and recorded (`matched_architecture` in the audit TSV,
  `[matched_arch=...]` in the FASTA header).
- Each peptide sets **exactly one** of `hmm` and `hmms`.
- Spec names must be unique within a virus.

### Cut strategies (the load-bearing science choice)

1. **`boundary`** — each peptide is exactly its HMM hit (`ali_from..ali_to`).
   Deterministic, but residues between domains are lost.
2. **`bisect`** — cuts at the midpoint between adjacent hits. The ends extend
   to the protein's N- and C-terminus only when the first / last declared
   peptide was located. Cut sites are geometric, not biological.
3. **`motif`** — starts from `bisect`, then moves each cut to the last
   occurrence of the downstream peptide's `cleavage_motif` within
   ±`motif_window_aa` (keeps the bisect point if no motif is found).
   `cleavage_motif` is the residues just **N-terminal** of the cut: `LQ` for
   coronavirus 3CL, `Q` for picornavirus 3C, `RR` / `R[RK]` for flavivirus
   NS2B-3.

The default is `motif` if any peptide declares `cleavage_motif`, else
`bisect`.

### Edge cases

| Situation | Result (audit `status`) |
| --- | --- |
| A peptide's HMM does not hit the parent CDS | `missing`: the peptide is skipped; its neighbours keep their hit boundary on that side (`cut_method_actual=hit-boundary`) and the gap stays unassigned. |
| Peptide hits are out of N→C order | `out_of_order` for every row of that representative (almost always a database problem). |
| Adjacent hits overlap | `overlap`: the cut is at the midpoint of the hit centres; sequences are still written. |
| No CDS is hit by ≥ `min_peptides_hit` peptides | `no_parent_cds` per peptide; no FASTAs for that representative. |

### Outputs

All in `{prefix}_polyprotein/`:

- **`{prefix}_<spec>_<peptide>.fasta`** — one FASTA per peptide, with every
  clean (`ok` / `overlap`) slice. Headers carry the standard protein tags plus
  `[polyprotein=<spec>]`, `[peptide=<peptide>]`,
  `[peptide_range_aa=<from>-<to>]`, `[cut_method=<actual>]`,
  `[matched_arch=<token>]`.
- **`{prefix}_<spec>_polyprotein.fasta`** — the whole parent CDS of every
  representative carrying it.
- **`{prefix}_<spec>_peptides.tsv`** — the audit, one row per (representative,
  peptide): `isolate_id`, `peptide_name`, `parent_accession`,
  `parent_protein_id`, `range_aa_from`, `range_aa_to`, `length_aa`,
  `cut_method_actual`, `matched_architecture`, `status`, `note`.

With `--per-protein-phylo`:

- **Per-peptide trees** — `{prefix}_<spec>_<peptide>_msa.fasta`,
  `_tree.xml`, `_tree.pdf` / `.png`, `_tree_id_map.tsv` (`.nwk` with
  `phylo.newick`), built like the marker trees with the `phylo.per_protein`
  settings. Peptides with fewer than `min_taxa` clean slices are skipped. The
  domain boxes on each leaf use the peptide's own coordinates.
- **Whole-polyprotein tree** (`phylo.per_protein.whole_polyprotein_tree`,
  default off) — one tree per spec on the entire parent CDS, with a
  `_polyprotein` file stem. Its leaves show every HMM domain along the whole
  polyprotein.
- **`{prefix}_peptide_incongruence.tsv`**
  (`phylo.per_protein.peptide_incongruence`, default off) — pairwise unrooted
  Robinson-Foulds across the peptide trees, plus the genome tree (`GENOME`),
  the codon tree (`CODON`) and any whole-polyprotein trees. Peptide trees
  never enter `_incongruence.tsv`, which compares different genes. Turn this
  on when the genome is a single ORF (picornaviruses, flaviviruses): there the
  peptides *are* the genes, and peptide-vs-peptide incongruence is the
  recombination signal.

> **Nested specs are not independent evidence.** With two specs over the same
> CDS (fine peptides *and* coarse P1/P2/P3 regions), the table also pairs a
> peptide with the region containing it (`VP4` vs `regions_P1`). Those trees
> share sequence. Read only **non-overlapping** pairs as evidence.

### Soft-fail posture

If the HMM tier did not run, polyprotein cutting prints one stderr line and
writes nothing. A spec whose every representative is `no_parent_cds` still
writes its audit TSV.

---

## The local cache

Every NCBI/UniProt lookup is saved to a SQLite database (`~/.repseq/cache/` by
default), so you pay the network cost once. Each kind of lookup has its own
**source** name:

| Source | What's cached |
|---|---|
| `ncbi_nuccore` | Per-accession metadata: organism, taxon id, host, country, date. |
| `ncbi_taxonomy` | Ranked lineages, by taxon id. |
| `ncbi_proteins` | GenBank CDS records (`/isolate`, `/segment`, protein translations). |
| `ncbi_nuc_seq` | Nucleotide sequences fetched by `repseq replay`. |
| `uniprot`, `uniprot_taxonomy` | UniProt entries and their lineages. |
| `hmmscan` | Per-CDS HMM hit lists (see below). |

```bash
repseq cache stats -c your_config.yaml                          # how big, what's in it
repseq cache purge-expired -c your_config.yaml                  # remove entries older than 90 days
repseq cache clear -c your_config.yaml                          # wipe everything (asks first)
repseq cache clear -c your_config.yaml --source ncbi_taxonomy   # wipe just one source
```

**Entries expire, and the cache is the expensive part of a big run.** An entry
older than `taxonomy.cache_ttl_days` (default 90, counted from when it was
written) is deleted the next time a run reads it. Before re-running an old
dataset, raise `taxonomy.cache_ttl_days` first. `cache purge-expired` always
uses 90 days, whatever the config says.

### When (and when not) to clear the `hmmscan` cache

The `hmmscan` cache stores the raw hit list for every CDS amino-acid sequence,
keyed on the sequence **and** a fingerprint of the database file (size and
modification time).

- **Changing cutoffs needs no clear:** pass/fail is recomputed from your live
  config on every run.
- **Changing the database needs no clear either:** a different or rebuilt file
  has a different fingerprint, and the old entries expire on their own.

Clear it only to reclaim disk after a database swap, after editing a `.hmm`
file in place without changing its size or mtime, or if you suspect
corruption:

```bash
repseq cache clear -c your_config.yaml --source hmmscan    # add --yes to skip the prompt
```

---

## Troubleshooting

**"WARNING: no representative sequences were selected."** The run finished but
nothing came out. `repseq` prints the most likely cause; the usual ones:

- *No sequences were loaded* — wrong input path, empty file, or unrecognised
  header format. Try `--source ncbi_virus` (or `ncbi` / `uniprot`) to force it.
- *QC removed everything* — thresholds too strict. Look at `_qc_removed.tsv` to
  see which step did it, then loosen that setting. A common one: `median_percent`
  length filtering on a mixed-gene file — switch to `min_max`.
- *The segmented step dropped everything* — no isolate had all its segments. Most
  often the `isolate_regex` doesn't match your headers; also check segment
  names/aliases and any `segment_lengths` bounds.

**`MMseqs2Error` / "mmseqs not found"** (or **`CDHitError` / "cd-hit not found"**
with `clustering.backend: cdhit`) — the clustering program isn't installed or
isn't on `PATH`. Install it (see [Installation](#installation)), or use a mode
that doesn't need it (`global -n`, or a stratified mode where every group is
already small).

**`cd-hit identity threshold X is below the supported floor`** — cd-hit refuses
identities below 0.40 (protein) or 0.80 (nucleotide). Raise your threshold, or
switch the backend to `mmseqs2` (no floor).

**Everything is grouped under "Unknown"** — the metadata lookups didn't run or
found nothing. Don't use `--no-resolve` for the real run, and set `ncbi_email`.

**Lookups are slow the first time** — expected; they're cached, so the *second*
run is fast. An NCBI API key speeds up the first run.

**Not sure if everything's installed?** Run `repseq doctor`. It checks every
required and optional dependency, the external tools (`mmseqs`, `cd-hit`,
`cd-hit-est`, `mafft`, `FastTree`, `iqtree2`, `trimal`, `hmmscan`), reaches NCBI
and UniProt to confirm the network, and verifies your config — then tells you in
plain English what needs fixing. Add `--no-network` to skip the database pings.

**`[phylo skipped]` / `[phylo failed]`** — the `--phylo` step is fail-soft: if
fewer than 3 representatives survived, or `mafft` / `iqtree2` / `FastTree` are
missing or errored, the message is printed to stderr and the rest of the run's
outputs are still written. IQ-TREE refuses UFBoot with fewer than 4 sequences; the
wrapper falls back to no-bootstrap automatically.

**`CDHitError: Cluster round-trip mismatch: N sequences in, M accounted for…`** —
the cd-hit wrapper does a strict round-trip check on its `.clstr` output and
refuses to silently undercount. The error names the seq IDs that fell out (both
directions). The usual cause is a seq id with characters cd-hit transforms —
internal `...`, very long IDs, or whitespace.

**`taxonomy_mismatch:<rank>` rows in `_qc_removed.tsv`** — isolates dropped because
their segments resolved to different taxa at the configured rank (reassortants or
`/isolate` collisions). To keep them, set
`segmented.taxonomy_consistency.enabled: false` (or relax the rank to e.g.
`genus`).

**Per-segment length-filter drops surprised you** — open `_run.log` and scroll to
the "QC SUMMARY" block, which prints a per-segment, isolate-level breakdown
(`L too short : 257` etc.). Widen the `segment_lengths` bounds for the bottleneck
segment.

**`Strain-collision check: found N (isolate, segment) pair(s)…`** — the detector
found two or more distinct accessions sharing a strain-derived `isolate_id` *and*
a segment, the over-merge signature of the `/strain → isolate_id` fallback. By
default the run continues (action: `warn`); to remove them set
`segmented.strain_collision_action: drop` (they then appear in `_qc_removed.tsv`
with reason `strain_collision:<segment>`). The `isolate_id_source` column shows
which records relied on the fallback.

---

## Testing

```bash
pip install pytest
pytest tests/
```

The suite runs fully offline (all network calls are simulated) in under a
minute. An opt-in test runs the real mafft / FastTree / mmseqs end to end:
`pytest -m integration`.

---

## License

`repseq` is free software, released under the **GNU General Public License,
version 3** (GPLv3). You may redistribute it and/or modify it under the terms of
that license; it comes with **no warranty**. The full license text is in the
[`LICENSE`](LICENSE) file, and at <https://www.gnu.org/licenses/gpl-3.0.html>.

---

## Status

Current: **`v0.82.2`**. The NCBI-backed paths have been validated end to end
against live influenza A and B, Peribunyaviridae, Hantaviridae, Coronaviridae,
Amarillovirales, Elliovirales and Hareavirales datasets.
