## [1.4.2] - 2026-12-03

### Annotation configuration
- Restored the complete supported INSDC feature-key list as selectable options; no feature types were removed from the editor or transfer selection.
- The five defaults are now exactly UTR, CDS, exon, intron, and gene. UTR is one UI selection that expands to both 5′UTR and 3′UTR.
- All other supported feature keys remain available as optional pill selections. The source feature remains automatic and cannot be disabled.

### Submission-format correctness
- Gene features are exported as one continuous spanning interval, consistent with NCBI five-column feature-table guidance. Spliced features such as CDS, mRNA, and exon retain their separate intervals.
- Added regression coverage for optional feature types and gene interval formatting.

### Validation
- Full automated test suite: 153 passed.
- Python compilation and ZIP integrity checks passed.

## [1.4.1] - 2026-12-03

### UI
- Loaded reference is now shown in a compact right-side summary; the picker collapses after loading and can be reopened with Change.
- Replaced the feature multiselect with compact switch-style controls for UTR, CDS, exon, intron, and gene.
- Enabled only UTR, CDS, exon, intron, and gene by default; UTR controls both 5′UTR and 3′UTR.

### Annotation transfer
- Added explicit feature-key normalization and selection filtering. The source feature is retained automatically, while only selected biological feature classes are transferred.
- Added a per-sequence feature-transfer audit showing reference availability, transferred count, and unmapped status.
- Added warnings when a selected feature exists in the reference but no segment maps to an input sequence.
- Kept joined feature parts and strand-aware projection behavior intact.

### Validation
- Added tests for UTR selection expansion and strict feature-type filtering.
- Full automated test suite: 151 passed.

## [1.4.0] - 2026-12-03

### Fixed
- Improved reference-to-query alignment with a semiglobal fallback when local alignment clips terminal sequence context. This helps retain supported terminal annotations, including upstream 5′ UTR segments.
- Preserved gap-separated coordinate blocks during projection so introns and joined feature locations can be mapped without filling unaligned gaps with invented coordinates.

### UI
- Reference selection now collapses after a reference is loaded, while the selected accession remains visible in the annotation workflow.
- Replaced the feature-type multiselect with compact selectable pills.
- Removed the FASTA examples expander and original-reference-notes control.
- Reduced excess vertical spacing and removed the workflow navigation panel for a more compact workspace.

### Validation
- Added regression coverage for terminal-context alignment and joined coordinate projection across insertions.

# Changelog

## 1.1.1 — Submission-clean annotations and improved metadata inputs

- Removed internal FASTA2GenBank alignment provenance from GenBank `note` qualifiers and table2asn feature-table qualifiers. Provenance remains visible in the read-only review column.
- Changed reference-note inclusion to opt-in, reducing accidental transfer of database-generated commentary into submission files.
- Replaced organism and gene free-text-only controls with searchable Streamlit selectboxes that support clearing the selection and entering arbitrary custom values.
- Added user-entered organism to the source feature only when the source feature does not already contain organism metadata.
- Updated regression tests to enforce separation between biological qualifiers and internal provenance.

The organism and gene dropdowns include common starting suggestions; they are not exhaustive NCBI taxonomy or Gene database autocomplete services. Custom values can always be typed directly.

## [1.2.0] - 2026-12-03

### Added
- Reorganized the Streamlit interface into a guided sequence-annotation workspace with a workflow sidebar and clearer input/configuration sections.
- Added on-demand NCBI Taxonomy search for canonical organism names.
- Added on-demand NCBI Gene search with optional organism filtering and selectable GeneID results.
- Added clear-reference and clear-sequence controls.
- Added side-by-side FASTA upload and sequence-paste panels, FASTA examples, and visible upload feedback.
- Added an option to disable reference-feature transfer and create source-only records.
- Added results metrics and per-feature provenance review tables.
- Added explicit per-sequence export-readiness status messages.

### Notes
- NCBI discovery is user-triggered, not per-keystroke autocomplete. Manual entry remains supported for organisms, genes, and regions not returned by the search.
- Core annotation, alignment, feature projection, validation, and export logic remain in the existing Python/Streamlit architecture.

## [1.3.0] - Unified reference discovery and accession loading

- Replaced the separate organism and gene discovery panels with one unified NCBI Nucleotide search field.
- Search accepts scientific names, gene symbols, region names, descriptions, and accession strings.
- Results are presented in one bordered selection frame with accession-first labels and an explicit checkmark Load action.
- The currently loaded reference accession and record title are displayed clearly and used for the annotation run.
- Added cached NCBI search results to reduce repeated requests during interactive use.

## [1.3.1] - 2026-12-03

- Removed the sidebar and all NCBI connection/email-secret messaging.
- Removed `NCBI_EMAIL` secret loading; the app now initializes the public NCBI client without connection settings.
- Restricted gene, organism, region, and descriptive nucleotide searches to RefSeq records.
- Accession-shaped queries bypass the RefSeq filter and search that accession directly, allowing explicit non-RefSeq accessions.


## 1.4.3

- Restored switch-style annotation controls for every supported feature type.
- Kept UTR as one grouped switch for both 5′UTR and 3′UTR.
- Preserved the five requested defaults (UTR, CDS, exon, intron, gene); all other feature types remain available and can be switched on individually.


## [1.4.4] - 2026-12-03

- Added a concise note beneath the annotation feature switches clarifying that only annotations present in the selected RefSeq reference are transferred.
- Preserved all existing feature switches, default selections, and transfer behavior.
