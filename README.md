# FASTA2GenBank

Reference-guided annotation transfer for nucleotide sequences. FASTA2GenBank aligns your sequences to an NCBI reference record, projects the reference's INSDC features onto them, lets you review and edit the result, and exports NCBI `table2asn` feature tables or GenBank flat files.

**Web application:** [fasta2genbank.streamlit.app](https://fasta2genbank.streamlit.app/)  
**Repository:** [github.com/s4n7/FASTA2GenBank](https://github.com/s4n7/FASTA2GenBank)

## Overview

Preparing a sequence for submission to GenBank usually means re-creating annotation that already exists on a closely related reference record: gene, CDS, exon and UTR coordinates, qualifiers, and the reading frame. Doing this by hand is slow and error-prone, particularly for multi-exon genes, reverse-strand sequences and sequences with unaligned flanks.

FASTA2GenBank automates that transfer while staying conservative. It annotates only where the alignment supports it, reports what it withholds and why, labels how well each feature is supported, and keeps every base of your sequence. It is a lightweight tool for **reference-guided transfer**; it does not predict genes de novo.

## Key features

- **NCBI reference retrieval:** search NCBI Nucleotide through E-utilities (RefSeq-restricted descriptive searches, or direct accession lookup) and use the record as the annotation source.
- **FASTA input:** upload or paste single- or multi-record nucleotide FASTA, or raw sequence. IUPAC ambiguity codes are accepted.
- **Orientation-aware alignment:** forward and reverse-complement alignments are both evaluated, and the orientation with more *matching* bases is used.
- **Coordinate projection through alignment blocks:** reference coordinates are mapped through the alignment rather than copied or interpolated, preserving joined (multi-exon) locations, strands and partial (`<`/`>`) boundaries.
- **Safe handling of ambiguity:** repeated or duplicated sequence and strand-ambiguous queries are detected, and the affected annotations are withheld with an explanation instead of guessed.
- **Complete sequences:** the full query sequence is always exported, including unaligned flanks. Annotations are placed only on aligned regions.
- **36 INSDC feature keys**, including `gene`, `CDS`, `exon`, `intron`, `mRNA`, `5'UTR`/`3'UTR`, RNA, regulatory and variation features.
- **Repeated qualifiers:** multiple `/db_xref`, `/EC_number`, `/note` or `/inference` values are kept, edited and exported individually.
- **Evidence labels:** every transferred feature records how well the alignment supports it.
- **CDS validation:** frame, `codon_start`, translation table, partial boundaries, internal stop codons and joined-part order, with *blocking errors* separated from *warnings*.
- **Interactive review:** a per-sequence mapping summary, a table editor for coordinates, strands, keys and qualifiers, and a readiness banner that says what can be exported.
- **Export:** `table2asn` five-column feature table, or individual GenBank (`.gb`) files that are re-parsed with Biopython as a consistency check.

## Quick start

**Requirements:** Python 3.11 or newer (developed and tested on 3.12).

```bash
git clone https://github.com/s4n7/FASTA2GenBank.git
cd FASTA2GenBank

python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate

pip install -r requirements.txt
streamlit run app.py
```

The application opens at `http://localhost:8501`.

To install the package for use from Python:

```bash
pip install .
```

### Dependencies

| Package | Minimum | Versions tested |
|---|---|---|
| Streamlit | 1.49.0 | 1.68 |
| Biopython | 1.81 | 1.81, 1.82, 1.83, 1.85, 1.87, 1.88 |
| pandas | 2.0.0 | 2.1, 2.2, 2.3, 3.1 |
| requests | 2.28.0 | – |

"Versions tested" lists the releases the full test suite has been run against.

## Using the web application

1. **Reference sequence.** Search NCBI Nucleotide by accession, gene, organism or region and load a record. The reference is optional; without one the application produces source-only records.
2. **Sequence input.** Upload a FASTA file or paste FASTA or raw nucleotide sequence.
3. **Features to export.** Choose which feature types to transfer. `UTR`, `CDS`, `exon`, `intron` and `gene` are on by default; `Variations` is off. Under *Output & advanced options* you can choose the output format, switch annotation transfer off, set the molecule type (or auto-detect it), toggle submission-clean qualifiers, and add further INSDC feature types.

After **Generate annotation**, the results show:

- **Mapping summary:** for each sequence, its length, orientation, identity, query coverage, number of annotations and a plain-language status (for example *Annotated*, *No annotations transferred*, *Withheld: ambiguous mapping*).
- **Notes:** every reason an annotation was withheld, skipped or inferred, with measured values where relevant.
- **Export readiness:** a banner that is green when every sequence passes validation, and otherwise names each blocked sequence and the reasons, so nothing is hidden in a collapsed section.
- **Review & edit feature tables:** editable tables per sequence. Repeat a qualifier name on several rows to keep several values. The *Join* and *Provenance* columns are read-only.
- **CDS validation:** per-CDS results, with blocking errors and warnings shown separately.
- **Export:** download `feature_table.txt` or individual `.gb` files. Sequences with blocking problems are not exported until they are fixed.

## How annotation transfer works

### Alignment

Two strategies are used, chosen by size:

- **Pairwise alignment** (`Bio.Align.PairwiseAligner`) when the query length × reference length is at most 4,000,000. Local alignment is used, with a semiglobal fallback when local query coverage is below 0.995.
- **Seeded alignment** (15-mer diagonal seeds) for larger pairs.

Both orientations are aligned. The orientation with more matching bases wins (ties go to forward), so a fragmented, low-identity alignment of the wrong orientation cannot outrank a clean one on aligned length alone. Alignment clean-up removes short, low-identity fragments at the ends of the alignment, snaps internal intron gaps onto canonical splice sites (GT–AG, GC–AG, AT–AC) where possible, and pulls the end of the last exon back onto a splice donor when the aligner overshoots by a base or two.

The same alignment blocks are used for scoring and for projecting features; the alignment is never recomputed during transfer.

### Thresholds

Annotations are transferred only when all of the following hold. Otherwise a source-only record is produced and the shortfall is reported with the measured values.

| Parameter | Requirement |
|---|---:|
| Sequence identity | ≥ 90% |
| Query coverage | ≥ 50% |
| Aligned length | ≥ 30 bases |
| Query and reference length | ≤ 250,000 bp each |

Within an accepted alignment, an individual feature is skipped when its own aligned bases (at least 20) are less than 80% identical to the reference.

### Coordinates and orientation

Internally, coordinates are 0-based and half-open. They are converted to 1-based inclusive coordinates on export.

Alignment blocks `(q0, q1, r0, r1)` are gap-free runs of equal length. For a reverse-orientation match, the query interval is expressed in the original query frame and pairs antiparallel with the reference; the code converts explicitly to the reverse-complement frame before projecting, and flips the strand of each projected feature. Sequences are always exported as submitted, never reverse-complemented.

### Ambiguous and repetitive mappings

A mapping is **not** transferred silently when its placement is uncertain. The query is withheld as a whole when:

- it aligns about equally well in both orientations (for example a palindromic or inverted-repeat sequence), so the strand cannot be assigned; or
- the aligned region matches additional locations in the reference with comparable similarity, such as a repeated reference segment or a duplicated query segment.

A query that carries the *same* number of repeat copies as the reference is not treated as ambiguous. When only part of a query is repetitive, the rest is transferred and any feature that lies at least 50% inside the repetitive part is skipped, with a message. Detection uses exact k-mer evidence (8–12 bases depending on query length) and is skipped for sequences above 250,000 bp.

### Unaligned flanks

The full query sequence is always preserved. Reference features are projected only through aligned blocks, so flanking sequence that does not align carries no transferred feature.

The single inference that can extend into an unaligned flank is a *partial intron*: where the last aligned exon is fully covered and followed by unaligned sequence that begins with a splice donor (GT or GC), and the reference continues with further exons, a partial intron is added over the flank (and the gene feature extended to include it). This is labelled `inferred`, noted in the provenance, and reported in the results so it can be removed.

### Joined (compound) features

- Joined locations keep their parts in transcription order: ascending on the plus strand, descending on the minus strand. Parts must not overlap, and a joined feature's outer coordinates must equal the extent of its parts.
- Partial markers on the reference location (`<`, `>`) are carried to the transferred feature at the matching 5′ or 3′ end, including on the minus strand.
- If only part of a CDS is covered at its 5′ end, `codon_start` is recomputed so translation stays in the reference frame.
- Compound locations whose parts lie on different strands cannot be represented by a single-strand feature and are skipped with a message.
- `gene` features are represented as a single spanning interval.

### Evidence labels

Each transferred feature carries an evidence level describing its **computational** support. None of these levels means that a feature has been experimentally or biologically verified.

| Level | Meaning |
|---|---|
| `alignment_supported` | Every reference base of the feature maps through the alignment, both ends are aligned, and identity within the feature is at least 90%. |
| `partially_supported` | Only part of the feature maps, or an end lies outside the aligned region. |
| `inferred` | Derived from the alignment structure rather than copied from the reference: introns between aligned exons, UTRs derived from exon and CDS coordinates, and the partial intron over an unaligned flank. |
| `no_alignment_support` | No supporting alignment: source-only records and user-entered features. |

Evidence labels are shown in the editor's *Provenance* column. They are review metadata and are not written into exported qualifiers.

## Validation

### CDS checks

`valid` is true exactly when there are no blocking errors. Blocking errors prevent export of the affected sequence; warnings never do.

**Blocking errors**

- Strand not `+`/`−`, or interval outside the sequence.
- `codon_start` not 1, 2 or 3, or an invalid NCBI `transl_table`.
- Conflicting repeated values of a once-only qualifier.
- Malformed `partial` (expected two digits such as `50`, `03`, `00`).
- Joined parts that overlap or are out of transcription order.
- Coding length not a multiple of 3 on a CDS that is not flagged partial.
- A CDS shorter than one codon.
- An internal stop codon, unless the CDS carries `/pseudo`, `/pseudogene`, `/transl_except` or `/exception`.

**Warnings**

- A CDS not flagged 5′ partial that does not begin with a start codon for its translation table.
- A CDS not flagged 3′ partial that lacks a terminal stop codon.
- A CDS flagged 3′ partial that ends in a stop codon.
- Ambiguous bases (N or IUPAC codes) in the coding sequence.
- A supplied `/translation` that differs from the derived translation.
- Coding length not a multiple of 3 on a CDS flagged partial.
- An internal stop codon on a CDS that carries one of the qualifiers listed above.

### Feature table checks

Feature keys, coordinate bounds, strands, interval ordering, joined-part extents, duplicate features and qualifier consistency are checked. Two features are duplicates only if their key, bounds, joined parts and qualifiers are all identical, so isoforms that differ in their joined parts are distinct. These qualifiers may appear only once per feature: `gene`, `locus_tag`, `product`, `codon_start`, `transl_table`, `protein_id`, `translation`, `organism`, `mol_type`. Any other qualifier may repeat.

### GenBank records

Each GenBank record is serialized and independently re-parsed with Biopython to confirm sequence length and feature coordinates. This is a consistency check, not a substitute for NCBI's own validators.

## Qualifiers and submission-clean output

- Reference `translation` qualifiers are removed from projected CDS features.
- With *submission-clean qualifiers* on (the default): `gene_synonym` is kept only on `gene` features; `protein_id` and CCDS cross-references are removed from CDS features; `inference` is removed from `exon` and `intron` features. Other cross-references are kept.
- A CDS in which the query carries a premature stop codon is truncated at that stop codon, with a note.
- Molecule type is determined from an explicit selection, `mol_type` qualifiers, reference metadata, or nucleotide composition.

## Output formats

**NCBI five-column feature table.** Tab-delimited annotation for `table2asn`. Joined features are written as several coordinate rows; repeated qualifiers are written as one line per value.

**GenBank flat file.** One `.gb` file per sequence, with the complete sequence in `ORIGIN`.

Review the output and run NCBI's `table2asn` or the Submission Portal validation before submitting.

## Python API

The package can be used without the web interface.

```python
from pathlib import Path

from fasta2genbank.export import build_table_text
from fasta2genbank.features import validate_table
from fasta2genbank.genbank import build_genbank_record
from fasta2genbank.matching import match_query_to_reference
from fasta2genbank.sequences import parse_fasta, parse_reference_record
from fasta2genbank.transfer import transfer_annotations

reference, ref_features = parse_reference_record(Path("reference.gb").read_text())

for subject in parse_fasta(Path("query.fasta").read_text()):
    match = match_query_to_reference(
        str(subject.seq), str(reference.seq), reference.identifier, reference.length
    )
    notes = []  # human-readable reasons for anything withheld, skipped or inferred
    features = transfer_annotations(
        ref_features, reference, subject, match,
        selected_features=["gene", "CDS", "exon", "intron", "UTR"],
        diagnostics=notes,
    )
    print(f"{subject.identifier}: {match.orientation}, identity {match.identity:.1%}, "
          f"ambiguous={match.ambiguous}, {len(features) - 1} annotations")
    for note in notes:
        print("  note:", note)

    if not validate_table(features, subject.identifier, sequence_length=subject.length):
        Path(f"{subject.identifier}.tbl").write_text(build_table_text(subject.identifier, features))
        Path(f"{subject.identifier}.gb").write_text(
            build_genbank_record(subject.identifier, str(subject.seq), features)
        )
```

`MatchResult` exposes `orientation`, `identity`, `query_coverage`, `aligned_blocks`, `ambiguous`, `ambiguity_reasons` and `repetitive_query_intervals`. `NcbiClient` (in `fasta2genbank.ncbi`) accepts an optional NCBI `api_key`; the web application uses unauthenticated requests.

## Project layout

| Module | Purpose |
|---|---|
| `app.py` | Streamlit interface |
| `fasta2genbank/sequences.py` | FASTA and reference parsing; pairwise and seeded alignment; splice-aware refinement |
| `fasta2genbank/matching.py` | Orientation choice, quality metrics, ambiguity detection |
| `fasta2genbank/coord.py` | Interval projection through alignment blocks; frame conversion |
| `fasta2genbank/transfer.py` | Feature projection, derived features, evidence assignment, diagnostics |
| `fasta2genbank/features.py` | Feature model, qualifier helpers, table validation |
| `fasta2genbank/cds.py` | CDS validation |
| `fasta2genbank/provenance.py` | Evidence levels |
| `fasta2genbank/editor.py` | Conversion between features and the editable table |
| `fasta2genbank/export.py`, `genbank.py` | Feature-table and GenBank output |
| `fasta2genbank/molecule.py`, `inputs.py`, `ncbi.py` | Molecule type, input limits, NCBI E-utilities client |

## Testing

```bash
pip install -r requirements.txt pytest      # or: pip install -e ".[test]"
pytest
```

`pytest` and `python -m pytest` both work from the project root. The suite needs no network access (NCBI calls are mocked). It covers alignment and orientation, ambiguity handling, joined and reverse-strand features, CDS validation, repeated qualifiers, provenance, the editor round trip, export, and end-to-end FASTA-to-GenBank workflows, including the Streamlit interface driven through Streamlit's `AppTest`. A GitHub Actions workflow for Python 3.11–3.13 is included in `.github/workflows`.

Parsing and alignment size benchmarks are in [BENCHMARKS.md](BENCHMARKS.md).

## Limitations

- **Reference-guided only.** Annotation is limited to features present on the selected reference record; one reference is used per run. There is no de novo gene prediction.
- **Documented thresholds.** Below 90% identity, 50% query coverage or 30 aligned bases, or above 250,000 bp (query or reference), a source-only record is produced. Input files and pasted sequences are limited to 10 MB.
- **Heuristics.** Ambiguity detection relies on exact k-mer matches, so strongly diverged repeats may not be detected, and highly repetitive or low-complexity sequence may cause features to be withheld. Splice-site snapping and end trimming are heuristics; alignment boundaries can shift by a few bases next to low-complexity sequence.
- **Warnings are not errors.** A CDS without a start or terminal stop codon is reported as a warning, so `table2asn` may still reject it.
- **Unsupported locations.** Compound locations with parts on different strands are skipped.
- **Validation scope.** Output is checked by this tool and by Biopython re-parsing, not by NCBI's validators.
- **Accuracy evidence.** Transfer has been tested on synthetic constructs and a small number of real records; no large-scale benchmark against curated annotation is included.
- **NCBI access.** Reference search and download need network access to NCBI.

## License

Released under the [MIT License](LICENSE).
