"""Deterministic synthetic sequences and GenBank records for regression tests.

Everything is generated from fixed seeds, so tests are reproducible and need no
network access.  The ORFs are built from a codon list with a *per-call* RNG:
using a single shared codon would create an accidental tandem repeat, which the
matcher (correctly) treats as a repetitive, non-uniquely placeable sequence.
"""

from __future__ import annotations

import random
from typing import List, Sequence as Seq_

from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

_SENSE_CODONS = [
    a + b + c
    for a in "ACGT"
    for b in "ACGT"
    for c in "ACGT"
    if a + b + c not in ("TAA", "TAG", "TGA")
]


def rnd(n: int, seed: int) -> str:
    """Random ACGT string of length *n* (unique for a given seed)."""
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def orf(total_codons: int, seed: int) -> str:
    """ATG + (total_codons - 2) random sense codons + TAA."""
    rng = random.Random(seed)
    body = "".join(rng.choice(_SENSE_CODONS) for _ in range(total_codons - 2))
    return "ATG" + body + "TAA"


def revcomp(seq: str) -> str:
    return str(Seq(seq).reverse_complement())


def intron(length: int, seed: int) -> str:
    """A GT...AG intron of *length* bases."""
    return "GT" + rnd(length - 4, seed) + "AG"


def genbank_text(
    sequence: str,
    features: List[SeqFeature],
    accession: str = "REF1.1",
    organism: str = "Testus exemplaris",
) -> str:
    """Render a GenBank flat file for *sequence* with a leading source feature."""
    record = SeqRecord(
        Seq(sequence),
        id=accession,
        name=accession.split(".")[0],
        description="synthetic reference",
        annotations={"molecule_type": "DNA"},
    )
    record.features = [
        SeqFeature(
            FeatureLocation(0, len(sequence), strand=1),
            type="source",
            qualifiers={"organism": [organism], "mol_type": ["genomic DNA"]},
        )
    ] + list(features)
    return record.format("genbank")


def simple_feature(key: str, start: int, end: int, strand: int = 1, **quals) -> SeqFeature:
    return SeqFeature(
        FeatureLocation(start, end, strand=strand),
        type=key,
        qualifiers={k: v if isinstance(v, list) else [v] for k, v in quals.items()},
    )


def joined_feature(
    key: str, intervals: Seq_[tuple], strand: int = 1, **quals
) -> SeqFeature:
    """Compound feature; *intervals* must already be in transcription order."""
    parts = [FeatureLocation(s, e, strand=strand) for s, e in intervals]
    return SeqFeature(
        CompoundLocation(parts, operator="join"),
        type=key,
        qualifiers={k: v if isinstance(v, list) else [v] for k, v in quals.items()},
    )


class ThreeExonGene:
    """A 3-exon plus-strand gene on a synthetic genomic reference.

    ``genomic`` = upstream + exon1 + intron1 + exon2 + intron2 + exon3 + downstream.
    The CDS spans all three exons (ATG ... TAA, 264 bp, 88 codons).
    """

    def __init__(self, seed: int = 100):
        self.cds = orf(88, seed)
        self.exon_seqs = [self.cds[:90], self.cds[90:180], self.cds[180:]]
        self.upstream = rnd(100, seed + 1)
        self.downstream = rnd(100, seed + 2)
        self.introns = [intron(60, seed + 3), intron(70, seed + 4)]
        parts = [self.upstream]
        self.exons: List[tuple] = []
        pos = len(self.upstream)
        for i, exon in enumerate(self.exon_seqs):
            self.exons.append((pos, pos + len(exon)))
            parts.append(exon)
            pos += len(exon)
            if i < 2:
                parts.append(self.introns[i])
                pos += len(self.introns[i])
        parts.append(self.downstream)
        self.genomic = "".join(parts)
        self.length = len(self.genomic)

    def plus_features(self, **cds_quals) -> List[SeqFeature]:
        cds_quals.setdefault("gene", "TGX")
        cds_quals.setdefault("product", "test protein")
        cds_quals.setdefault("codon_start", "1")
        cds_quals.setdefault("transl_table", "1")
        return [
            simple_feature("gene", self.exons[0][0], self.exons[-1][1], 1, gene="TGX"),
            joined_feature("CDS", self.exons, 1, **cds_quals),
        ]

    def minus_genomic(self) -> str:
        return revcomp(self.genomic)

    def minus_features(self, **cds_quals) -> List[SeqFeature]:
        """The same gene on the reverse strand of ``minus_genomic()``."""
        n = self.length
        flipped = [(n - e, n - s) for s, e in self.exons]  # ascending genomic order flipped
        transcription_order = list(reversed(flipped))  # exon1 has the highest coordinates
        cds_quals.setdefault("gene", "TGX")
        cds_quals.setdefault("product", "test protein")
        cds_quals.setdefault("codon_start", "1")
        cds_quals.setdefault("transl_table", "1")
        return [
            simple_feature("gene", n - self.exons[-1][1], n - self.exons[0][0], -1, gene="TGX"),
            joined_feature("CDS", transcription_order, -1, **cds_quals),
        ]
