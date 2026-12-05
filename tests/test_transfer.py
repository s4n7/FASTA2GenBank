"""Regression tests for splice-aware transfer, UTR/intron derivation, and premature stop codons."""

from Bio.Seq import Seq

from fasta2genbank.export import build_table_text
from fasta2genbank.matching import match_query_to_reference
from fasta2genbank.sequences import Sequence
from fasta2genbank.transfer import transfer_annotations

PZ780857 = (
    "gcagagccatctattgcttacatttgcttctgacacaactgtgttcactagcaacctcaa"
    "acagacaccatggtgcatctgactcctgaggagaagtctgccgttactgccctgtggggc"
    "aaggtgaacgtggatgaagttggtggtgaggccctgggcaggttggtatcaaggttacaa"
    "gacaggtttaaggagaccaatagaaactgggcatgtggagacagagaagactcttgggtt"
    "tctgataggcactgactctctctgcctattggtctattttcccacccttaggctgctggt"
    "ggtctacccttggacccagaggttctttgagtcctttggggatctgtccactcctgatgc"
    "tgttatgggcaaccctaaggtgaaggctcatggcaagaaagtgctcggtgcctttagtga"
    "tggcctggctcacctggacaacctcaagggcacctttgccacactgagtgagctgcactg"
    "tgacaagctgcacgtggatcctgagaacttcagggtgagtctatgggacgcttgat"
).upper()

PZ780858 = (
    "gcagagccatctattgcttacatttgcttctgacacaactgtgttcactagcaacctcaa"
    "acagacaccatggtgcacctgactcctgtggagaagtctgccgttactgccctgtagggc"
    "aaggtgaacgtggatgaagttggtggtgaggccctgggcaggttggtatcaaggttacaa"
    "gacaggtttaaggagaccaatagaaactgggcatgtggagacagagaagactcttgggtt"
    "tctgataggcactgactctctctgcctattggtctattttcccacccttaggctgctggt"
    "ggtctacccttggacccagaggttctttgagtcctttggggatctgtccactcctgatgc"
    "tgttatgggcaaccctaaggtgaaggctcatggcaagaaagtgctcggtgcctttagtga"
    "tggcctggctcacctggacaacctcaagggcacctttgccacactgagtgagctgcactg"
    "tgacaagctgcacgtggatcctgagaacttcagggtgagtctatgggacgcttgat"
).upper()

REF_EXON1 = PZ780857[19:161]
REF_EXON2 = PZ780857[291:514]
REF_EXON3 = "GCTCCTGGGCAACGTGCTGGTCTGTGTGCTGGCCCATCACTTTGGCAAAGAATTCACCCCACCAGTGCAGGCTGCCTATCAGAAAGTGGTGGCTGGTGTGGCTAATGCCCTGGCCCACAAGTATCACTAA"
REF_SEQ = REF_EXON1 + REF_EXON2 + REF_EXON3

REF_FEATURES = [
    {"key": "source", "start": 0, "end": len(REF_SEQ), "strand": 1,
     "qualifiers": {"organism": ["Homo sapiens"], "mol_type": ["mRNA"]}, "parts": []},
    {"key": "gene", "start": 0, "end": len(REF_SEQ), "strand": 1,
     "qualifiers": {"gene": ["HBB"]}, "parts": []},
    {"key": "exon", "start": 0, "end": len(REF_EXON1), "strand": 1,
     "qualifiers": {"gene": ["HBB"], "inference": ["alignment:Splign:2.1.0"]}, "parts": []},
    {"key": "exon", "start": len(REF_EXON1), "end": len(REF_EXON1) + len(REF_EXON2), "strand": 1,
     "qualifiers": {"gene": ["HBB"], "inference": ["alignment:Splign:2.1.0"]}, "parts": []},
    {"key": "exon", "start": len(REF_EXON1) + len(REF_EXON2), "end": len(REF_SEQ), "strand": 1,
     "qualifiers": {"gene": ["HBB"], "inference": ["alignment:Splign:2.1.0"]}, "parts": []},
    {"key": "CDS", "start": 50, "end": len(REF_SEQ), "strand": 1,
     "qualifiers": {"gene": ["HBB"], "product": ["hemoglobin subunit beta"],
                    "protein_id": ["NP_000509.1"], "codon_start": ["1"], "transl_table": ["1"]},
     "parts": []},
]


def test_pz780857_genomic_structure_and_partial_markers():
    ref = Sequence("NM_000518.5", Seq(REF_SEQ))
    subj = Sequence("PZ780857", Seq(PZ780857))
    match = match_query_to_reference(PZ780857, REF_SEQ, "NM_000518.5", len(REF_SEQ))
    feats = transfer_annotations(
        REF_FEATURES, ref, subj, match,
        selected_features=["UTR", "CDS", "exon", "intron", "gene"],
    )
    table = build_table_text("PZ780857", feats)
    src = next(f for f in feats if f.key == "source")
    assert src.qualifiers["mol_type"] == "genomic DNA"
    assert "20\t>536\tgene" in table
    assert "20\t161\texon" in table
    assert "162\t291\tintron" in table
    assert "292\t514\texon" in table
    assert "515\t>536\tintron" in table
    assert "20\t69\t5'UTR" in table
    assert "70\t161\tCDS\n292\t>514" in table
    assert "NP_000509.1" not in table
    assert "Splign" not in table


def test_pz780858_premature_stop_truncates_cds_and_emits_variations():
    ref = Sequence("NM_000518.5", Seq(REF_SEQ))
    subj = Sequence("PZ780858", Seq(PZ780858))
    match = match_query_to_reference(PZ780858, REF_SEQ, "NM_000518.5", len(REF_SEQ))
    feats = transfer_annotations(
        REF_FEATURES, ref, subj, match,
        selected_features=["UTR", "CDS", "exon", "intron", "gene", "variation"],
    )
    table = build_table_text("PZ780858", feats)
    assert "70\t117\tCDS" in table
    assert "c.47G>A (p.Trp16Ter)" in table
    assert "c.20A>T (p.Glu7Val)" in table
    assert any(f.key == "variation" and "c.47G>A" in f.qualifiers.get("note", "") for f in feats)
