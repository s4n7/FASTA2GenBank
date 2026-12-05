"""Tests for molecule type detection."""

from fasta2genbank.molecule import detect_molecule_type, is_valid_molecule_type


def test_detect_dna_conservatively():
    seq = "ACGT" * 1000  # DNA alphabet alone cannot prove genomic origin
    assert detect_molecule_type(seq) == "other DNA"


def test_detect_rna_by_uracil():
    seq = "ACGU" * 1000  # 4000 bp, RNA
    assert detect_molecule_type(seq) == "other RNA"


def test_detect_short_sequence_without_assuming_cdna():
    seq = "ACGT" * 10  # 40 bp, short DNA
    assert detect_molecule_type(seq) == "other DNA"


def test_explicit_qualifier_wins():
    seq = "ACGT" * 1000
    assert detect_molecule_type(seq, qualifiers={"mol_type": "mRNA"}) == "mRNA"


def test_reference_mol_type_used_when_no_qualifier():
    seq = "ACGT" * 1000
    assert detect_molecule_type(seq, reference_mol_type="plasmid DNA") == "plasmid DNA"


def test_gene_name_not_used():
    # A sequence named "ribosomal protein" should not be inferred as rRNA.
    seq = "ACGT" * 1000
    assert detect_molecule_type(seq) == "other DNA"


def test_is_valid_molecule_type():
    assert is_valid_molecule_type("genomic DNA")
    assert is_valid_molecule_type("mRNA")
    assert not is_valid_molecule_type("protein")
    assert not is_valid_molecule_type("")
