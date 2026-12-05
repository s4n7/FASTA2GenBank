"""FASTA2GenBank - Streamlit application."""

from __future__ import annotations

from typing import Dict, List, Optional

import pandas as pd
import streamlit as st
import streamlit.components.v1 as components

from fasta2genbank.cds import validate_cds
from fasta2genbank.editor import (
    EDITOR_COLUMNS,
    JOIN_COLUMN,
    PROVENANCE_COLUMN,
    features_to_rows,
    rows_to_features,
)
from fasta2genbank.export import build_text
from fasta2genbank.features import (
    FEATURE_TYPES,
    SOURCE_STATES,
    Feature,
    first_qualifier,
    validate_table,
)
from fasta2genbank.genbank import build_genbank_record, validate_genbank_record
from fasta2genbank.inputs import prepare_sequence_input
from fasta2genbank.matching import match_query_to_reference
from fasta2genbank.molecule import MOLECULE_TYPES, detect_molecule_type
from fasta2genbank.ncbi import NcbiClient
from fasta2genbank.provenance import NO_ALIGNMENT_SUPPORT, Provenance
from fasta2genbank.sequences import parse_fasta, parse_reference_record
from fasta2genbank.transfer import transfer_annotations

PAGE_SIZE = 20

st.set_page_config(page_title="FASTA2GenBank", page_icon="🧬", layout="wide")

st.markdown(
    """
    <style>
    /* FASTA2GenBank visual layer — presentation only */
    :root {
        --f2g-primary: #2459a6;
        --f2g-primary-soft: rgba(36, 89, 166, .09);
        --f2g-teal: #168477;
        --f2g-border: rgba(112, 130, 153, .24);
        --f2g-muted: #718096;
        --f2g-surface: var(--secondary-background-color);
        --f2g-shadow: 0 2px 10px rgba(25, 45, 75, .035);
    }

    .block-container {
        max-width: 1260px;
        padding: 1.65rem 2rem 3.5rem;
    }
    [data-testid="stAppViewContainer"] { scroll-behavior: smooth; }
    [data-testid="stHeader"] { background: transparent; }

    /* Header: compact, editorial, science-focused */
    .hero-card {
        display: flex;
        align-items: center;
        justify-content: space-between;
        gap: 1.5rem;
        position: relative;
        overflow: hidden;
        padding: 1.55rem 1.8rem;
        margin: .15rem 0 1.35rem;
        border: 1px solid rgba(36, 89, 166, .18);
        border-left: 4px solid var(--f2g-primary);
        border-radius: 12px;
        background: linear-gradient(105deg,
            rgba(36, 89, 166, .075),
            rgba(36, 89, 166, .025) 62%,
            rgba(22, 132, 119, .045));
        box-shadow: var(--f2g-shadow);
    }
    .hero-card:after {
        content: "";
        position: absolute;
        width: 190px;
        height: 190px;
        right: -88px;
        top: -115px;
        border: 1px solid rgba(36, 89, 166, .12);
        border-radius: 50%;
        box-shadow: 0 0 0 24px rgba(36, 89, 166, .025), 0 0 0 48px rgba(36, 89, 166, .018);
        pointer-events: none;
    }
    .hero-kicker {
        margin: 0 0 .38rem;
        color: var(--f2g-primary);
        font-size: .67rem;
        font-weight: 800;
        letter-spacing: .14em;
        text-transform: uppercase;
    }
    .hero-title {
        margin: 0;
        color: var(--text-color);
        font-size: clamp(1.75rem, 3.2vw, 2.25rem);
        line-height: 1.12;
        font-weight: 780;
        letter-spacing: -.04em;
    }
    .hero-sub {
        max-width: 760px;
        margin-top: .5rem;
        color: var(--text-color);
        opacity: .72;
        font-size: .9rem;
        line-height: 1.55;
    }
    .hero-tags { display:flex; flex-wrap:wrap; gap:.42rem; margin-top:.82rem; }
    .hero-tag {
        padding:.24rem .55rem;
        border:1px solid var(--f2g-border);
        border-radius:5px;
        background:rgba(255,255,255,.48);
        color:var(--text-color);
        opacity:.86;
        font-size:.68rem;
        font-weight:650;
    }

    /* Clear section hierarchy */
    .step-heading {
        display:flex;
        align-items:center;
        gap:.62rem;
        margin:.05rem 0 .72rem;
        color:var(--text-color);
        font-size:1.02rem;
        font-weight:750;
        letter-spacing:-.018em;
    }
    .step-badge {
        display:inline-flex;
        width:1.65rem;
        height:1.65rem;
        flex:0 0 1.65rem;
        align-items:center;
        justify-content:center;
        border:1px solid rgba(36, 89, 166, .16);
        border-radius:7px;
        background:var(--f2g-primary-soft);
        color:var(--f2g-primary);
        font-size:.74rem;
        font-weight:800;
    }
    .section-note {
        margin:-.25rem 0 .9rem 2.27rem;
        color:var(--f2g-muted);
        font-size:.8rem;
        line-height:1.45;
    }
    [data-testid="stVerticalBlockBorderWrapper"] {
        border:1px solid var(--f2g-border);
        border-radius:12px;
        box-shadow:var(--f2g-shadow);
    }

    /* Inputs and controls */
    [data-testid="stTextInput"] input,
    [data-testid="stTextArea"] textarea,
    [data-testid="stSelectbox"] [data-baseweb="select"] > div,
    [data-testid="stMultiSelect"] [data-baseweb="select"] > div {
        border-radius:7px !important;
    }
    [data-testid="stTextInput"] input:focus,
    [data-testid="stTextArea"] textarea:focus {
        border-color:rgba(36, 89, 166, .65) !important;
        box-shadow:0 0 0 1px rgba(36, 89, 166, .12) !important;
    }
    [data-testid="stFileUploader"] section {
        border:1px dashed rgba(36, 89, 166, .38);
        border-radius:9px;
        background:rgba(36, 89, 166, .025);
    }
    [data-testid="stToggle"] {
        min-height:2.45rem;
        padding:.38rem .62rem;
        border:1px solid var(--f2g-border);
        border-radius:7px;
        background:rgba(120, 135, 155, .035);
        transition:border-color .15s ease, background .15s ease;
    }
    [data-testid="stToggle"]:has(input:checked) {
        border-color:rgba(36, 89, 166, .42);
        background:var(--f2g-primary-soft);
    }
    [data-testid="stForm"] {
        padding:1.15rem 1.25rem 1.2rem;
        border:1px solid var(--f2g-border);
        border-radius:12px;
        background:var(--secondary-background-color);
        box-shadow:var(--f2g-shadow);
    }

    /* Buttons: quiet secondary actions, clear primary action */
    .stButton button, .stFormSubmitButton button,
    [data-testid="stDownloadButton"] button {
        min-height:2.4rem;
        border-radius:7px;
        font-weight:650;
        transition:transform .12s ease, box-shadow .12s ease;
    }
    button[kind="primary"] {
        border:1px solid var(--f2g-primary);
        background:var(--f2g-primary);
        box-shadow:0 2px 6px rgba(36, 89, 166, .14);
    }
    button[kind="primary"]:hover {
        border-color:#194782;
        background:#194782;
        box-shadow:0 4px 10px rgba(36, 89, 166, .18);
        transform:translateY(-1px);
    }

    /* Loaded reference and results */
    .ref-active {
        padding:.72rem .9rem;
        border:1px solid rgba(22, 132, 119, .3);
        border-radius:8px;
        background:rgba(22, 132, 119, .065);
        color:var(--text-color);
        font-size:.86rem;
        line-height:1.5;
    }
    .results-heading {
        margin:.15rem 0 .18rem;
        color:var(--text-color);
        font-size:1.48rem;
        font-weight:780;
        letter-spacing:-.035em;
    }
    .results-subheading {
        margin-bottom:1rem;
        color:var(--f2g-muted);
        font-size:.84rem;
    }
    [data-testid="stMetric"] {
        min-height:98px;
        padding:.82rem .95rem;
        border:1px solid var(--f2g-border);
        border-top:2px solid var(--f2g-primary);
        border-radius:9px;
        background:var(--secondary-background-color);
        box-shadow:var(--f2g-shadow);
    }
    [data-testid="stMetricLabel"] { font-size:.76rem; font-weight:650; opacity:.78; }
    [data-testid="stMetricValue"] { font-size:1.48rem; font-weight:760; letter-spacing:-.03em; }
    [data-testid="stExpander"] {
        border:1px solid var(--f2g-border);
        border-radius:9px;
        background:transparent;
    }
    [data-testid="stDataFrame"], [data-testid="stDataEditor"] {
        border:1px solid var(--f2g-border);
        border-radius:8px;
        overflow:hidden;
    }
    [data-testid="stCode"] { border:1px solid var(--f2g-border); border-radius:8px; }
    [data-testid="stAlert"] { border-radius:8px; }
    hr { border-color:var(--f2g-border); }

    @media (max-width: 760px) {
        .block-container { padding:1rem .8rem 2.5rem; }
        .hero-card { padding:1.2rem; }
        .hero-title { font-size:1.75rem; }
        [data-testid="stForm"] { padding:.8rem; }
    }
</style>
    """,
    unsafe_allow_html=True,
)

for _key, _default in (
    ("result", None),
    ("run_id", 0),
    ("scroll_to_results", False),
    ("reference_query", ""),
    ("reference_search_term", ""),
    ("reference_candidates", []),
    ("reference_total_count", 0),
    ("selected_reference_accession", ""),
    ("loaded_reference", None),
    ("show_reference_picker", False),
    ("upload_widget_version", 0),
    ("sequence_widget_version", 0),
):
    if _key not in st.session_state:
        st.session_state[_key] = _default

client = NcbiClient()


@st.cache_data(ttl=600, show_spinner=False)
def _cached_search_page(query: str, retmax: int, retstart: int):
    return NcbiClient().search_nucleotide_page(query, retmax=retmax, retstart=retstart)


# --------------------------------------------------------------------------- #
# Header
# --------------------------------------------------------------------------- #
st.markdown(
    """
    <div class="hero-card">
        <div>
            <div class="hero-kicker">Sequence annotation workspace</div>
            <div class="hero-title">🧬 FASTA2GenBank</div>
            <div class="hero-sub">Transfer NCBI RefSeq annotations to nucleotide FASTA records, review feature coordinates, check CDS features computationally, and export GenBank or table2asn files for review before submission.</div>
            <div class="hero-tags">
                <span class="hero-tag">NCBI RefSeq</span>
                <span class="hero-tag">Feature transfer</span>
                <span class="hero-tag">CDS validation</span>
                <span class="hero-tag">GenBank · table2asn</span>
            </div>
        </div>
    </div>
    """,
    unsafe_allow_html=True,
)

# --------------------------------------------------------------------------- #
# 1. Reference selection
# --------------------------------------------------------------------------- #
loaded_reference = st.session_state.get("loaded_reference")

with st.container(border=True):
    st.markdown(
        '<div class="step-heading"><span class="step-badge">1</span>Reference sequence</div>'
        '<div class="section-note">Choose an NCBI nucleotide record to use as the annotation source.</div>',
        unsafe_allow_html=True,
    )
    if loaded_reference and not st.session_state.get("show_reference_picker", False):
        info_col, change_col, clear_col = st.columns([6, 1, 1], vertical_alignment="center")
        with info_col:
            mol_label = loaded_reference.get("moltype") or "RefSeq"
            st.markdown(
                f'<div class="ref-active">● <strong>{loaded_reference["accession"]}</strong> · '
                f'<code>{mol_label}</code> · {loaded_reference.get("title", "")} '
                f'({loaded_reference["length"]:,} bp)</div>',
                unsafe_allow_html=True,
            )
        with change_col:
            if st.button("Change", key="change_ref_btn", width="stretch"):
                st.session_state["show_reference_picker"] = True
                st.rerun()
        with clear_col:
            if st.button("Clear", key="clear_ref_btn", width="stretch"):
                st.session_state["loaded_reference"] = None
                st.session_state["reference_query"] = ""
                st.session_state["reference_search_term"] = ""
                st.session_state["reference_candidates"] = []
                st.session_state["reference_total_count"] = 0
                st.session_state["selected_reference_accession"] = ""
                st.toast("Reference cleared.")
                st.rerun()
    else:
        reference_query = st.text_input(
            "Search NCBI Nucleotide",
            key="reference_query",
            placeholder="Search gene, organism, or accession (e.g. Homo sapiens HBB, NG_059281.1, NM_000518.5)…",
            label_visibility="collapsed",
        ).strip()

        if len(reference_query) >= 2:
            if st.session_state.get("reference_search_term") != reference_query:
                try:
                    with st.spinner("Searching NCBI RefSeq…"):
                        candidates, total_count = _cached_search_page(reference_query, PAGE_SIZE, 0)
                    st.session_state["reference_candidates"] = candidates
                    st.session_state["reference_total_count"] = total_count
                    st.session_state["reference_search_term"] = reference_query
                    st.session_state["selected_reference_accession"] = (
                        candidates[0]["accession"] if candidates else ""
                    )
                except Exception as exc:
                    st.session_state["reference_candidates"] = []
                    st.session_state["reference_total_count"] = 0
                    st.error(f"NCBI search failed: {exc}")
        else:
            st.session_state["reference_candidates"] = []
            st.session_state["reference_total_count"] = 0
            st.session_state["reference_search_term"] = ""

        candidates = st.session_state.get("reference_candidates", [])
        total_count = st.session_state.get("reference_total_count", 0)

        if len(reference_query) >= 2:
            if candidates:
                st.caption(f"Showing {len(candidates)} of {total_count:,} matches (scroll list to browse)")
                labels = {
                    item["accession"]: (
                        f"{item['accession']} [{item.get('moltype') or 'DNA/RNA'}] · "
                        f"{item.get('title', 'Untitled')} · {int(item.get('length') or 0):,} bp"
                    )
                    for item in candidates
                }
                with st.container(height=260, border=True):
                    selected = st.radio(
                        "Reference candidates",
                        options=list(labels),
                        format_func=lambda acc: labels[acc],
                        key="selected_reference_accession",
                        label_visibility="collapsed",
                    )

                btn_cols = st.columns([2, 2, 1, 3])
                with btn_cols[0]:
                    if st.button("Load reference", type="primary", width="stretch"):
                        try:
                            with st.spinner(f"Loading {selected}…"):
                                gb_text = client.fetch_reference_genbank([selected])
                                ref_record, ref_features = parse_reference_record(gb_text)
                            if ref_record is None:
                                st.error("NCBI returned no parseable GenBank record for this accession.")
                            else:
                                chosen = next((x for x in candidates if x["accession"] == selected), {})
                                st.session_state["loaded_reference"] = {
                                    "accession": selected,
                                    "title": chosen.get("title", ""),
                                    "moltype": chosen.get("moltype", ""),
                                    "length": ref_record.length,
                                    "sequence": str(ref_record.seq),
                                    "features": ref_features,
                                    "record": ref_record,
                                }
                                st.session_state["show_reference_picker"] = False
                                st.toast(f"Loaded reference {selected}")
                                st.rerun()
                        except Exception as exc:
                            st.error(f"Could not load {selected}: {exc}")
                with btn_cols[1]:
                    if len(candidates) < total_count:
                        if st.button(f"Load more ({min(PAGE_SIZE, total_count - len(candidates))})", width="stretch"):
                            try:
                                with st.spinner("Fetching more results…"):
                                    more, new_total = _cached_search_page(
                                        reference_query, PAGE_SIZE, len(candidates)
                                    )
                                existing = {c["accession"] for c in candidates}
                                merged = candidates + [c for c in more if c["accession"] not in existing]
                                st.session_state["reference_candidates"] = merged
                                st.session_state["reference_total_count"] = new_total
                                st.rerun()
                            except Exception as exc:
                                st.error(f"Could not load more results: {exc}")
                if loaded_reference:
                    with btn_cols[2]:
                        if st.button("Cancel", width="stretch"):
                            st.session_state["show_reference_picker"] = False
                            st.rerun()
            else:
                st.info("No RefSeq matches found. Try a gene symbol, organism, or exact accession.")


# --------------------------------------------------------------------------- #
# 2 & 3. Sequences and features
# --------------------------------------------------------------------------- #
with st.form("annotation_form"):
    st.markdown(
        '<div class="step-heading"><span class="step-badge">2</span>'
        'Sequence input</div>'
        '<div class="section-note">Upload a FASTA file or paste nucleotide sequence data.</div>',
        unsafe_allow_html=True,
    )

    upload_col, paste_col = st.columns(2)

    with upload_col:
        uploaded_file = st.file_uploader(
            "Upload FASTA file (max 10 MB)",
            type=["fa", "fasta", "fna", "ffn", "fas", "txt"],
            key=f"sequence_upload_input_{st.session_state['upload_widget_version']}",
        )

    with paste_col:
        query_text = st.text_area(
            "Or paste FASTA / raw DNA",
            height=135,
            placeholder=">Sequence1\nATGGAGGAGCCATGATGCTGGGCACAGTGGATGCCAGTGCCAGAG",
            key=f"sequence_text_input_{st.session_state['sequence_widget_version']}",
        )

    # Clear DNA button directly below sequence inputs
    clear_col, _ = st.columns([1, 4])
    with clear_col:
        clear_seq = st.form_submit_button(
            "🗑️ Clear DNA",
            width="stretch",
        )

    st.markdown(
        '<div class="step-heading"><span class="step-badge">3</span>'
        'Features to export</div>'
        '<div class="section-note">Select the feature types to transfer from the reference record.</div>',
        unsafe_allow_html=True,
    )

    primary_feature_types = ["UTR", "CDS", "exon", "intron", "gene", "variation"]
    default_on = {"UTR", "CDS", "exon", "intron", "gene"}

    feature_cols = st.columns(len(primary_feature_types))
    selected_features: List[str] = []

    for idx, fkey in enumerate(primary_feature_types):
        with feature_cols[idx]:
            label = "Variations" if fkey == "variation" else fkey
            if st.toggle(
                label,
                value=(fkey in default_on),
                key=f"feature_transfer_{fkey}",
            ):
                selected_features.append(fkey)

    other_feature_types = [
        k for k in FEATURE_TYPES
        if k not in {"source", "5'UTR", "3'UTR", *primary_feature_types}
    ]

    with st.expander("Output & advanced options", expanded=False):
        opt1, opt2 = st.columns(2)

        with opt1:
            output_format = st.selectbox(
                "Output format",
                options=["table2asn feature table", "GenBank flat file"],
            )
            auto_transfer_choice = st.toggle(
                "Transfer reference annotations",
                value=True,
            )

        with opt2:
            molecule_type_choice = st.selectbox(
                "Molecule type",
                options=["Auto-detect"] + sorted(MOLECULE_TYPES),
            )
            submission_clean_choice = st.toggle(
                "Submission-clean qualifiers (omit reference protein_id / inference / exon synonyms)",
                value=True,
            )

        extra_features = st.multiselect(
            "Additional INSDC feature types",
            options=other_feature_types,
            default=[],
        )

        selected_features.extend(extra_features)

        if not auto_transfer_choice:
            selected_features = []

    # Main action button
    submitted = st.form_submit_button(
        "Generate annotation",
        type="primary",
        width="stretch",
    )

# Clear DNA handling (keep outside the form)
if clear_seq:
    st.session_state["sequence_widget_version"] += 1
    st.session_state["upload_widget_version"] += 1
    st.toast("Sequence input cleared.")
    st.rerun()


def run_annotation(
    client: NcbiClient,
    organism: str,
    gene: str,
    query_text: str,
    auto_transfer: bool,
    molecule_type: str = "",
    selected_features: Optional[List[str]] = None,
    include_notes: bool = False,
    submission_clean: bool = True,
    selected_reference_accession: str = "",
) -> dict:
    warnings: List[str] = []
    errors: List[str] = []
    payload_lengths: Dict[str, int] = {}
    cds_validation: Dict[str, List[dict]] = {}

    if query_text.strip():
        try:
            subjects = parse_fasta(query_text)
        except ValueError as exc:
            return {
                "sequences": {}, "payload_lengths": {}, "reference_id": "", "region": "",
                "warnings": warnings, "errors": [str(exc)],
                "molecule_type": molecule_type or "other DNA", "cds_validation": {},
            }
    else:
        subjects = []

    reference, ref_features, reference_id, region_label = None, [], "", ""
    if selected_reference_accession:
        try:
            gb_text = client.fetch_reference_genbank([selected_reference_accession])
            reference, parsed_features = parse_reference_record(gb_text)
            if reference is not None:
                ref_features = [item for item in parsed_features if item["key"] in FEATURE_TYPES]
                reference_id = selected_reference_accession
                region_label = "selected NCBI accession"
            else:
                errors.append(f"NCBI returned no parseable record for {selected_reference_accession}.")
        except Exception as exc:  # noqa: BLE001
            errors.append(f"Could not fetch {selected_reference_accession}: {exc}")
    elif subjects:
        warnings.append("No reference selected; creating source-only records.")

    if reference is None:
        fallback_sequences = {}
        for subject in subjects:
            seq_str = str(subject.seq).upper()
            mol = molecule_type or detect_molecule_type(seq_str)
            fallback_sequences[subject.identifier] = {
                "length": subject.length,
                "features": [
                    Feature(
                        key="source", start=0, end=subject.length, strand=1, source="Manual",
                        qualifiers={"mol_type": mol, **({"organism": organism} if organism else {})},
                        provenance=Provenance(evidence_level=NO_ALIGNMENT_SUPPORT, database="none"),
                    )
                ],
                "sequence": seq_str,
            }
            payload_lengths[subject.identifier] = subject.length
            cds_validation[subject.identifier] = []
        return {
            "sequences": fallback_sequences, "payload_lengths": payload_lengths,
            "reference_id": "", "region": "", "warnings": warnings, "errors": errors,
            "molecule_type": molecule_type or "other DNA", "cds_validation": cds_validation,
        }

    if not subjects:
        subjects = [reference]

    detected_mol = detect_molecule_type(str(subjects[0].seq), qualifiers={})
    final_molecule_type = molecule_type or detected_mol
    sequences: Dict[str, dict] = {}

    for subject in subjects:
        match_result = None
        try:
            match_result = match_query_to_reference(
                str(subject.seq), str(reference.seq),
                reference_accession=reference_id, reference_length=reference.length,
            )
        except Exception:  # noqa: BLE001
            warnings.append(f"Could not align {subject.identifier} to {reference_id}.")

        transfer_notes: List[str] = []
        features = (
            transfer_annotations(
                ref_features=ref_features, reference=reference, subject=subject,
                match_result=match_result, selected_features=selected_features,
                include_notes=include_notes, submission_clean=submission_clean,
                molecule_type_override=molecule_type,
                diagnostics=transfer_notes,
            )
            if auto_transfer else []
        )
        # Anything withheld, skipped or inferred is reported, never silent.
        warnings.extend(f"{subject.identifier}: {message}" for message in transfer_notes)

        if not features:
            seq_str_src = str(subject.seq).upper()
            features = [
                Feature(
                    key="source", start=0, end=subject.length, strand=1, source="Manual",
                    qualifiers={"mol_type": molecule_type or detect_molecule_type(seq_str_src)},
                    provenance=Provenance(evidence_level=NO_ALIGNMENT_SUPPORT, database="none"),
                )
            ]

        seq_str = str(subject.seq).upper()
        n_annotations = sum(1 for feature in features if feature.key != "source")
        if not auto_transfer:
            map_status = "Transfer switched off"
        elif match_result is None:
            map_status = "Alignment failed"
        elif match_result.ambiguous:
            map_status = "Withheld: ambiguous mapping"
        elif n_annotations:
            map_status = "Annotated"
        else:
            map_status = "No annotations transferred"
        aligned = bool(match_result is not None and match_result.aligned_blocks)
        sequences[subject.identifier] = {
            "length": subject.length, "features": features, "sequence": seq_str,
            "match": {
                "orientation": match_result.orientation if aligned else None,
                "identity": match_result.identity if aligned else None,
                "query_coverage": match_result.query_coverage if aligned else None,
                "ambiguous": bool(match_result is not None and match_result.ambiguous),
                "annotations": n_annotations,
                "status": map_status,
            },
        }
        payload_lengths[subject.identifier] = subject.length

        cds_results = []
        for feature in features:
            if feature.key == "CDS":
                res = validate_cds(
                    seq_str, feature.start, feature.end, feature.strand,
                    feature.qualifiers, feature.parts,
                )
                cds_results.append({
                    "feature": feature.key, "start": feature.start + 1, "end": feature.end,
                    "valid": res.valid, "errors": res.errors, "warnings": res.warnings,
                })
        if cds_results:
            cds_validation[subject.identifier] = cds_results

    return {
        "sequences": sequences,
        "payload_lengths": payload_lengths,
        "reference_id": reference_id,
        "region": region_label,
        "warnings": warnings,
        "errors": errors,
        "molecule_type": final_molecule_type,
        "cds_validation": cds_validation,
    }


if submitted:
    st.session_state["run_id"] += 1
    try:
        sequence_text = prepare_sequence_input(
            pasted_text=query_text,
            upload_name=uploaded_file.name if uploaded_file else None,
            upload_bytes=uploaded_file.getvalue() if uploaded_file else None,
        )
    except ValueError as exc:
        st.session_state["result"] = {
            "sequences": {}, "reference_id": "", "region": "",
            "warnings": [], "errors": [str(exc)],
        }
        st.session_state["scroll_to_results"] = True
    else:
        selected_acc = (st.session_state.get("loaded_reference") or {}).get("accession", "")
        if not sequence_text.strip() and not selected_acc:
            st.session_state["result"] = {
                "sequences": {}, "reference_id": "", "region": "",
                "warnings": [], "errors": ["Provide a FASTA sequence or load an NCBI reference."],
            }
            st.session_state["scroll_to_results"] = True
        else:
            with st.status("Running annotation pipeline…", expanded=True) as status:
                st.write("Validating FASTA input and loading reference annotations…")
                res = run_annotation(
                    client=client, organism="", gene="",
                    query_text=sequence_text, auto_transfer=auto_transfer_choice,
                    molecule_type=("" if molecule_type_choice == "Auto-detect" else molecule_type_choice),
                    selected_features=selected_features, include_notes=False,
                    submission_clean=submission_clean_choice,
                    selected_reference_accession=selected_acc,
                )
                st.session_state["result"] = res
                st.session_state["scroll_to_results"] = True
                if res.get("errors"):
                    status.update(label="Annotation finished with errors", state="error", expanded=False)
                else:
                    status.update(label="Annotation complete", state="complete", expanded=False)
                    st.toast("Annotation ready below.")

# --------------------------------------------------------------------------- #
# Results
# --------------------------------------------------------------------------- #
result = st.session_state.get("result")
run_id = st.session_state["run_id"]

if result:
    st.divider()
    st.markdown('<div id="results-section"></div>', unsafe_allow_html=True)
    st.markdown('<div class="results-heading">Annotation results</div><div class="results-subheading">Review sequence statistics, validate transferred features, and export your annotated records.</div>', unsafe_allow_html=True)

    for warning in result.get("warnings", []):
        st.warning(warning)
    for error in result.get("errors", []):
        st.error(error)

    sequences = result.get("sequences", {})
    if sequences:
        total_bp = sum(p.get("length", 0) for p in sequences.values())
        total_features = sum(len(p.get("features", [])) for p in sequences.values())
        transferred = sum(
            1 for p in sequences.values() for f in p.get("features", []) if f.source == "Transferred"
        )
        m1, m2, m3, m4 = st.columns(4)
        m1.metric("Sequences", f"{len(sequences):,}")
        m2.metric("Total length", f"{total_bp:,} bp")
        m3.metric("Features", f"{total_features:,}")
        m4.metric("Transferred", f"{transferred:,}")

        def _pct(value):
            return f"{value:.1%}" if value is not None else "–"

        summary_rows = []
        for seq_id, payload in sequences.items():
            match = payload.get("match") or {}
            summary_rows.append({
                "Sequence": seq_id,
                "Length (bp)": payload.get("length", 0),
                "Orientation": match.get("orientation") or "–",
                "Identity": _pct(match.get("identity")),
                "Query coverage": _pct(match.get("query_coverage")),
                "Annotations": match.get(
                    "annotations", sum(1 for f in payload.get("features", []) if f.key != "source")
                ),
                "Status": match.get("status", "Source only (no reference)"),
            })
        st.dataframe(pd.DataFrame(summary_rows), hide_index=True, width="stretch")
        st.caption(
            "Identity and coverage describe how each sequence aligns to the reference. They are "
            "computational support for the transferred annotations, not experimental verification. "
            "Review the annotations and run NCBI's table2asn or Submission Portal validation before submitting."
        )
        # Filled in after validation below, but rendered here so it is never hidden in a collapsed section.
        readiness = st.container()

        sequences_features: Dict[str, List[Feature]] = {}
        sequence_validity: Dict[str, bool] = {}
        sequence_problems: Dict[str, List[str]] = {}
        edited_cds_validation: Dict[str, List[dict]] = {}

        with st.expander("Review & edit feature tables", expanded=False):
            st.caption(
                "Edit coordinates, qualifiers or strand below. Repeat a qualifier name on several rows to "
                "keep several values (for example two db_xref entries). The Provenance column reports "
                "computational alignment support only."
            )
            for seq_id, payload in sequences.items():
                st.markdown(f"**{seq_id}** ({payload['length']:,} bp)")
                frame = pd.DataFrame(features_to_rows(payload["features"]), columns=EDITOR_COLUMNS)
                edited = st.data_editor(
                    frame, num_rows="dynamic", width="stretch", hide_index=True,
                    column_config={
                        "Key": st.column_config.SelectboxColumn("Key", options=FEATURE_TYPES, required=True),
                        "Start (1-based)": st.column_config.NumberColumn("Start (1-based)", min_value=1, step=1),
                        "End": st.column_config.NumberColumn("End", min_value=1, step=1),
                        "Strand": st.column_config.SelectboxColumn("Strand", options=["+", "-"], required=True),
                        "Source": st.column_config.SelectboxColumn("Source", options=SOURCE_STATES, required=True),
                        JOIN_COLUMN: st.column_config.TextColumn(
                            JOIN_COLUMN, disabled=True,
                            help="Parts of a joined feature, in transcription order (read-only). "
                                 "Changing Start or End removes the join.",
                        ),
                        PROVENANCE_COLUMN: st.column_config.TextColumn(
                            PROVENANCE_COLUMN, disabled=True,
                            help="Computational support from the alignment to the reference (read-only): "
                                 "alignment_supported, partially_supported, inferred or no_alignment_support. "
                                 "This is not experimental verification.",
                        ),
                        "Qualifier": st.column_config.TextColumn(
                            "Qualifier",
                            help="Qualifier name, e.g. gene, product, db_xref. Repeat the same name on several "
                                 "rows to keep several values (db_xref, EC_number, note ...).",
                        ),
                        "Value": st.column_config.TextColumn("Value"),
                    },
                    key=f"editor_{run_id}_{seq_id}",
                )
                features, row_errors = rows_to_features(edited, seq_id)
                val_errors = (
                    validate_table(features, seq_id, sequence_length=payload["length"])
                    if features else ["No features to export."]
                )
                for msg in dict.fromkeys(row_errors + val_errors):
                    st.error(msg)
                sequence_validity[seq_id] = bool(features) and not row_errors and not val_errors
                sequence_problems[seq_id] = list(dict.fromkeys(row_errors + val_errors))
                sequences_features[seq_id] = features

                for feat in features:
                    if feat.key == "CDS":
                        res = validate_cds(
                            payload.get("sequence", ""), feat.start, feat.end,
                            feat.strand, feat.qualifiers, feat.parts,
                        )
                        edited_cds_validation.setdefault(seq_id, []).append({
                            "start": feat.start + 1, "end": feat.end,
                            "valid": res.valid, "errors": res.errors, "warnings": res.warnings,
                        })

                # CDS errors are blocking (like coordinate errors); CDS warnings are not.
                cds_blocking = [
                    err for item in edited_cds_validation.get(seq_id, []) for err in item["errors"]
                ]
                if cds_blocking:
                    sequence_validity[seq_id] = False
                    sequence_problems[seq_id] = sequence_problems.get(seq_id, []) + list(dict.fromkeys(cds_blocking))
                    st.error(
                        f"{seq_id}: {len(cds_blocking)} blocking CDS error(s) must be fixed before "
                        "this sequence can be exported (details under 'CDS validation')."
                    )

        with readiness:
            n_total = len(sequence_validity)
            n_ready = sum(1 for ok in sequence_validity.values() if ok)
            if n_total and n_ready == n_total:
                st.success(f"{n_ready} of {n_total} sequence(s) passed validation and can be exported below.")
            elif n_total:
                blocked_lines = []
                for blocked_id, ok in sequence_validity.items():
                    if ok:
                        continue
                    problems = sequence_problems.get(blocked_id, []) or ["see the feature table"]
                    extra = len(problems) - 3
                    blocked_lines.append(
                        f"- **{blocked_id}**: " + "; ".join(problems[:3]) + (f" (+{extra} more)" if extra > 0 else "")
                    )
                outcome = (
                    "Nothing can be exported until this is fixed."
                    if n_ready == 0
                    else f"The other {n_ready} sequence(s) are exported below."
                )
                st.error(
                    f"{n_total - n_ready} of {n_total} sequence(s) cannot be exported yet. {outcome} "
                    "Open **Review & edit feature tables** to fix them.\n\n" + "\n".join(blocked_lines)
                )

        if edited_cds_validation:
            has_cds_issues = any(
                c["errors"] or c["warnings"]
                for items in edited_cds_validation.values() for c in items
            )
            with st.expander("CDS validation", expanded=has_cds_issues):
                for seq_id, cds_list in edited_cds_validation.items():
                    for cds in cds_list:
                        st.caption(
                            f"{seq_id} CDS {cds['start']}..{cds['end']}: "
                            f"{'passed computational checks' if cds['valid'] else 'BLOCKING ERRORS'}"
                        )
                        for err in cds["errors"]:
                            st.error(err)
                        for warn in cds["warnings"]:
                            st.warning(warn)

        export_sequences = {
            sid: feats for sid, feats in sequences_features.items() if sequence_validity.get(sid, False)
        }
        if export_sequences:
            if output_format == "GenBank flat file":
                for seq_id, features in export_sequences.items():
                    seq_len = sequences[seq_id]["length"]
                    mol = next(
                        (first_qualifier(f.qualifiers, "mol_type") for f in features if f.key == "source" and first_qualifier(f.qualifiers, "mol_type")),
                        result.get("molecule_type", "other DNA"),
                    )
                    try:
                        gb_text = build_genbank_record(
                            seq_id=seq_id,
                            sequence=sequences[seq_id].get("sequence", "N" * seq_len),
                            features=features,
                            molecule_type=mol,
                        )
                    except ValueError as exc:
                        st.error(f"{seq_id}: cannot write GenBank record: {exc}")
                        continue
                    valid, gb_errors, _ = validate_genbank_record(gb_text)
                    for err in gb_errors:
                        st.error(err)
                    if valid:
                        st.subheader(f"GenBank — {seq_id}")
                        st.code(gb_text, language="text")
                        st.download_button(
                            f"Download {seq_id}.gb", data=gb_text,
                            file_name=f"{seq_id}.gb", mime="text/plain",
                            type="primary", width="stretch",
                            key=f"gb_dl_{run_id}_{seq_id}",
                        )
            else:
                exported_text = build_text(export_sequences)
                st.subheader("Export feature table")
                st.code(exported_text, language="text")
                st.download_button(
                    "Download feature_table.txt",
                    data=exported_text,
                    file_name="feature_table.txt",
                    mime="text/plain",
                    type="primary",
                    width="stretch",
                    key=f"dl_{run_id}",
                )

    if st.session_state.pop("scroll_to_results", False):
        components.html(
            """
            <script>
            setTimeout(() => {
                const el = window.parent.document.getElementById("results-section");
                if (el) { el.scrollIntoView({ behavior: "smooth", block: "start" }); }
            }, 80);
            </script>
            """,
            height=0,
        )
