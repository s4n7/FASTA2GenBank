# FASTA2GenBank synthetic file-size benchmark

Environment: local container with 5.8 GiB reported RAM; Python 3.13; Biopython;
one synthetic single-record FASTA file per run. These are local process
measurements, not Streamlit Community Cloud or concurrent-user guarantees.

| FASTA size | Parse time | Peak process RSS | End-to-end status |
|---:|---:|---:|---|
| 10 MB | 0.27 s | 188 MB | Parsing passed |
| 50 MB | 0.56 s | 549 MB | Parsing only |
| 100 MB | 1.13 s | 998 MB | Parsing only |
| 200 MB | 1.98 s | 1,897 MB | Parsing only |

A separate 10 MB run exercised parsing, GenBank writing, Biopython re-parsing,
and seeded alignment against a 200 kb reference: parse 0.12 s, export 0.17 s,
validation 0.22 s, alignment 5.45 s, peak RSS 233 MB. The exported record was
10,485,760 bp and passed independent validation.
