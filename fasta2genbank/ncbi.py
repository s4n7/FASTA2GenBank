"""NCBI public-service client: E-utilities + BLAST URL API."""

from __future__ import annotations

import re
import time
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

import requests

BASE_EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
BASE_BLAST = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
DEFAULT_USER_AGENT = "FASTA2GenBank/1.5 (Streamlit; NCBI E-utilities client)"


@dataclass
class NcbiClient:
    """Thin wrapper around NCBI E-utilities and the BLAST URL API."""

    api_key: str = ""
    tool: str = "fasta2genbank"
    user_agent: str = DEFAULT_USER_AGENT
    timeout: int = 30
    max_retries: int = 3
    backoff: float = 1.5
    _session: requests.Session = field(default_factory=requests.Session, repr=False)

    def __post_init__(self) -> None:
        self._session.headers.update({"User-Agent": self.user_agent})

    def _get(self, url: str, params: Optional[Dict[str, str]] = None) -> requests.Response:
        last_error: Optional[Exception] = None
        for attempt in range(self.max_retries):
            try:
                resp = self._session.get(url, params=params, timeout=self.timeout)
                if resp.status_code == 200:
                    return resp
                if resp.status_code in (429, 500, 502, 503, 504):
                    time.sleep(self.backoff ** attempt)
                    continue
                resp.raise_for_status()
            except requests.RequestException as exc:
                last_error = exc
                time.sleep(self.backoff ** attempt)
        if last_error is not None:
            raise last_error
        raise RuntimeError(f"NCBI request failed after {self.max_retries} attempts: {url}")

    def esearch(
        self,
        db: str = "nucleotide",
        term: str = "",
        retmax: int = 10,
        retmode: str = "json",
        retstart: int = 0,
    ) -> Dict:
        params: Dict[str, str] = {
            "db": db,
            "term": term,
            "retmax": str(retmax),
            "retmode": retmode,
        }
        if retstart > 0:
            params["retstart"] = str(retstart)
        if self.api_key:
            params["api_key"] = self.api_key
        if self.tool:
            params["tool"] = self.tool
        resp = self._get(BASE_EUTILS + "esearch.fcgi", params=params)
        return resp.json()

    def esummary(self, db: str = "nucleotide", id_list: List[str] = ()) -> Dict:
        if not id_list:
            return {}
        params: Dict[str, str] = {
            "db": db,
            "id": ",".join(id_list),
            "retmode": "json",
        }
        if self.api_key:
            params["api_key"] = self.api_key
        resp = self._get(BASE_EUTILS + "esummary.fcgi", params=params)
        return resp.json()

    def efetch(
        self,
        db: str = "nucleotide",
        id_list: List[str] = (),
        rettype: str = "fasta",
        retmode: str = "text",
        seq_start: Optional[int] = None,
        seq_stop: Optional[int] = None,
    ) -> str:
        if not id_list:
            return ""
        params: Dict[str, str] = {
            "db": db,
            "id": ",".join(id_list),
            "rettype": rettype,
            "retmode": retmode,
        }
        if seq_start is not None:
            params["seq_start"] = str(seq_start)
        if seq_stop is not None:
            params["seq_stop"] = str(seq_stop)
        if self.api_key:
            params["api_key"] = self.api_key
        resp = self._get(BASE_EUTILS + "efetch.fcgi", params=params)
        return resp.text

    def find_reference(
        self,
        gene: str,
        organism: str,
        refseq_only: bool = True,
    ) -> List[Dict[str, str]]:
        clauses: List[str] = []
        if organism:
            clauses.append(f"{organism}[Organism]")
        if refseq_only:
            clauses.append("refseq[Filter]")

        terms: List[str] = []
        if gene:
            terms.append(" AND ".join([f"{gene}[Gene Name]"] + clauses))
            terms.append(" AND ".join([f"{gene}[All Fields]"] + clauses))
        elif clauses:
            terms.append(" AND ".join(clauses))
        if not terms:
            return []

        id_list: List[str] = []
        for term in dict.fromkeys(terms):
            result = self.esearch(db="nucleotide", term=term, retmax=20)
            id_list = result.get("esearchresult", {}).get("idlist", [])
            if id_list:
                break
        if not id_list:
            return []

        summary = self.esummary(db="nucleotide", id_list=id_list)
        docsum = summary.get("result", {})
        candidates: List[Dict[str, str]] = []
        for uid in id_list:
            item = docsum.get(uid, {})
            candidates.append(
                {
                    "id": uid,
                    "title": item.get("title", ""),
                    "accession": item.get("accessionversion", item.get("caption", uid)),
                    "length": item.get("slen", ""),
                }
            )
        return candidates

    def search_nucleotide_page(
        self, query: str, retmax: int = 20, retstart: int = 0
    ) -> Tuple[List[Dict[str, str]], int]:
        """Search NCBI Nucleotide with pagination; returns (candidates, total_count)."""
        query = (query or "").strip()
        if not query:
            return [], 0
        safe_query = query.replace("[", " ").replace("]", " ").strip()
        accession_pattern = re.compile(
            r"(?i)\b(?:[A-Z]{1,4}_\d{5,}|[A-Z]{1,2}\d{5,})(?:\.\d+)?\b"
        )
        accession_match = accession_pattern.search(safe_query)
        if accession_match:
            term = f"{accession_match.group(0)}[Accession]"
        else:
            term = f"({safe_query}[All Fields]) AND refseq[Filter]"

        result = self.esearch(db="nucleotide", term=term, retmax=retmax, retstart=retstart)
        esearch_res = result.get("esearchresult", {})
        ids = esearch_res.get("idlist", [])
        try:
            total_count = int(esearch_res.get("count") or len(ids))
        except (TypeError, ValueError):
            total_count = len(ids)
        if not ids:
            return [], total_count

        summary = self.esummary(db="nucleotide", id_list=ids).get("result", {})
        candidates: List[Dict[str, str]] = []
        for uid in ids:
            item = summary.get(uid, {})
            accession = item.get("accessionversion") or item.get("caption") or uid
            candidates.append(
                {
                    "id": str(uid),
                    "accession": str(accession),
                    "title": str(item.get("title", "")),
                    "length": str(item.get("slen", "")),
                    "moltype": str(item.get("moltype", "")),
                }
            )
        return candidates, total_count

    def search_nucleotide(self, query: str, retmax: int = 12) -> List[Dict[str, str]]:
        """Search NCBI Nucleotide and return candidate records."""
        candidates, _ = self.search_nucleotide_page(query, retmax=retmax, retstart=0)
        return candidates

    def find_gene_location(
        self, gene: str, organism: str = ""
    ) -> Optional[Dict[str, object]]:
        if not gene:
            return None
        term = f"{gene}[Gene Name]"
        if organism:
            term += f" AND {organism}[Organism]"

        result = self.esearch(db="gene", term=term, retmax=5)
        id_list = result.get("esearchresult", {}).get("idlist", [])
        if not id_list:
            return None

        summary = self.esummary(db="gene", id_list=id_list)
        docsum = summary.get("result", {})
        for uid in id_list:
            item = docsum.get(uid, {})
            infos = item.get("genomicinfo") or []
            if isinstance(infos, dict):
                infos = [infos]
            for info in infos:
                accession = info.get("chraccver")
                raw_start = info.get("chrstart")
                raw_stop = info.get("chrstop")
                if not accession or raw_start is None or raw_stop is None:
                    continue
                try:
                    start, stop = int(raw_start), int(raw_stop)
                except (TypeError, ValueError):
                    continue
                low, high = sorted((start, stop))
                if low < 1 or high < low:
                    continue
                return {
                    "gene_id": uid,
                    "name": item.get("name", gene),
                    "description": item.get("description", ""),
                    "accession": accession,
                    "start": low,
                    "end": high,
                }
        return None

    def fetch_reference_fasta(
        self, id_list: List[str], seq_start: Optional[int] = None, seq_stop: Optional[int] = None
    ) -> str:
        return self.efetch("nucleotide", id_list, "fasta", "text", seq_start, seq_stop)

    def fetch_reference_genbank(
        self, id_list: List[str], seq_start: Optional[int] = None, seq_stop: Optional[int] = None
    ) -> str:
        return self.efetch("nucleotide", id_list, "gb", "text", seq_start, seq_stop)

    def blast_put(
        self,
        query: str,
        database: str = "nt",
        program: str = "blastn",
        expect: float = 1e-5,
        hitlist_size: int = 10,
    ) -> str:
        params: Dict[str, str] = {
            "CMD": "Put", "PROGRAM": program, "DATABASE": database,
            "QUERY": query, "EXPECT": str(expect), "HITLIST_SIZE": str(hitlist_size),
        }
        if self.tool:
            params["TOOL"] = self.tool
        resp = self._session.post(BASE_BLAST, data=params, timeout=self.timeout)
        resp.raise_for_status()
        for line in resp.text.splitlines():
            if line.startswith("RID = "):
                return line.split("=", 1)[1].strip()
        raise RuntimeError(f"No RID returned by BLAST PUT:\n{resp.text[:500]}")

    def blast_get(self, rid: str, fmt_type: str = "XML", wait_ms: int = 0) -> str:
        params: Dict[str, str] = {"CMD": "Get", "RID": rid, "FORMAT_TYPE": fmt_type}
        if wait_ms:
            params["FORMAT_OBJECT"] = "Alignment"
        resp = self._session.get(BASE_BLAST, params=params, timeout=self.timeout)
        resp.raise_for_status()
        return resp.text

    def blast_is_ready(self, xml_text: str) -> bool:
        return ("<BlastOutput" in xml_text) or ("<BlastXML2" in xml_text)
