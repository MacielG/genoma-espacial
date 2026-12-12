#!/usr/bin/env python3
"""Genoma Espacial — Fase 0: coleta auditada (somente biblioteca padrão).

Lê config/loci.json (apenas símbolos, zero números genômicos), consulta
Ensembl, NCBI Datasets v2 e UCSC Genome Browser, salva os payloads brutos
em data/raw/ e gera data/published/<locus>.json com proveniência completa.
Nenhum número genético é digitado à mão. O site nunca chama API no navegador.
"""
import hashlib
import json
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CONFIG = json.loads((ROOT / "config" / "loci.json").read_text(encoding="utf-8"))
SYMBOLS = CONFIG["symbols"]
ASSEMBLY = CONFIG["assembly"]
RAW_DIR = ROOT / "data" / "raw"
OUT = ROOT / "data" / "published" / f"{CONFIG['locus_id']}.json"
USER_AGENT = "GenomaEspacial/0.1 (atlas educacional; pipeline em lote)"
SOURCES = []


def fetch_json(name, database, url, payload=None, pause=0.5, version=""):
    """Busca JSON, salva o bruto e registra a proveniência com hash."""
    time.sleep(pause)  # educado com os limites: NCBI 5/s, Ensembl ~15/s, UCSC ~1/s
    data = json.dumps(payload).encode() if payload is not None else None
    req = urllib.request.Request(
        url, data=data,
        headers={"User-Agent": USER_AGENT, "Accept": "application/json",
                 "Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        raw = resp.read()
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    raw_path = RAW_DIR / f"{name}.json"
    raw_path.write_bytes(raw)
    SOURCES.append({
        "provenance_id": name,
        "database": database,
        "query_url": url,
        "retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
        "response_sha256": hashlib.sha256(raw).hexdigest(),
        "raw_file": str(raw_path.relative_to(ROOT)),
        "database_version": version or "versão não retornada neste endpoint; vale a data da coleta",
        "assembly": ASSEMBLY,
        "method": "POST JSON" if payload is not None else "GET",
    })
    return json.loads(raw)


def collect_ensembl():
    info = fetch_json("ensembl-info-data", "Ensembl REST",
                      "https://rest.ensembl.org/info/data/?content-type=application/json")
    releases = info.get("releases") or []
    release = f"Ensembl release {releases[0]}" if releases else ""
    asm = fetch_json("ensembl-info-assembly", "Ensembl REST",
                     "https://rest.ensembl.org/info/assembly/homo_sapiens?content-type=application/json",
                     version=release)
    if not str(asm.get("assembly_name", "")).startswith(ASSEMBLY):
        raise SystemExit(f"Ensembl assembly inesperado: {asm.get('assembly_name')}")
    url = "https://rest.ensembl.org/lookup/symbol/homo_sapiens"
    body = fetch_json("ensembl-lookup-symbol", "Ensembl REST", url,
                      {"symbols": SYMBOLS}, version=release)
    genes = {}
    for symbol in SYMBOLS:
        rec = body.get(symbol)
        if not rec or rec.get("assembly_name") != ASSEMBLY:
            raise SystemExit(f"Ensembl {symbol} inválido: {rec}")
        genes[symbol] = {
            "ensembl_id": rec["id"],
            "display_name": rec.get("display_name"),
            "biotype": rec.get("biotype"),
            "description": rec.get("description"),
            "chromosome": str(rec["seq_region_name"]),
            "start_1based_inclusive": rec["start"],
            "end_1based_inclusive": rec["end"],
            "strand": rec["strand"],
            "assembly": rec["assembly_name"],
        }
    return genes


def collect_ncbi():
    genes = {}
    for symbol in SYMBOLS:
        url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/gene/symbol/{symbol}/taxon/human"
        body = fetch_json(f"ncbi-datasets-{symbol.lower()}", "NCBI Datasets v2", url)
        reports = body.get("reports") or []
        if len(reports) != 1:
            raise SystemExit(f"NCBI Datasets {symbol}: {len(reports)} relatórios")
        gene = reports[0]["gene"]
        if gene.get("symbol") != symbol:
            raise SystemExit(f"NCBI Datasets {symbol}: símbolo {gene.get('symbol')}")
        annotation = next((a for a in gene.get("annotations", [])
                           if str(a.get("assembly_name", "")).startswith(ASSEMBLY)), None)
        if not annotation:
            raise SystemExit(f"NCBI Datasets {symbol}: sem anotação {ASSEMBLY}")
        locations = [loc for loc in annotation.get("genomic_locations", [])
                     if str(loc.get("genomic_accession_version", "")).startswith("NC_")]
        if len(locations) != 1:
            raise SystemExit(f"NCBI Datasets {symbol}: {len(locations)} locais primários")
        loc, rng = locations[0], locations[0]["genomic_range"]
        genes[symbol] = {
            "ncbi_gene_id": str(gene["gene_id"]),
            "name": gene.get("symbol"),
            "description": gene.get("description"),
            "chromosome": str(loc["sequence_name"]),
            "chromosome_accession": loc["genomic_accession_version"],
            "start_1based_inclusive": int(rng["begin"]),
            "end_1based_inclusive": int(rng["end"]),
            "strand": 1 if rng["orientation"] == "plus" else -1,
            "ensembl_gene_ids": gene.get("ensembl_gene_ids", []),
            "annotation_name": annotation.get("annotation_name"),
            "annotation_release_date": annotation.get("annotation_release_date"),
            "assembly_name": annotation.get("assembly_name"),
        }
        SOURCES[-1]["database_version"] = (
            f"anotação {annotation.get('annotation_name')} "
            f"({annotation.get('assembly_name')}, {annotation.get('annotation_release_date')})")
    return genes


def check_identity_xrefs(ensembl, ncbi):
    """O NCBI Gene ID precisa aparecer nos xrefs do Ensembl, e vice-versa."""
    for symbol in SYMBOLS:
        ens_id = ensembl[symbol]["ensembl_id"]
        url = f"https://rest.ensembl.org/xrefs/id/{ens_id}?content-type=application/json"
        xrefs = fetch_json(f"ensembl-xrefs-{symbol.lower()}", "Ensembl REST", url)
        entrez = [x for x in xrefs if x.get("dbname") == "EntrezGene"]
        if not entrez or str(entrez[0].get("primary_id")) != ncbi[symbol]["ncbi_gene_id"]:
            raise SystemExit(f"Identidade cruzada falhou para {symbol}: {entrez}")
        if ens_id not in ncbi[symbol]["ensembl_gene_ids"]:
            raise SystemExit(f"NCBI não lista {ens_id} para {symbol}")


def ucsc_0based_to_1based(start0, end0):
    """UCSC: [start, end) em base 0 -> inclusivo em base 1."""
    return start0 + 1, end0


def collect_ucsc(ensembl):
    chroms = {g["chromosome"] for g in ensembl.values()}
    if len(chroms) != 1:
        raise SystemExit(f"Genes em cromossomos distintos: {chroms}")
    chrom = chroms.pop()
    start0 = min(g["start_1based_inclusive"] for g in ensembl.values()) - 1
    end0 = max(g["end_1based_inclusive"] for g in ensembl.values())
    q = urllib.parse.urlencode({
        "genome": "hg38", "track": "ncbiRefSeq", "chrom": f"chr{chrom}",
        "start": start0, "end": end0, "maxItemsOutput": 10000})
    url = f"https://api.genome.ucsc.edu/getData/track?{q}"
    body = fetch_json("ucsc-ncbirefseq", "UCSC Genome Browser REST", url, pause=1.5,
                      version="hg38, trilha ncbiRefSeq (RefSeq público)")
    SOURCES[-1]["database_version"] += f"; dataTime retornado: {body.get('dataTime')}"
    by_symbol = {s: [] for s in SYMBOLS}
    for rec in body.get("ncbiRefSeq") or []:
        if rec.get("name2") in by_symbol:
            start1, end1 = ucsc_0based_to_1based(rec["txStart"], rec["txEnd"])
            by_symbol[rec["name2"]].append({
                "transcript": rec.get("name"), "chrom": rec.get("chrom"),
                "start_1based_inclusive": start1, "end_1based_inclusive": end1,
                "strand": rec.get("strand")})
    missing = [s for s, v in by_symbol.items() if not v]
    if missing:
        raise SystemExit(f"UCSC sem transcritos para {missing}")
    return {s: {"transcript_count": len(v), "transcripts": v,
                "gene_span_1based_inclusive": [
                    min(t["start_1based_inclusive"] for t in v),
                    max(t["end_1based_inclusive"] for t in v)]}
            for s, v in by_symbol.items()}


def cross_check(ensembl, ncbi, ucsc):
    checks = []
    for symbol in SYMBOLS:
        e, n, u = ensembl[symbol], ncbi[symbol], ucsc[symbol]
        spans = [(e["start_1based_inclusive"], e["end_1based_inclusive"]),
                 (n["start_1based_inclusive"], n["end_1based_inclusive"]),
                 tuple(u["gene_span_1based_inclusive"])]
        common_overlap = max(s for s, _ in spans) <= min(e_ for _, e_ in spans)
        check = {
            "symbol": symbol,
            "same_chromosome": e["chromosome"] == n["chromosome"],
            "same_strand": e["strand"] == n["strand"],
            "intervals_overlap": common_overlap,
            "boundary_difference_bp": {
                "start_ensembl_minus_ncbi": e["start_1based_inclusive"] - n["start_1based_inclusive"],
                "end_ensembl_minus_ncbi": e["end_1based_inclusive"] - n["end_1based_inclusive"]},
            "note": "Ensembl/GENCODE e NCBI RefSeq anotam fronteiras de gene de formas "
                    "diferentes; exigimos mesmo cromossomo, mesma fita, identidade cruzada "
                    "e sobreposição comum — e exibimos a diferença, nunca a escondemos.",
        }
        if not (check["same_chromosome"] and check["same_strand"] and common_overlap):
            raise SystemExit(f"Cruzamento falhou para {symbol}: {check}")
        checks.append(check)
    return checks


def main():
    ensembl = collect_ensembl()
    ncbi = collect_ncbi()
    check_identity_xrefs(ensembl, ncbi)
    ucsc = collect_ucsc(ensembl)
    doc = {
        "schema_version": "0.1.0",
        "project": "Genoma Espacial",
        "subtitle_pt": "Atlas visual do território do DNA humano",
        "locus_id": CONFIG["locus_id"],
        "trait": {"id": CONFIG["trait_id"], "label_pt": CONFIG["trait_label_pt"],
                  "status": "fase-0-teste"},
        "assembly": ASSEMBLY,
        "coord_system": "1-based-inclusive",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "genes": {s: {"ensembl": ensembl[s], "ncbi": ncbi[s], "ucsc_ncbi_refseq": ucsc[s]}
                  for s in SYMBOLS},
        "cross_checks": cross_check(ensembl, ncbi, ucsc),
        "claims": CONFIG.get("claims", []),
        "sources": SOURCES,
        "disclaimer_pt": "Atlas educacional — não é ferramenta diagnóstica nem orientação médica.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"OK: {OUT.relative_to(ROOT)} gerado com {len(SOURCES)} fontes auditadas.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
