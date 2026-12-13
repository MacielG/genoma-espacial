#!/usr/bin/env python3
"""Validador de publicação do Genoma Espacial (somente biblioteca padrão).

Reprova (exit 1) se:
- assembly não for GRCh38 ou faltar o selo educacional;
- fonte sem URL https, data, versão, arquivo bruto ou hash que não confira;
- faltar qualquer uma das 3 fontes (Ensembl, NCBI, UCSC);
- gene sem os 3 blocos, coordenadas inválidas ou cruzamento falho;
- afirmação sem evidência PMID/DOI verificada;
- frontend mencionar host de API externa (navegador nunca chama API).
"""
import hashlib
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DOI = re.compile(r"^10\.\d{4,9}/\S+$")
FORBIDDEN_FRONTEND_HOSTS = ("rest.ensembl.org", "api.ncbi.nlm.nih.gov",
                            "eutils.ncbi.nlm.nih.gov", "api.genome.ucsc.edu")


def validate_doc(path):
    errors = []
    doc = json.loads(Path(path).read_text(encoding="utf-8"))
    if doc.get("assembly") != "GRCh38":
        errors.append(f"assembly deve ser GRCh38, veio {doc.get('assembly')!r}")
    if doc.get("coord_system") != "1-based-inclusive":
        errors.append("coord_system deve ser 1-based-inclusive")
    if "educacional" not in (doc.get("disclaimer_pt") or ""):
        errors.append("falta o selo de atlas educacional")
    databases = set()
    for src in doc.get("sources") or []:
        databases.add(src.get("database", "").split()[0])
        for field in ("provenance_id", "database", "query_url", "retrieved_at_utc",
                      "response_sha256", "raw_file", "database_version", "method"):
            if not src.get(field):
                errors.append(f"fonte {src.get('provenance_id')!r} sem {field}")
        if not str(src.get("query_url", "")).startswith("https://"):
            errors.append(f"fonte {src.get('provenance_id')!r} com URL não-https")
        raw = ROOT / str(src.get("raw_file", ""))
        if not raw.is_file():
            errors.append(f"payload bruto ausente: {src.get('raw_file')}")
        elif hashlib.sha256(raw.read_bytes()).hexdigest() != src.get("response_sha256"):
            errors.append(f"hash não confere: {src.get('raw_file')}")
    required_dbs = ("NCBI",) if doc.get("kind") == "ancestry" else ("Ensembl", "NCBI", "UCSC")
    for required in required_dbs:
        if required not in databases:
            errors.append(f"fonte obrigatória ausente: {required}")
    for symbol, gene in (doc.get("genes") or {}).items():
        for block in ("ensembl", "ncbi", "ucsc_ncbi_refseq"):
            if not gene.get(block):
                errors.append(f"gene {symbol} sem bloco {block}")
        for block in ("ensembl", "ncbi"):
            g = gene.get(block) or {}
            if not (isinstance(g.get("start_1based_inclusive"), int)
                    and isinstance(g.get("end_1based_inclusive"), int)
                    and 1 <= g["start_1based_inclusive"] <= g["end_1based_inclusive"]):
                errors.append(f"gene {symbol}/{block}: coordenadas inválidas")
    for check in doc.get("cross_checks") or []:
        if not (check.get("same_chromosome") and check.get("same_strand")
                and check.get("intervals_overlap")):
            errors.append(f"cruzamento falho: {check.get('symbol')}")
    variants = doc.get("variants") or []
    if doc.get("kind") == "ancestry":
        if not doc.get("ancestry_estimates"):
            errors.append("ficha de ancestralidade sem estimativas")
        for est in doc.get("ancestry_estimates") or []:
            total = sum(c.get("percent", 0) for c in est.get("components") or [])
            if not (95 <= total <= 105):
                errors.append(f"estimativa não soma ~100%: {est.get('label_pt')} = {total}")
    elif not variants:
        errors.append("nenhuma variante do interruptor")
    for variant in variants:
        if not variant.get("variant_id") or not isinstance(variant.get("position_1based"), int):
            errors.append("variante sem id ou posição")
        freqs = variant.get("frequencies_by_ancestry") or []
        if len(freqs) < 5:
            errors.append(f"frequências insuficientes: {variant.get('variant_id')}")
        for freq in freqs:
            value = freq.get("associated_allele_frequency")
            if value is not None and (not isinstance(value, (int, float)) or not 0 <= value <= 1):  # None = não reportado, ausência ≠ zero
                errors.append(f"frequência inválida: {variant.get('variant_id')} {freq.get('population_code')}")
    gwas = doc.get("gwas")
    if gwas is not None and not (gwas.get("association_count", 0) > 0):
        errors.append("camada GWAS vazia")
    for claim in doc.get("claims") or []:
        evidence = claim.get("evidence") or []
        ok = any(
            (ev.get("id_type") == "PMID" and str(ev.get("identifier", "")).isdigit())
            or (ev.get("id_type") == "DOI" and DOI.match(str(ev.get("identifier", ""))))
            for ev in evidence)
        verified = all(ev.get("verified_via") and ev.get("verified_at_utc")
                       for ev in evidence)
        if not evidence or not ok or not verified:
            errors.append(f"afirmação sem PMID/DOI verificado: "
                          f"{str(claim.get('text_pt', ''))[:60]!r}")
    return errors


def validate_frontend():
    errors = []
    for file_path in sorted((ROOT / "site").rglob("*")):
        if file_path.suffix in (".html", ".js", ".css"):
            content = file_path.read_text(encoding="utf-8", errors="ignore")
            # URLs de proveniência exibidas ao leitor são links, não chamadas:
            # proibimos fetch/XHR para APIs, detectado pelo host fora de href.
            for host in FORBIDDEN_FRONTEND_HOSTS:
                for match in re.finditer(re.escape(host), content):
                    before = content[max(0, match.start() - 60):match.start()]
                    if "fetch" in before or "XMLHttpRequest" in before:
                        errors.append(f"frontend chama API externa ({host}) "
                                      f"em {file_path.relative_to(ROOT)}")
    return errors


def main(argv):
    paths = argv[1:] or [str(p) for p in sorted((ROOT / "data" / "published").glob("*.json")) if p.name != "index.json"]
    if not paths:
        print("Nenhum JSON publicado para validar.")
        return 1
    failed = False
    for path in paths:
        errors = validate_doc(path)
        if errors:
            failed = True
            print(f"REPROVADO {path}:")
            for err in errors:
                print(f"  - {err}")
        else:
            print(f"APROVADO {path}")
    frontend_errors = validate_frontend()
    for err in frontend_errors:
        failed = True
        print(f"REPROVADO frontend: {err}")
    if not frontend_errors:
        print("APROVADO frontend (sem chamada de API no navegador)")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
