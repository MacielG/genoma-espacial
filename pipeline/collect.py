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
ASSEMBLY = CONFIG["assembly"]
CURRENT = {}  # característica em coleta (config/loci.json -> traits)
RAW_DIR = ROOT / "data" / "raw"
OUT_DIR = ROOT / "data" / "published"
USER_AGENT = "GenomaEspacial/0.1 (atlas educacional; pipeline em lote)"
SOURCES = []


def fetch_json(name, database, url, payload=None, pause=0.5, version=""):
    """Busca JSON, salva o bruto e registra a proveniência com hash."""
    time.sleep(pause)  # educado com os limites: NCBI 5/s, Ensembl ~15/s, UCSC ~1/s
    data = json.dumps(payload).encode() if payload is not None else None
    for attempt in range(5):
        req = urllib.request.Request(
            url, data=data,
            headers={"User-Agent": USER_AGENT, "Accept": "application/json",
                     "Content-Type": "application/json"})
        try:
            with urllib.request.urlopen(req, timeout=60) as resp:
                raw = resp.read()
            break
        except Exception:
            if attempt == 4:
                raise
            time.sleep(2 * (attempt + 1))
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
    info = fetch_json(f"{CURRENT['locus_id']}-ensembl-info-data", "Ensembl REST",
                      "https://rest.ensembl.org/info/data/?content-type=application/json")
    releases = info.get("releases") or []
    release = f"Ensembl release {releases[0]}" if releases else ""
    asm = fetch_json(f"{CURRENT['locus_id']}-ensembl-info-assembly", "Ensembl REST",
                     "https://rest.ensembl.org/info/assembly/homo_sapiens?content-type=application/json",
                     version=release)
    if not str(asm.get("assembly_name", "")).startswith(ASSEMBLY):
        raise SystemExit(f"Ensembl assembly inesperado: {asm.get('assembly_name')}")
    url = "https://rest.ensembl.org/lookup/symbol/homo_sapiens"
    body = fetch_json(f"{CURRENT['locus_id']}-ensembl-lookup-symbol", "Ensembl REST", url,
                      {"symbols": CURRENT["symbols"]}, version=release)
    genes = {}
    for symbol in CURRENT["symbols"]:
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
    for symbol in CURRENT["symbols"]:
        url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/gene/symbol/{symbol}/taxon/human"
        body = fetch_json(f"{CURRENT['locus_id']}-ncbi-datasets-{symbol.lower()}", "NCBI Datasets v2", url)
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
    for symbol in CURRENT["symbols"]:
        ens_id = ensembl[symbol]["ensembl_id"]
        url = f"https://rest.ensembl.org/xrefs/id/{ens_id}?content-type=application/json"
        xrefs = fetch_json(f"{CURRENT['locus_id']}-ensembl-xrefs-{symbol.lower()}", "Ensembl REST", url)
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
    body = fetch_json(f"{CURRENT['locus_id']}-ucsc-ncbirefseq", "UCSC Genome Browser REST", url, pause=1.5,
                      version="hg38, trilha ncbiRefSeq (RefSeq público)")
    SOURCES[-1]["database_version"] += f"; dataTime retornado: {body.get('dataTime')}"
    by_symbol = {s: [] for s in CURRENT["symbols"]}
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
    for symbol in CURRENT["symbols"]:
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



POPULATION_LABELS_PT = {
    "gnomADg:fin": "Finlandeses",
    "gnomADg:nfe": "Europeus não finlandeses",
    "gnomADg:ami": "Amish",
    "gnomADg:asj": "Judeus asquenazes",
    "gnomADg:amr": "Latino-americanos (amostra admista)",
    "gnomADg:remaining": "Outros grupos",
    "gnomADg:mid": "Oriente Médio",
    "gnomADg:afr": "Africanos",
    "gnomADg:sas": "Sul-asiáticos",
    "gnomADg:eas": "Leste-asiáticos",
}


ABRAOM_VCF = "https://hgdownload.soe.ucsc.edu/gbdb/hg38/varFreqs/abraom/abraom.vcf.gz"
_ABRAOM_INDEX = None


def _fetch_bytes(url, byte_range=None):
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    if byte_range:
        req.add_header("Range", f"bytes={byte_range[0]}-{byte_range[1]}")
    with urllib.request.urlopen(req, timeout=120) as resp:
        return resp.read()


def _abraom_index():
    """Índice tabix da trilha ABraOM no UCSC (coorte SABE-WGS-1171)."""
    global _ABRAOM_INDEX
    if _ABRAOM_INDEX is not None:
        return _ABRAOM_INDEX
    import gzip as gz
    import struct
    raw = gz.decompress(_fetch_bytes(ABRAOM_VCF + ".tbi"))
    off = 4
    n_ref, _fmt, _cs, _cb, _ce, _meta, _skip, l_nm = struct.unpack_from("<8i", raw, off)
    off += 32
    names = raw[off:off + l_nm].split(b"\x00")
    off += l_nm
    refs = {}
    for name in names:
        if not name:
            continue
        n_bin, = struct.unpack_from("<i", raw, off); off += 4
        bins = {}
        for _ in range(n_bin):
            bin_id, n_chunk = struct.unpack_from("<Ii", raw, off); off += 8
            chunks = []
            for _ in range(n_chunk):
                beg, end = struct.unpack_from("<QQ", raw, off); off += 16
                chunks.append((beg, end))
            bins[bin_id] = chunks
        n_intv, = struct.unpack_from("<i", raw, off); off += 4 + 8 * n_intv
        refs[name.decode()] = bins
    _ABRAOM_INDEX = refs
    return refs


def collect_brazilian_frequency(chromosome, position, associated_allele, variant_id):
    """Frequência brasileira (ABraOM/SABE) via consulta tabix por intervalo.

    Uso acadêmico/educacional; citar Naslavsky et al., Nat Commun 2022.
    Amostra: idosos de São Paulo — não representa o país inteiro.
    """
    import zlib
    refs = _abraom_index()
    bins = refs.get("chr" + str(chromosome), {})
    beg, end = position - 1, position
    bin_ids = [0]
    for k in range(1, 8):
        offset = ((1 << (3 * k)) - 1) // 7
        bin_ids += list(range(offset + (beg >> (29 - 3 * k)),
                              offset + ((end - 1) >> (29 - 3 * k)) + 1))
    chunks = [c for b in bin_ids for c in bins.get(b, [])]
    lines = set()
    for cb, ce in chunks:
        data = _fetch_bytes(ABRAOM_VCF, (cb >> 16, (ce >> 16) + 65536))
        text, rest = "", data
        while rest:
            dec = zlib.decompressobj(31)
            try:
                text += dec.decompress(rest).decode("utf-8", "replace")
            except Exception:
                break
            if not dec.unused_data:
                break
            rest = dec.unused_data
        for line in text.splitlines():
            f = line.split("\t")
            if len(f) > 7 and f[0] == "chr" + str(chromosome) and int(f[1]) == position:
                lines.add(line)
    extract = {
        "variant_id": variant_id, "chromosome": str(chromosome),
        "position_1based": position, "vcf_lines": sorted(lines),
        "source_vcf": ABRAOM_VCF, "cohort": "SABE-WGS-1171 (ABraOM)",
    }
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    name = f"{CURRENT['locus_id']}-abraom-{variant_id}"
    raw_path = RAW_DIR / f"{name}.json"
    raw_path.write_text(json.dumps(extract, ensure_ascii=False, indent=2), encoding="utf-8")
    SOURCES.append({
        "provenance_id": name,
        "database": "ABraOM via UCSC Genome Browser (trilha varFreqs)",
        "query_url": ABRAOM_VCF,
        "retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
        "database_version": "SABE-WGS-1171; uso acadêmico, citar Naslavsky et al. Nat Commun 2022",
        "assembly": ASSEMBLY,
        "method": "consulta tabix por intervalo (range request), extrato auditado",
        "raw_file": f"data/raw/{name}.json",
        "response_sha256": hashlib.sha256(raw_path.read_bytes()).hexdigest(),
    })
    result = {
        "cohort_label_pt": "Brasil — idosos de São Paulo (ABraOM/SABE)",
        "associated_allele": associated_allele,
        "observed": bool(lines),
        "associated_allele_frequency": None,
        "note_pt": "Amostra de idosos paulistanos da coorte SABE; não representa o Brasil inteiro.",
    }
    for line in lines:
        f = line.split("\t")
        ref, alt = f[3], f[4].split(",")
        info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
        afs = [float(x) for x in info.get("AF", "").split(",") if x]
        if associated_allele in alt and len(afs) == len(alt):
            result["associated_allele_frequency"] = afs[alt.index(associated_allele)]
        elif associated_allele == ref and afs:
            result["associated_allele_frequency"] = round(1 - sum(afs), 6)
    return result


def collect_variants():
    return [collect_one_variant(spec) for spec in CURRENT.get("variants", [])]


def collect_one_variant(spec):
    """Variante do interruptor: posição, alelos e frequências por ancestralidade."""
    variant_id = spec["variant_id"]
    url = (f"https://rest.ensembl.org/variation/human/{variant_id}"
           "?content-type=application/json;pops=1")
    body = fetch_json(f"{CURRENT['locus_id']}-ensembl-variation-{variant_id}", "Ensembl REST", url)
    mappings = [m for m in body.get("mappings", [])
                if m.get("assembly_name") == ASSEMBLY and m.get("coord_system") == "chromosome"]
    if len(mappings) != 1:
        raise SystemExit(f"Variante {variant_id}: {len(mappings)} mapeamentos primários")
    m = mappings[0]
    frequencies = []
    by_population = {}
    for pop in body.get("populations", []):
        if pop["population"] in POPULATION_LABELS_PT:
            by_population.setdefault(pop["population"], {})[pop["allele"]] = pop["frequency"]
    for code, label in POPULATION_LABELS_PT.items():
        alleles = by_population.get(code)
        if alleles:
            frequencies.append({
                "population_code": code,
                "population_label_pt": label,
                "allele_frequencies": alleles,
                # G na fita de referência do GRCh38 = C na fita oposta,
                # a letra citada em parte da literatura clássica.
                "associated_allele_frequency": alleles.get(spec["associated_allele_reference_strand"]),  # ausência ≠ zero
            })
    frequencies.sort(key=lambda f: -(f["associated_allele_frequency"] or 0))
    return {
        "variant_id": variant_id,
        "chromosome": str(m["seq_region_name"]),
        "position_1based": m["start"],
        "allele_string_reference_strand": m["allele_string"],
        "ancestral_allele": m.get("ancestral_allele"),
        "label_pt": spec.get("label_pt"),
        "origin_label_pt": spec.get("origin_label_pt"),
        "associated_allele_reference_strand": spec["associated_allele_reference_strand"],
        "associated_allele_opposite_strand": spec.get("associated_allele_opposite_strand"),
        "most_severe_consequence": body.get("most_severe_consequence"),
        "brazilian_frequency": collect_brazilian_frequency(
            str(m["seq_region_name"]), m["start"],
            spec["associated_allele_reference_strand"], variant_id),
        "frequencies_by_ancestry": frequencies,
        "frequency_source_note_pt": "Frequências gnomAD (genomas) servidas pelo Ensembl; "
                                    "rótulos de ancestralidade são os do gnomAD, traduzidos.",
    }


def collect_gwas():
    """Camada poligênica: associações do GWAS Catalog para a característica."""
    if not CURRENT.get("gwas_trait"):
        return None
    trait = CURRENT["gwas_trait"]
    base = ("https://www.ebi.ac.uk/gwas/rest/api/v2/associations?efo_trait="
            + urllib.parse.quote(trait))
    # Amostragem espalhada: quando há teto de páginas, salta pelo catálogo
    # inteiro em vez de pegar só os primeiros estudos.
    max_pages = CURRENT.get("gwas_max_pages")
    rows, page, total, total_pages = [], 0, None, None
    while True:
        body = fetch_json(f"{CURRENT['locus_id']}-gwas-associations-p{page}", "GWAS Catalog REST v2",
                          f"{base}&size=100&page={page}",
                          version=f"GWAS Catalog, termo de ontologia {trait}")
        rows.extend(body.get("_embedded", {}).get("associations", []))
        total = body["page"]["totalElements"]
        total_pages = body["page"]["totalPages"]
        if max_pages and total_pages > max_pages:
            stride = max(1, total_pages // max_pages)
            page += stride
            if page >= total_pages or len(rows) >= max_pages * 100:
                break
        else:
            page += 1
            if page >= total_pages:
                break
    from collections import Counter
    genes = Counter(g for r in rows for g in r.get("mapped_genes", []))
    chroms = Counter(r["locations"][0].split(":")[0] for r in rows if r.get("locations"))
    reported = Counter(tuple(r.get("reported_trait", [])) for r in rows)
    import math
    points = []
    for r in rows:
        loc = (r.get("locations") or [""])[0]
        pval = r.get("p_value")
        if ":" not in loc or not pval:
            continue
        chrom, pos = loc.split(":", 1)
        if not chrom.isdigit() or not pos.isdigit():
            continue
        points.append({"chromosome": chrom, "position": int(pos),
                       "neglog10_p": round(min(-math.log10(pval), 60), 2)})
    assembly_body = json.loads((RAW_DIR / f"{CURRENT['locus_id']}-ensembl-info-assembly.json").read_text())
    chrom_lengths = {}
    for region in assembly_body.get("top_level_region", []):
        name = region.get("name", "")
        if name.isdigit() and region.get("coord_system") == "chromosome":
            chrom_lengths[name] = region["length"]
    return {
        "trait_query": trait,
        "association_count": total,
        "study_count": len({r["accession_id"] for r in rows}),
        "distinct_mapped_genes": len(genes),
        "chromosomes_with_associations": sorted(
            chroms, key=lambda c: (len(c), c)),
        "top_mapped_genes": [{"gene": g, "associations": n}
                             for g, n in genes.most_common(8)],
        "reported_traits": [{"trait": list(k), "associations": n}
                            for k, n in reported.most_common()],
        "sampled_associations": len(rows),
        "manhattan_points": points,
        "chromosome_lengths": chrom_lengths,
        "note_pt": f"Associações curadas pelo GWAS Catalog sob o termo de ontologia "
                   f"'{trait}'. Contagem de associações não é contagem de causas: "
                   "GWAS aponta o quarteirão, não o culpado.",
    }


def verify_claims():
    """Toda afirmação precisa de PMID cujo título confere no PubMed."""
    claims = json.loads(json.dumps(CURRENT.get("claims", [])))
    # DOI: verifica título no Crossref, um a um.
    for claim in claims:
        for ev in claim["evidence"]:
            if ev["id_type"] != "DOI":
                continue
            url = "https://api.crossref.org/works/" + urllib.parse.quote(ev["identifier"], safe="")
            body = fetch_json(f"{CURRENT['locus_id']}-crossref-{ev['identifier'].split('/')[-1]}",
                              "Crossref REST", url,
                              version="metadados bibliográficos; sem republicar resumos")
            record = body.get("message", {})
            title = (record.get("title") or [""])[0]
            expected = ev.pop("expected_title_contains", "")
            if expected.lower() not in title.lower():
                raise SystemExit(f"DOI {ev['identifier']}: título não confere ({title!r})")
            published = (record.get("published", {}).get("date-parts") or [[None]])[0][0]
            ev.update({
                "title": title,
                "journal": (record.get("container-title") or [None])[0],
                "pubdate": str(published) if published else None,
                "url": f"https://doi.org/{ev['identifier']}",
                "verified_via": "Crossref REST (título conferido)",
                "verified_at_utc": datetime.now(timezone.utc).isoformat(),
            })
    pmids = sorted({ev["identifier"] for c in claims for ev in c["evidence"]
                    if ev["id_type"] == "PMID"})
    if not pmids:
        return claims
    q = urllib.parse.urlencode({"db": "pubmed", "id": ",".join(pmids),
                                "retmode": "json", "tool": "genoma_espacial"})
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?{q}"
    body = fetch_json(f"{CURRENT['locus_id']}-pubmed-claims", "NCBI PubMed E-utilities", url,
                      version="metadados bibliográficos; sem republicar resumos")
    now = datetime.now(timezone.utc).isoformat()
    for claim in claims:
        for ev in claim["evidence"]:
            if ev["id_type"] != "PMID":
                continue
            record = body["result"].get(ev["identifier"])
            if not record or not record.get("title"):
                raise SystemExit(f"PMID {ev['identifier']} não encontrado no PubMed")
            expected = ev.pop("expected_title_contains", "")
            if expected.lower() not in record["title"].lower():
                raise SystemExit(
                    f"PMID {ev['identifier']}: título não confere "
                    f"({record['title']!r} sem {expected!r})")
            ev.update({
                "title": record["title"],
                "journal": record.get("fulljournalname"),
                "pubdate": record.get("pubdate"),
                "url": f"https://pubmed.ncbi.nlm.nih.gov/{ev['identifier']}/",
                "verified_via": "NCBI PubMed E-utilities esummary (título conferido)",
                "verified_at_utc": now,
            })
    return claims


def collect_trait(trait):
    global SOURCES
    CURRENT.clear(); CURRENT.update(trait)
    SOURCES = []
    if trait.get("kind") == "ancestry":
        doc = {
            "schema_version": "0.2.0", "project": "Genoma Espacial",
            "subtitle_pt": "Atlas visual do território do DNA humano",
            "locus_id": trait["locus_id"], "kind": "ancestry",
            "trait": {"id": trait["trait_id"], "label_pt": trait["trait_label_pt"],
                      "status": trait.get("status", "")},
            "assembly": ASSEMBLY, "coord_system": "1-based-inclusive",
            "generated_at_utc": datetime.now(timezone.utc).isoformat(),
            "genes": {}, "cross_checks": [], "variants": [], "gwas": None,
            "ancestry_estimates": trait.get("ancestry_estimates", []),
            "claims": verify_claims(), "sources": SOURCES,
            "disclaimer_pt": "Atlas educacional — não é ferramenta diagnóstica nem orientação médica.",
        }
        OUT_DIR.mkdir(parents=True, exist_ok=True)
        out = OUT_DIR / f"{trait['locus_id']}.json"
        out.write_text(json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        print(f"OK: {out.relative_to(ROOT)} gerado com {len(SOURCES)} fontes auditadas.")
        return {"locus_id": trait["locus_id"], "trait_id": trait["trait_id"],
                "label_pt": trait["trait_label_pt"], "file": f"data/{trait['locus_id']}.json"}
    ensembl = collect_ensembl()
    ncbi = collect_ncbi()
    check_identity_xrefs(ensembl, ncbi)
    ucsc = collect_ucsc(ensembl)
    doc = {
        "schema_version": "0.2.0",
        "project": "Genoma Espacial",
        "subtitle_pt": "Atlas visual do território do DNA humano",
        "locus_id": trait["locus_id"],
        "trait": {"id": trait["trait_id"], "label_pt": trait["trait_label_pt"],
                  "status": trait.get("status", "")},
        "assembly": ASSEMBLY,
        "coord_system": "1-based-inclusive",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "genes": {s: {"ensembl": ensembl[s], "ncbi": ncbi[s], "ucsc_ncbi_refseq": ucsc[s]}
                  for s in trait["symbols"]},
        "cross_checks": cross_check(ensembl, ncbi, ucsc),
        "variants": collect_variants(),
        "gwas": collect_gwas(),
        "phenotype_note_pt": trait.get("phenotype_note_pt", ""),
        "claims": verify_claims(),
        "sources": SOURCES,
        "disclaimer_pt": "Atlas educacional — não é ferramenta diagnóstica nem orientação médica.",
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = OUT_DIR / f"{trait['locus_id']}.json"
    out.write_text(json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"OK: {out.relative_to(ROOT)} gerado com {len(SOURCES)} fontes auditadas.")
    return {"locus_id": trait["locus_id"], "trait_id": trait["trait_id"],
            "label_pt": trait["trait_label_pt"], "file": f"data/{trait['locus_id']}.json"}


def main():
    index = [collect_trait(trait) for trait in CONFIG["traits"]]
    # Zoom cromossômico: comprimentos do assembly (payload já coletado) e
    # posição de cada ficha, para o mapa do território inteiro.
    lengths = {}
    for raw in sorted(RAW_DIR.glob("*-ensembl-info-assembly.json")):
        asm = json.loads(raw.read_text(encoding="utf-8"))
        for region in asm.get("top_level_region", []):
            if region.get("coord_system") == "chromosome":
                lengths[str(region["name"])] = region["length"]
        if lengths:
            break
    for entry in index:
        doc = json.loads((OUT_DIR / f"{entry['locus_id']}.json").read_text(encoding="utf-8"))
        variants = doc.get("variants") or []
        if variants:
            entry["chromosome"] = variants[0]["chromosome"]
            entry["position_1based"] = variants[0]["position_1based"]
    (OUT_DIR / "index.json").write_text(
        json.dumps({"traits": index, "chromosome_lengths": lengths},
                   ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"OK: índice com {len(index)} características.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
