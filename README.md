# Genoma Espacial — Atlas visual do território do DNA humano

Para todos: um explorador visual, em português e gratuito,
que responde por característica **onde atua**, **como funciona** e **o que ainda não vemos**.

- Público: todos, em camadas de profundidade na mesma página (chegando / indo além / técnica).
- MVP (Fase 1, no ar): cor dos olhos (OCA2/HERC2) com o interruptor rs12913832, frequências por ancestralidade, camada poligênica do GWAS Catalog e afirmações com PMID verificado no PubMed. Fase 2 (no ar): persistência da lactase (LCT/MCM6) com quatro soluções convergentes — europeia, Oriente Médio, leste-africana e etíope/sudanesa — e seletor de características no site. Fase 3 (no ar): coentro com gosto de sabão (OR6A2) e cerume seco/molhado (ABCC11). Fase 4 (no ar): altura (GDF5 exemplar + mapa Manhattan traduzido do GWAS Catalog).
- Núcleo matemático: regressão mede, grafo estrutura, projeção desenha.
- Custo: R$ 0 (GitHub Actions + GitHub Pages, dados públicos).

## Blindagens

- Nenhum número genético digitado à mão: tudo vem de JSON gerado das APIs, com fonte linkada.
- Afirmação científica sem PMID/DOI verificável reprova a publicação (`pipeline/validate.py`).
- Tudo em GRCh38; rodapé de cada ficha com fonte, data da coleta e hash da resposta.
- Nunca aceitar upload de DNA de usuário. Sem temas clínicos nas primeiras fases.
- Selo fixo: atlas educacional — não é ferramenta diagnóstica nem orientação médica.
- O site nunca chama API no navegador; lê só o JSON auditado.

## Estrutura

- `config/loci.json` — apenas símbolos e metadados de consulta; zero números genômicos.
- `pipeline/collect.py` — coleta Ensembl + NCBI Datasets v2 + UCSC + GWAS Catalog v2 e verifica PMIDs no PubMed (só biblioteca padrão), salva brutos em `data/raw/` e gera `data/published/*.json`.
- `pipeline/validate.py` — validador que reprova publicação fora das blindagens.
- `schema/trait.schema.json` — schema da ficha de característica.
- `data/published/oca2_herc2.json` — ficha da Fase 0 (gerada, não editar à mão).
- `docs/ATRIBUICAO.md` — licenças e regras de atribuição de cada fonte.
- `site/index.html` — página de teste mobile-first em camadas.
- `.github/workflows/pipeline.yml` — coleta, valida, testa e publica no Pages; se o validador reprovar, nada é publicado.

## Rodar localmente

```bash
python3 pipeline/collect.py
python3 pipeline/validate.py
python3 -m unittest discover -s tests -v
python3 -m http.server --directory . 8000   # abrir /site/ no navegador
```


## Estado (12/12/2026)

Seis fichas no ar: cor dos olhos, lactase, coentro, cerume, altura e
ancestralidade brasileira, com barra brasileira ABraOM/SABE nas fichas de
variante. Fase 6 de consolidação em execução: 6A saneamento (precisão
científica, ausência ≠ zero, denominadores, tradutor alelo→fenótipo,
licenças de código × dados em DATA_LICENSES.md) e 6B zoom cromossômico
com links permanentes. Promessa honesta: coordenadas e frequências são
coletadas automaticamente de fontes identificadas com hash; valores de
artigos são transcritos com referência e conferência documentadas;
PMID/DOI conferido significa referência bibliográfica conferida, e a
sustentação de cada afirmação passa por revisão editorial registrada.
