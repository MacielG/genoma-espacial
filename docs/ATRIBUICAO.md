# Atribuição e licenças das fontes

Registro conferido na Fase 0 (12/12/2026). Antes de adicionar qualquer nova
fonte ou trilha, revisar a licença específica e registrar aqui.

## NCBI / NLM (Datasets v2, E-utilities)

- Dados produzidos pelo governo dos EUA: domínio público, redistribuição livre
  com reconhecimento à NLM/NCBI, sem implicar endosso governamental.
- Cuidado: o NCBI também distribui conteúdo de terceiros protegido (resumos
  PubMed/PMC, Bookshelf, OMIM). Regra do projeto: extrair só coordenadas,
  metadados factuais e identificadores bibliográficos (PMID, DOI, título,
  autores, ano); nunca republicar resumo ou texto integral sem licença aberta
  verificada item a item.

## Ensembl / EMBL-EBI

- Dados do projeto Ensembl disponíveis sem restrição de acesso ou uso sob os
  Termos de Uso do EMBL-EBI, fornecidos sem garantia.
- Regra do projeto: registrar o release exato do Ensembl em cada JSON
  (campo `database_version` da fonte) e nesta atribuição.

## UCSC Genome Browser

- Dados públicos e gráficos do navegador podem ser reutilizados em sites
  públicos com citação adequada (genome.ucsc.edu). A licença comercial da
  UCSC incide sobre o software/instâncias comerciais, não sobre a consulta
  educacional de coordenadas públicas de referência.
- Cuidado: trilhas contribuídas por terceiros podem ter condições próprias.
  Regra do projeto: só trilhas de referência pública (RefSeq/GENCODE) até
  revisão específica registrada aqui. Fase 0 usa `ncbiRefSeq` em hg38.

## Código deste repositório

MIT (ver `LICENSE`). Os dados derivados mantêm a atribuição das fontes acima;
a licença do código não substitui os termos de cada banco.

## GWAS Catalog (NHGRI-EBI) e PubMed

- GWAS Catalog: dados abertos sob os Termos de Uso do EMBL-EBI, com citação ao
  catálogo e aos estudos originais (PMIDs preservados nas associações).
  Fase 1 usa a API REST v2, termo de ontologia "eye colour measurement".
- PubMed: apenas metadados bibliográficos (título, periódico, data, PMID)
  para verificar afirmações; nenhum resumo é republicado.
- Frequências por ancestralidade: gnomAD (genomas) servidas pelo Ensembl,
  com os rótulos de população do gnomAD traduzidos e a fonte declarada.
