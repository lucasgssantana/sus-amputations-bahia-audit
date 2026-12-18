# SUS Amputations Bahia Audit (2015–2025)

[![Reproduce Analysis](https://github.com/lucasgssantana/sus-amputations-bahia-audit/actions/workflows/reproduce.yml/badge.svg)](https://github.com/lucasgssantana/sus-amputations-bahia-audit/actions/workflows/reproduce.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0001--5977--775X-A6CE39.svg)](https://orcid.org/0009-0001-5977-775X)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25366555.svg)](https://doi.org/10.5281/zenodo.25366555)

Pipeline computacional 100% determinístico e auditável para o estudo:
> **Tendência temporal, dupla carga etiológica e triagem algorítmica de apoio à qualificação dos registros de amputações no SUS da Bahia, 2015–2025**

## Governança Ética e Dados Públicos
- **Fonte 100% pública e agregada:** Dados secundários do SIH/SUS (DATASUS) e denominadores populacionais oficiais do IBGE, sem qualquer dado pessoal identificável.
- **Enquadramento legal:** Dispensado de apreciação por Comitê de Ética em Pesquisa (Resolução CNS nº 510/2016 e Lei de Acesso à Informação nº 12.527/2011).
- **Proteção territorial:** Municípios de pequeno porte sinalizados pela triagem não supervisionada (*Isolation Forest*) são reportados de forma estritamente agrupada por perfil operacional.

## Reprodução Rápida (1 comando)
```bash
pip install -r requirements.txt
python src/run_all.py
```

Todos os artefatos (Tabelas 1–3 em `.csv`, Figuras 1–2 em 300 DPI, `outputs/audit_summary.json` e hashes criptográficos em `SHA256SUMS.txt`) são regenerados integralmente do zero com `random_state = 42`.

## Estrutura do Repositório
```text
sus-amputations-bahia-audit/
├── .github/workflows/reproduce.yml   # CI/CD de reprodutibilidade independente
├── data/Amputacoes_Bahia_2015-2025.xlsx
├── outputs/                          # Tabelas CSV, Figuras 300 DPI e resumo JSON
├── src/run_all.py                    # Pipeline único auditável (Prais-Winsten, Pettitt, Isolation Forest)
├── CITATION.cff                      # Metadados de citação (ORCID + Zenodo)
├── METHOD_LOCK.md                    # Registro transparente de decisões analíticas
├── SHA256SUMS.txt                    # Integridade criptográfica de entradas e saídas
├── requirements.txt                  # Dependências travadas
└── LICENSE                           # MIT
```

## Como Citar
Consulte o arquivo [`CITATION.cff`](CITATION.cff) ou utilize o botão *"Cite this repository"* no GitHub. Após publicação da release `v1.0.0`, o DOI imutável do Zenodo será adicionado a este README.

