# METHOD_LOCK — Decisões Metodológicas e Auditoria

Este documento registra formalmente todas as decisões analíticas adotadas no pipeline `src/run_all.py` para fins de transparência e auditabilidade (RECORD/STROBE).

1. **Caráter do estudo:** Estudo ecológico exploratório sobre dados secundários públicos agregados (DATASUS/SIH-SUS e IBGE), sem pré-registro prospectivo.
2. **Janela primária vs. sensibilidade:**
   - **Primária:** `2015–2024` (evita viés de defasagem de processamento de AIHs no ano corrente).
   - **Sensibilidade:** `2015–2025` (reportada lado a lado na Tabela 1).
3. **Denominadores populacionais (IBGE / padrão TABNET-SESAB):**
   - `2015–2021`: Estimativas intercensitárias oficiais do IBGE.
   - `2022–2023`: Censo Demográfico 2022 (`14.141.626`), conforme convenção operacional TABNET/SESAB.
   - `2024–2025`: Estimativas oficiais atualizadas (`14.850.513` e `14.870.907`).
4. **Derivação de série ausente:** `Procedimentos I70.2 (Masculino)` derivada exatamente via `Geral - Feminino` (`n = 207`), com verificação por `assert` no script.
5. **Modelagem estatística:**
   - Regressão linear generalizada de **Prais-Winsten** sobre $\ln(Y_t)$ com correção AR(1) para estimativa de APC e IC95%.
   - Teste não paramétrico de **Pettitt** ($\alpha = 0,05$) para detecção de quebra estrutural única.
6. **Triagem algorítmica (Machine Learning):**
   - `IsolationForest(contamination=0.05, random_state=42)` sobre 5 atributos padronizados (*z-score*) dos 417 municípios (`Total`, `CV`, `Max_Jump_Ratio`, `Anos_Zero`, `Var_2024_2025`).
   - **Blindagem territorial:** Apenas polos macrorregionais de alto volume (`Total >= 600`) são citados como referência; municípios de pequeno porte são reportados estritamente de forma agregada por perfil operacional.
