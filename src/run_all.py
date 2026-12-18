#!/usr/bin/env python3
"""
Deterministic, auditable pipeline for:
"Temporal trends, dual etiological burden, and algorithmic screening to support
coding qualification of amputations in the Unified Health System of Bahia, Brazil, 2015–2025"

Author: Lucas Gabriel Silva de Santana (ORCID: 0009-0001-5977-775X)
License: MIT
"""

import hashlib
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from sklearn.ensemble import IsolationForest
from sklearn.preprocessing import StandardScaler

# Global deterministic seed
RANDOM_STATE = 42
CONTAMINATION = 0.05

ROOT = Path(__file__).resolve().parent.parent
DATA_PATH = ROOT / "data" / "Amputacoes_Bahia_2015-2025.xlsx"
OUT_DIR = ROOT / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)

YEARS_ALL = list(range(2015, 2026))
YEARS_STR = [str(y) for y in YEARS_ALL]

# Official IBGE / TABNET-SESAB Bahia resident population denominators
POP_IBGE = {
    2015: 15203934,
    2016: 15276566,
    2017: 15344447,
    2018: 14812617,
    2019: 14873064,
    2020: 14930634,
    2021: 14985284,
    2022: 14141626,  # Censo Demográfico 2022
    2023: 14141626,  # Padrão TABNET/SESAB
    2024: 14850513,  # Estimativa IBGE 2024
    2025: 14870907,  # Estimativa IBGE 2025
}
POP_VEC = np.array([POP_IBGE[y] for y in YEARS_ALL], dtype=float)

TARGET_SERIES = [
    ("Faixa etária", "Geral", "Total Geral (AIHs)"),
    ("Trauma", "Geral", "Trauma (S48–S98)"),
    ("Procedimentos R02", "Geral", "Gangrena NE (R02)"),
    ("Procedimentos I73.9", "Geral", "DVP NE (I73.9)"),
    ("Procedimentos E10.5", "Geral", "DM1 compl. circ. (E10.5)"),
    ("Procedimentos A48.0", "Geral", "Gangrena gasosa (A48.0)"),
    ("Procedimentos E11.5", "Geral", "DM2 compl. circ. (E11.5)"),
    ("Procedimentos I70.2", "Geral", "Aterosclerose (I70.2)"),
]


def prais_winsten_apc(y_vals: np.ndarray):
    """Prais-Winsten generalized linear regression on ln(y) for AR(1) correction."""
    y = np.asarray(y_vals, dtype=float)
    log_y = np.log(y)
    t = np.arange(len(y), dtype=float)
    X = sm.add_constant(t)

    ols = sm.OLS(log_y, X).fit()
    e = ols.resid
    rho = float(np.sum(e[1:] * e[:-1]) / np.sum(e[:-1] ** 2))

    y_pw = np.empty_like(log_y)
    X_pw = np.empty_like(X)
    y_pw[0] = np.sqrt(1.0 - rho ** 2) * log_y[0]
    X_pw[0] = np.sqrt(1.0 - rho ** 2) * X[0]
    y_pw[1:] = log_y[1:] - rho * log_y[:-1]
    X_pw[1:] = X[1:] - rho * X[:-1]

    pw = sm.OLS(y_pw, X_pw).fit()
    b = float(pw.params[1])
    se = float(pw.bse[1])
    p_val = float(pw.pvalues[1])
    t_crit = float(stats.t.ppf(0.975, df=pw.df_resid))

    apc = (np.exp(b) - 1.0) * 100.0
    ci_low = (np.exp(b - t_crit * se) - 1.0) * 100.0
    ci_high = (np.exp(b + t_crit * se) - 1.0) * 100.0
    return apc, ci_low, ci_high, p_val, rho


def pettitt_test(x: np.ndarray):
    """Non-parametric Pettitt test for single structural changepoint."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    U = np.array([
        sum(np.sign(x[i] - x[j]) for i in range(t) for j in range(t, n))
        for t in range(1, n)
    ])
    idx = int(np.argmax(np.abs(U)))
    K = int(np.max(np.abs(U)))
    p_val = float(min(2.0 * np.exp((-6.0 * K ** 2) / (n ** 3 + n ** 2)), 1.0))
    return idx + 1, K, p_val


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def fmt_br(val: float, dec: int = 2) -> str:
    return f"{val:.{dec}f}".replace(".", ",")


def main():
    assert DATA_PATH.exists(), f"Input file not found: {DATA_PATH}"
    base = pd.read_excel(DATA_PATH, sheet_name="Base")
    series = pd.read_excel(DATA_PATH, sheet_name="Séries")

    # Audit derivation: I70.2 Masculino = Geral - Feminino
    i702_g = series[(series["Recorte"] == "Procedimentos I70.2") & (series["Sexo"] == "Geral")].iloc[0]
    i702_f = series[(series["Recorte"] == "Procedimentos I70.2") & (series["Sexo"] == "Feminino")].iloc[0]
    i702_m_total = int(sum(i702_g[y] - i702_f[y] for y in YEARS_STR))
    assert i702_m_total == 207, f"Unexpected I70.2 Masculino total: {i702_m_total}"

    # 1. Table 1 (Rates + Prais-Winsten) & Table 2 (Pettitt)
    t1_records = []
    t2_records = []
    for rec, sex, label in TARGET_SERIES:
        row_s = series[(series["Recorte"] == rec) & (series["Sexo"] == sex)].iloc[0]
        counts = np.array([row_s[y] for y in YEARS_STR], dtype=float)
        rates = (counts / POP_VEC) * 100000.0

        apc24, lo24, hi24, p24, rho24 = prais_winsten_apc(rates[:-1])
        apc25, lo25, hi25, p25, rho25 = prais_winsten_apc(rates)
        cp_idx, K, p_pet = pettitt_test(rates)
        m_pre = float(np.mean(rates[:cp_idx]))
        m_pos = float(np.mean(rates[cp_idx:]))

        t1_records.append({
            "Recorte": label,
            "Total_2015_2025": int(counts.sum()),
            "Taxa_2015": round(rates[0], 2),
            "Taxa_2020": round(rates[5], 2),
            "Taxa_2024": round(rates[-2], 2),
            "Taxa_2025": round(rates[-1], 2),
            "APC_2015_2024": round(apc24, 2),
            "IC95_Low_24": round(lo24, 2),
            "IC95_High_24": round(hi24, 2),
            "p_24": round(p24, 4),
            "rho_24": round(rho24, 4),
            "APC_2015_2025": round(apc25, 2),
            "IC95_Low_25": round(lo25, 2),
            "IC95_High_25": round(hi25, 2),
            "p_25": round(p25, 4),
            "rho_25": round(rho25, 4),
        })
        t2_records.append({
            "Recorte": label,
            "Ano_Quebra": YEARS_ALL[cp_idx],
            "Media_Pre_100k": round(m_pre, 2),
            "Media_Pos_100k": round(m_pos, 2),
            "Var_Relativa_Pct": round((m_pos / m_pre - 1.0) * 100.0, 1),
            "K": K,
            "p_Pettitt": round(p_pet, 4),
        })

    df_t1 = pd.DataFrame(t1_records)
    df_t2 = pd.DataFrame(t2_records)
    df_t1.to_csv(OUT_DIR / "table1_rates_apc.csv", index=False)
    df_t2.to_csv(OUT_DIR / "table2_pettitt.csv", index=False)

    # 2. Municipal Screening via Isolation Forest (417 municipalities)
    mun = base[base["Recorte"] == "Município"].copy()
    mun_piv = mun.pivot_table(index="Categoria", columns="Ano", values="Frequência", aggfunc="sum", fill_value=0)
    assert mun_piv.shape == (417, 11), f"Unexpected municipal matrix shape: {mun_piv.shape}"

    feat = pd.DataFrame(index=mun_piv.index)
    feat["Total"] = mun_piv.sum(axis=1)
    feat["Media"] = mun_piv.mean(axis=1)
    feat["DP"] = mun_piv.std(axis=1)
    feat["CV"] = feat["DP"] / (feat["Media"] + 1e-6)
    feat["Max_Jump_Ratio"] = mun_piv.max(axis=1) / (mun_piv.median(axis=1) + 1.0)
    feat["Anos_Zero"] = (mun_piv == 0).sum(axis=1)
    feat["Var_2024_2025"] = (mun_piv[2025] - mun_piv[2024]) / (mun_piv[2024] + 1.0)

    X_cols = ["Total", "CV", "Max_Jump_Ratio", "Anos_Zero", "Var_2024_2025"]
    X_scaled = StandardScaler().fit_transform(feat[X_cols])
    iso = IsolationForest(contamination=CONTAMINATION, random_state=RANDOM_STATE)
    feat["Anomaly"] = iso.fit_predict(X_scaled)
    feat["Score"] = iso.decision_function(X_scaled)

    anom = feat[feat["Anomaly"] == -1]
    polos = anom[anom["Total"] >= 600]
    intermitentes = anom[(anom["Total"] < 600) & (anom["Anos_Zero"] >= 5)]
    oscilacao = anom[(anom["Total"] < 600) & (anom["Anos_Zero"] < 5)]
    norm = feat[feat["Anomaly"] == 1]

    # Shielded operational profile summary (no naming of small municipalities)
    profile_rows = []
    for name, sub in [
        ("Polos de alta concentração assistencial", polos),
        ("Pequeno porte com alta intermitência (>=5 anos zerados)", intermitentes),
        ("Variação acentuada no biênio 2024–2025", oscilacao),
        ("Padrão esperado (referência)", norm),
    ]:
        profile_rows.append({
            "Perfil_Operacional": name,
            "n_Municipios": int(len(sub)),
            "Mediana_AIHs": int(round(sub["Total"].median())),
            "Min_AIHs": int(sub["Total"].min()),
            "Max_AIHs": int(sub["Total"].max()),
            "Mediana_CV": round(float(sub["CV"].median()), 2),
            "Mediana_Anos_Zero": int(round(sub["Anos_Zero"].median())),
        })
    df_t3 = pd.DataFrame(profile_rows)
    df_t3.to_csv(OUT_DIR / "table3_municipal_profiles.csv", index=False)

    # 3. Figures (300 DPI)
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
    plt.rcParams["axes.edgecolor"] = "#333333"
    plt.rcParams["axes.linewidth"] = 0.8

    # Figure 1
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.6), dpi=300)
    s_ger = series[(series["Recorte"] == "Faixa etária") & (series["Sexo"] == "Geral")].iloc[0][YEARS_STR].values.astype(float)
    r_ger = (s_ger / POP_VEC) * 100000.0
    apc_ger = df_t1.loc[0, "APC_2015_2024"]

    ax1.axvspan(2024.5, 2025.3, color="#eeeeee", alpha=0.85, zorder=0, label="2025 (preliminar)")
    ax1.axvline(2020, color="#b2182b", linestyle="--", linewidth=1.2, alpha=0.85, zorder=1)
    ax1.text(2019.82, 27.8, "Quebra estrutural em 2020\n(Pettitt, p = 0,0485)", color="#b2182b",
             fontsize=8.3, fontweight="bold", va="top", ha="right",
             bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#f4a582", alpha=0.92))
    ax1.plot(YEARS_ALL, r_ger, marker="o", linewidth=2.5, color="#1b365d",
             label=f"Taxa Geral (APC 15–24: +{fmt_br(apc_ger)}%*)".replace("))", ")"), zorder=3)
    pre_m, pos_m = float(np.mean(r_ger[:5])), float(np.mean(r_ger[5:]))
    ax1.hlines(pre_m, 2015, 2019, colors="#1b365d", linestyles=":", linewidth=1.4, alpha=0.75)
    ax1.hlines(pos_m, 2020, 2025, colors="#1b365d", linestyles=":", linewidth=1.4, alpha=0.75)
    ax1.text(2016.6, 20.6, f"Média 15–19:\n{fmt_br(pre_m, 1)}/100 mil", fontsize=8.0, color="#1b365d", ha="center",
             bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="none", alpha=0.85))
    ax1.text(2023.2, 27.6, f"Média 20–25:\n{fmt_br(pos_m, 1)}/100 mil (+{fmt_br((pos_m/pre_m-1)*100, 1)}%)",
             fontsize=8.0, color="#1b365d", ha="center",
             bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="none", alpha=0.85))
    for x, y in zip(YEARS_ALL, r_ger):
        offset = -1.25 if x == 2020 else (0.70 if x == 2022 else 0.65)
        ax1.text(x, y + offset, fmt_br(y, 1), fontsize=7.5, ha="center", color="#1b365d", fontweight="bold")
    ax1.set_title("A. Taxa bruta anual de internações por amputação (por 100 mil hab.)", fontsize=10.8, fontweight="bold", loc="left", pad=10)
    ax1.set_xlabel("Ano de internação", fontsize=9.5)
    ax1.set_ylabel("AIHs por 100.000 habitantes", fontsize=9.5)
    ax1.set_xticks(YEARS_ALL)
    ax1.set_xticklabels(YEARS_STR, fontsize=8.5, rotation=45)
    ax1.set_ylim(12.5, 29.5)
    ax1.set_xlim(2014.7, 2025.3)
    ax1.grid(axis="y", linestyle="--", alpha=0.35)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="lower right", fontsize=8.2, frameon=True, facecolor="white", framealpha=0.95)

    etio_cfg = [
        ("Trauma", "Trauma (S48–S98)", "#1f78b4", "o", 2.2),
        ("Procedimentos R02", "Gangrena NE (R02)", "#d73027", "s", 2.2),
        ("Procedimentos I73.9", "DVP NE (I73.9)", "#fc8d59", "^", 1.7),
        ("Procedimentos E10.5", "DM1 circ. (E10.5)", "#7570b3", "D", 1.7),
        ("Procedimentos A48.0", "Gangrena gasosa (A48.0)", "#1b9e77", "v", 1.5),
        ("Procedimentos E11.5", "DM2 circ. (E11.5)", "#a6761d", "P", 1.4),
        ("Procedimentos I70.2", "Aterosclerose (I70.2)", "#666666", "x", 1.3),
    ]
    ax2.axvspan(2024.5, 2025.3, color="#eeeeee", alpha=0.85, zorder=0)
    ax2.axvline(2020, color="#b2182b", linestyle="--", linewidth=1.0, alpha=0.6, zorder=1)
    for rec, lbl, col, mk, lw in etio_cfg:
        vals = series[(series["Recorte"] == rec) & (series["Sexo"] == "Geral")].iloc[0][YEARS_STR].values.astype(float)
        r_vals = (vals / POP_VEC) * 100000.0
        apc24, _, _, p24, _ = prais_winsten_apc(r_vals[:-1])
        star = "*" if p24 < 0.05 else ""
        sign = "+" if apc24 > 0 else ""
        ax2.plot(YEARS_ALL, r_vals, marker=mk, markersize=4.5, linewidth=lw, color=col,
                 label=f"{lbl} [{sign}{fmt_br(apc24)}%{star}]", zorder=3)
    ax2.annotate("Pico Trauma 2024\n(10,18 / 100 mil)", xy=(2024, (1512 / POP_IBGE[2024]) * 1e5), xytext=(2020.9, 9.8),
                 arrowprops=dict(arrowstyle="->", color="#1f78b4", lw=1.1),
                 fontsize=8.1, fontweight="bold", color="#1f78b4",
                 bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#a6cee3", alpha=0.92))
    ax2.set_title("B. Taxa bruta anual por recortes etiológicos (APC 2015–2024)", fontsize=10.8, fontweight="bold", loc="left", pad=10)
    ax2.set_xlabel("Ano de internação", fontsize=9.5)
    ax2.set_ylabel("AIHs por 100.000 habitantes", fontsize=9.5)
    ax2.set_xticks(YEARS_ALL)
    ax2.set_xticklabels(YEARS_STR, fontsize=8.5, rotation=45)
    ax2.set_ylim(-0.3, 11.4)
    ax2.set_xlim(2014.7, 2025.3)
    ax2.grid(axis="y", linestyle="--", alpha=0.35)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.95)
    fig.text(0.01, 0.005, "Fonte: SIH/SUS (DATASUS) e População Residente (IBGE), Bahia, 2015–2025. *p < 0,05 (Prais-Winsten, 2015–2024).",
             fontsize=7.8, color="#555555")
    plt.tight_layout(rect=[0, 0.03, 1, 1])
    plt.savefig(OUT_DIR / "fig1_rates_trends.png", dpi=300)
    plt.close()

    # Figure 2
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.6), dpi=300)
    age_order = ["<1a", "1-4a", "5-9a", "10-14a", "15-19a", "20-24a", "25-29a", "30-34a",
                 "35-39a", "40-44a", "45-49a", "50-54a", "55-59a", "60-64a", "65-69a", "70-74a", "75-79a", "80e+a"]
    faixa_m = base[(base["Recorte"] == "Faixa etária") & (base["Sexo"] == "Masculino")].groupby("Categoria")["Frequência"].sum().reindex(age_order, fill_value=0)
    faixa_f = base[(base["Recorte"] == "Faixa etária") & (base["Sexo"] == "Feminino")].groupby("Categoria")["Frequência"].sum().reindex(age_order, fill_value=0)
    y_pos = np.arange(len(age_order))
    ax1.barh(y_pos, -faixa_m.values, color="#2b8cbe", height=0.75, label="Masculino (61,0%; n = 21.119)")
    ax1.barh(y_pos, faixa_f.values, color="#e08214", height=0.75, label="Feminino (39,0%; n = 13.530)")
    ax1.axhspan(12.5, 17.5, color="#fde0dd", alpha=0.35, zorder=0)
    ax1.axhline(12.5, color="#b2182b", linestyle="--", linewidth=1.0, alpha=0.8)
    ax1.text(2050, 14.3, "60+ anos:\n68,8% do total\n(n = 23.852)", fontsize=8.3, fontweight="bold", color="#b2182b", ha="left",
             bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#f4a582", alpha=0.92))
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(age_order, fontsize=8.2)
    ax1.set_xticks([-3500, -2500, -1500, -500, 0, 500, 1500, 2500, 3500])
    ax1.set_xticklabels(["3.500", "2.500", "1.500", "500", "0", "500", "1.500", "2.500", "3.500"], fontsize=8.2)
    ax1.set_xlim(-3850, 3850)
    ax1.set_xlabel("Total acumulado de AIHs (2015–2025)", fontsize=9.5)
    ax1.set_title("A. Pirâmide etária das amputações por sexo (n = 34.649)", fontsize=11, fontweight="bold", loc="left", pad=10)
    ax1.axvline(0, color="#333333", linewidth=0.8)
    ax1.grid(axis="x", linestyle="--", alpha=0.35)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="lower right", fontsize=8.2, frameon=True, facecolor="white", framealpha=0.95)

    ax2.scatter(norm["Total"], norm["CV"], c="#9ecae1", edgecolors="#3182bd", alpha=0.65, s=28, label=f"Padrão esperado (n = {len(norm)})", zorder=2)
    ax2.scatter(polos["Total"], polos["CV"], c="#1b365d", edgecolors="#081d38", alpha=0.95, s=65, marker="s", label=f"Polos de concentração (n = {len(polos)})", zorder=4)
    ax2.scatter(intermitentes["Total"], intermitentes["CV"], c="#d73027", edgecolors="#67000d", alpha=0.9, s=55, marker="D", label=f"Pequeno porte: alta intermitência (n = {len(intermitentes)})", zorder=4)
    ax2.scatter(oscilacao["Total"], oscilacao["CV"], c="#fc8d59", edgecolors="#8c2d04", alpha=0.9, s=55, marker="^", label=f"Variação acentuada 2024–2025 (n = {len(oscilacao)})", zorder=4)
    ax2.set_xscale("log")
    ax2.set_xlabel("Total acumulado de AIHs por município (escala log)", fontsize=9.5)
    ax2.set_ylabel("Coeficiente de Variação anual (CV)", fontsize=9.5)
    ax2.set_title("B. Triagem municipal via Isolation Forest (417 municípios)", fontsize=11, fontweight="bold", loc="left", pad=10)
    ax2.grid(True, which="major", linestyle="--", alpha=0.35)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    for city, (dx, dy) in {"Salvador": (-42, 24), "Feira de Santana": (-58, 30)}.items():
        ax2.annotate(city, xy=(feat.loc[city, "Total"], feat.loc[city, "CV"]), xytext=(dx, dy),
                     textcoords="offset points", fontsize=8.0, fontweight="bold", color="#1b365d",
                     arrowprops=dict(arrowstyle="-", color="#1b365d", lw=0.8))
    ax2.text(3.2, 2.08, "Municípios de pequeno porte\nprioritários para suporte técnico\n(identificação preservada)",
             fontsize=7.8, fontweight="bold", color="#67000d",
             bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff5f0", edgecolor="#fcae91", alpha=0.92))
    ax2.legend(loc="upper right", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.95)
    fig.text(0.01, 0.005, "Fonte: SIH/SUS (DATASUS), Bahia, 2015–2025. Isolation Forest (contaminação = 5%) como ferramenta de apoio à qualificação dos registros.",
             fontsize=7.8, color="#555555")
    plt.tight_layout(rect=[0, 0.03, 1, 1])
    plt.savefig(OUT_DIR / "fig2_demographics_screening.png", dpi=300)
    plt.close()

    # 4. Write audit manifest (SHA256SUMS.txt)
    tracked_files = [
        DATA_PATH,
        OUT_DIR / "table1_rates_apc.csv",
        OUT_DIR / "table2_pettitt.csv",
        OUT_DIR / "table3_municipal_profiles.csv",
        OUT_DIR / "fig1_rates_trends.png",
        OUT_DIR / "fig2_demographics_screening.png",
    ]
    lines = [f"{sha256_file(p)}  {p.relative_to(ROOT).as_posix()}" for p in tracked_files]
    (ROOT / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")

    summary = {
        "total_aihs": int(s_ger.sum()),
        "i702_masculino_derivado": i702_m_total,
        "anomalies_total": int(len(anom)),
        "anomalies_breakdown": {
            "polos": int(len(polos)),
            "intermitentes": int(len(intermitentes)),
            "oscilacao_2024_2025": int(len(oscilacao)),
        },
    }
    (OUT_DIR / "audit_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print("Pipeline completed cleanly:", json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
