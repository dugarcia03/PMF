#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Analisis y graficacion de resultados de EPA PMF 5.0 - SOLUCION DE 8 FACTORES
============================================================================
Base Run #2 (convergente). 8 factores, 30 especies, 2 sitios (A y B).

Lee los archivos de salida de PMF de ESTA carpeta:
  Output_profiles.csv       (Factor Profiles)
  Output_contributions.csv  (Factor Contributions)
  Output_residuals.csv      (Scaled Residuals -> Q(true)/Qexp por especie)

Genera, en la subcarpeta figuras/ (dentro de '8 factores/'):
  perfiles_especies.png, perfil_concentracion.png, factor_1..8.png,
  contribucion_PM25_sitio.png, aporte_porcentual_sitio.png,
  series_temporales_sitio_*.png, mapeo_bootstrap.png, ajuste_Q_por_especie.png
Y la tabla outputs/resumen_contribuciones.csv
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(BASE)
# Salidas crudas de EPA PMF (8 factores) que subio el usuario:
CRUDO = os.path.join(ROOT, "00_DATOS_ORIGINALES", "salida_PMF_8factores")
FIG_DIR = os.path.join(BASE, "figuras")
OUT_DIR = os.path.join(BASE, "tablas")
os.makedirs(FIG_DIR, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)

N_FACTORES = 8
PERFILES_FILE = os.path.join(CRUDO, "Output_profiles.csv")
CONTRIB_FILE = os.path.join(CRUDO, "Output_contributions.csv")
RESID_FILE = os.path.join(CRUDO, "Output_residuals.csv")

# Nombres neutros tal como los entrega EPA PMF (sin interpretacion de fuente).
NOMBRES_FUENTES = {f"Factor {i}": f"Factor {i}" for i in range(1, N_FACTORES + 1)}

# Abreviaturas SOLO para los ejes (los datos conservan el nombre completo).
ABREV = {
    "17a(H)-22-29-30-trisnorhopane": "Trisnorhopano",
    "17b(H)-21a(H)-30-norhopane": "Norhopano",
    "Chrysene": "CHR", "Benzo(b)fluoranthene": "BbF",
    "Benzo(a)pyrene": "BaP", "Picene": "PIC", "Coronene": "COR",
}


def etiquetas(especies):
    return [ABREV.get(sp, sp) for sp in especies]


# Mapeo bootstrap -> factor base de la solucion de 8 factores
# (de Output_diagnostics.csv, "Mapping of bootstrap factors to base factors").
MAPEO_BOOT = np.array([
    [19, 0,  0,  0,  1,  0,  0,  0],
    [1, 16,  2,  0,  0,  0,  0,  1],
    [0,  0, 20,  0,  0,  0,  0,  0],
    [0,  0,  0, 15,  0,  4,  0,  1],
    [0,  0,  0,  0, 20,  0,  0,  0],
    [0,  0,  0,  0,  0, 19,  0,  0],
    [0,  0,  0,  0,  0,  0, 20,  0],
    [0,  0,  1,  0,  2,  0,  0, 17],
])


# ===========================================================================
# LECTURA (formato de la carpeta de 8 factores: linea en blanco inicial, CRLF)
# ===========================================================================
def leer_perfiles(ruta):
    df = pd.read_csv(ruta, skiprows=3)
    df = df.rename(columns={df.columns[1]: "Especie"})
    df["Especie"] = df["Especie"].astype(str)
    facs = [c for c in df.columns if c.strip().startswith("Factor")]
    # quedarse con el primer bloque de 30 especies (corta al reaparecer PM2.5)
    idx = df.index[df["Especie"] == "PM2.5"].tolist()
    end = idx[1] if len(idx) > 1 else len(df)
    blk = df.iloc[:end].set_index("Especie")[facs]
    blk = blk.apply(pd.to_numeric, errors="coerce").dropna(how="all")
    blk.columns = [c.strip() for c in blk.columns]
    return blk


def leer_contribuciones(ruta):
    df = pd.read_csv(ruta, skiprows=3)
    df = df.iloc[:, 1:].rename(columns={df.columns[1]: "Muestra"})
    df = df.dropna(axis=1, how="all")
    df.columns = [c.strip() for c in df.columns]
    df["Muestra"] = df["Muestra"].astype(str)
    df = df[df["Muestra"].str.match(r"\d{4}-\d{2}-\d{2}_[AB]")]
    df["Sitio"] = df["Muestra"].str.extract(r"_([AB])$")
    df["Fecha"] = pd.to_datetime(df["Muestra"].str.replace(r"_[AB]$", "", regex=True),
                                 errors="coerce")
    factores = [c for c in df.columns if c.startswith("Factor")]
    df[factores] = df[factores].apply(pd.to_numeric, errors="coerce")
    return df, factores


def contribucion_absoluta(contrib, factores, perfiles):
    pm25 = perfiles.loc["PM2.5"]
    abs_df = contrib.copy()
    for f in factores:
        abs_df[f] = contrib[f] * pm25[f]
    abs_df[factores] = abs_df[factores].clip(lower=0)
    return abs_df


# ===========================================================================
# FIGURAS
# ===========================================================================
def fig_perfil_porcentual(perfiles, factores):
    pct = perfiles.div(perfiles.sum(axis=1).replace(0, np.nan), axis=0) * 100
    fig, ax = plt.subplots(figsize=(14, 8))
    especies = perfiles.index.tolist()
    x = np.arange(len(especies))
    abajo = np.zeros(len(especies))
    cmap = plt.get_cmap("tab10")
    for i, f in enumerate(factores):
        vals = pct[f].fillna(0).values
        ax.bar(x, vals, bottom=abajo, label=f, color=cmap(i))
        abajo += vals
    ax.set_xticks(x); ax.set_xticklabels(etiquetas(especies), rotation=90, fontsize=7)
    ax.set_ylabel("% de la especie explicado por el factor")
    ax.set_title("Perfil de fuentes (8 factores): aporte porcentual de cada factor a cada especie")
    ax.legend(bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=8)
    fig.tight_layout()
    r = os.path.join(FIG_DIR, "perfiles_especies.png"); fig.savefig(r, dpi=150); plt.close(fig)
    return r


def fig_perfil_concentracion(perfiles, factores):
    pct = perfiles.div(perfiles.sum(axis=1).replace(0, np.nan), axis=0) * 100
    fig, axes = plt.subplots(N_FACTORES, 1, figsize=(14, 3 * N_FACTORES), sharex=True)
    especies = perfiles.index.tolist(); x = np.arange(len(especies))
    for i, f in enumerate(factores):
        ax = axes[i]
        vals = perfiles[f].values.copy(); vals[vals <= 0] = np.nan
        ax.bar(x, vals, color="#4472c4", width=0.7)
        ax.set_yscale("log")
        ax.set_ylabel("conc.\n(ug/m3)", fontsize=8, color="#4472c4")
        ax.tick_params(axis="y", labelcolor="#4472c4", labelsize=7)
        ax.set_title(f, fontsize=9, loc="left")
        ax2 = ax.twinx()
        ax2.plot(x, pct[f].fillna(0).values, "o", color="#c00000", ms=4)
        ax2.set_ylim(0, 100)
        ax2.set_ylabel("% especie", fontsize=8, color="#c00000")
        ax2.tick_params(axis="y", labelcolor="#c00000", labelsize=7)
    axes[-1].set_xticks(x); axes[-1].set_xticklabels(etiquetas(especies), rotation=90, fontsize=7)
    fig.suptitle("Perfil por factor (8 factores): concentracion (barras) y % de la especie (puntos)", y=0.997)
    fig.tight_layout()
    r = os.path.join(FIG_DIR, "perfil_concentracion.png"); fig.savefig(r, dpi=150); plt.close(fig)
    return r


def fig_perfil_individual(perfiles, factores):
    pct = perfiles.div(perfiles.sum(axis=1).replace(0, np.nan), axis=0) * 100
    especies = perfiles.index.tolist(); x = np.arange(len(especies)); rutas = []
    for f in factores:
        fig, ax1 = plt.subplots(figsize=(13, 5))
        conc = perfiles[f].values.copy(); conc[conc <= 0] = np.nan
        ax1.bar(x, conc, color="#4472c4", width=0.7)
        ax1.set_yscale("log")
        ax1.set_ylabel("Concentracion de la especie (ug/m3)", color="#4472c4")
        ax1.tick_params(axis="y", labelcolor="#4472c4")
        ax1.set_xticks(x); ax1.set_xticklabels(etiquetas(especies), rotation=90, fontsize=7)
        ax2 = ax1.twinx()
        ax2.plot(x, pct[f].fillna(0).values, "o", color="#c00000", ms=5)
        ax2.set_ylabel("% de la especie explicado por el factor", color="#c00000")
        ax2.tick_params(axis="y", labelcolor="#c00000"); ax2.set_ylim(0, 100)
        ax1.set_title(f"Perfil de {f} (Base Run #2, solucion de 8 factores)")
        fig.tight_layout()
        num = f.split()[-1]
        r = os.path.join(FIG_DIR, f"factor_{num}.png"); fig.savefig(r, dpi=150); plt.close(fig)
        rutas.append(r)
    return rutas


def fig_contribucion_por_sitio(abs_df, factores):
    medias = abs_df.groupby("Sitio")[factores].mean()
    fig, ax = plt.subplots(figsize=(13, 6))
    x = np.arange(len(factores)); ancho = 0.38; cmap = plt.get_cmap("Set2")
    for j, s in enumerate(medias.index):
        ax.bar(x + (j - 0.5) * ancho, medias.loc[s].values, ancho, label=f"Sitio {s}", color=cmap(j))
    ax.set_xticks(x); ax.set_xticklabels(factores, rotation=30, ha="right", fontsize=8)
    ax.set_ylabel("Contribucion media al PM2.5 (ug/m3)")
    ax.set_title("Contribucion media de cada factor al PM2.5 por sitio (8 factores)")
    ax.legend(); fig.tight_layout()
    r = os.path.join(FIG_DIR, "contribucion_PM25_sitio.png"); fig.savefig(r, dpi=150); plt.close(fig)
    return r, medias


def fig_pie_por_sitio(medias, factores):
    sitios = medias.index.tolist()
    fig, axes = plt.subplots(1, len(sitios), figsize=(7 * len(sitios), 7))
    if len(sitios) == 1:
        axes = [axes]
    cmap = plt.get_cmap("tab10"); colores = [cmap(i) for i in range(len(factores))]
    for ax, s in zip(axes, sitios):
        vals = medias.loc[s].values; total = vals.sum()
        ax.pie(vals, autopct="%1.1f%%", colors=colores, startangle=90,
               pctdistance=0.8, textprops={"fontsize": 8})
        ax.set_title(f"Sitio {s}\nPM2.5 modelado medio = {total:.1f} ug/m3")
    fig.legend(factores, loc="lower center", ncol=4, fontsize=8)
    fig.suptitle("Aporte porcentual de cada factor al PM2.5 por sitio (8 factores)", y=0.98)
    fig.tight_layout(rect=[0, 0.08, 1, 0.96])
    r = os.path.join(FIG_DIR, "aporte_porcentual_sitio.png"); fig.savefig(r, dpi=150); plt.close(fig)
    return r


def fig_series(abs_df, factores):
    rutas = []
    for s, sub in abs_df.groupby("Sitio"):
        sub = sub.sort_values("Fecha")
        fig, ax = plt.subplots(figsize=(14, 6)); cmap = plt.get_cmap("tab10")
        for i, f in enumerate(factores):
            ax.plot(sub["Fecha"], sub[f], marker="o", ms=3, lw=1, label=f, color=cmap(i))
        ax.set_ylabel("Contribucion al PM2.5 (ug/m3)"); ax.set_xlabel("Fecha")
        ax.set_title(f"Serie temporal de contribuciones por factor - Sitio {s} (8 factores)")
        ax.legend(bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=8); fig.tight_layout()
        r = os.path.join(FIG_DIR, f"series_temporales_sitio_{s}.png"); fig.savefig(r, dpi=150); plt.close(fig)
        rutas.append(r)
    return rutas


def fig_mapeo_bootstrap(factores):
    fig, ax = plt.subplots(figsize=(8.5, 7.5))
    im = ax.imshow(MAPEO_BOOT, cmap="YlGnBu", vmin=0, vmax=20)
    n = len(factores)
    ax.set_xticks(np.arange(n)); ax.set_yticks(np.arange(n))
    ax.set_xticklabels([f"F{i+1}" for i in range(n)])
    ax.set_yticklabels([f"Boot F{i+1}" for i in range(n)])
    ax.set_xlabel("Factor base"); ax.set_ylabel("Factor bootstrap")
    for i in range(n):
        for j in range(n):
            v = MAPEO_BOOT[i, j]
            ax.text(j, i, str(v), ha="center", va="center",
                    color="white" if v > 10 else "black", fontsize=9)
    ax.set_title("Mapeo bootstrap -> factor base (8 factores, de 20 corridas)\nDiagonal alta = solucion estable")
    fig.colorbar(im, ax=ax, label="N de corridas bootstrap mapeadas")
    fig.tight_layout()
    r = os.path.join(FIG_DIR, "mapeo_bootstrap.png"); fig.savefig(r, dpi=150); plt.close(fig)
    return r


def fig_q_especie(ruta):
    with open(ruta, encoding="utf-8", errors="ignore") as fh:
        L = fh.readlines()
    hdr = [l for l in L if l.startswith("Base_Run,Sample_IDs,PM2.5")][0]
    especies = [c.strip() for c in hdr.strip().split(",")[2:]
                if c.strip() and c.strip() != "Q(true)/Qexp"]
    qline = [l for l in L if "Q(true)/Qexp:" in l][0]
    vals = [float(v) for v in qline.strip().split(",")[2:] if v.strip()]
    n = min(len(especies), len(vals)); especies, vals = especies[:n], vals[:n]
    fig, ax = plt.subplots(figsize=(14, 6)); x = np.arange(n)
    col = ["#c0392b" if v > 5 else "#2980b9" for v in vals]
    ax.bar(x, vals, color=col)
    ax.axhline(1.0, color="gray", ls="--", lw=1, label="Q/Qexp = 1 (ideal)")
    ax.set_xticks(x); ax.set_xticklabels(etiquetas(especies), rotation=90, fontsize=7)
    ax.set_ylabel("Q(true)/Qexp por especie")
    ax.set_title("Ajuste del modelo por especie (8 factores; rojo = Q/Qexp > 5)")
    ax.legend(); fig.tight_layout()
    r = os.path.join(FIG_DIR, "ajuste_Q_por_especie.png"); fig.savefig(r, dpi=150); plt.close(fig)
    return r


def main():
    perfiles = leer_perfiles(PERFILES_FILE)
    contrib, factores = leer_contribuciones(CONTRIB_FILE)
    print(f"Especies: {len(perfiles)}  |  Factores: {len(factores)}")
    print(f"Muestras: {len(contrib)}  |  Sitios: {sorted(contrib['Sitio'].dropna().unique())}")

    abs_df = contribucion_absoluta(contrib, factores, perfiles)

    r1 = fig_perfil_porcentual(perfiles, factores)
    r2 = fig_perfil_concentracion(perfiles, factores)
    r_ind = fig_perfil_individual(perfiles, factores)
    r3, medias = fig_contribucion_por_sitio(abs_df, factores)
    r4 = fig_pie_por_sitio(medias, factores)
    r5 = fig_series(abs_df, factores)
    r6 = fig_mapeo_bootstrap(factores)
    r7 = fig_q_especie(RESID_FILE)

    resumen = medias.T.copy()
    resumen.columns = [f"Sitio {c} (ug/m3)" for c in medias.index]
    for s in medias.index:
        col = f"Sitio {s} (ug/m3)"
        resumen[f"Sitio {s} (%)"] = resumen[col] / resumen[col].sum() * 100
    resumen.loc["TOTAL PM2.5 modelado"] = resumen.sum(numeric_only=True)
    ruta_resumen = os.path.join(OUT_DIR, "resumen_contribuciones.csv")
    resumen.round(3).to_csv(ruta_resumen, encoding="utf-8")

    print("\n===== CONTRIBUCIONES AL PM2.5 (8 factores) =====\n")
    with pd.option_context("display.width", 160, "display.max_columns", None):
        print(resumen.round(2))
    print("\nFiguras:")
    for r in [r1, r2, *r_ind, r3, r4, *r5, r6, r7]:
        print("  -", os.path.relpath(r, BASE))
    print("  -", os.path.relpath(ruta_resumen, BASE))


if __name__ == "__main__":
    main()
