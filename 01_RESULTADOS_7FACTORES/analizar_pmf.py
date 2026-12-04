#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Analisis y graficacion de resultados de EPA PMF 5.0
====================================================
Proyecto PM2.5 - 2 sitios de muestreo (A y B), 7 factores, Base Run #15.

Lee los archivos de salida de EPA PMF:
  - outputs/Output-profiles.csv       (Factor Profiles: concentracion de especie por factor)
  - outputs/Output-contributions.csv  (Factor Contributions: aporte por muestra/dia)

Genera, en la carpeta figuras/:
  1. perfiles_especies.png       -> % de cada especie explicado por cada factor (fingerprint)
  2. perfil_concentracion.png    -> concentracion de especie en cada factor (escala log)
  3. contribucion_PM25_sitio.png -> contribucion media de cada fuente al PM2.5, por sitio (ug/m3)
  4. aporte_porcentual_sitio.png -> aporte porcentual de cada fuente al PM2.5, por sitio (pie)
  5. series_temporales_*.png     -> serie de tiempo de la contribucion de cada fuente, por sitio

Tambien imprime una tabla resumen y la guarda en outputs/resumen_contribuciones.csv
"""

import os
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")  # backend sin pantalla, escribe a archivo
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(BASE)
# Salidas crudas de EPA PMF (7 factores) que subio el usuario:
CRUDO = os.path.join(ROOT, "00_DATOS_ORIGINALES", "salida_PMF_7factores")
OUT_DIR = os.path.join(BASE, "tablas")
FIG_DIR = os.path.join(BASE, "figuras")
os.makedirs(FIG_DIR, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)

N_FACTORES = 7

# ---------------------------------------------------------------------------
# Nombres tentativos de las fuentes, deducidos del perfil de especies.
# EDITALOS segun tu interpretacion (marcadores quimicos de cada factor).
# ---------------------------------------------------------------------------
# Nombres neutros, tal como los entrega EPA PMF (sin interpretacion de fuente).
NOMBRES_FUENTES = {
    "Factor 1": "Factor 1",
    "Factor 2": "Factor 2",
    "Factor 3": "Factor 3",
    "Factor 4": "Factor 4",
    "Factor 5": "Factor 5",
    "Factor 6": "Factor 6",
    "Factor 7": "Factor 7",
}

# Abreviaturas SOLO para el eje de las figuras (los datos conservan el nombre completo).
# HAP: acronimos estandar; hopanos: forma corta descriptiva.
ABREV = {
    "17a(H)-22-29-30-trisnorhopane": "Trisnorhopano",
    "17b(H)-21a(H)-30-norhopane": "Norhopano",
    "Chrysene": "CHR",
    "Benzo(b)fluoranthene": "BbF",
    "Benzo(a)pyrene": "BaP",
    "Picene": "PIC",
    "Coronene": "COR",
}


def etiquetas(especies):
    """Devuelve la lista de nombres de especie con las abreviaturas aplicadas."""
    return [ABREV.get(sp, sp) for sp in especies]


# ===========================================================================
# 1. LECTURA DE LOS ARCHIVOS DE SALIDA
# ===========================================================================
def leer_perfiles(ruta):
    """Lee el bloque Factor Profile. Devuelve DataFrame [especie x factor]."""
    df = pd.read_csv(ruta, skiprows=2, header=0)
    df = df.iloc[:, 1:]                       # quita la primera col (numero de run)
    df = df.rename(columns={df.columns[0]: "Especie"})
    df = df.dropna(axis=1, how="all")         # quita columnas vacias de cola
    df = df.set_index("Especie")
    df.columns = [c.strip() for c in df.columns]
    return df.astype(float)


def leer_contribuciones(ruta):
    """Lee el bloque Factor Contributions. Devuelve DataFrame [muestra x factor] + Sitio + Fecha."""
    df = pd.read_csv(ruta, skiprows=2, header=0)
    df = df.iloc[:, 1:]                        # quita la col del numero de run
    df = df.rename(columns={df.columns[0]: "Muestra"})
    df = df.dropna(axis=1, how="all")
    df.columns = [c.strip() for c in df.columns]
    # La muestra viene como 'YYYY-MM-DD_A' o '..._B' -> separo sitio y fecha
    df["Sitio"] = df["Muestra"].str.extract(r"_([AB])$")
    df["Fecha"] = pd.to_datetime(
        df["Muestra"].str.replace(r"_[AB]$", "", regex=True), errors="coerce"
    )
    factores = [c for c in df.columns if c.startswith("Factor")]
    df[factores] = df[factores].astype(float)
    return df, factores


# ===========================================================================
# 2. CONTRIBUCION ABSOLUTA AL PM2.5 (ug/m3)
# ===========================================================================
def contribucion_absoluta(contrib, factores, perfiles):
    """
    Las contribuciones de PMF estan normalizadas (promedio = 1).
    Se multiplican por la concentracion de PM2.5 en el perfil de cada factor
    para obtener la masa de PM2.5 (ug/m3) aportada por cada fuente en cada dia.
    """
    pm25_perfil = perfiles.loc["PM2.5"]        # ug/m3 de PM2.5 por factor
    abs_df = contrib.copy()
    for f in factores:
        abs_df[f] = contrib[f] * pm25_perfil[f]
    # Los valores negativos de contribucion no tienen sentido fisico -> a 0
    abs_df[factores] = abs_df[factores].clip(lower=0)
    return abs_df


# ===========================================================================
# 3. GRAFICAS
# ===========================================================================
def fig_perfil_porcentual(perfiles, factores):
    """% de cada especie explicado por cada factor (suma por especie = 100%)."""
    pct = perfiles.div(perfiles.sum(axis=1).replace(0, np.nan), axis=0) * 100
    fig, ax = plt.subplots(figsize=(14, 8))
    especies = perfiles.index.tolist()
    x = np.arange(len(especies))
    abajo = np.zeros(len(especies))
    cmap = plt.get_cmap("tab10")
    for i, f in enumerate(factores):
        vals = pct[f].fillna(0).values
        ax.bar(x, vals, bottom=abajo, label=NOMBRES_FUENTES.get(f, f), color=cmap(i))
        abajo += vals
    ax.set_xticks(x)
    ax.set_xticklabels(etiquetas(especies), rotation=90, fontsize=7)
    ax.set_ylabel("% de la especie explicado por el factor")
    ax.set_title("Perfil de fuentes: aporte porcentual de cada factor a cada especie")
    ax.legend(bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=8)
    fig.tight_layout()
    ruta = os.path.join(FIG_DIR, "perfiles_especies.png")
    fig.savefig(ruta, dpi=150)
    plt.close(fig)
    return ruta


def fig_perfil_concentracion(perfiles, factores):
    """
    Un subplot por factor con, en cada panel:
      - barras azules: concentracion de la especie en el perfil (ug/m3, eje izq, log)
      - puntos rojos: % de la especie explicado por ese factor (eje der, 0-100)
    """
    pct = perfiles.div(perfiles.sum(axis=1).replace(0, np.nan), axis=0) * 100
    fig, axes = plt.subplots(N_FACTORES, 1, figsize=(14, 3 * N_FACTORES), sharex=True)
    especies = perfiles.index.tolist()
    x = np.arange(len(especies))
    for i, f in enumerate(factores):
        ax = axes[i]
        vals = perfiles[f].values.copy()
        vals[vals <= 0] = np.nan
        ax.bar(x, vals, color="#4472c4", width=0.7)
        ax.set_yscale("log")
        ax.set_ylabel("conc.\n(ug/m3)", fontsize=8, color="#4472c4")
        ax.tick_params(axis="y", labelcolor="#4472c4", labelsize=7)
        ax.set_title(NOMBRES_FUENTES.get(f, f), fontsize=9, loc="left")

        ax2 = ax.twinx()
        ax2.plot(x, pct[f].fillna(0).values, "o", color="#c00000", ms=4)
        ax2.set_ylim(0, 100)
        ax2.set_ylabel("% especie", fontsize=8, color="#c00000")
        ax2.tick_params(axis="y", labelcolor="#c00000", labelsize=7)
    axes[-1].set_xticks(x)
    axes[-1].set_xticklabels(etiquetas(especies), rotation=90, fontsize=7)
    fig.suptitle("Perfil por factor: concentracion (barras) y % de la especie (puntos)", y=0.997)
    fig.tight_layout()
    ruta = os.path.join(FIG_DIR, "perfil_concentracion.png")
    fig.savefig(ruta, dpi=150)
    plt.close(fig)
    return ruta


def fig_perfil_individual(perfiles, factores):
    """
    Una figura por cada factor (estilo EPA PMF):
      - barras: concentracion de la especie en el perfil (ug/m3, eje izq, escala log)
      - puntos: % de la especie explicado por ese factor (eje der)
    Nombra los archivos factor_1.png ... factor_7.png.
    """
    pct = perfiles.div(perfiles.sum(axis=1).replace(0, np.nan), axis=0) * 100
    especies = perfiles.index.tolist()
    x = np.arange(len(especies))
    rutas = []
    for i, f in enumerate(factores):
        fig, ax1 = plt.subplots(figsize=(13, 5))
        conc = perfiles[f].values.copy()
        conc_plot = conc.copy()
        conc_plot[conc_plot <= 0] = np.nan
        ax1.bar(x, conc_plot, color="#4472c4", width=0.7, label="Concentracion (ug/m3)")
        ax1.set_yscale("log")
        ax1.set_ylabel("Concentracion de la especie (ug/m3)", color="#4472c4")
        ax1.tick_params(axis="y", labelcolor="#4472c4")
        ax1.set_xticks(x)
        ax1.set_xticklabels(etiquetas(especies), rotation=90, fontsize=7)

        ax2 = ax1.twinx()
        ax2.plot(x, pct[f].fillna(0).values, "o", color="#c00000", ms=5,
                 label="% de la especie")
        ax2.set_ylabel("% de la especie explicado por el factor", color="#c00000")
        ax2.tick_params(axis="y", labelcolor="#c00000")
        ax2.set_ylim(0, 100)

        ax1.set_title(f"Perfil de {NOMBRES_FUENTES.get(f, f)} (Base Run #15)")
        fig.tight_layout()
        num = f.split()[-1]
        ruta = os.path.join(FIG_DIR, f"factor_{num}.png")
        fig.savefig(ruta, dpi=150)
        plt.close(fig)
        rutas.append(ruta)
    return rutas


def fig_contribucion_por_sitio(abs_df, factores):
    """Barras agrupadas: contribucion media (ug/m3) de cada fuente, por sitio."""
    medias = abs_df.groupby("Sitio")[factores].mean()
    fig, ax = plt.subplots(figsize=(12, 6))
    x = np.arange(len(factores))
    ancho = 0.38
    cmap = plt.get_cmap("Set2")
    for j, sitio in enumerate(medias.index):
        ax.bar(x + (j - 0.5) * ancho, medias.loc[sitio].values, ancho,
               label=f"Sitio {sitio}", color=cmap(j))
    ax.set_xticks(x)
    ax.set_xticklabels([NOMBRES_FUENTES.get(f, f) for f in factores],
                       rotation=30, ha="right", fontsize=8)
    ax.set_ylabel("Contribucion media al PM2.5 (ug/m3)")
    ax.set_title("Contribucion media de cada fuente al PM2.5 por sitio de muestreo")
    ax.legend()
    fig.tight_layout()
    ruta = os.path.join(FIG_DIR, "contribucion_PM25_sitio.png")
    fig.savefig(ruta, dpi=150)
    plt.close(fig)
    return ruta, medias


def fig_pie_por_sitio(medias, factores):
    """Un pie chart por sitio con el aporte porcentual de cada fuente."""
    sitios = medias.index.tolist()
    fig, axes = plt.subplots(1, len(sitios), figsize=(7 * len(sitios), 7))
    if len(sitios) == 1:
        axes = [axes]
    cmap = plt.get_cmap("tab10")
    colores = [cmap(i) for i in range(len(factores))]
    etiquetas = [NOMBRES_FUENTES.get(f, f) for f in factores]
    for ax, sitio in zip(axes, sitios):
        vals = medias.loc[sitio].values
        total = vals.sum()
        ax.pie(vals, labels=None, autopct="%1.1f%%", colors=colores,
               startangle=90, pctdistance=0.8, textprops={"fontsize": 8})
        ax.set_title(f"Sitio {sitio}\nPM2.5 modelado medio = {total:.1f} ug/m3")
    fig.legend(etiquetas, loc="lower center", ncol=3, fontsize=8)
    fig.suptitle("Aporte porcentual de cada fuente al PM2.5 por sitio", y=0.98)
    fig.tight_layout(rect=[0, 0.08, 1, 0.96])
    ruta = os.path.join(FIG_DIR, "aporte_porcentual_sitio.png")
    fig.savefig(ruta, dpi=150)
    plt.close(fig)
    return ruta


def fig_series_temporales(abs_df, factores):
    """Serie de tiempo de la contribucion de cada fuente, un panel por sitio."""
    rutas = []
    for sitio, sub in abs_df.groupby("Sitio"):
        sub = sub.sort_values("Fecha")
        fig, ax = plt.subplots(figsize=(14, 6))
        cmap = plt.get_cmap("tab10")
        for i, f in enumerate(factores):
            ax.plot(sub["Fecha"], sub[f], marker="o", ms=3, lw=1,
                    label=NOMBRES_FUENTES.get(f, f), color=cmap(i))
        ax.set_ylabel("Contribucion al PM2.5 (ug/m3)")
        ax.set_xlabel("Fecha")
        ax.set_title(f"Serie temporal de contribuciones por fuente - Sitio {sitio}")
        ax.legend(bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=8)
        fig.tight_layout()
        ruta = os.path.join(FIG_DIR, f"series_temporales_sitio_{sitio}.png")
        fig.savefig(ruta, dpi=150)
        plt.close(fig)
        rutas.append(ruta)
    return rutas


# ===========================================================================
# 4. INCERTIDUMBRE Y DIAGNOSTICOS (bootstrap, DISP, residuales, Q)
# ===========================================================================
# Matriz de mapeo bootstrap -> factor base (de Output-diagnostics / Output-profile-boot).
# Fila i = cuantas de las 20 corridas bootstrap mapearon al factor base j.
# La diagonal alta indica una solucion estable.
MAPEO_BOOT = np.array([
    [20, 0,  0,  0,  0,  0,  0],
    [1, 13,  0,  2,  1,  2,  1],
    [1,  0, 18,  0,  1,  0,  0],
    [1,  0,  0, 19,  0,  0,  0],
    [0,  3,  1,  2, 11,  0,  3],
    [0,  0,  0,  0,  1, 19,  0],
    [0,  0,  0,  0,  0,  1, 19],
])


def leer_incertidumbre(ruta):
    """Lee la tabla con base run, percentiles bootstrap y rango DISP del PM2.5 por factor."""
    return pd.read_csv(ruta).set_index("Factor")


def fig_incertidumbre_pm25(unc, factores):
    """
    PM2.5 aportado por cada factor en el perfil, con:
      - barra de error = IC 90% bootstrap (5th-95th)
      - rango DISP (min-max desplazamiento) como marcadores.
    Muestra la robustez de la masa atribuida a cada fuente.
    """
    fig, ax = plt.subplots(figsize=(12, 6))
    x = np.arange(len(factores))
    base = unc.loc[factores, "Base"].values
    lo = base - unc.loc[factores, "BS_5th"].values
    hi = unc.loc[factores, "BS_95th"].values - base
    ax.bar(x, base, color="#6ea8c7", label="Base Run #15 (PM2.5 en perfil)")
    ax.errorbar(x, base, yerr=[lo, hi], fmt="none", ecolor="black",
                capsize=5, lw=1.5, label="IC 90% bootstrap (5th-95th)")
    ax.plot(x, unc.loc[factores, "DISP_min"].values, "v", color="darkred",
            ms=8, label="DISP min")
    ax.plot(x, unc.loc[factores, "DISP_max"].values, "^", color="darkgreen",
            ms=8, label="DISP max")
    ax.set_xticks(x)
    ax.set_xticklabels([NOMBRES_FUENTES.get(f, f) for f in factores],
                       rotation=30, ha="right", fontsize=8)
    ax.set_ylabel("PM2.5 en el perfil del factor (ug/m3)")
    ax.set_title("Incertidumbre de la masa de PM2.5 por fuente (bootstrap + DISP)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    ruta = os.path.join(FIG_DIR, "incertidumbre_PM25.png")
    fig.savefig(ruta, dpi=150)
    plt.close(fig)
    return ruta


def fig_mapeo_bootstrap(factores):
    """Heatmap del mapeo bootstrap->factor base (estabilidad de la solucion)."""
    fig, ax = plt.subplots(figsize=(8, 7))
    im = ax.imshow(MAPEO_BOOT, cmap="YlGnBu", vmin=0, vmax=20)
    ax.set_xticks(np.arange(len(factores)))
    ax.set_yticks(np.arange(len(factores)))
    ax.set_xticklabels([f"F{i+1}" for i in range(len(factores))])
    ax.set_yticklabels([f"Boot F{i+1}" for i in range(len(factores))])
    ax.set_xlabel("Factor base")
    ax.set_ylabel("Factor bootstrap")
    for i in range(len(factores)):
        for j in range(len(factores)):
            v = MAPEO_BOOT[i, j]
            ax.text(j, i, str(v), ha="center", va="center",
                    color="white" if v > 10 else "black", fontsize=10)
    ax.set_title("Mapeo bootstrap -> factor base (de 20 corridas)\nDiagonal alta = solucion estable")
    fig.colorbar(im, ax=ax, label="N de corridas bootstrap mapeadas")
    fig.tight_layout()
    ruta = os.path.join(FIG_DIR, "mapeo_bootstrap.png")
    fig.savefig(ruta, dpi=150)
    plt.close(fig)
    return ruta


def fig_q_por_especie(ruta_residuales):
    """
    Lee la ultima fila (Q(true)/Qexp por especie) de los residuales escalados
    y grafica el ajuste del modelo por especie. Valores altos = especie peor modelada.
    """
    with open(ruta_residuales, encoding="utf-8", errors="ignore") as fh:
        lineas = fh.readlines()
    # Encabezado del bloque de residuales escalados (tiene las especies)
    hdr = next(l for l in lineas if l.startswith("Base_Run,Sample_IDs,PM2.5"))
    especies = [c.strip() for c in hdr.strip().split(",")[2:] if c.strip() and c.strip() != "Q(true)/Qexp"]
    qline = next(l for l in lineas if "Q(true)/Qexp:" in l)
    vals = [float(v) for v in qline.strip().split(",")[2:] if v.strip()]
    n = min(len(especies), len(vals))
    especies, vals = especies[:n], vals[:n]

    fig, ax = plt.subplots(figsize=(14, 6))
    x = np.arange(n)
    colores = ["#c0392b" if v > 5 else "#2980b9" for v in vals]
    ax.bar(x, vals, color=colores)
    ax.axhline(1.0, color="gray", ls="--", lw=1, label="Q/Qexp = 1 (ajuste ideal)")
    ax.set_xticks(x)
    ax.set_xticklabels(etiquetas(especies), rotation=90, fontsize=7)
    ax.set_ylabel("Q(true)/Qexp por especie")
    ax.set_title("Ajuste del modelo por especie (rojo = Q/Qexp > 5, peor modelada)")
    ax.legend()
    fig.tight_layout()
    ruta = os.path.join(FIG_DIR, "ajuste_Q_por_especie.png")
    fig.savefig(ruta, dpi=150)
    plt.close(fig)
    return ruta


# ===========================================================================
# MAIN
# ===========================================================================
def main():
    perfiles = leer_perfiles(os.path.join(CRUDO, "Output-profiles.csv"))
    contrib, factores = leer_contribuciones(os.path.join(CRUDO, "Output-contributions.csv"))

    print(f"Especies leidas: {len(perfiles)}  |  Factores: {len(factores)}")
    print(f"Muestras: {len(contrib)}  |  Sitios: {sorted(contrib['Sitio'].dropna().unique())}")

    abs_df = contribucion_absoluta(contrib, factores, perfiles)

    # --- Figuras ---
    r1 = fig_perfil_porcentual(perfiles, factores)
    r2 = fig_perfil_concentracion(perfiles, factores)
    r_ind = fig_perfil_individual(perfiles, factores)
    r3, medias = fig_contribucion_por_sitio(abs_df, factores)
    r4 = fig_pie_por_sitio(medias, factores)
    r5 = fig_series_temporales(abs_df, factores)

    # --- Incertidumbre y diagnosticos ---
    extra = []
    ruta_unc = os.path.join(OUT_DIR, "incertidumbre_PM25.csv")
    if os.path.exists(ruta_unc):
        unc = leer_incertidumbre(ruta_unc)
        extra.append(fig_incertidumbre_pm25(unc, factores))
    extra.append(fig_mapeo_bootstrap(factores))
    ruta_res = os.path.join(CRUDO, "Output-residuals.csv")
    if os.path.exists(ruta_res):
        extra.append(fig_q_por_especie(ruta_res))

    # --- Tabla resumen: contribucion media (ug/m3) y % por sitio ---
    resumen = medias.T.copy()
    resumen.index = [NOMBRES_FUENTES.get(f, f) for f in factores]
    resumen.columns = [f"Sitio {c} (ug/m3)" for c in medias.index]
    for s in medias.index:
        col = f"Sitio {s} (ug/m3)"
        resumen[f"Sitio {s} (%)"] = resumen[col] / resumen[col].sum() * 100
    resumen.loc["TOTAL PM2.5 modelado"] = resumen.sum(numeric_only=True)
    ruta_resumen = os.path.join(OUT_DIR, "resumen_contribuciones.csv")
    resumen.round(3).to_csv(ruta_resumen, encoding="utf-8")

    print("\n===== RESUMEN DE CONTRIBUCIONES DE FUENTES AL PM2.5 =====\n")
    with pd.option_context("display.width", 160, "display.max_columns", None):
        print(resumen.round(2))

    print("\nFiguras generadas:")
    for r in [r1, r2, *r_ind, r3, r4, *r5, *extra]:
        print("  -", os.path.relpath(r, BASE))
    print("  -", os.path.relpath(ruta_resumen, BASE))


if __name__ == "__main__":
    main()
