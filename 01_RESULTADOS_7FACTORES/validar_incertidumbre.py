#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Validacion de la matriz de INCERTIDUMBRE de entrada a EPA PMF 5.0
=================================================================
Trabaja sobre los DATOS CRUDOS (antes de correr PMF):

  data/PMF_concentracion_PM25.csv   -> concentraciones (ug/m3) por muestra y especie
  data/PMF_incertidumbre_PM25.csv   -> incertidumbres (ug/m3) usadas en PMF

Que hace:
  1. Reconstruye, por especie, el MDL (limite de deteccion) y la fraccion de error
     a partir de los pares (concentracion, incertidumbre) usando la formula EPA/Polissar:
        - si conc <= MDL:  Unc = (5/6) * MDL
        - si conc >  MDL:  Unc = sqrt( (ef * conc)^2 + (0.5 * MDL)^2 )
     (el valor plano = (5/6)*MDL aparece en las muestras bajo MDL; de ahi se despeja MDL,
      y con las muestras altas se ajusta la fraccion de error ef por minimos cuadrados).
  2. Recalcula la incertidumbre con esos parametros y la compara con el archivo PMF
     (grafica paridad + error relativo) -> valida que el calculo de Unc es correcto.
  3. Calcula la relacion senal/ruido (S/N) por especie y la clasifica
     Strong / Weak / Bad (umbral tipico: S/N>=2 Strong, 0.5-2 Weak, <0.5 o 0% datos Bad).
  4. Grafica conc vs Unc por especie (nube con la curva EPA ajustada).

Genera en figuras/:
  - validacion_incertidumbre.png   (paridad Unc recalculada vs PMF + error %)
  - senal_ruido_SN.png             (S/N por especie con clasificacion)
Y en outputs/:
  - parametros_incertidumbre.csv   (MDL, fraccion de error, S/N y categoria por especie)
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(BASE)
DATA_DIR = os.path.join(ROOT, "00_DATOS_ORIGINALES", "datos_entrada")
OUT_DIR = os.path.join(BASE, "tablas")
FIG_DIR = os.path.join(BASE, "figuras")
os.makedirs(FIG_DIR, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)

CONC_FILE = os.path.join(DATA_DIR, "PMF_concentracion_PM25.csv")
UNC_FILE = os.path.join(DATA_DIR, "PMF_incertidumbre_PM25.csv")


def cargar():
    conc = pd.read_csv(CONC_FILE).set_index("Sample")
    unc = pd.read_csv(UNC_FILE).set_index("Sample")
    # alinear columnas comunes
    cols = [c for c in conc.columns if c in unc.columns]
    return conc[cols].astype(float), unc[cols].astype(float)


def reconstruir_parametros(conc, unc):
    """
    Devuelve DataFrame por especie con MDL estimado y fraccion de error ef.
    - MDL: las muestras 'bajo MDL' tienen Unc = (5/6)*MDL (valor plano, el minimo
      repetido de la columna de Unc). MDL = 6/5 * min(Unc).
    - ef: para muestras altas, Unc^2 = (ef*conc)^2 + (0.5*MDL)^2
          => ef = sqrt( (Unc^2 - (0.5*MDL)^2) ) / conc, promediado sobre esas muestras.
    """
    filas = []
    for sp in conc.columns:
        c = conc[sp].values
        u = unc[sp].values
        mdl = (6.0 / 5.0) * np.nanmin(u[u > 0]) if np.any(u > 0) else np.nan
        # muestras claramente por encima del MDL (conc > MDL y Unc > (5/6)MDL*1.01)
        mask = (c > mdl) & (u > (5.0 / 6.0) * mdl * 1.01)
        if mask.sum() >= 3:
            dentro = u[mask] ** 2 - (0.5 * mdl) ** 2
            dentro = np.clip(dentro, 0, None)
            ef_vals = np.sqrt(dentro) / c[mask]
            ef = float(np.nanmedian(ef_vals))
        else:
            ef = np.nan
        filas.append({"Especie": sp, "MDL": mdl, "frac_error": ef})
    return pd.DataFrame(filas).set_index("Especie")


def recalcular_unc(conc, params):
    """Aplica la formula EPA con los parametros reconstruidos."""
    rec = pd.DataFrame(index=conc.index, columns=conc.columns, dtype=float)
    for sp in conc.columns:
        mdl = params.loc[sp, "MDL"]
        ef = params.loc[sp, "frac_error"]
        c = conc[sp].values
        u = np.where(
            c <= mdl,
            (5.0 / 6.0) * mdl,
            np.sqrt((ef * c) ** 2 + (0.5 * mdl) ** 2) if not np.isnan(ef) else (5.0 / 6.0) * mdl,
        )
        rec[sp] = u
    return rec


def senal_ruido(conc, unc):
    """S/N por especie (Paatero & Hopke): media de max(0,(conc-unc))/unc."""
    sn = {}
    for sp in conc.columns:
        c = conc[sp].values
        u = unc[sp].values
        d = np.where(c > u, (c - u) / u, 0.0)
        sn[sp] = float(np.mean(d))
    return pd.Series(sn, name="S/N")


def clasificar(sn):
    def cat(v):
        if v >= 2.0:
            return "Strong"
        if v >= 0.5:
            return "Weak"
        return "Bad"
    return sn.apply(cat)


def fig_validacion(unc_pmf, unc_rec):
    """Paridad entre Unc recalculada y Unc del archivo PMF + histograma de error %."""
    x = unc_pmf.values.flatten()
    y = unc_rec.values.flatten()
    m = np.isfinite(x) & np.isfinite(y) & (x > 0)
    x, y = x[m], y[m]
    err = (y - x) / x * 100

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))
    ax1.loglog(x, y, ".", ms=2, alpha=0.3, color="#2980b9")
    lims = [min(x.min(), y.min()), max(x.max(), y.max())]
    ax1.plot(lims, lims, "r--", lw=1, label="1:1")
    ax1.set_xlabel("Unc EPA PMF (ug/m3)")
    ax1.set_ylabel("Unc recalculada (ug/m3)")
    ax1.set_title("Paridad: incertidumbre recalculada vs. archivo PMF")
    ax1.legend()

    ax2.hist(np.clip(err, -50, 50), bins=60, color="#27ae60")
    ax2.axvline(0, color="k", lw=1)
    ax2.set_xlabel("Error relativo (%)")
    ax2.set_ylabel("N de valores")
    ax2.set_title(f"Error de la formula EPA\nmediana |err| = {np.nanmedian(np.abs(err)):.1f}%")
    fig.tight_layout()
    ruta = os.path.join(FIG_DIR, "validacion_incertidumbre.png")
    fig.savefig(ruta, dpi=150)
    plt.close(fig)
    return ruta, float(np.nanmedian(np.abs(err)))


def fig_sn(sn, cat):
    colores = {"Strong": "#2ecc71", "Weak": "#f39c12", "Bad": "#e74c3c"}
    orden = sn.sort_values(ascending=False)
    fig, ax = plt.subplots(figsize=(14, 6))
    x = np.arange(len(orden))
    ax.bar(x, orden.values, color=[colores[cat[s]] for s in orden.index])
    ax.axhline(2.0, color="gray", ls="--", lw=1, label="Umbral Strong (S/N=2)")
    ax.axhline(0.5, color="gray", ls=":", lw=1, label="Umbral Weak (S/N=0.5)")
    ax.set_yscale("symlog")
    ax.set_xticks(x)
    _abrev = {
        "17a(H)-22-29-30-trisnorhopane": "Trisnorhopano",
        "17b(H)-21a(H)-30-norhopane": "Norhopano",
        "Chrysene": "CHR", "Benzo(b)fluoranthene": "BbF",
        "Benzo(a)pyrene": "BaP", "Picene": "PIC", "Coronene": "COR",
    }
    ax.set_xticklabels([_abrev.get(s, s) for s in orden.index], rotation=90, fontsize=7)
    ax.set_ylabel("Relacion senal/ruido (S/N)")
    ax.set_title("S/N por especie y clasificacion (verde=Strong, naranja=Weak, rojo=Bad)")
    ax.legend()
    fig.tight_layout()
    ruta = os.path.join(FIG_DIR, "senal_ruido_SN.png")
    fig.savefig(ruta, dpi=150)
    plt.close(fig)
    return ruta


def main():
    if not (os.path.exists(CONC_FILE) and os.path.exists(UNC_FILE)):
        print("Faltan los datos crudos. Coloca en data/:")
        print("  - PMF_concentracion_PM25.csv")
        print("  - PMF_incertidumbre_PM25.csv")
        return

    conc, unc = cargar()
    print(f"Muestras: {len(conc)}  |  Especies: {len(conc.columns)}")

    params = reconstruir_parametros(conc, unc)
    unc_rec = recalcular_unc(conc, params)
    sn = senal_ruido(conc, unc)
    cat = clasificar(sn)

    tabla = params.copy()
    tabla["S/N"] = sn
    tabla["Categoria"] = cat
    ruta_tabla = os.path.join(OUT_DIR, "parametros_incertidumbre.csv")
    tabla.round(6).to_csv(ruta_tabla, encoding="utf-8")

    r1, err_med = fig_validacion(unc, unc_rec)
    r2 = fig_sn(sn, cat)

    print("\n===== PARAMETROS DE INCERTIDUMBRE POR ESPECIE =====\n")
    with pd.option_context("display.width", 140, "display.max_rows", None):
        print(tabla.round(5))
    print(f"\nValidacion formula EPA: mediana |error relativo| = {err_med:.1f}%")
    print("\nArchivos generados:")
    for r in [ruta_tabla, r1, r2]:
        print("  -", os.path.relpath(r, BASE))


if __name__ == "__main__":
    main()
