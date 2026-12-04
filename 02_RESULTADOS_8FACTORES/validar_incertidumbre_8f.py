#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Validacion de la INCERTIDUMBRE de entrada (solucion de 8 factores).

La incertidumbre de entrada NO depende del numero de factores: usa las mismas
matrices crudas que la corrida de 7. Este script reutiliza esos datos y deja las
figuras/tabla dentro de la carpeta '8 factores/' para que el analisis quede
autocontenido.

Lee (de la carpeta raiz del proyecto):
  ../data/PMF_concentracion_PM25.csv
  ../data/PMF_incertidumbre_PM25.csv

Genera en figuras/ y outputs/ de '8 factores/':
  validacion_incertidumbre.png, senal_ruido_SN.png, parametros_incertidumbre.csv
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(BASE)
DATA = os.path.join(ROOT, "00_DATOS_ORIGINALES", "datos_entrada")
FIG_DIR = os.path.join(BASE, "figuras")
OUT_DIR = os.path.join(BASE, "tablas")
os.makedirs(FIG_DIR, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)

CONC = os.path.join(DATA, "PMF_concentracion_PM25.csv")
UNC = os.path.join(DATA, "PMF_incertidumbre_PM25.csv")

ABREV = {
    "17a(H)-22-29-30-trisnorhopane": "Trisnorhopano",
    "17b(H)-21a(H)-30-norhopane": "Norhopano",
    "Chrysene": "CHR", "Benzo(b)fluoranthene": "BbF",
    "Benzo(a)pyrene": "BaP", "Picene": "PIC", "Coronene": "COR",
}


def cargar():
    c = pd.read_csv(CONC).set_index("Sample")
    u = pd.read_csv(UNC).set_index("Sample")
    cols = [x for x in c.columns if x in u.columns]
    return c[cols].astype(float), u[cols].astype(float)


def reconstruir(conc, unc):
    filas = []
    for sp in conc.columns:
        c = conc[sp].values; u = unc[sp].values
        mdl = (6.0 / 5.0) * np.nanmin(u[u > 0]) if np.any(u > 0) else np.nan
        mask = (c > mdl) & (u > (5.0 / 6.0) * mdl * 1.01)
        if mask.sum() >= 3:
            dentro = np.clip(u[mask] ** 2 - (0.5 * mdl) ** 2, 0, None)
            ef = float(np.nanmedian(np.sqrt(dentro) / c[mask]))
        else:
            ef = np.nan
        filas.append({"Especie": sp, "MDL": mdl, "frac_error": ef})
    return pd.DataFrame(filas).set_index("Especie")


def recalcular(conc, p):
    rec = pd.DataFrame(index=conc.index, columns=conc.columns, dtype=float)
    for sp in conc.columns:
        mdl = p.loc[sp, "MDL"]; ef = p.loc[sp, "frac_error"]; c = conc[sp].values
        rec[sp] = np.where(c <= mdl, (5.0/6.0)*mdl,
                           np.sqrt((ef*c)**2 + (0.5*mdl)**2) if not np.isnan(ef) else (5.0/6.0)*mdl)
    return rec


def sn(conc, unc):
    d = {}
    for sp in conc.columns:
        c = conc[sp].values; u = unc[sp].values
        d[sp] = float(np.mean(np.where(c > u, (c-u)/u, 0.0)))
    return pd.Series(d, name="S/N")


def cat(v):
    return "Strong" if v >= 2 else ("Weak" if v >= 0.5 else "Bad")


def fig_val(unc_pmf, unc_rec):
    x = unc_pmf.values.flatten(); y = unc_rec.values.flatten()
    m = np.isfinite(x) & np.isfinite(y) & (x > 0); x, y = x[m], y[m]
    err = (y - x) / x * 100
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(14, 6))
    a1.loglog(x, y, ".", ms=2, alpha=0.3, color="#2980b9")
    lim = [min(x.min(), y.min()), max(x.max(), y.max())]
    a1.plot(lim, lim, "r--", lw=1, label="1:1")
    a1.set_xlabel("Unc EPA PMF (ug/m3)"); a1.set_ylabel("Unc recalculada (ug/m3)")
    a1.set_title("Paridad: incertidumbre recalculada vs. archivo PMF"); a1.legend()
    a2.hist(np.clip(err, -50, 50), bins=60, color="#27ae60"); a2.axvline(0, color="k", lw=1)
    a2.set_xlabel("Error relativo (%)"); a2.set_ylabel("N de valores")
    a2.set_title(f"Error de la formula EPA\nmediana |err| = {np.nanmedian(np.abs(err)):.1f}%")
    fig.tight_layout()
    r = os.path.join(FIG_DIR, "validacion_incertidumbre.png"); fig.savefig(r, dpi=150); plt.close(fig)
    return r, float(np.nanmedian(np.abs(err)))


def fig_sn(s, c):
    col = {"Strong": "#2ecc71", "Weak": "#f39c12", "Bad": "#e74c3c"}
    o = s.sort_values(ascending=False)
    fig, ax = plt.subplots(figsize=(14, 6)); x = np.arange(len(o))
    ax.bar(x, o.values, color=[col[c[i]] for i in o.index])
    ax.axhline(2, color="gray", ls="--", lw=1, label="Umbral Strong (S/N=2)")
    ax.axhline(0.5, color="gray", ls=":", lw=1, label="Umbral Weak (S/N=0.5)")
    ax.set_yscale("symlog")
    ax.set_xticks(x); ax.set_xticklabels([ABREV.get(i, i) for i in o.index], rotation=90, fontsize=7)
    ax.set_ylabel("Relacion senal/ruido (S/N)")
    ax.set_title("S/N por especie y clasificacion (verde=Strong, naranja=Weak, rojo=Bad)")
    ax.legend(); fig.tight_layout()
    r = os.path.join(FIG_DIR, "senal_ruido_SN.png"); fig.savefig(r, dpi=150); plt.close(fig)
    return r


def main():
    if not (os.path.exists(CONC) and os.path.exists(UNC)):
        print("Faltan los datos crudos en ../data/."); return
    conc, unc = cargar()
    p = reconstruir(conc, unc); rec = recalcular(conc, p)
    s = sn(conc, unc); c = s.apply(cat)
    t = p.copy(); t["S/N"] = s; t["Categoria"] = c
    rt = os.path.join(OUT_DIR, "parametros_incertidumbre.csv"); t.round(6).to_csv(rt)
    r1, err = fig_val(unc, rec); r2 = fig_sn(s, c)
    print(f"Muestras: {len(conc)}  Especies: {len(conc.columns)}")
    print(f"Validacion formula EPA: mediana |error| = {err:.1f}%")
    for r in [rt, r1, r2]:
        print("  -", os.path.relpath(r, BASE))


if __name__ == "__main__":
    main()
