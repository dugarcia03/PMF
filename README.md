# Distribución de fuentes de PM2.5 mediante EPA PMF 5.0

Análisis de source apportionment de material particulado fino (PM2.5) en dos
sitios de muestreo (A y B), con el modelo receptor **EPA PMF 5.0**. El
repositorio separa de forma explícita **lo que es dato original** (lo que se
cargó al modelo y las salidas crudas de EPA PMF) de **lo que son resultados
generados** (figuras y tablas de análisis), y distingue las dos soluciones
evaluadas: **7 factores** (solución final) y **8 factores** (prueba descartada).

---

## 📁 Organización del repositorio

```
PMF/
│
├── 00_DATOS_ORIGINALES/            ← TODO lo que se subió (sin modificar)
│   ├── datos_entrada/              ← matrices de entrada al modelo
│   │   ├── PMF_concentracion_PM25.csv   (concentraciones, 133 muestras × 31 especies)
│   │   └── PMF_incertidumbre_PM25.csv   (incertidumbres asociadas)
│   ├── salida_PMF_7factores/       ← salidas crudas de EPA PMF (solución 7F)
│   │   ├── Output-profiles.csv          (perfiles de factores)
│   │   ├── Output-contributions.csv     (contribuciones por muestra)
│   │   └── Output-residuals.csv         (residuales y Q/Qexp por especie)
│   └── salida_PMF_8factores/       ← salidas crudas de EPA PMF (solución 8F)
│       ├── Output_profiles.csv · Output_contributions.csv · Output_residuals.csv
│       ├── Output_diagnostics.csv       (bootstrap, resumen de corridas)
│       ├── Output_DISPres1..4.txt · Output_DISPest.dat   (análisis DISP)
│       └── Output_profile_boot.csv · Output_run_comparison.csv · ...
│
├── 01_RESULTADOS_7FACTORES/        ← GENERADO · solución final (Base Run #15)
│   ├── figuras/                    ← 18 figuras (perfiles, contribuciones, diagnósticos)
│   ├── tablas/                     ← resúmenes y parámetros calculados
│   ├── analizar_pmf.py             ← script: perfiles, contribuciones, figuras
│   └── validar_incertidumbre.py    ← script: validación de incertidumbre y S/N
│
├── 02_RESULTADOS_8FACTORES/        ← GENERADO · prueba de 8 factores (Base Run #2)
│   ├── figuras/                    ← 18 figuras equivalentes para 8 factores
│   ├── tablas/
│   ├── analizar_pmf_8f.py
│   └── validar_incertidumbre_8f.py
│
├── informe/                        ← informe técnico por secciones (Markdown)
└── README.md
```

> **Regla de lectura:** `00_DATOS_ORIGINALES/` no se modifica (es la fuente).
> Todo lo de `01_` y `02_` se puede **regenerar** ejecutando los scripts.

---

## ¿Por qué dos soluciones (7 y 8 factores)?

El número de factores es una decisión del usuario. Se evaluaron ambas:

- **8 factores** (`02_`): mejor ajuste numérico (Q/Qexp ≈ 5.4) y separa el sulfato
  del nitrato, pero genera un factor difuso (nitrato + metales) sin fuente clara
  y menos estable en bootstrap.
- **7 factores** (`01_`): ajuste algo mayor (Q/Qexp ≈ 6.6) pero todos los factores
  son físicamente interpretables.

**Se adoptó la solución de 7 factores** por su mejor equilibrio entre ajuste e
interpretabilidad. La de 8 se conserva como evidencia de la exploración.

---

## Cómo reproducir los resultados

Desde la raíz del repositorio, con Python 3 y las librerías pandas, numpy y
matplotlib instaladas:

```bash
# Solución de 7 factores (final)
python 01_RESULTADOS_7FACTORES/analizar_pmf.py
python 01_RESULTADOS_7FACTORES/validar_incertidumbre.py

# Solución de 8 factores (prueba)
python 02_RESULTADOS_8FACTORES/analizar_pmf_8f.py
python 02_RESULTADOS_8FACTORES/validar_incertidumbre_8f.py
```

Cada script lee las salidas crudas de `00_DATOS_ORIGINALES/` y escribe las
figuras en `figuras/` y las tablas en `tablas/` de su propia carpeta.

---

## Resultados principales (solución de 7 factores)

| Fuente | Sitio A | Sitio B |
|---|---|---|
| F1 Polvo de suelo resuspendido | 6.6 % | 18.8 % |
| F2 Quema de residuos | 23.3 % | 31.4 % |
| F3 Sulfato secundario | 12.4 % | 15.4 % |
| F4 Nitrato de amonio secundario | 19.5 % | 14.9 % |
| F5 Combustión vehicular | 12.7 % | 3.8 % |
| F6 Industrial / metales | 8.3 % | 6.7 % |
| F7 Quema de biomasa + vehicular | 17.2 % | 9.0 % |

- **Cierre de masa:** 89 % (sitio A) y 94 % (sitio B).
- La quema de residuos (F2) fue la principal fuente en ambos sitios.
- Los aerosoles secundarios (sulfato + nitrato) aportaron ~30 % en ambos sitios.
- El sitio A está más influido por combustión; el sitio B, por polvo de suelo.
