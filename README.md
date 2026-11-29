# Análisis EPA PMF 5.0 — PM2.5 en 2 sitios de muestreo

Resultados de la aplicación del modelo **Positive Matrix Factorization (EPA PMF 5.0)**
para identificar y cuantificar las fuentes de PM2.5 en dos sitios (**A** y **B**).

- **Solución:** Base Run #15 (convergente), **7 factores**, 30 especies químicas.
- **Muestras:** 133 (66 en el sitio A, 67 en el sitio B).
- **Periodo:** nov–dic 2016 y may–jun 2017.

## Cómo reproducir

```bash
# 1. Crear entorno e instalar dependencias (una sola vez)
python3 -m venv .venv
.venv/bin/pip install pandas matplotlib numpy

# 2. Ejecutar el análisis
.venv/bin/python analizar_pmf.py
```

El script lee los archivos de salida de PMF en `outputs/` y genera las figuras
en `figuras/` más la tabla `outputs/resumen_contribuciones.csv`.

## Archivos

| Archivo | Contenido |
|---|---|
| `outputs/Output-profiles.csv` | *Factor Profiles*: concentración (µg/m³) de cada especie en cada factor |
| `outputs/Output-contributions.csv` | *Factor Contributions*: aporte normalizado (media = 1) por muestra/día |
| `outputs/resumen_contribuciones.csv` | Contribución media al PM2.5 por fuente y sitio (µg/m³ y %) |
| `analizar_pmf.py` | Script de lectura, cálculo y graficación |

## Metodología de la estimación de incertidumbre (contexto)

La incertidumbre de entrada a PMF se calcula con las fórmulas estándar EPA
(Polissar et al.), a partir del límite de detección (MDL) y la fracción de error:

- Si `concentración ≤ MDL`:  `Unc = (5/6) × MDL`
- Si `concentración > MDL`:   `Unc = sqrt( (fracción_error × concentración)² + (0.5 × MDL)² )`

Las especies se clasifican por su relación señal/ruido (S/N):
**Strong** (S/N alto), **Weak** (S/N bajo, incertidumbre triplicada) y
**Bad** (excluida). En esta corrida: V, Ni y PM2.5 fueron *Weak*, y Cu *Bad*.

## Cálculo de la contribución absoluta al PM2.5

Las contribuciones de PMF están normalizadas (media = 1). La masa de PM2.5
aportada por cada fuente en cada día se obtiene multiplicando la contribución
normalizada por la concentración de PM2.5 en el perfil de ese factor:

```
PM2.5_fuente_dia = contribución_normalizada × PM2.5_en_perfil_del_factor
```

Los valores negativos (ruido del modelo) se fijan en 0.

## Identificación de las 7 fuentes (según especies marcadoras)

| Factor | Fuente asignada | Marcadores dominantes (% de la especie) |
|---|---|---|
| F1 | Polvo/suelo resuspendido | Ca²⁺ (64%), Fe (28%), C31 |
| F2 | Combustión / aerosol clorado | Cl⁻ (62%), K⁺ (38%), EC, OC, Pb |
| F3 | Sulfato secundario | SO₄²⁻ (48%) |
| F4 | Nitrato-amonio secundario | NH₄⁺ (56%), NO₃⁻ (54%) |
| F5 | Vehicular / combustión fósil | Coroneno (86%), Piceno (82%), EC |
| F6 | Industrial / metales | Ti (71%), Fe (56%), V (52%), Mn, Zn, Pb |
| F7 | Quema de biomasa + vehicular | Benzo(a)pireno (89%), criseno (89%), levoglucosano (66%), hopanos |

> **Nota:** los nombres de fuente son interpretativos. Ajústalos en el diccionario
> `NOMBRES_FUENTES` dentro de `analizar_pmf.py` según tu criterio y la bibliografía.

## Resultados — contribución media al PM2.5 (µg/m³ y %)

| Fuente | Sitio A (µg/m³) | Sitio A (%) | Sitio B (µg/m³) | Sitio B (%) |
|---|---|---|---|---|
| F1 Polvo/suelo | 3.63 | 6.6 | 10.72 | 18.8 |
| F2 Combustión/clorado | 12.94 | 23.3 | 17.94 | 31.4 |
| F3 Sulfato secundario | 6.87 | 12.4 | 8.80 | 15.4 |
| F4 Nitrato-amonio | 10.83 | 19.5 | 8.52 | 14.9 |
| F5 Vehicular/fósil | 7.01 | 12.7 | 2.16 | 3.8 |
| F6 Industrial/metales | 4.59 | 8.3 | 3.85 | 6.7 |
| F7 Biomasa+vehicular | 9.54 | 17.2 | 5.16 | 9.0 |
| **TOTAL PM2.5 modelado** | **55.4** | **100** | **57.1** | **100** |

### Lectura rápida

- Ambos sitios tienen una carga media de PM2.5 modelada similar (**~55–57 µg/m³**).
- **Sitio B** está más dominado por **combustión/aerosol clorado (31%)** y **polvo (19%)**.
- **Sitio A** reparte más el aporte: destacan **combustión (23%)**, **nitrato (20%)**
  y **quema de biomasa/vehicular (17%)**.
- Las fuentes de **combustión orgánica** (F5 + F7) pesan mucho más en A (30%) que en B (13%).

## Figuras generadas (`figuras/`)

- `perfiles_especies.png` — fingerprint: % de cada especie explicado por cada factor.
- `perfil_concentracion.png` — concentración de especie por factor (escala log).
- `contribucion_PM25_sitio.png` — contribución media (µg/m³) por fuente y sitio.
- `aporte_porcentual_sitio.png` — reparto porcentual (pie) por sitio.
- `series_temporales_sitio_A.png` / `_B.png` — evolución diaria por fuente.
