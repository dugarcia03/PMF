# Determinación de la contribución de fuentes al PM2.5 mediante EPA PMF

## Informe técnico — Metodología

---

## 1. Objetivo

Determinar la contribución de las fuentes de material particulado fino (PM2.5) en
dos sitios de muestreo (A y B), a partir de concentraciones de PM2.5 y especies
químicas. El trabajo comprende dos etapas:

1. **Estimación y validación de la incertidumbre** de las mediciones, a partir de
   los límites de detección (MDL) y las fracciones de error de cada especie.
2. **Aplicación del modelo de Factorización de Matriz Positiva (PMF)** de la EPA
   para identificar los factores (fuentes) y cuantificar su aporte al PM2.5 en
   cada sitio.

---

## 2. Datos de entrada

| Concepto | Valor |
|---|---|
| Muestras | 133 (66 sitio A + 67 sitio B) |
| Especies químicas | 31 (+ PM2.5) |
| Periodo | nov–dic 2016 y may–jun 2017 |
| Identificador de muestra | `YYYY-MM-DD_A` o `YYYY-MM-DD_B` (fecha + sitio) |

Las especies incluyen la masa de PM2.5, carbono orgánico (OC) y elemental (EC),
iones solubles (K⁺, Na⁺, Ca²⁺, NH₄⁺, NO₃⁻, SO₄²⁻, Cl⁻), elementos traza
(Ti, V, Mn, Ni, Zn, Pb, Cu, Fe, Al) y marcadores orgánicos (n-alcanos C26/C29/C31,
hopanos, HAP —criseno, benzo(b)fluoranteno, benzo(a)pireno, piceno, coroneno—,
levoglucosano y ácido esteárico).

El modelo requiere **dos matrices** de igual dimensión:

- **Matriz de concentraciones** `X` (`PMF_concentracion_PM25.csv`).
- **Matriz de incertidumbres** `U` (`PMF_incertidumbre_PM25.csv`).

---

## 3. Estimación de la incertidumbre

### 3.1 Fórmula de cálculo

La incertidumbre de cada dato se calculó con el esquema estándar de la EPA
(Polissar et al., 1998), en función del límite de detección (MDL) y la fracción
de error analítico de cada especie:

$$
Unc =
\begin{cases}
\dfrac{5}{6}\,MDL & \text{si } concentración \le MDL \\[2mm]
\sqrt{\left(ef \cdot concentración\right)^2 + \left(0.5 \cdot MDL\right)^2} & \text{si } concentración > MDL
\end{cases}
$$

donde `ef` es la fracción de error (error relativo del método analítico).

### 3.2 Reconstrucción de parámetros y validación

Para verificar que la matriz de incertidumbre se construyó correctamente, se
reconstruyeron por especie el **MDL** y la **fracción de error** a partir de los
pares (concentración, incertidumbre):

- El **MDL** se despeja de las muestras por debajo del límite de detección, donde
  la incertidumbre toma el valor plano `Unc = (5/6)·MDL`; por lo tanto
  `MDL = (6/5)·min(Unc)`.
- La **fracción de error** se ajusta con las muestras por encima del MDL,
  despejando `ef` de la ecuación cuadrática y tomando la mediana sobre esas
  muestras.

Con esos parámetros se **recalculó** la matriz de incertidumbre y se comparó,
valor por valor, contra la matriz original de PMF (≈ 4 000 valores). El acuerdo
obtenido fue de **0.7 % de error relativo mediano**, lo que confirma que las
incertidumbres de entrada se calcularon de forma consistente con la fórmula EPA.

> Figura: `figuras/validacion_incertidumbre.png` (paridad 1:1 + histograma de error).

### 3.3 Clasificación de especies por relación señal/ruido (S/N)

Cada especie se clasificó según su relación señal/ruido (Paatero & Hopke, 2003),
que mide cuánta señal real aporta frente al ruido de la medición:

- **Strong** (S/N ≥ 2): se usa con su incertidumbre original.
- **Weak** (0.5 ≤ S/N < 2): la incertidumbre se triplica para reducir su peso.
- **Bad** (S/N < 2 con señal muy baja / sin información útil): se excluye del modelo.

Resultado (consistente con las estadísticas de entrada de EPA PMF):

| Clasificación | Especies |
|---|---|
| **Bad** (excluida) | Cu (S/N ≈ 0.14, `ef` ≈ 0.87) |
| **Weak** | V (0.64), Ni (0.66), Al (1.55) y varios HAP/hopanos de baja señal |
| **Strong** | PM2.5, OC, EC, iones principales, Mn, Zn, Pb, Fe, n-alcanos, levoglucosano, ácido esteárico |

> Figura: `figuras/senal_ruido_SN.png`. Tabla completa: `outputs/parametros_incertidumbre.csv`.

---

## 4. Aplicación del modelo PMF

### 4.1 Fundamento

PMF descompone la matriz de concentraciones `X` (muestras × especies) en el
producto de dos matrices no negativas:

$$
X = G \cdot F + E
$$

- `G` — **contribuciones** de cada factor en cada muestra (serie temporal del aporte).
- `F` — **perfiles** de cada factor (composición química de la fuente).
- `E` — **residuales** (lo que el modelo no explica).

El modelo minimiza la función objetivo `Q`, que pondera cada residual por su
incertidumbre:

$$
Q = \sum_{i}\sum_{j} \left( \frac{e_{ij}}{u_{ij}} \right)^2
$$

De ahí la importancia de una matriz de incertidumbre bien estimada: define cuánto
pesa cada dato en la solución.

### 4.2 Configuración de la corrida

| Parámetro | Valor |
|---|---|
| Número de factores | 7 |
| Corridas base | 20 |
| Semilla aleatoria | 7 |
| Incertidumbre extra de modelado | 0 % |
| Solución seleccionada | Base Run #15 (Q robusto mínimo, convergente) |

### 4.3 Cálculo de la contribución absoluta al PM2.5

Las contribuciones que entrega PMF están normalizadas (promedio = 1). Para
expresar el aporte de cada fuente en masa (µg/m³) se multiplicó la contribución
normalizada de cada muestra por la concentración de PM2.5 en el perfil del
factor correspondiente:

$$
PM2.5_{\text{fuente, día}} = G_{\text{norm}} \times F_{\text{PM2.5, factor}}
$$

Los valores negativos (ruido del modelo) se fijaron en cero. Promediando por sitio
se obtuvo la contribución media (µg/m³) y el aporte porcentual de cada fuente.

### 4.4 Identificación de fuentes

Cada factor se interpretó según las especies marcadoras que domina en su perfil
(porcentaje de cada especie explicado por el factor), asignando un tipo de fuente
cuando los trazadores son característicos (p. ej. Ca²⁺/Fe → polvo; SO₄²⁻ → sulfato
secundario; NO₃⁻/NH₄⁺ → nitrato secundario; levoglucosano/HAP → quema de biomasa).

---

## 5. Validación de la solución

La robustez de la solución de 7 factores se evaluó con tres métodos de análisis
de error incluidos en EPA PMF:

- **Bootstrap (BS):** 20 remuestreos con mapeo de los factores bootstrap a los
  factores base. Una diagonal alta en el mapeo indica estabilidad.
- **Displacement (DISP):** desplazamiento de los valores del perfil para detectar
  mínimos locales y rotaciones. La ausencia de intercambios de factores confirma
  que la solución no está atrapada en un mínimo local.
- **Q(true)/Qexp por especie:** mide la calidad de ajuste del modelo a cada especie.

> Figuras: `figuras/mapeo_bootstrap.png`, `figuras/incertidumbre_PM25.png`,
> `figuras/ajuste_Q_por_especie.png`.

---

## 6. Herramientas

| Herramienta | Uso |
|---|---|
| EPA PMF 5.0 | Ejecución del modelo (perfiles, contribuciones, diagnósticos) |
| Python 3.11 (pandas, numpy, matplotlib) | Lectura de salidas, cálculos y figuras |
| `validar_incertidumbre.py` | Reconstrucción/validación de la incertidumbre y S/N |
| `analizar_pmf.py` | Contribuciones por sitio, perfiles y figuras de diagnóstico |

---

## 7. Referencias

- Paatero, P. & Tapper, U. (1994). *Positive matrix factorization.* Environmetrics, 5(2).
- Polissar, A. V. et al. (1998). *Atmospheric aerosol over Alaska: elemental composition and sources.* JGR Atmospheres, 103(D15).
- Paatero, P. & Hopke, P. K. (2003). *Discarding or downweighting high-noise variables.* Analytica Chimica Acta, 490.
- Norris, G. et al. (2014). *EPA Positive Matrix Factorization (PMF) 5.0 Fundamentals and User Guide.* U.S. EPA.
