# Determinación de la contribución de fuentes al PM2.5 mediante EPA PMF

## Metodología

El análisis se realizó sobre un conjunto de 133 muestras recolectadas en dos sitios de muestreo (66 en el sitio A y 67 en el sitio B) durante los periodos de noviembre–diciembre de 2016 y mayo–junio de 2017. Para cada muestra se midieron las concentraciones de PM2.5 y de 31 especies químicas, que comprenden carbono orgánico y elemental (OC, EC), iones solubles (K⁺, Na⁺, Ca²⁺, NH₄⁺, NO₃⁻, SO₄²⁻, Cl⁻), elementos traza (Ti, V, Mn, Ni, Zn, Pb, Cu, Fe, Al) y marcadores orgánicos como n-alcanos (C26, C29, C31), hopanos, hidrocarburos aromáticos policíclicos (criseno, benzo(b)fluoranteno, benzo(a)pireno, piceno y coroneno), levoglucosano y ácido esteárico. El modelo de Factorización de Matriz Positiva (PMF) de la EPA requiere como entrada dos matrices de igual dimensión: una matriz de concentraciones y una matriz de incertidumbres asociada, esta última encargada de ponderar cuánto confía el modelo en cada medición individual.

La incertidumbre de cada dato se estimó mediante el esquema estándar de la EPA propuesto por Polissar et al. (1998), que calcula el valor a partir del límite de detección (LD) y de la fracción de error (EF) de cada especie, según la Ecuación (1):

$$
\sigma_{ij} =
\begin{cases}
\dfrac{5}{6}\,LD_j & \text{si } X_{ij} < LD_j \\[2mm]
\sqrt{(0.5 \times LD_j)^2 + (EF_j\,X_{ij})^2} & \text{si } X_{ij} \ge LD_j
\end{cases}
\tag{1}
$$

donde $LD_j$ es el límite de detección del compuesto $j$ y $EF_j$ su fracción de error. De acuerdo con esta expresión, cuando la concentración medida $X_{ij}$ es menor que el límite de detección, la incertidumbre se fija en cinco sextos del límite de detección; cuando la concentración es mayor o igual a dicho límite, se calcula como la raíz cuadrada de la suma del cuadrado de la mitad del límite de detección más el cuadrado del producto entre la fracción de error y la concentración. Los límites de detección de todos los compuestos empleados en el modelo PMF se presentan en la Tabla S1.

Una vez preparadas ambas matrices, se aplicó el modelo EPA PMF 5.0, que descompone la matriz de concentraciones en el producto de dos matrices no negativas: una matriz de contribuciones, que representa el aporte de cada factor a lo largo del tiempo, y una matriz de perfiles, que describe la composición química de cada fuente. El modelo busca la solución que minimiza la función objetivo Q, en la cual cada residual se pondera por su incertidumbre, de modo que la calidad de la matriz de incertidumbre estimada previamente determina directamente el peso de cada dato en el resultado. La corrida se configuró con siete factores, veinte ejecuciones base y una semilla aleatoria de 7, sin incertidumbre adicional de modelado, y se seleccionó como solución definitiva la ejecución base número 15, por presentar el valor mínimo de Q robusto y haber convergido. Dado que las contribuciones que entrega el modelo están normalizadas a un promedio de uno, el aporte de cada fuente se expresó en masa (µg/m³) multiplicando la contribución normalizada de cada muestra por la concentración de PM2.5 contenida en el perfil del factor correspondiente, fijando en cero los valores negativos atribuibles al ruido del modelo y promediando posteriormente por sitio de muestreo. La identificación de cada factor con un tipo de fuente se realizó a partir de las especies marcadoras que dominan su perfil.

Finalmente, la robustez de la solución de siete factores se evaluó mediante los tres métodos de análisis de error que ejecuta el propio EPA PMF 5.0: el remuestreo bootstrap, que mediante veinte repeticiones verifica la estabilidad de los factores a través del mapeo entre los factores remuestreados y los factores base; el desplazamiento (DISP), que descarta la presencia de mínimos locales y rotaciones en la solución; y el indicador Q(true)/Qexp por especie, que cuantifica la calidad del ajuste del modelo a cada variable.

---

## Referencias

- Paatero, P. & Tapper, U. (1994). *Positive matrix factorization: a non-negative factor model with optimal utilization of error estimates of data values.* Environmetrics, 5(2), 111–126.
- Polissar, A. V., Hopke, P. K., Paatero, P., Malm, W. C. & Sisler, J. F. (1998). *Atmospheric aerosol over Alaska: 2. Elemental composition and sources.* Journal of Geophysical Research: Atmospheres, 103(D15), 19045–19057.
- Norris, G., Duvall, R., Brown, S. & Bai, S. (2014). *EPA Positive Matrix Factorization (PMF) 5.0 Fundamentals and User Guide.* U.S. Environmental Protection Agency.
