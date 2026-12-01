## Resultados

### Identificación de las fuentes

La aplicación del modelo PMF con siete factores permitió identificar siete fuentes de PM2.5, caracterizadas a partir de las especies marcadoras que dominan cada perfil (Figura X, perfiles de especies). El primer factor está dominado por Ca²⁺ (64 % de la especie), con aportes relevantes de Fe (28 %), EC (28 %) y el n-alcano C31 (41 %), composición consistente con **polvo de suelo resuspendido**. El segundo factor concentra Cl⁻ (62 %), K⁺ (38 %), EC (34 %), OC y Pb (32 %), y es además el que mayor masa de PM2.5 presenta en su perfil (14.9 µg/m³); esta mezcla de carbono y especies cloradas se asocia a **combustión y aerosol clorado**. El tercer factor está definido casi exclusivamente por SO₄²⁻ (48 %), marcador inequívoco de **sulfato secundario** de origen fotoquímico. El cuarto factor agrupa NH₄⁺ (56 %) y NO₃⁻ (54 %), par característico del **nitrato de amonio secundario**. El quinto factor está dominado por hidrocarburos aromáticos policíclicos pesados —coroneno (86 %) y piceno (82 %)— junto con EC, trazadores de **combustión vehicular de origen fósil**. El sexto factor reúne los elementos traza metálicos Ti (71 %), Fe (56 %), V (52 %), Mn (51 %), Zn y Pb, perfil típico de **fuentes industriales y de metales**. Finalmente, el séptimo factor está dominado por HAP —benzo(a)pireno (89 %), criseno (89 %), benzo(b)fluoranteno (77 %)—, n-alcanos, levoglucosano y hopanos, combinación asociada a la **quema de biomasa y la emisión vehicular**.

### Contribución de las fuentes al PM2.5 por sitio

El PM2.5 medio modelado fue similar en ambos sitios, con 55.4 µg/m³ en el sitio A y 57.1 µg/m³ en el sitio B. Sin embargo, el reparto entre fuentes mostró diferencias marcadas entre uno y otro (Tabla 1; Figuras de contribución y de aporte porcentual por sitio).

**Tabla 1. Contribución media de cada fuente al PM2.5 por sitio de muestreo.**

| Fuente | Sitio A (µg/m³) | Sitio A (%) | Sitio B (µg/m³) | Sitio B (%) |
|---|---:|---:|---:|---:|
| F1 — Polvo/suelo resuspendido | 3.6 | 6.6 | 10.7 | 18.8 |
| F2 — Combustión / aerosol clorado | 12.9 | 23.3 | 17.9 | 31.4 |
| F3 — Sulfato secundario | 6.9 | 12.4 | 8.8 | 15.4 |
| F4 — Nitrato-amonio secundario | 10.8 | 19.5 | 8.5 | 14.9 |
| F5 — Vehicular / combustión fósil | 7.0 | 12.7 | 2.2 | 3.8 |
| F6 — Industrial / metales | 4.6 | 8.3 | 3.8 | 6.7 |
| F7 — Quema de biomasa + vehicular | 9.5 | 17.2 | 5.2 | 9.0 |
| **Total PM2.5 modelado** | **55.4** | **100** | **57.1** | **100** |

En ambos sitios la fuente de mayor peso fue la combustión/aerosol clorado (F2), que aportó el 23.3 % del PM2.5 en el sitio A y el 31.4 % en el sitio B. En el sitio A, el aporte se reparte de forma más equilibrada entre varias fuentes: además de la combustión (23.3 %), destacan el nitrato-amonio secundario (19.5 %), la quema de biomasa y emisión vehicular (17.2 %) y la combustión vehicular fósil (12.7 %). En el sitio B, en cambio, el PM2.5 está más concentrado en dos fuentes: la combustión/aerosol clorado (31.4 %) y el polvo de suelo resuspendido (18.8 %), este último con un aporte casi tres veces mayor que en el sitio A (10.7 frente a 3.6 µg/m³).

La diferencia más notable entre sitios se observa en las fuentes de combustión de materia orgánica. Sumadas, la combustión vehicular fósil (F5) y la quema de biomasa + vehicular (F7) representan cerca del 30 % del PM2.5 en el sitio A, frente a apenas un 13 % en el sitio B. En contraste, el polvo de suelo tiene una presencia considerablemente mayor en el sitio B. Las fuentes secundarias (sulfato y nitrato) y la fuente industrial de metales mantuvieron aportes del mismo orden de magnitud en ambos sitios.

### Evaluación de la robustez de la solución

El análisis bootstrap, basado en veinte remuestreos, mostró que la mayoría de los factores son estables: los factores F1, F4, F6 y F7 se mapearon correctamente en 19 o 20 de las 20 corridas, y el F3 en 18, lo que indica una identificación sólida de esas fuentes. Los factores F2 y F5 presentaron la menor estabilidad (mapeos de 13 y 11 sobre 20, respectivamente), lo que señala que ambas fuentes comparten parcialmente especies y constituyen el punto más incierto de la solución (Figura, mapeo bootstrap). El análisis de desplazamiento (DISP) no produjo intercambios de factores y arrojó un cambio máximo de Q de −0.006, lo que descarta que la solución corresponda a un mínimo local y confirma su estabilidad frente a rotaciones.

Respecto a la calidad del ajuste por especie, medida mediante el indicador Q(true)/Qexp, las especies mejor reproducidas por el modelo fueron el Ni, el V, el SO₄²⁻ y la masa de PM2.5 (valores de 0.19 a 0.76), mientras que la peor ajustada fue el NO₃⁻ (22.9), seguida del Na⁺, el NH₄⁺, el Ca²⁺ y el Ti (Figura, ajuste Q por especie). El elevado valor del NO₃⁻ es coherente con su naturaleza semivolátil, que introduce mayor variabilidad en las mediciones y dificulta su modelado.
