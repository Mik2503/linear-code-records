# Refutación del [50,25,17] sobre GF(9) (y del [49,24,17])

Fecha: 21-dic-2026. Refutador independiente (no participó en la búsqueda; no ha leído el código de `qtsearch` ni de `verificador_go`).

## Veredicto: RESISTE

No he conseguido romperlo. Con un programa propio, conjuntos de información distintos y controles, sale **d = 17 exacto** para el [50,25] y **d = 17 exacto** para el [49,24]. La tabla de hoy da 16 en las dos celdas, con la misma convención (códigos lineales sobre GF(9)).

Dos matices, que no rompen el resultado:
1. **GAP/GUAVA no ha calculado la distancia mínima.** El proceso `gap` (PID 54268, lanzado a las 10:46) **no calcula este código**. Ejecuta `codigos/herramientas/prueba_guava.g`, la prueba de instalación, y está atascado en `MinimumDistance(RandomLinearCode(40,20,GF(8)))`, que no va a terminar (8^20 palabras). Sigue corriendo y no lo he tocado. Además, `MinimumDistance` de `verifica.g` tampoco terminaría (enumera 9^25 palabras). Por tanto, la regla del README «GAP/GUAVA + comprobador propio» no se cumple al pie de la letra para la distancia. GAP solo confirma la estructura: rango, testigo, acortamiento e irreducibilidad. La distancia está demostrada por tres implementaciones independientes de Brouwer–Zimmermann: Rust, Go y la mía.
2. No he buscado en arXiv/Zenodo si alguien ya lo ha publicado (no era mi encargo). Sigue pendiente antes de enviar nada.

## Qué he comprobado (salidas en `refutador/`)

| # | Comprobación | Resultado | Fichero |
|---|---|---|---|
| 1a | x²+x+2 irreducible sobre GF(3): no tiene raíces (valores 2, 1, 2). Comprobados por fuerza bruta los axiomas de cuerpo de la representación c0+3c1 y que hay un elemento de orden 8 | OK. También `IsIrreducibleRingElement` en GAP = true | `bz/src/main.rs` (`check_field`), `gap_refutador.out` |
| 1b | Rango de la matriz 50×25 (Gauss propio y `RankMat` de GAP) | 25 | `rango.txt`, `gap_refutador.out` |
| 2 | Distancia por una tercera vía: Brouwer–Zimmermann propio en Rust, GF(3) bitsliced, con 2 conjuntos de información disjuntos elegidos tras permutar las columnas al azar (semilla 2026), distintos de las mitades sistemáticas | **d = 17 exacto**: ninguna palabra de peso < 17 y el límite inferior llega a 17 tras w=8 en el conjunto 0. 713 s con 12 hilos | `bz_50_25_semilla2026.txt` |
| 2a | Control con códigos conocidos: RS [9,3,7], [9,4,6] y [9,5,5]; 18 códigos aleatorios ([14,5] a [30,6]) frente a enumeración exhaustiva, con dos semillas | Todos OK | `control_a.txt` |
| 2b | Misma matriz con una sola entrada cambiada (fila 1, columna 26: 2→3) | Baja a d ≤ 16: encuentra una palabra de peso 16 que pertenece al código | `control_b_alterada.txt`, `matriz_alterada.txt` |
| 2c | Palabra de peso 17 | Mi programa encuentra otra distinta, de peso 17 y del código. La testigo de la búsqueda también pertenece al código (comprobado en mi programa y en GAP, con las dos raíces de x²+x+2) | `bz_50_25_semilla2026.txt`, `testigo_suyo.txt`, `gap_refutador.out` |
| 3 | GAP: rango, pertenencia del testigo, dimensión del acortado | Rango 25. Testigo dentro. El subcódigo {c₁=0} sin la coordenada 1 tiene dimensión 24 y es el mismo espacio que `matriz_49_24_17.txt` | `gap_refutador.g`, `gap_refutador.out` |
| 4 | [49,24]: `matriz_49_24_17.txt` es exactamente G sin la fila 1 ni la columna 1. La columna 1 de las filas 2–25 es nula porque G es sistemática, así que es el acortamiento en la coordenada 1 | Idéntica, y d ≥ 17 se sigue (subcódigo + borrar una coordenada nula). Además, cálculo directo: **d = 17 exacto** (semilla 77, 487 s) | `acortamiento_check.txt`, `bz_49_24_semilla77.txt` |
| 5 | codetables.de hoy, celdas q=9 (50,25) y (49,24) | «Bounds on linear codes [n,k] over GF(9)»: cota inferior 16 y superior 23 en las dos. Ambas vienen de acortar un AG [54,29,16]. Misma convención: lineal sobre GF(9), no aditivo | `codetables_q9_n50_k25.html`, `codetables_q9_n49_k24.html` |

## Notas de método
- La cota de Brouwer–Zimmermann con m=2 conjuntos disjuntos es LB = (j+1)(w+1) + (1−j)·w tras el nivel w del conjunto j. Se enumeran las combinaciones con el primer coeficiente igual a 1, porque los múltiplos escalares tienen el mismo peso.
- El código está fijado por la representación declarada en la cabecera. Con las dos raíces de x²+x+2 se obtienen códigos conjugados por Frobenius, con los mismos pesos, y GAP confirma el resultado con ambas.
- Código fuente del refutador: `refutador/bz/` (Rust, sin dependencias).
