# Método: candidato a récord [50,25,17] sobre GF(9) (y [49,24,17] por acortamiento)

Documentación técnica de cómo se ha construido y verificado el candidato. Describe lo que hacen de verdad los programas en `busquedas/qtsearch/src/*.rs` y `busquedas/verificador_go/main.go`, leídos directamente, no lo que se supone que deberían hacer. Sobre el uso de IA en este trabajo, ver `docs/IA.md` (no se repite aquí).

---

## 1. Resultado

### 1.1 Parámetros

Código lineal **[50, 25, 17]** sobre **GF(9)**: longitud n=50, dimensión k=25, distancia mínima d=17 (demostrada exacta, no solo acotada). Por acortamiento en una coordenada, de aquí sale también **[49, 24, 17]** sobre GF(9) (sección 4.4).

### 1.2 El cuerpo GF(9) y su representación

GF(9) se construye como GF(3)[a] / (a² + a + 2), con a un elemento primitivo (orden 8). Cada elemento se representa como un entero 0..8: el entero `s = c0 + 3·c1` representa `c0 + c1·a`, con c0, c1 ∈ {0,1,2}. Esta convención es la misma en los tres programas independientes del proyecto:
- Rust, `busquedas/qtsearch/src/gf.rs` (tablas de suma/producto construidas a mano a partir de `(x0+x1 a)(y0+y1 a) = x0y0 + (x0y1+x1y0) a + x1y1 a²`, con a² = 2a+1 porque a²+a+2=0 ⟹ a² = -a-2 = 2a+1 en GF(3)).
- Go, `busquedas/verificador_go/main.go` (`newField`, genérico: construye log/antilog a partir de potencias de a y de ahí deriva la tabla de producto; no hay tablas escritas a mano).
- GAP, `busquedas/50_25_9/verifica.g` (toma la raíz real de x²+x+2 en `GF(9)` de GAP y convierte con `conv := function(s) return (s mod 3)*One(F) + Int(s/3)*a; end`).

El elemento primitivo es el entero 3. El selftest de Rust (`cargo run -- selftest`, ver sección 5) comprueba los axiomas de cuerpo y que 3 tiene orden 8, y lo mismo para GF(8) = GF(2)[a]/(a³+a+1) (entero `b0+2b1+4b2`), que se usó en otras celdas de la búsqueda pero no en el resultado final.

### 1.3 Cota de codetables.de el día de la búsqueda

Consultado el 21-dic-2026 (`busquedas/tabla_dia/q9_n50_k25.html` y `q9_n49_k24.html`, repetido por la tarde en `..._tarde.html`, sin cambios):

| Celda | lower | upper | construcción de la cota inferior | fecha |
|---|---|---|---|---|
| [50,25]_9 | 16 | 23 | *shortening* de un `[54,29,16]` AG-código (curva sobre GF(9)), construido en MAGMA | página modificada 2001-12-17; cota superior de Brouwer citada a 2007-02-13; "Last change" de la página: 30-12-2011 |
| [49,24]_9 | 16 | 23 | mismo `[54,29,16]`, *shortening* en un punto más | igual |

El candidato con d=17 mejoraría la cota inferior publicada (16→17) en ambas celdas, si se confirma que nadie lo ha publicado ya (`busquedas/50_25_9/novedad.md`, PENDIENTE: novedad más abajo).

### 1.4 La matriz generadora

Guardada en `busquedas/50_25_9/matriz_50_25_17.txt`. Cabecera del fichero:

```
# q=9
# GF(9)=GF(3)[a]/(a^2+a+2); entero c0+3c1 = c0+c1*a
# QT un generador: l=2 m=25 lambda=6 g=[1] f=[1,0,...,0] [2,2,0,4,5,0,0,8,8,5,4,4,1,8,7,2,0,6,7,3,3,4,4,3,5] ext=[] punct=0 short=0
```

Es decir: código *quasi-twisted de un generador* (sección 3.1) con índice l=2, bloques de tamaño m=25, g(x)=1 (grado 0, sin factor de generador: k0 = m = 25), λ=6, f₁(x)=1 y f₂(x) el polinomio de 25 coeficientes de la cabecera. Reconstrucción exacta de la matriz a partir de los polinomios: fila i (i=0..24) = [xⁱ·g·f₁ mod (xᵐ-λ) | xⁱ·g·f₂ mod (xᵐ-λ)], i.e. como g=f₁=1, el primer bloque es la identidad 25×25 y el segundo bloque es la matriz "twistulante" de f₂ (fila i = desplazamiento cíclico de la fila i-1 con acarreo multiplicado por λ=6; ver `twist_rows` en `code.rs` y `twistulant` en `main.rs`, idénticas en su efecto). La matriz completa (25×50, ya en forma sistemática `[I | T]`) está escrita explícitamente en el propio fichero y se reproduce también dentro de `busquedas/50_25_9/verifica.g`.

### 1.5 La palabra de peso 17 (testigo de d ≤ 17)

```
1 0 7 0 0 0 0 0 0 0 0 0 0 0 0 0 2 0 0 0 0 0 0 0 0 4 6 3 0 4 2 7 8 1 7 8 0 5 0 0 0 0 0 7 3 0 0 0 1 0
```

17 coordenadas no nulas de 50. Encontrada por el buscador (como subproducto de la criba, sección 3.4) y reconfirmada como testigo explícito al final de la verificación exacta en Rust y en Go (secciones 4.1-4.2), y comprobada en GAP que pertenece al código (sección 4.3).

---

## 2. Cómo se eligió la celda

El criterio de selección no está en un único script de decisión automática; combina dos piezas:

1. **Catálogo de huecos** (`investigacion/01-tablas-codigos.md`, `02-donde-buscar.md`): de las tablas completas de codetables.de para GF(7), GF(8), GF(9) (`investigacion/datos/tablas_parseadas.csv`, 55.232 celdas parseadas), se identificó que la mayoría de las cotas inferiores en n moderado (20-80) son de **2001-2012**, con construcciones genéricas (BCH, cíclico, "stored generator matrix", shortening de AG-códigos) y **sin ningún código con fecha 2020+** en la muestra de 18 celdas de GF(7,8,9) revisada a mano — a diferencia de GF(2) (barrido reciente por LinCodeEvolve y Duplichan) o parte de la tabla cuántica (barrida por Ezerman-Grassl-Ling-Özbudak-Özkaya en 2024). Es decir: cota vieja y genérica, método quasi-twisted no aplicado todavía ahí.
2. **Coste estimado de verificación exacta** (`busquedas/coste.py`): para cada celda candidata de GF(8)/GF(9) con 40≤n≤90, 12≤k≤40 y hueco (lower<upper), estima el número de palabras que habría que enumerar en Brouwer-Zimmermann para demostrar d=lower+1 (fórmula de combinaciones `C(k,t)·(q-1)^(t-1)` sumada sobre los conjuntos de información disjuntos necesarios para que la cota inferior alcance el objetivo) y descarta las celdas con coste estimado > 2·10¹³. Ordena el resto por `lower − d_típico`, donde `d_típico` es la distancia que tendría un código aleatorio de esos (q,n,k) según la cota de Gilbert-Varshamov esperada (función `dtyp`, por la aproximación de Poisson a la cola binomial). Cuanto más floja es la cota publicada frente a lo que un código aleatorio típico ya daría, más margen hay para que una búsqueda aleatoria la supere.

El registro de búsquedas (`busquedas/*/log.txt`) muestra que se probaron varias celdas antes de [50,25]_9:
- `[50,25]` sobre **GF(8)** (`busquedas/50_25_8/log.txt`): 10 minutos, 6.739.111 matrices probadas, ninguna con UB(criba) ≥ 17 (objetivo); mejor visto 16, igual que la cota ya publicada. Sin mejora.
- `[52,26]` sobre **GF(9)** (`busquedas/52_26_9/log.txt`): 10 minutos, 2.973.329 probadas, ninguna con UB ≥ 18 (objetivo); mejor visto 17, igual que la cota publicada (17). Sin mejora.
- `[60,20]` sobre GF(8) y GF(9) (`busquedas/60_20_8/log.txt`, `60_20_9/log.txt`): registradas, no revisadas en detalle aquí por no ser las que dieron el resultado.
- `[50,25]` sobre **GF(9)** (`busquedas/50_25_9/log.txt`): **sí** dio mejora, en 120 segundos (ver sección 3.4).

No hay en los ficheros una regla explícita de "por qué GF(9) y no GF(8) para n=50,k=25"; lo que hay es el resultado empírico: se intentó primero GF(8) en esa misma celda y no mejoró, y GF(9) sí.

---

## 3. Familia de códigos y búsqueda

### 3.1 Definición precisa: quasi-twisted de un generador

Implementado en `busquedas/qtsearch/src/code.rs`, función `build`. Parámetros (`struct Spec`):; q, l (índice), m (tamaño de bloque), gdeg (grado del factor "generador" g), ext (columnas extra aleatorias), punct (columnas punzadas al final), short (coordenadas acortadas al principio).

Construcción, paso a paso tal como la ejecuta el código:
1. Se elige λ ∈ GF(q)\{0} (al azar si `--lambda all`, o fijo).
2. Se factoriza x^m − λ en irreducibles de grado ≤4 por división de prueba (`factor_xm`); si `gdeg>0`, se arma g(x) como producto de una subcolección aleatoria de esos factores cuyos grados sumen exactamente `gdeg` (si no es posible, se descarta el intento). Con `gdeg=0` (el caso del resultado final) g(x)=1 y k0 = m.
3. Para cada j=0..l-1 se elige un polinomio f_j(x) de m coeficientes aleatorios en GF(q) (salvo f₀=1 cuando g=1, para fijar un bloque identidad); se calcula h = g·f_j mod (x^m−λ); la fila i del bloque j es x^i·h mod (x^m−λ) (`twist_rows`: fila 0 = h; fila i = desplazamiento cíclico por la derecha de la fila i-1, con el coeficiente que sale por la derecha multiplicado por λ y reinsertado por la izquierda — esto es lo que hace "twisted" al código: un desplazamiento cíclico normal sería λ=1).
4. Se concatenan los l bloques de tamaño m cada uno (aquí l=2, m=25, dando n=50 antes de puntuar/acortar). Se añaden `ext` columnas aleatorias si las hay (aquí 0) y se quitan las `punct` últimas columnas (aquí 0).
5. Se comprueba que las k0 filas tienen rango completo k0 (si no, se descarta el intento).
6. Si `short>0` se acorta (ver sección 4.4); aquí short=0 para el [50,25,17].

Para el resultado final: **l=2, m=25, λ=6, g(x)=1, f₁(x)=1, f₂(x)** = el polinomio de 25 coeficientes de la cabecera de `matriz_50_25_17.txt`, sin extensión ni punzado ni acortamiento en la búsqueda que lo encontró. El resultado es sistemático por construcción: `[I₂₅ | T(f₂)]`.

### 3.2 Espacio de búsqueda y aleatorización

El generador de números pseudoaleatorios es un **xorshift64** propio (`struct Rng`, `code.rs`/`search.rs`): `x ^= x<<13; x ^= x>>7; x ^= x<<17`. Cada hilo deriva su semilla a partir de la semilla global y su índice de hilo (`seed.wrapping_mul(0x9E3779B97F4A7C15) ^ (hilo+1).wrapping_mul(0x2545F4914F6CDD1D)`, con 5 descartes iniciales), de modo que los hilos no repiten la misma secuencia. La ejecución que encontró el resultado usó **semilla base = 1**, **12 hilos**, y con `--lambda all` cada construcción elige λ al azar entre 1 y 8; cada f_j se genera coeficiente a coeficiente, uniforme en {0,...,8}, sin ninguna otra restricción (no hay ciclado exhaustivo de λ ni de f_j: es muestreo aleatorio puro del espacio de parámetros, repetido en bucle hasta agotar el tiempo).

### 3.3 Criba rápida: qué cota da y por qué es solo cota superior

Función `sieve` en `search.rs`. Para cada matriz candidata: se eligen permutaciones aleatorias de las n columnas, se reduce la matriz por filas sobre esa permutación (`rref`), lo que da un conjunto de información (no necesariamente el canónico) y sus filas reducidas; se mira el peso mínimo de esas filas y además se enumeran mensajes de peso ≤ `p` sobre ese único conjunto de información (no disjunto de nada, solo ese), repitiendo con `iters` permutaciones distintas. El mínimo peso visto a lo largo de todas esas permutaciones y niveles es la salida.

Esto da **solo una cota superior** de d, no una demostración de cota inferior: para cada permutación concreta se enumeran únicamente los mensajes de peso ≤p sobre ese conjunto de información (no todos los mensajes posibles del código), así que puede existir una palabra de peso menor que la criba no vio en ninguna de las permutaciones probadas. Cuantas más permutaciones (`iters`) y mayor `p`, más fiable la cota, pero nunca es una prueba: por eso cada candidato que pasa la criba se re-verifica de forma exacta (sección 4) antes de aceptarlo.

En la búsqueda que dio el resultado (`search.rs::search`, invocada con `--q 9 --l 2 --m 25 --gdeg 0 --threads 12 --minutes 2 --iters 20 --p 3 --seed 1`, visible en la primera línea del log): cada matriz nueva pasa primero una criba barata (`sieve(..., 3, 2, save)`, 3 permutaciones, peso ≤2) y solo si su cota upper sigue ≥ `save` (=lower de tabla =16) se repite con la criba completa (`sieve(..., iters=20, p=3, save)`).

### 3.4 Candidatos probados, parámetros, hilos y tiempos reales

Del log `busquedas/50_25_9/log.txt` (ejecución real, no reconstruida):

```
== búsqueda q=9 celda [50,25] (QT l=2 m=25 gdeg=0 ext=0 punct=0 short=0) lambda=all
   tabla 16-23 objetivo d>=17 guardar d>=16 hilos=12 criba iters=20 p=3 minutos=2 semilla=1
```

En 120 segundos (`minutes=2`) se probaron **53.079 matrices**. De ellas, **37** alcanzaron UB(criba)=17 (etiquetadas `CANDIDATO`, el objetivo lower+1) y se guardaron en `busquedas/50_25_9/CANDIDATO_50_25_s1_*.txt`; otras 30.358 "igualaron" la cota ya publicada (UB=16, no guardadas como ficheros individuales para no llenar el disco, solo contadas) y el resto quedó por debajo. Histograma final de UB(criba) sobre las 53.079 probadas: `5:3 10:41 12:2 13:65 14:1213 15:21397 16:30321 17:37`. Es decir, de cada ~1.400 matrices aleatorias de esta familia, aproximadamente 1 pasó la criba con UB=17.

De los 37 candidatos con UB(criba)=17, se seleccionaron 4 para verificación exacta completa (`busquedas/50_25_9/sobreviven.txt`): `CANDIDATO_50_25_s1_23448`, `_14996`, `_2152`, `_8502`. El que se llevó hasta el final (y cuya matriz quedó como resultado) fue **`CANDIDATO_50_25_s1_2152.txt`**.

---

## 4. Verificación exacta

### 4.1 El algoritmo: Brouwer–Zimmermann con conjuntos de información disjuntos

Implementado en paralelo e independientemente en Rust (`search.rs::min_distance`) y Go (`verificador_go/main.go::main`+`enumerate`). Idea común a ambos:

- Se eligen varios **conjuntos de información disjuntos**: se reduce la matriz generadora por columnas en un orden dado (`rref`/`reduce`), lo que da k pivotes; las columnas pivote ya "usadas" se apartan y se repite la reducción con las columnas restantes primero en el orden, hasta agotar las n columnas. Cada conjunto de información aporta un **rango propio** r (los pivotes que consigue que no estaban ya usados por conjuntos anteriores). En Rust el orden de partida de columnas puede barajarse con una semilla (`perm_seed`); en Go se recorre siempre de derecha a izquierda — es una de las diferencias deliberadas entre ambas implementaciones (ver cabecera de `main.go`).
- Para cada "nivel" t=1,2,3,... y cada conjunto de información, se enumeran **todos** los mensajes de peso exactamente t sobre ese conjunto (proyectivamente: el primer coeficiente no nulo fijado a 1, para no repetir múltiplos escalares) y se calcula el peso de la palabra de código completa resultante (los t coeficientes más el peso de la combinación en las columnas no pivote). Se actualiza el mínimo peso visto (`best`/`UB`) cada vez que aparece algo mejor.
- **Por qué la cota inferior crece así:** si un conjunto de información tiene rango propio r (de n−k columnas no pivote... en realidad r pivotes propios de un total de k), cualquier palabra de código no nula que use ese conjunto con peso de mensaje t tiene, como mínimo, t coordenadas no nulas entre los pivotes propios de ese conjunto (siempre que t ≤ r) más lo que caiga en las columnas no pivote — por tanto, si ya se ha comprobado (por enumeración exhaustiva) que ningún mensaje de peso ≤t da una palabra de peso menor que el UB actual en NINGÚN conjunto, la cota inferior demostrada es la suma, sobre todos los conjuntos, de `max(0, nivel_alcanzado_en_ese_conjunto + 1 − (k − rango_propio_del_conjunto))` — la fórmula exacta que calculan ambos programas (`lb` en Go, el `.sum()` en Rust). Intuitivamente: cada conjunto disjunto "cubre" una parte distinta de las columnas, así que una palabra de peso bajo no puede evitarlos todos a la vez sin tener peso de mensaje pequeño en alguno de ellos.
- **Por qué llegar a 17 demuestra el resultado:** en cuanto la cota inferior (`LB`) acumulada sobre todos los conjuntos alcanza o supera el mejor peso ya visto (`UB`), se sabe con certeza que no existe ninguna palabra no nula de peso menor que `UB`: se ha enumerado exhaustivamente (sin descartar nada por heurística) toda palabra que pudiera tener peso menor, en todos los niveles y conjuntos necesarios. Es una demostración matemática, no una heurística: el algoritmo de Brouwer-Zimmermann es exacto por construcción, no probabilístico.

### 4.2 Las dos implementaciones independientes

**Rust** (`qtsearch exact --file matriz.txt`, en `main.rs::exact`, que llama a `min_distance` de `search.rs`): representación "bitsliced" de los vectores (4 × u128 por elemento de código, 2 planos de bits para GF(3)-por-componente, ver `gf.rs::Ch3`), suma vectorial por operaciones de bits en paralelo sobre hasta 128 posiciones a la vez, hilos con trabajo repartido por `AtomicUsize` sobre "unidades" (pares de filas iniciales), recursión para los coeficientes intermedios. Salida real (`busquedas/50_25_9/exact_2152.out` / `verificacion_exacta.txt`, idénticos):

```
matriz 50_25_9/CANDIDATO_50_25_s1_2152.txt: q=9 n=50 filas=25 rango=25
conjuntos de información disjuntos: 2 con rangos [25, 25]
nivel w=1 .. w=7 conjunto 1 (rango 25): 126012620800 palabras, UB=17 LB=16 (133.2s)
nivel w=8 conjunto 0 (rango 25): 2268227174400 palabras, UB=17 LB=17 (1366.4s)
RESULTADO: [50,25,17]_9 exacto=true (1366.4s); palabra de peso 17 en el código: true
palabra testigo: 1 0 7 0 0 0 0 0 0 0 0 0 0 0 0 0 2 0 0 0 0 0 0 0 0 4 6 3 0 4 2 7 8 1 7 8 0 5 0 0 0 0 0 7 3 0 0 0 1 0
```

Tiempo total: **1366,4 segundos** (~22,8 minutos) hasta demostrar LB≥UB=17. La enumeración más cara fue el nivel w=8 del primer conjunto de información: 2.268.227.174.400 (≈2,27×10¹²) mensajes de peso 8 comprobados uno por uno.

**Go** (`verificador.exe -file matriz.txt -d 17`, en `verificador_go/main.go`): segunda implementación deliberadamente distinta (ver cabecera del fichero): cuerpo genérico por log/antilog en vez de tablas escritas a mano, vectores byte a byte sin bitslicing, enumeración iterativa en vez de recursiva (aunque también hay recursión interna para los coeficientes intermedios) y conjuntos de información elegidos recorriendo columnas de derecha a izquierda en vez de con permutación aleatoria. Salida real (`busquedas/50_25_9/verificacion_go.txt`):

```
q=9 n=50 k=25; se quiere demostrar d >= 17
conjuntos de información disjuntos: 2, rangos: 25 25
w=7 conjunto 1: 126012620800 palabras, mínimo visto 17, cota inferior 16 (687s)
w=8 conjunto 0: 2268227174400 palabras, mínimo visto 17, cota inferior 17 (6935s)
RESULTADO: d = 17 exacto (demostrado: ninguna palabra de peso < 17)
COINCIDE con el valor esperado
```

Tiempo total: **6935 segundos** (~1 hora 55 min) — unas 5 veces más lento que Rust en el mismo punto más caro, coherente con que esta implementación no usa bitslicing ni tablas de suma precomputadas tan agresivamente. Ambas coinciden exactamente en: los dos conjuntos de información tienen rango 25 cada uno (máxima disjunción posible, k=25 cabe en 2 bloques de 25); el mismo número de palabras enumeradas en cada nivel; el mismo mínimo visto en cada paso; y el mismo resultado final d=17 exacto.

### 4.3 Controles

**Positivos** (`busquedas/controles/`, construidos a partir de páginas reales de codetables.de con `construir_controles.py`, que parsea la notación de Magma `w^e` de la página HTML y la convierte a la representación entera de este proyecto): se pasó el mismo verificador Rust (`qtsearch exact`) sobre dos códigos de distancia conocida publicada:
- `[39,13,20]` sobre GF(8) (Grassl-Han, matriz almacenada): BZ exacto en 0,0s → **d=20**, coincide con la tabla (`ctrl_39_13_8.out`).
- `[43,21,16]` sobre GF(9) (cíclico, de la página de `[38,18]_9`, reconstruido a partir del polinomio generador): BZ exacto en 52,7s → **d=16**, coincide con la tabla (`ctrl_43_21_9.out`).

También verificados en GAP (`ctrl_39_13_8.g`, `ctrl_43_21_9.g`), mismo patrón que `verifica.g` de la sección 4.4.

**Negativos**: no hay ficheros de control negativo específicos para este código en `busquedas/controles/`; el control negativo está integrado en el `selftest` de Rust (`main.rs::selftest`, ejecutable con `qtsearch selftest`): para q=8 y q=9, construye 20 veces un código [30,6] con una palabra de peso ≤4 plantada deliberadamente en la primera fila (mezclada después con las demás filas para no dejarla "a la vista"), y comprueba que tanto `min_distance` (BZ exacto) como `sieve` (la criba) la detectan correctamente — es decir, que el algoritmo no "se cree" un UB más alto del real cuando sí hay una palabra débil escondida. Se ejecutó este selftest completo en esta sesión de redacción, el 21-dic-2026, y terminó con **`SELFTEST OK`**, incluyendo "ok control negativo q=8" y "ok control negativo q=9", y también sus controles cruzados contra fuerza bruta (60 códigos aleatorios por cuerpo, BZ comparado con enumeración completa de las q^k palabras) y los Reed-Solomon extendidos (MDS, distancia conocida exacta por fórmula). No queda registro de que este selftest se ejecutara explícitamente antes de aceptar el [50,25,17] (no hay fichero de log de ese momento), aunque el binario compilado sí estaba ya presente.

### 4.4 GAP: qué se comprobó y qué queda pendiente

Script `busquedas/50_25_9/verifica.g` (generado por el patrón de `busquedas/genera_gap.py`, ejecutado a mano con los datos concretos), con GAP 4.16.1 + GUAVA 3.21. Lo que comprueba, en el orden real del script:
1. Construye el cuerpo GF(9) de GAP y localiza una raíz `a` de x²+x+2 entre sus elementos (`First(Elements(F), ...)`), con la nota explícita de que cualquier raíz vale porque las dos raíces son conjugadas por Frobenius y éste conserva los pesos de Hamming.
2. Convierte la matriz entera a GF(9) de GAP con `conv` y construye el código con `GeneratorMatCode`.
3. Imprime longitud y dimensión (comprobación de que la reconstrucción tiene efectivamente n=50, k=25 — registrado en `gap_estructura.txt`: `longitud 50 dimension 25`).
4. Comprueba que la palabra testigo tiene peso 17 y que, convertida a codeword de GAP, pertenece al código (`Codeword(w,F) in C`) — registrado: `testigo: peso 17 ; pertenece al codigo: true`. Esto confirma la **cota superior** d≤17 de forma independiente (tercera vía, distinta de Rust y Go), y también confirma que la matriz guardada en el fichero de texto genera realmente un código que contiene esa palabra.
5. Comprueba la invariancia de la estructura quasi-twisted: que cada fila, desplazada cíclicamente dentro de cada uno de los l=2 bloques de tamaño m=25 con acarreo multiplicado por λ=6, sigue siendo una palabra del código — registrado: `invariante por desplazamiento twist: true`. Esto es una comprobación de consistencia de la *estructura* declarada, no de la distancia.
6. El script **no llega a ejecutar `MinimumDistance(C)` de GUAVA** sobre este código: el propio comentario en el fichero explica por qué — GUAVA solo tiene Brouwer-Zimmermann implementado para GF(2) y GF(3) (`MinimumWeight`); para otros cuerpos, `MinimumDistance` cae a enumerar las q^k palabras por fuerza bruta, inviable para k=25, q=9 (9²⁵ ≈ 7×10²³ palabras). El script deja una variable `SOLO_ESTRUCTURA` para saltarse ese paso, que es justamente la que se usó.

**Lo que GAP demostró de forma independiente:** la cota superior d≤17 (vía la palabra testigo) y la estructura (dimensión, pertenencia, invariancia quasi-twisted). **Lo que GAP no demostró:** la cota inferior d≥17 — eso solo lo demuestran, hasta ahora, las dos implementaciones de Brouwer-Zimmermann en Rust y Go (sección 4.2), no una tercera vía completamente independiente de software de terceros para la cota inferior exacta.

**Refutador** (`busquedas/50_25_9/refutacion.md`, 21-dic-2026): un agente nuevo, sin haber leído el código de `qtsearch` ni de `verificador_go`, construyó un tercer programa Rust independiente (`refutador/bz/`) e intentó romper el resultado. Veredicto: **RESISTE**. Con conjuntos de información distintos (permutación de columnas con semilla 2026) obtuvo **d=17 exacto** para el [50,25] (713 s, 12 hilos) y, calculando directamente sobre `matriz_49_24_17.txt` (no solo por el argumento de acortamiento), también **d=17 exacto** para el [49,24] (semilla 77, 487 s). Controles: el cuerpo GF(9)=GF(3)[a]/(a²+a+2) es correcto (x²+x+2 irreducible sobre GF(3), comprobado también con `IsIrreducibleRingElement` en GAP); el rango de la matriz es 25 (Gauss propio y `RankMat` de GAP); 18 códigos aleatorios y 3 Reed-Solomon de control dan el resultado esperado frente a enumeración exhaustiva; y un control negativo (una sola entrada de la matriz cambiada) baja la distancia a 16, confirmando que el programa sí detecta cuando el código es peor. Dos matices que no rompen el resultado: (1) el proceso GAP que vio corriendo en ese momento era la prueba de instalación (`prueba_guava.g`), no un cálculo sobre este código — no contradice nada, pero deja constancia de que no vio a GAP calculando esta distancia (ya se sabía que GAP/GUAVA no puede, sección 4.4); (2) no comprobó novedad bibliográfica, por no ser su encargo.

**Novedad** (`busquedas/50_25_9/novedad.md`, 21-dic-2026): búsqueda bibliográfica de solo lectura (codetables.de con moderación, API de arXiv, Zenodo, tablas de Edel/Bierbrauer). Veredicto: **NUEVO-PROBABLE**. La cota inferior publicada en codetables.de para [50,25]_9, [49,24]_9 y también [51,26]_9 sigue en 16 hoy, y las tres cuelgan de la misma construcción heredada (shortening de un único [54,29,16] AG-código, sin cambios desde 2001-2007). No se encontró ninguna publicación 2015-2026 con d≥17 en estos parámetros: el único paper 2026 específico de GF(9) (arXiv 2611.14433) destaca un código [44,7,31]_9 muy distinto en k, sin indicios de tocar k≈25; LinCodeEvolve y Duplichan son binarios; no hay trabajo reciente de Aydin/Siap/Daskalov/Bierbrauer/Edel sobre GF(9) en esta zona; la tabla de Edel/Bierbrauer no tiene entrada para `[50,25,17]_9` (404); Zenodo no devuelve nada relevante. Quedan dos cabos sueltos explícitos: no se pudo leer el cuerpo completo de 2611.14433 (solo el resumen) ni acceder a la base de códigos quasi-twisted de Eric Chen (fallo de conexión) — la fuente más específica para esta familia, pendiente si Miquel quiere más confianza antes de enviar.

### 4.5 El [49,24,17] por acortamiento

`busquedas/49_24_9/matriz_49_24_17.txt`, cabecera: *"acortado del [50,25,17]_9 ... en la coordenada 1 (se quita la fila 1 y la columna 1)"*. Esto corresponde exactamente a la operación `shorten(f, g, 1)` de `code.rs`: se reduce la matriz por columnas en orden natural, se descartan las filas cuyo pivote cae antes de la coordenada acortada (aquí solo la fila 0, con pivote en la columna 0, porque la matriz ya es sistemática `[I|T]`) y se borra esa primera columna de las filas restantes. Comprobado a mano en esta redacción: la fila 1 de la matriz original (índice 1, pivote en columna 1), con la columna 0 quitada, coincide carácter a carácter con la primera fila de `matriz_49_24_17.txt`.

**Por qué d=17 sin volver a correr Brouwer-Zimmermann:** acortar un código en una coordenada da un **subcódigo** del código punzado en esa misma coordenada — en concreto, el conjunto de palabras del código original que ya tenían un 0 en esa coordenada, con esa coordenada (ya cero) quitada. El peso de cada una de esas palabras no cambia al quitar una coordenada que ya era cero. Por tanto, el peso mínimo del código acortado es **mayor o igual** que el del código original: no puede aparecer una palabra más ligera que no existiera ya (con un 0 de más) en el original. Como la palabra testigo de peso 17 del [50,25,17] tiene efectivamente un 0 en la coordenada 1 (comprobado: segundo valor de la lista es `0`), sigue siendo una palabra válida del código acortado tras quitarle esa coordenada, y sigue teniendo peso 17. Combinando las dos cosas: d([49,24]) ≥ 17 (por el argumento de acortamiento) y d([49,24]) ≤ 17 (por esa misma palabra testigo), luego d([49,24]) = 17 exactamente.

**Lo que esto NO incluye:** no se ha vuelto a ejecutar el verificador exacto (ni Rust ni Go) directamente sobre `matriz_49_24_17.txt`, ni se ha comprobado en GAP que esa matriz concreta tenga rango 24 y que la palabra restringida siga perteneciendo al código que genera esa matriz en concreto (son cosas distintas: que el argumento matemático de acortamiento sea correcto no sustituye a comprobar que el fichero de texto concreto es consistente). Queda como limitación explícita (sección 6) y como paso barato pendiente si Miquel quiere una cuarta comprobación directa sobre este fichero en particular.

---

## 5. Cómo reproducirlo

Versiones usadas en este PC (comprobadas en esta misma redacción, 21-dic-2026):
- `cargo 1.100.0 (3acc79c0c 2026-11-05)`
- `go version go1.25.4 windows/amd64`
- GAP **4.16.1** con GUAVA **3.21** (comprobado en `herramientas/prueba_guava.out`: `MinimumDistance(BinaryGolayCode())=7`, `MinimumDistance(HammingCode(3,GF(2)))=3`, ambos correctos)

Pasos, desde `busquedas/qtsearch`:

```sh
# 1) compilar (optimizado; el perfil release del Cargo.toml usa lto=true, codegen-units=1)
cargo build --release

# 2) autocomprobación interna (axiomas de cuerpo, RS extendidos, BZ vs fuerza bruta,
#    control negativo, invariancia del constructor QT). Tarda unos segundos.
./target/release/qtsearch selftest

# 3) repetir la búsqueda que encontró el candidato (no determinista más allá de la semilla:
#    el reparto de trabajo entre hilos no garantiza repetir exactamente los mismos 53.079
#    intentos en el mismo orden, pero con la misma semilla y los mismos hilos el conjunto
#    de matrices probadas por cada hilo es reproducible)
./target/release/qtsearch search --q 9 --l 2 --m 25 --gdeg 0 --threads 12 --minutes 2 \
    --iters 20 --p 3 --seed 1 --table ../investigacion/datos/tablas_parseadas.csv \
    --out ../busquedas/50_25_9

# 4) verificación exacta del candidato concreto (el paso caro: del orden de 23 minutos,
#    el cuello de botella es el nivel w=8 de cada conjunto de información, con threads=12 por defecto)
./target/release/qtsearch exact --file ../busquedas/50_25_9/CANDIDATO_50_25_s1_2152.txt --threads 12
```

Segunda vía, desde `busquedas/verificador_go`:

```sh
go build -o verificador.exe .
./verificador.exe -file ../50_25_9/matriz_50_25_17.txt -d 17 -threads 12
```

Tiempo esperado: del orden de 20-25 minutos en Rust y de 1 hora 45 min a 2 horas en Go para esta celda concreta (son los tiempos reales medidos, sección 4.2; en otra máquina variarán con la velocidad de un núcleo y el número de hilos disponibles, pero el cuello de botella — el nivel w=8 con ~2,27×10¹² mensajes — es fijo para esta matriz).

Tercera vía, GAP+GUAVA:

```sh
gap busquedas/50_25_9/verifica.g
```

Con GUAVA cargado, confirma estructura (dimensión, pertenencia de la palabra testigo, invariancia quasi-twisted) en segundos; **no** intenta la distancia mínima completa (ver 4.4 sobre por qué GUAVA no sirve aquí para la cota inferior).

Para reconstruir el `[49,24,17]` acortado: tomar `matriz_50_25_17.txt`, quitar la primera fila y la primera columna (equivalente a `shorten(f, g, 1)` de `code.rs`, o simplemente editar el fichero de texto a mano dado que ya está en forma sistemática con pivote en la columna 0 para la fila 0).

---

## 6. Limitaciones y lo no comprobado

- **Cota inferior sin tercera implementación independiente.** Las dos únicas implementaciones que demuestran d≥17 (Rust y Go) comparten el mismo algoritmo (Brouwer-Zimmermann con conjuntos de información disjuntos) y el mismo diseño general, aunque con cuerpo, estructura de datos y orden de conjuntos distintos. GAP/GUAVA no pudo usarse para esto (sección 4.4). El refutador en curso (`busquedas/50_25_9/refutador/`) es el intento de tener una tercera vía genuinamente distinta; su resultado está pendiente (PENDIENTE: refutador).
- **Novedad no cerrada del todo.** `busquedas/50_25_9/novedad.md` (borrador) no pudo revisar el cuerpo completo del único paper 2026 específico de GF(9) encontrado (arXiv 2611.14433, solo resumen), ni acceder a la base de códigos quasi-twisted de Eric Chen (ECONNREFUSED). Veredicto provisional: "NUEVO-PROBABLE", no cerrado (PENDIENTE: novedad).
- **[49,24,17] no re-verificado directamente** sobre su propio fichero de matriz por ningún verificador exacto ni por GAP; se apoya en un argumento matemático de acortamiento (correcto, pero no mecánicamente re-comprobado sobre ese fichero en concreto — sección 4.5).
- **No se ha repetido la verificación exacta sobre los otros 3 candidatos supervivientes** (`_23448`, `_14996`, `_8502` de `sobreviven.txt`): solo se llevó `_2152` hasta el final; los otros tres solo pasaron la criba (cota superior probabilística), no la demostración exacta. No se sabe si también tienen d=17 o más.
- **No se ha comprobado si el candidato admite extensión/Construction X** hacia `[51,26]` o `[52,27]` sobre GF(9) (celdas que `novedad.md` menciona como posible mejora adicional heredada): no se intentó en este trabajo.
- **Selftest no registrado en el momento de la búsqueda original.** El `selftest` de Rust pasa hoy (ejecutado en esta misma redacción, sección 4.3), pero no hay un log guardado de que se ejecutara y pasara *antes* de que se aceptara el candidato [50,25,17]; se confía en que el binario usado fuera el mismo código fuente que pasa el selftest ahora (no hay cambios registrados en `code.rs`/`search.rs`/`gf.rs` desde entonces visibles en este repositorio, pero no se ha hecho un `git log` exhaustivo de esos ficheros para esta redacción).
- **No se ha comprobado nada sobre el grupo de automorfismos ni sobre si el código es equivalente a alguna familia ya conocida** (más allá de su propia estructura quasi-twisted, que sí está comprobada): si resultara equivalente por permutación de coordenadas a un código ya publicado con otro nombre, eso afectaría a la novedad y no se ha descartado explícitamente.
- **No se ha enviado ni publicado nada.** Ningún paso de esta documentación implica que el resultado esté ya comunicado a Grassl ni a nadie; eso requiere el visto bueno explícito de Miquel al texto concreto, y está fuera del alcance de este documento.
