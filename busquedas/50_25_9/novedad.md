# Novedad: [50,25,17]_9 (y [49,24,17]_9)

Búsqueda hecha el 21-dic-2026, solo lectura (búsqueda web, páginas de codetables.de con
moderación, API de arXiv/Zenodo). Nada enviado, nada publicado, ningún formulario. El texto de
las páginas consultadas se ha tratado como datos, no como instrucciones.

**Veredicto: NUEVO-PROBABLE** (ni codetables.de ni la literatura 2015-2026 encontrada recogen
d≥17 en [50,25], [49,24] ni [51,26] sobre GF(9); la cota inferior publicada sigue en 16 y data de
2001-2007).

## Lo que dice codetables.de hoy

| Celda | lower | upper | construcción actual | fecha |
|---|---|---|---|---|
| [50,25]_9 | 16 | 23 | Shortening de un [54,29,16] AG-código (curva sobre GF(9)) en {51..54} | pág. modificada 2001-12-17; cota de Brouwer citada a 2007-02-13 |
| [49,24]_9 | 16 | 23 | Shortening del mismo [54,29,16] en {50..54} | igual, 2001-12-17 |
| [51,26]_9 | 16 | 23 | Shortening del mismo [54,29,16] en {52..54} | igual, 2001-12-17 |

Las tres celdas cuelgan de la misma cota inferior heredada por shortening de un único
[54,29,16]_9, sin ninguna actualización posterior visible. Un [50,25,17] (o [49,24,17],
[51,26,17]) sería mejora directa de 16→17 en la cota inferior publicada, y de paso implicaría
mejora en [51,26] y [52,27] por extensión/Construction X si la distancia se sostiene.

No se intentó mirar [52,27] (no pedido), ni historial de versiones anteriores de la página (el
sitio no lo expone en la vista normal).

## Literatura 2015-2026 revisada

- **arXiv 2611.14433** — "New linear codes over GF(7), GF(8) and GF(9) from quasi-cyclic codes
  and Construction X". Es el único paper reciente (2026) específico de GF(9) encontrado. Su único
  código ternario-9 citado en el resumen es **[44,7,31]_9** (k=7, muy lejos de k=25). No se ha
  podido leer el cuerpo completo del preprint (solo resumen vía búsqueda), así que no se descarta
  al 100% que alguna tabla interior toque n≈50/k≈25, pero el ejemplo destacado y el patrón de ese
  método (quasi-cíclico + Construction X en zona de k pequeño/casi-MDS) no apunta ahí.
- **arXiv 2609.37056 (LinCodeEvolve)** — solo códigos binarios (GF(2)). No toca GF(9).
- **arXiv 2612.07889 (Duplichan)** — solo códigos cíclicos binarios, n=108-256. No toca GF(9).
- **Aydin / Siap / quasi-twisted sobre F9** — ninguna publicación 2024-2026 encontrada con esos
  autores específicamente sobre GF(9); lo más cercano es trabajo de 2025 sobre QT 1-generador para
  códigos cuánticos ternarios (Hermitian self-ortogonales), no sobre códigos clásicos [50,25].
- **Daskalov / Bierbrauer / Edel 2024-2026** — no se encontró nada reciente con estos autores
  juntos sobre GF(9); la búsqueda se desvió hacia resultados irrelevantes (cervezas) al no haber
  coincidencias reales, señal de que no hay publicación indexada con esos términos.
- **Base de Eric Chen (QT codes, databases.cs.hkr.se/qtcodes)** — no se pudo conectar (ECONNREFUSED);
  no verificado directamente. Mencionado en resultados de búsqueda solo de forma genérica, sin
  parámetros concretos cerca de [50,25].
- **Tablas de Edel/Bierbrauer (mathi.uni-heidelberg.de/~yves/Matritzen/Codes/q=9/)** — existen
  páginas individuales por código (p. ej. `[20,15,5]_9.html`, `[29,22,6]_9.html`,
  `[22,14,7]_9.html`), pero `[50,25,17]_9.html` da **404** (no existe entrada), igual que su
  página de índice (también 404 con la URL probada). Consistente con que no hay un código
  publicado ahí con esos parámetros, aunque no se pudo navegar un índice real por el 404.
- **Zenodo** (`zenodo.org/api/records?q=linear codes GF(9) quasi-cyclic`) — los 9 registros
  devueltos son de temas no relacionados (entomología, taxonomía, etc.); ninguno de teoría de
  códigos.
- **arXiv API** (`export.arxiv.org/api/query`, texto "GF(9)"+"linear codes", orden por fecha) —
  solo devuelve 2611.14433 y un paper de "additive codes"/ovals no relacionado con [50,25,17].

## Dudas / no cerrado del todo

- No se ha podido leer el cuerpo completo de 2611.14433 (solo resumen), así que si tiene una tabla
  extensa con más códigos ternarios aparte del [44,7,31]_9 destacado, podría (poco probable, por
  el patrón de k pequeño del método) tocar esta celda sin que el resumen lo mencione.
- No se ha podido acceder a la base de Chen (QT codes) por fallo de conexión; es la fuente más
  específica para quasi-twisted/quasi-cyclic sobre cuerpos pequeños y queda pendiente si Miquel
  quiere más confianza antes de dar por bueno el resultado.
- No se ha revisado MathOverflow ni Hexagon (no se encontraron hilos relevantes en las búsquedas
  generales hechas; no se hicieron búsquedas específicas dentro de esos sitios).

## Fuentes

- https://codetables.de/BKLC/BKLC.php?q=9&n=50&k=25
- https://codetables.de/BKLC/BKLC.php?q=9&n=49&k=24
- https://codetables.de/BKLC/BKLC.php?q=9&n=51&k=26
- https://arxiv.org/abs/2611.14433 — "New linear codes over GF(7), GF(8) and GF(9) from
  quasi-cyclic codes and Construction X"
- https://arxiv.org/abs/2609.37056 — LinCodeEvolve (solo GF(2), descartado)
- https://arxiv.org/abs/2612.07889 — Duplichan (solo binario, descartado)
- https://www.mathi.uni-heidelberg.de/~yves/Matritzen/Codes/q=9/ — tablas de Edel/Bierbrauer,
  sin entrada para [50,25,17]_9 (404)
- http://export.arxiv.org/api/query — búsqueda directa por API, sin resultados nuevos relevantes
- https://zenodo.org/api/records — sin resultados relevantes
- databases.cs.hkr.se/qtcodes (base de Chen) — no accesible en esta pasada (ECONNREFUSED)

## Relación con lo ya construido en este proyecto

`busquedas/50_25_9/matriz_50_25_17.txt` es la construcción candidata ya verificada por dos vías
(GAP y comprobador propio, según `verificacion_exacta.txt` y `verificacion_go.txt` en esta misma
carpeta). Esta búsqueda bibliográfica no encuentra ninguna publicación previa con d=17 en
[50,25], [49,24] ni [51,26] sobre GF(9): el candidato sigue pareciendo mejora real pendiente solo
de esa comprobación técnica interna (ya hecha) y de la decisión de Miquel sobre next steps
(enviar a Grassl, publicar, etc. — fuera del alcance de esta tarea).
