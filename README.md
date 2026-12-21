# New linear codes over GF(9): [50,25,17] and [49,24,17]

Two linear codes over GF(9) whose minimum distance improves the lower bound listed on [codetables.de](https://www.codetables.de) (Markus Grassl) as of 21 December 2026:

| Code | Lower bound on codetables.de (21-Dec-2026) | This repository |
|---|---|---|
| [50,25]_9 | 16 | **17** |
| [49,24]_9 | 16 | **17** |

Author: **Miquel Gelabert Cifre**. The search and verification were carried out by AI coding agents under his direction (see [AI use](#ai-use)).

## The codes
- GF(9) = GF(3)[a]/(a² + a + 2); `a` is primitive (order 8). Field elements are written as integers c0 + 3·c1 meaning c0 + c1·a.
- **[50,25,17]_9**: a one-generator quasi-twisted code with index ℓ = 2, block length m = 25 and twist λ = 6. Generator matrix `[ I_25 | T ]`, where T is the 25×25 λ-twistulant matrix of a polynomial f₂(x) given in the matrix file.
  - Matrix: [`busquedas/50_25_9/matriz_50_25_17.txt`](busquedas/50_25_9/matriz_50_25_17.txt)
  - Magma: [`envio/C_50_25_17_GF9.magma`](envio/C_50_25_17_GF9.magma) · GAP: [`envio/C_50_25_17_GF9.g`](envio/C_50_25_17_GF9.g)
- **[49,24,17]_9**: the [50,25,17] code shortened at coordinate 1.
  - Matrix: [`busquedas/49_24_9/matriz_49_24_17.txt`](busquedas/49_24_9/matriz_49_24_17.txt) · Magma: [`envio/C_49_24_17_GF9.magma`](envio/C_49_24_17_GF9.magma)
- A codeword of weight 17 (so d ≤ 17):
  `1 0 7 0 0 0 0 0 0 0 0 0 0 0 0 0 2 0 0 0 0 0 0 0 0 4 6 3 0 4 2 7 8 1 7 8 0 5 0 0 0 0 0 7 3 0 0 0 1 0`

## How d = 17 was verified
Exact minimum distance (Brouwer–Zimmermann with two disjoint information sets), computed by **three independently written programs**:

| Program | Code | Result | Time | Log |
|---|---|---|---|---|
| Search tool (Rust) | [`busquedas/qtsearch`](busquedas/qtsearch) | d = 17 | 1366 s | [`verificacion_exacta.txt`](busquedas/50_25_9/verificacion_exacta.txt) |
| Verifier (Go) | [`busquedas/verificador_go`](busquedas/verificador_go) | d = 17 | 6935 s | [`verificacion_go.txt`](busquedas/50_25_9/verificacion_go.txt) |
| Refuter (Rust, written without access to the other two) | [`busquedas/50_25_9/refutador/bz`](busquedas/50_25_9/refutador/bz) | d = 17 for [50,25] and for [49,24] | 713 s / 487 s | [`refutador/`](busquedas/50_25_9/refutador) |

Controls: Reed–Solomon codes and random codes checked against exhaustive enumeration; a matrix with one altered entry drops to weight 16; two known codes from codetables.de ([`busquedas/controles`](busquedas/controles)). GAP 4.16.1 + GUAVA 3.21 confirmed rank, membership of the weight-17 word and the shortening (GUAVA's `MinimumDistance` does not finish for this field and size, so it was not used for the distance).

Full reasoning and report of the refuter: [`busquedas/50_25_9/refutacion.md`](busquedas/50_25_9/refutacion.md). Prior-work search: [`busquedas/50_25_9/novedad.md`](busquedas/50_25_9/novedad.md).

### Reproduce
```
cd busquedas/50_25_9/refutador/bz && cargo build --release
# then follow docs/METODO.md, section "Cómo reproducirlo"
```
Exact commands, versions and expected times are in [`docs/METODO.md`](docs/METODO.md) (Spanish). The search itself used a parsed copy of the codetables.de bounds, which is not redistributed here; the verification does not need it.

## AI use
All code in this repository was written and run by AI coding agents — **Claude Opus 5.5** and **Claude Sonnet 5** (Anthropic), working through Claude Code — under the direction of Miquel Gelabert Cifre, who designed the multi-agent system and its rules (independent refutation, prior-work search, no claim without saved code and output), directed the research and reviewed the result. Who did what is recorded in [`docs/IA.md`](docs/IA.md) (Spanish).

Negative results are kept too: the search logs for other cells ([48,24]_9, [52,26]_9, [50,25]_8, [60,20]_8, [60,20]_9) found codes matching, but not beating, the current bounds.

## License
Code: MIT. Data, matrices and documentation: CC BY 4.0. © 2026 Miquel Gelabert Cifre.
