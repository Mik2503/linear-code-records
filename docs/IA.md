# Uso de inteligencia artificial en este proyecto

Registro de qué hizo cada sistema de IA, con qué modelo, y qué comprobó una persona. Se mantiene al día durante el trabajo, no se reconstruye al final.

## Persona
- **Miquel Gelabert Cifre**: decide el objetivo (mejorar récords de codetables.de), aprueba cada paso con consecuencias (instalar herramientas, gastar cómputo, cualquier envío) y revisa el resultado final. Nada se envía ni se publica sin su visto bueno al texto concreto.

## Sistema de IA
Todo el trabajo de IA se hizo con **Claude Code** (Anthropic), un entorno en el que un modelo de lenguaje trabaja en el ordenador de Miquel con herramientas: leer y escribir ficheros, ejecutar programas, buscar en la web. Sin API de pago aparte: con la suscripción de Claude de Miquel.

Organización: un agente **coordinador** reparte el trabajo en **subagentes** independientes. Cada subagente recibe un encargo escrito (objetivo, contexto, criterios de «hecho», qué no tocar), trabaja solo y entrega ficheros y un informe. Los subagentes no ven el trabajo de los demás salvo lo que se les pasa por fichero. Esto se usa a propósito: el refutador no ve el proceso del buscador.

### Cómo trabajan estos modelos (resumen)
- Son modelos de lenguaje grandes: generan texto (incluido código) a partir de instrucciones y del contexto que leen. No «calculan» los resultados matemáticos de memoria: escriben programas, los ejecutan en el PC y leen la salida.
- Pueden equivocarse (código con errores, citas inexistentes, conclusiones precipitadas). Por eso ningún resultado se acepta por lo que diga un modelo: solo por la salida de programas deterministas, comprobada por al menos dos programas independientes y por un agente distinto cuyo encargo es intentar romperlo.

### Modelos y papeles
| Papel | Modelo | Qué hizo |
|---|---|---|
| Coordinador | Claude Opus 5.5 (`claude-opus-5-5`) | Planificó, redactó los encargos, eligió objetivos, revisó entregas, llevó el registro y los commits. No escribió el buscador ni verificó por sí mismo |
| Investigación de fuentes | Claude Sonnet 5 | Panorama de listas de problemas abiertos y tablas de récords; estado de codetables.de; análisis de las tablas de GF(7), GF(8), GF(9) y QECC (`investigacion/`) |
| Instalación de herramientas | Claude Sonnet 5 | Instaló GAP 4.16.1 + GUAVA 3.21 desde la fuente oficial y la probó con códigos conocidos (`herramientas/`) |
| Buscador | Claude Opus 5.5 | Escribió el buscador de códigos quasi-twisted en Rust (`busquedas/qtsearch`) y el verificador exacto en Go (`busquedas/verificador_go`), los validó con controles y ejecutó las búsquedas |
| Refutador | Claude Opus 5.5 (agente nuevo) | Intenta romper el resultado con un tercer programa propio y con GAP (`busquedas/50_25_9/refutacion.md`) |
| Bibliográfico | Claude Sonnet 5 | Comprueba que el código no esté ya publicado (`busquedas/50_25_9/novedad.md`) |
| Redactor | Claude Sonnet 5 | Documentación del método (huecos de `docs/METODO.md`) y paquete de envío: ficheros Magma y GAP de la construcción, comprobación cruzada con Python, borrador de correo a Grassl (`envio/`) |

### Herramientas que no son IA
- **GAP 4.16.1** con el paquete **GUAVA 3.21** (software libre de álgebra computacional): comprobación independiente de rango, pertenencia del testigo y acortamiento. La distancia mínima exacta no la comprueba GAP (GUAVA no tiene Brouwer-Zimmermann para GF(9); para este tamaño, `MinimumDistance` no termina): la prueban tres programas propios independientes (Rust, Go y el refutador en Rust).
- Programas propios en **Rust** y **Go** (escritos por IA, revisados por ejecución con controles), y Python para descargar y analizar tablas.
- **codetables.de** (Markus Grassl) como referencia de las cotas vigentes.

## Papel de Miquel Gelabert Cifre
- **Diseñó y montó el sistema de agentes** con el que se hizo este trabajo: los papeles (coordinador, investigación, buscador, refutador, bibliográfico, redactor), qué modelo hace cada uno y sus normas de trabajo: toda afirmación numérica va con su código y su salida guardados; cada resultado debe intentar romperlo un agente independiente que no vio el proceso; hay que buscar trabajo previo antes y después; nada se da por bueno sin verificar y nada se publica ni se envía sin su aprobación.
- **Dirigió la investigación**: tras ver que los problemas de Erdős estaban saturados por otros agentes, pidió buscar problemas abiertos poco atendidos y verificables, aprobó el cambio a las tablas de codetables.de y cada paso con coste (instalación de herramientas, cómputo).
- **Revisó el resultado y la documentación** y aprobó el envío a codetables.de y la publicación de este repositorio.
