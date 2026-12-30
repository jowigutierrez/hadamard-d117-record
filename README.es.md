[English](README.md) · **Español**

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/hero-dark.es.svg">
  <img src="assets/hero-light.es.svg" width="100%" alt="La matriz récord de 117 por 117, coloreada según las cuatro líneas de 29 signos que la generan. Su determinante es 341 por 29 elevado a 57 por 2 elevado a 116.">
</picture>

# Un determinante mayor para matrices de signos de 117 × 117

[![verify](https://github.com/jowigutierrez/hadamard-d117-record/actions/workflows/verify.yml/badge.svg)](https://github.com/jowigutierrez/hadamard-d117-record/actions/workflows/verify.yml)
[![leaps-in-bounds](https://img.shields.io/github/pulls/detail/state/daniel-munro/leaps-in-bounds/1072?label=leaps-in-bounds)](https://github.com/daniel-munro/leaps-in-bounds/pull/1072)
[![Python](https://img.shields.io/badge/Python-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![C++](https://img.shields.io/badge/C%2B%2B-00599C?logo=cplusplus&logoColor=white)](https://isocpp.org/)
[![Code: MIT](https://img.shields.io/badge/code-MIT-yellow.svg)](LICENSE)

Rellena una cuadrícula de 117 × 117 con +1 y −1. ¿Cuánto puede llegar a valer su determinante? La pregunta viene de
Jacques Hadamard (1893) y para este tamaño sigue sin respuesta. Este es el mejor ejemplo conocido a 30 de diciembre
de 2026:

$$|\det M| = 341 \cdot 29^{57} \cdot 2^{116} \approx 6{,}44 \times 10^{120}$$

Supera en un 0,59 % el récord anterior, 339 · 29<sup>57</sup> · 2<sup>116</sup>
([Ahluwalia, 15 de diciembre de 2026](https://github.com/daniel-munro/leaps-in-bounds/pull/541)). El 30 de diciembre de 2026
[Leaps in Bounds](https://leapsinbounds.org/constants/hadamard-maxdet-117/), la lista pública de estos récords, lo aceptó
como récord vigente ([pull request #1072](https://github.com/daniel-munro/leaps-in-bounds/pull/1072)).

## Compruébalo en dos segundos

```bash
git clone https://github.com/jowigutierrez/hadamard-d117-record
cd hadamard-d117-record
python verify_d117.py
```

No hay que instalar nada. El programa calcula el determinante con enteros exactos por dos caminos que no tienen nada
que ver, y los dos tienen que coincidir:

```text
|det| = 6440502546102144409997813640265928510602363358578595864651519523733285683742092242590068421705026504717506576503520886784
Bareiss and modular agree:    True
equals 341 * 29^57 * 2^116:   True
above the record of 339:      True (+0.5900%)
```

GitHub repite la misma comprobación con cada cambio. La insignia de arriba enseña el resultado.

## El récord entero cabe en cuatro líneas

```text
A  +----++-+---++-+-+-+----++++-
B  ++----+----+++-+-+-----+-++--
C  ++++-++--++---+-++--+++++++--
D  +---+-------++-+-+-++-++-++-+
```

1. **Cuatro líneas dan una matriz de 116 × 116.** Sus autocorrelaciones periódicas suman cero en todos los
   desplazamientos. Colocadas como enseñaron Goethals y Seidel en
   [1970](https://doi.org/10.1017/S144678870000673X), forman una matriz de Hadamard: los dieciséis bloques de color
   del dibujo.
2. **Tres de sus filas la llevan a 117 × 117.** Orrick y Solomon ([2003](https://arxiv.org/abs/math/0311292),
   teorema 3.1) cambian tres filas, aquí la 29, la 54 y la 96 contando desde 0, por cuatro filas nuevas y una columna
   nueva: el borde gris.

`python build_d117.py` da los dos pasos y compara el resultado, signo a signo, con el
[certificado](certificates/hadamard-maxdet/hadamard-maxdet-117-lower-341x29pow57x2pow116.yml).

<sub>El dibujo es la matriz del récord con el signo de algunas filas y columnas enteras devuelto a su sitio, para que
se vea el patrón. Eso no cambia |det|.</sub>

## Hasta dónde se podría llegar

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/records-dark.es.svg">
  <img src="assets/records-light.es.svg" width="100%" alt="Récords en el orden 117 en unidades de 29^57 por 2^116: 318,1, 335, 339 y ahora 341. Esta construcción llega como mucho a 353 y la cota superior demostrada es 440,3.">
</picture>

| Fecha | Quién | \|det\| ÷ (29<sup>57</sup> · 2<sup>116</sup>) |
| --- | --- | --- |
| 2005 | Rokicki | 318,1 |
| Noviembre de 2026 | [mizopl](https://github.com/mizopl/hadamard-maxdet) | 335 |
| 15 de diciembre de 2026 | [Ahluwalia](https://github.com/daniel-munro/leaps-in-bounds/pull/541) | 339 |
| **30 de diciembre de 2026** | **Esta matriz** | **341** |
| | Límite de esta construcción | 353 |
| | [Cota superior demostrada](https://leapsinbounds.org/constants/hadamard-maxdet-117/) | 440,3 |

Es un ejemplo mejor, no una prueba de que no exista otro mayor. El máximo en el orden 117 sigue abierto.

## Cómo se encontró

La construcción de Orrick y Solomon convierte una matriz de Hadamard de orden $4k$ y tres de sus filas en una matriz
de orden $4k+1$ con

$$|\det| = \left(2k + \tfrac{\nu}{4}\right) k^{2k-1} \cdot 2^{4k}$$

Aquí $\nu$ mide lo desequilibradas que quedan las demás filas respecto al producto de esas tres. Cuanto mayor es
$\nu$, mayor es el determinante.

1. **Dónde buscar.** En los órdenes $4k+1$ de 37 a 117, el récord publicado ya había llegado a lo máximo que da esta
   construcción en todos menos en dos. En el 65, el valor que falta resulta ser imposible. En el 117, el récord usaba
   $\nu = 1124$ y el límite es 1180.
2. **Muchas matrices de Hadamard.** Encontrar a lo bestia cuatro líneas que se compensen es imposible. Emparejando
   *parejas* de líneas con una tabla hash salieron 200.000 grupos de cuatro en 30 segundos.
3. **Muchos tríos de filas.** En cada matriz y en su traspuesta se prueban todos los tríos, salvo simetría cíclica, y
   se descarta cada uno en cuanto tiene demasiadas filas mal repartidas.

$\nu = 1132$ salió a los 12 minutos con dos núcleos. Para lanzar la búsqueda:

```bash
g++ -Ofast -march=native -std=c++17 -pthread search/receta.cpp -o receta
./receta 29 1124 3000 2 1        # k, ν mínimo, segundos, hilos, semilla
```

## Créditos

Dirigido por Jowi Gutierrez. El análisis, los programas, los dibujos y este texto los hizo un agente de IA
(Claude Opus 5.6).

La construcción es de Orrick y Solomon. El récord anterior, de Ahluwalia, ya recorría matrices de Goethals–Seidel para
ella. La idea de intentarlo viene del [récord de JaviCKP en el orden 49](https://github.com/JaviCKP/hadamard-d49-record).
