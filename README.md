**English** · [Español](README.es.md)

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/hero-dark.svg">
  <img src="assets/hero-light.svg" width="100%" alt="The 117 by 117 record matrix, coloured by the four lines of 29 signs that generate it. Its determinant is 341 times 29 to the 57 times 2 to the 116.">
</picture>

# A larger determinant for 117 × 117 sign matrices

[![verify](https://github.com/jowigutierrez/hadamard-d117-record/actions/workflows/verify.yml/badge.svg)](https://github.com/jowigutierrez/hadamard-d117-record/actions/workflows/verify.yml)
[![leaps-in-bounds](https://img.shields.io/github/pulls/detail/state/daniel-munro/leaps-in-bounds/1072?label=leaps-in-bounds)](https://github.com/daniel-munro/leaps-in-bounds/pull/1072)
[![Python](https://img.shields.io/badge/Python-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![C++](https://img.shields.io/badge/C%2B%2B-00599C?logo=cplusplus&logoColor=white)](https://isocpp.org/)
[![Code: MIT](https://img.shields.io/badge/code-MIT-yellow.svg)](LICENSE)

Fill a 117 × 117 grid with +1 and −1. How large can its determinant be? The question goes back to Jacques
Hadamard (1893), and at this size the answer is still unknown. This is the best example known on
30 December 2026:

$$|\det M| = 341 \cdot 29^{57} \cdot 2^{116} \approx 6.44 \times 10^{120}$$

That is 0.59% above the previous record, 339 · 29<sup>57</sup> · 2<sup>116</sup>
([Ahluwalia, 15 December 2026](https://github.com/daniel-munro/leaps-in-bounds/pull/541)). On 30 December 2026
[Leaps in Bounds](https://leapsinbounds.org/constants/hadamard-maxdet-117/), the public list of these bounds, accepted it
as the current record ([pull request #1072](https://github.com/daniel-munro/leaps-in-bounds/pull/1072)).

## Check it in two seconds

```bash
git clone https://github.com/jowigutierrez/hadamard-d117-record
cd hadamard-d117-record
python verify_d117.py
```

Nothing to install. The program computes the determinant with exact integers in two unrelated ways, and they
have to agree:

```text
|det| = 6440502546102144409997813640265928510602363358578595864651519523733285683742092242590068421705026504717506576503520886784
Bareiss and modular agree:    True
equals 341 * 29^57 * 2^116:   True
above the record of 339:      True (+0.5900%)
```

GitHub runs the same check after every change. The badge at the top shows the result.

## The whole record fits in four lines

```text
A  +----++-+---++-+-+-+----++++-
B  ++----+----+++-+-+-----+-++--
C  ++++-++--++---+-++--+++++++--
D  +---+-------++-+-+-++-++-++-+
```

1. **Four lines make a 116 × 116 matrix.** Their periodic autocorrelations add up to zero at every shift. Arranged
   as Goethals and Seidel showed in [1970](https://doi.org/10.1017/S144678870000673X), they give a Hadamard matrix.
   Those are the sixteen coloured blocks in the picture.
2. **Three of its rows make it 117 × 117.** Orrick and Solomon ([2003](https://arxiv.org/abs/math/0311292),
   Theorem 3.1) swap three rows, here 29, 54 and 96 counting from 0, for four new rows and one new column. That is
   the grey edge.

`python build_d117.py` takes both steps and compares the result, sign by sign, with the
[certificate](certificates/hadamard-maxdet/hadamard-maxdet-117-lower-341x29pow57x2pow116.yml).

<sub>The picture is the record matrix with the signs of some whole rows and columns changed back, to show its
pattern. That leaves |det| as it is.</sub>

## How far it could go

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/records-dark.svg">
  <img src="assets/records-light.svg" width="100%" alt="Records at order 117 in units of 29^57 times 2^116: 318.1, 335, 339 and now 341. This construction can reach 353 at most, and the proved upper bound is 440.3.">
</picture>

| Date | Found by | \|det\| ÷ (29<sup>57</sup> · 2<sup>116</sup>) |
| --- | --- | --- |
| 2005 | Rokicki | 318.1 |
| November 2026 | [mizopl](https://github.com/mizopl/hadamard-maxdet) | 335 |
| 15 December 2026 | [Ahluwalia](https://github.com/daniel-munro/leaps-in-bounds/pull/541) | 339 |
| **30 December 2026** | **This matrix** | **341** |
| | Limit of this construction | 353 |
| | [Proved upper bound](https://leapsinbounds.org/constants/hadamard-maxdet-117/) | 440.3 |

This is a better example, not a proof that nothing larger exists. The maximum at order 117 is still open.

## How it was found

Orrick and Solomon's construction turns a Hadamard matrix of order $4k$ and three of its rows into a matrix of
order $4k+1$ with

$$|\det| = \left(2k + \tfrac{\nu}{4}\right) k^{2k-1} \cdot 2^{4k}$$

Here $\nu$ measures how unbalanced the other rows are against the product of those three. The larger $\nu$, the
larger the determinant.

1. **Where to look.** Of the orders $4k+1$ from 37 to 117, the published record had already reached the most this
   construction can give in all but two. At 65 the missing value turns out to be impossible. At 117 the record used
   $\nu = 1124$, and the limit is 1180.
2. **Many Hadamard matrices.** Finding four lines that cancel out by brute force is hopeless. Matching *pairs* of
   lines through a hash table gave 200,000 sets of four in 30 seconds.
3. **Many triples of rows.** In each matrix and its transpose, every triple is tried up to cyclic symmetry, and
   dropped as soon as too many rows are badly unbalanced.

$\nu = 1132$ came up after 12 minutes on two cores. To run the search yourself (the comments are in Spanish):

```bash
g++ -Ofast -march=native -std=c++17 -pthread search/receta.cpp -o receta
./receta 29 1124 3000 2 1        # k, minimum ν, seconds, threads, seed
```

## Credits

Directed by Jowi Gutierrez. The analysis, the programs, the pictures and this text were made by an AI agent
(Claude Opus 5.6).

The construction is Orrick and Solomon's. Ahluwalia's previous record already scanned Goethals–Seidel arrays for it.
The idea of trying came from [JaviCKP's record at order 49](https://github.com/JaviCKP/hadamard-d49-record).
