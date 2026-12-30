/*
LA RECETA: fabrica miles de matrices de Hadamard y busca la que da mejor resultado en el orden siguiente.

Para qué sirve
    Orrick y Solomon demostraron en 2003 que, a partir de una matriz de Hadamard H de orden 4k y tres de
    sus filas, sale una matriz de orden 4k+1 cuyo determinante es
        (2k + v/4) * k^(2k-1) * 2^(4k)
    donde v ("exceso") mide lo desequilibradas que quedan las demás filas respecto a esas tres.
    Más exceso, más determinante. Así que basta con encontrar una H y tres filas con v grande.

Cómo fabrica las H
    Con cuatro listas de k signos (A, B, C, D) que, juntas, "no se parecen a sí mismas" al correrlas de
    sitio. Goethals y Seidel (1970) enseñaron a montar con ellas una matriz de Hadamard de orden 4k.
    Encontrar cuatro listas así a lo bestia es imposible, pero se puede por parejas: se guardan millones
    de parejas (A, B) en una tabla y se busca qué pareja (C, D) las compensa exactamente.

Compilar:  g++ -Ofast -march=native -std=c++17 -pthread hadamard/receta.cpp -o hadamard/receta
Usar:      hadamard/receta k v_mínimo segundos hilos semilla
Escribe "EXCESO v" y la matriz de orden 4k+1 cada vez que supera el mínimo y lo mejor hasta entonces.
Solo para k impar menor de 64.
*/
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <map>
#include <mutex>
#include <random>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>
typedef std::uint64_t u64;
using std::vector;
static int k, n4;             // tamaño de cada lista y de la matriz de Hadamard
static u64 MASC;
struct Lista { u64 b; u64 h; };   // signos (bit 1 = -1) y resumen de su autocorrelación
struct Cuarteto { u64 s[4]; };

static inline u64 rota(u64 x, int d) { d %= k; if (d < 0) d += k; return d ? ((x << d) | (x >> (k - d))) & MASC : x; }
static inline u64 reves(u64 x) { u64 r = 0; for (int i = 0; i < k; i++) if (x >> i & 1) r |= (u64)1 << ((k - i) % k); return r; }  // x[-i]
static inline int paf(u64 x, int d) { return k - 2 * __builtin_popcountll(x ^ rota(x, d)); }

struct Fila { u64 w[4]; };  // una fila de la matriz: cuatro trozos de k signos

// Matriz de Goethals-Seidel. Filas de bloque: [A BR CR DR; -BR A D'R -C'R; -CR -D'R A B'R; -DR C'R -B'R A]
static void montar(const u64* s, vector<Fila>& H) {
    H.assign(n4, {});
    u64 inv[4]; for (int q = 0; q < 4; q++) inv[q] = reves(s[q]);
    for (int i = 0; i < k; i++) {
        // circulante X: fila i, columna j -> x[j-i].  XR: fila i, columna j -> x[-j-i] (la columna se invierte)
        auto circ = [&](u64 x) { return rota(x, i); };
        auto conR = [&](u64 x) { return rota(reves(x), -i); };
        u64 A = s[0], B = s[1], C = s[2], D = s[3], Bt = inv[1], Ct = inv[2], Dt = inv[3];
        H[i] = {{circ(A), conR(B), conR(C), conR(D)}};
        H[k + i] = {{~conR(B) & MASC, circ(A), conR(Dt), ~conR(Ct) & MASC}};
        H[2 * k + i] = {{~conR(C) & MASC, ~conR(Dt) & MASC, circ(A), conR(Bt)}};
        H[3 * k + i] = {{~conR(D) & MASC, conR(Ct), ~conR(Bt) & MASC, circ(A)}};
    }
}
static bool ortogonal(const vector<Fila>& H) {
    for (int i = 0; i < n4; i++) for (int j = 0; j < i; j++) { int c = 0; for (int q = 0; q < 4; q++) c += __builtin_popcountll(H[i].w[q] ^ H[j].w[q]); if (2 * c != n4) return false; }
    return true;
}
static void trasponer(const vector<Fila>& H, vector<Fila>& T) {
    T.assign(n4, {{0, 0, 0, 0}});
    for (int i = 0; i < n4; i++) for (int j = 0; j < n4; j++) if (H[i].w[j / k] >> (j % k) & 1) T[j].w[i / k] |= (u64)1 << (i % k);
}

// Las mismas filas empaquetadas en 2 palabras, para contar deprisa.
struct Pack { alignas(64) u64 a[256], b[256]; };  // las posiciones sobrantes repiten la fila 0
static void empaqueta(const vector<Fila>& H, Pack& P) {
    for (int i = 0; i < n4; i++) {
        unsigned __int128 x = 0; for (int q = 3; q >= 0; q--) x = x << k | H[i].w[q];
        P.a[i] = (u64)x; P.b[i] = (u64)(x >> 64);
    }
    for (int i = n4; i < n4 + 8; i++) P.a[i] = P.a[0], P.b[i] = P.b[0];
}
static inline int exceso(const Pack& P, int i, int j, int l) {
    u64 x = P.a[i] ^ P.a[j] ^ P.a[l], y = P.b[i] ^ P.b[j] ^ P.b[l]; long s = 0;
    for (int r = 0; r < n4; r++) { long c = n4 - 2 * (long)(__builtin_popcountll(P.a[r] ^ x) + __builtin_popcountll(P.b[r] ^ y)); s += c < 0 ? -c : c; }
    return (int)s;
}
// Descarte rápido. En una buena matriz casi todas las filas dan 4 o 12; cada fila que da 20 o más "cuesta"
// exceso. En cuanto un trío acumula demasiadas filas malas, se abandona sin mirar el resto.
// Los topes intermedios son más estrictos: se pierde algún trío bueno a cambio de ir mucho más rápido.
static int topes[4] = {999, 999, 999, 999};
#ifdef __AVX512VPOPCNTDQ__
#include <immintrin.h>
static inline bool prometedor(const Pack& P, u64 x, u64 y) {
    const __m512i vx = _mm512_set1_epi64((long long)x), vy = _mm512_set1_epi64((long long)y);
    const __m512i bajo = _mm512_set1_epi64(n4 / 2 - 9), ancho = _mm512_set1_epi64(18);  // |P| <= 18
    int malas = 0, r = 0;
    for (int tramo = 0; tramo < 4; tramo++) {
        int hasta = tramo == 3 ? n4 : 32 * (tramo + 1);
        for (; r < hasta; r += 8) {
            __m512i c = _mm512_add_epi64(_mm512_popcnt_epi64(_mm512_xor_si512(_mm512_load_si512(&P.a[r]), vx)), _mm512_popcnt_epi64(_mm512_xor_si512(_mm512_load_si512(&P.b[r]), vy)));
            malas += __builtin_popcount(_mm512_cmpgt_epu64_mask(_mm512_sub_epi64(c, bajo), ancho));
        }
        if (malas > topes[tramo]) return false;
        if (r >= n4) break;
    }
    return true;
}
#else
static inline bool prometedor(const Pack& P, u64 x, u64 y) {
    int malas = 0, r = 0;
    for (int tramo = 0; tramo < 4; tramo++) {
        int hasta = tramo == 3 ? n4 : std::min(n4, 32 * (tramo + 1));
        for (; r < hasta; r++) { int c = __builtin_popcountll(P.a[r] ^ x) + __builtin_popcountll(P.b[r] ^ y); malas += c < n4 / 2 - 9 || c > n4 / 2 + 9; }
        if (malas > topes[tramo]) return false;
    }
    return true;
}
#endif
static int mejorTrio(const Pack& P, int* t) {
    int mx = 0; t[0] = 0, t[1] = 1, t[2] = 2;
    for (int b = 0; b < 4; b++) {
        int i = b * k;
        for (int j = i + 1; j < n4; j++) {
            u64 x = P.a[i] ^ P.a[j], y = P.b[i] ^ P.b[j];
            for (int l = j + 1; l < n4; l++) if (prometedor(P, x ^ P.a[l], y ^ P.b[l])) { int v = exceso(P, i, j, l); if (v > mx) mx = v, t[0] = i, t[1] = j, t[2] = l; }
        }
    }
    return mx;
}

// Teorema 3.1 de Orrick y Solomon, deducido a mano: 4k-3 filas de H y 4 filas nuevas, más una columna.
static void escribir(const vector<Fila>& H, const int* t) {
    auto sg = [&](int i, int c) { return H[i].w[c / k] >> (c % k) & 1 ? -1 : 1; };
    vector<int> p(n4), tipo(n4);
    for (int c = 0; c < n4; c++) {
        p[c] = sg(t[0], c) * sg(t[1], c) * sg(t[2], c);
        int x = sg(t[0], c) * p[c], y = sg(t[1], c) * p[c], z = sg(t[2], c) * p[c];
        tipo[c] = x + y + z == 3 ? 0 : x == 1 ? 1 : y == 1 ? 2 : 3;
    }
    for (int i = 0; i < n4; i++) {
        if (i == t[0] || i == t[1] || i == t[2]) continue;
        int s = 0; for (int c = 0; c < n4; c++) s += sg(i, c) * p[c];
        int e = s < 0 ? -1 : 1; for (int c = 0; c < n4; c++) putchar(sg(i, c) * p[c] * e > 0 ? '+' : '-'); puts("-");
    }
    for (int a = 0; a < 4; a++) { for (int c = 0; c < n4; c++) putchar(tipo[c] == a ? '-' : '+'); puts("+"); }
    fflush(stdout);
}

int main(int c, char** v) {
    if (c < 6) { std::cerr << "uso: receta k v_minimo segundos hilos semilla\n"; return 2; }
    k = atoi(v[1]); n4 = 4 * k; MASC = ((u64)1 << k) - 1; int minimo = atoi(v[2]); double seg = atof(v[3]); int hilos = atoi(v[4]); u64 sem = strtoull(v[5], 0, 10);
    if (k < 5 || k > 31 || k % 2 == 0) { std::cerr << "k impar entre 5 y 31\n"; return 2; }
    auto t0 = std::chrono::steady_clock::now(); auto van = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    std::mt19937_64 az(sem); int D = (k - 1) / 2; vector<u64> R(D + 1); for (auto& x : R) x = az();
    vector<vector<double>> cs(k, vector<double>(k)), sn = cs; for (int f = 0; f < k; f++) for (int j = 0; j < k; j++) cs[f][j] = std::cos(2 * M_PI * f * j / k), sn[f][j] = std::sin(2 * M_PI * f * j / k);

    // Sumas posibles: a² + b² + c² + d² = 4k, todas impares
    vector<vector<int>> sumas; for (int a = 1; a * a <= n4; a += 2) for (int b = 1; b <= a; b += 2) for (int d = 1; d <= b; d += 2) for (int e = 1; e <= d; e += 2) if (a * a + b * b + d * d + e * e == n4) sumas.push_back({a, b, d, e});
    std::map<int, vector<Lista>> L; std::map<int, vector<vector<float>>> esp;
    for (auto& s : sumas) for (int x : s) if (!L.count(x)) {
        auto& l = L[x]; auto& e = esp[x]; int menos = (k - x) / 2;
        for (int tr = 0; (int)l.size() < 12000 && tr < 4000000; tr++) {
            u64 b = 0; int q = 0; while (q < menos) { int j = (int)(az() % (u64)k); if (!(b >> j & 1)) b |= (u64)1 << j, q++; }
            vector<float> pw(D); bool ok = true;
            for (int f = 1; f <= D && ok; f++) { double re = 0, im = 0; for (int j = 0; j < k; j++) { double g = b >> j & 1 ? -1 : 1; re += g * cs[f][j]; im += g * sn[f][j]; } pw[f - 1] = (float)(re * re + im * im); ok = pw[f - 1] <= n4 + 1e-3; }
            if (!ok) continue;
            u64 h = 0; for (int d = 1; d <= D; d++) h += R[d] * (u64)(std::int64_t)paf(b, d);
            l.push_back({b, h}); e.push_back(pw);
        }
    }
    auto cabe = [&](int x, int i, int y, int j) { auto &p = esp[x][i], &q = esp[y][j]; for (int f = 0; f < D; f++) if (p[f] + q[f] > n4 + 1e-3) return false; return true; };
    vector<Cuarteto> Q; double tope = std::max(4.0, seg * 0.06);
    for (size_t is = 0; is < sumas.size(); is++) {
        auto& s = sumas[is];
        std::unordered_map<u64, std::pair<int, int>> tabla; tabla.reserve(3000000);
        double lim = van() + tope / (double)sumas.size();
        while (tabla.size() < 2500000 && van() < lim - 0.6 * tope / (double)sumas.size()) for (int z = 0; z < 1000; z++) { int i = (int)(az() % L[s[0]].size()), j = (int)(az() % L[s[1]].size()); if (cabe(s[0], i, s[1], j)) tabla[L[s[0]][i].h + L[s[1]][j].h] = {i, j}; }
        while (van() < lim && Q.size() < 200000) for (int z = 0; z < 1000; z++) {
            int i = (int)(az() % L[s[2]].size()), j = (int)(az() % L[s[3]].size()); if (!cabe(s[2], i, s[3], j)) continue;
            auto it = tabla.find((u64)0 - L[s[2]][i].h - L[s[3]][j].h); if (it == tabla.end()) continue;
            Cuarteto q{{L[s[0]][it->second.first].b, L[s[1]][it->second.second].b, L[s[2]][i].b, L[s[3]][j].b}};
            bool ok = true; for (int d = 1; d <= D && ok; d++) ok = paf(q.s[0], d) + paf(q.s[1], d) + paf(q.s[2], d) + paf(q.s[3], d) == 0;
            if (ok) Q.push_back(q);
        }
    }
    // Cuántas filas malas caben para pasar del mínimo pedido (cada una resta 8 al máximo teórico).
    int y12 = (4 * n4 * k - 16 * (n4 - 3)) / 128, techo = 4 * (n4 - 3 - y12) + 12 * y12, caben = (techo - minimo - 1) / 8;
    if (minimo > 0 && caben >= 0 && caben < 20 && n4 > 96) { topes[0] = std::max(1, caben / 3); topes[1] = std::max(2, caben * 2 / 3); topes[2] = caben; topes[3] = caben + 1; }
    fprintf(stderr, "máximo teórico del exceso: %d · filas malas admitidas: %d\n", techo, caben);
    fprintf(stderr, "cuartetos encontrados: %zu en %.1f s\n", Q.size(), van());
    if (Q.empty()) return 1;
    static const bool TODAS = getenv("TODAS");  // con TODAS=1 escribe todas las que llegan al mínimo, no solo las que mejoran
    std::mutex mu; int mejor = minimo; std::atomic<long> hechas{0}; vector<long> hist(4 * n4 * 4, 0);
    auto hilo = [&](int h) {
        std::mt19937_64 a(sem * 7919 + h + 1); vector<Fila> H, T; Pack* P = new Pack;
        while (van() < seg) {
            const Cuarteto& q = Q[a() % Q.size()]; u64 s[4]; int o[4] = {0, 1, 2, 3}; std::shuffle(o, o + 4, a);
            for (int i = 0; i < 4; i++) { u64 x = rota(q.s[o[i]], (int)(a() % (u64)k)); if (a() & 1) x = reves(x); if (a() & 1) x = ~x & MASC; s[i] = x; }
            montar(s, H);
            if (hechas++ < 3 && !ortogonal(H)) { std::cerr << "la matriz no es de Hadamard: algo va mal\n"; exit(3); }
            for (int lado = 0; lado < 2; lado++) {
                if (lado) { trasponer(H, T); H.swap(T); }
                empaqueta(H, *P); int t[3]; int v = mejorTrio(*P, t);
                std::lock_guard<std::mutex> g(mu); hist[v]++;
                if (v > mejor || (TODAS && v >= minimo)) { mejor = std::max(mejor, v); printf("EXCESO %d T %.1f\n", v, van()); escribir(H, t); }
            }
        }
    };
    vector<std::thread> ts; for (int h = 0; h < hilos; h++) ts.emplace_back(hilo, h); for (auto& q : ts) q.join();
    fprintf(stderr, "matrices probadas: %ld · mejor exceso %d · reparto:", hechas.load(), mejor);
    int z = 0; for (int x = (int)hist.size() - 1; x >= 0 && z < 8; x--) if (hist[x]) fprintf(stderr, " %d:%ld", x, hist[x]), z++;
    fprintf(stderr, "\n");
}
