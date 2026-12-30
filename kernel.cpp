// Arch's local stage evaluator and Spinor-Pfaffian SIMD kernel.
// Compiled freestanding for WebAssembly (-O3 -msimd128).
#include <wasm_simd128.h>

using U = unsigned;
using Wide = unsigned long long;

struct Arg {
  U offset, mask;
  const U* lookup;

  U index(U v) const {
    if (!lookup) return offset + (__builtin_popcount(v & mask) & 1);
    return offset + (lookup[v & 511] ^ lookup[512 + ((v >> 9) & 511)] ^ lookup[1024 + (v >> 18)]);
  }
};

struct Complex {
  double r, i;
  static Complex one() { return {1, 0}; }
  Complex times(Complex z, U) const {
    return {r * z.r - i * z.i, r * z.i + i * z.r};
  }
  Complex plus(Complex z, U) const { return {r + z.r, i + z.i}; }
};

// Four residues in the basis 1, ω, ω², ω³ with ω⁴ = -1.
// With p < 2^30 the largest intermediate is below 7 * 2^60.
struct Ring {
  U a, b, c, d;
  static Ring one() { return {1, 0, 0, 0}; }
  Ring times(Ring z, U p) const {
    const Wide A = a, B = b, C = c, D = d, bias = Wide(3) * p * p;
    return {
      U((bias + A*z.a - B*z.d - C*z.c - D*z.b) % p),
      U((bias + A*z.b + B*z.a - C*z.d - D*z.c) % p),
      U((bias + A*z.c + B*z.b + C*z.a - D*z.d) % p),
      U((A*z.d + B*z.c + C*z.b + D*z.a) % p)
    };
  }
  Ring plus(Ring z, U p) const {
    auto sum = [p](U a, U b) { return a+b < p ? a+b : a+b-p; };
    return {sum(a,z.a), sum(b,z.b), sum(c,z.c), sum(d,z.d)};
  }
};

template<class T> inline T product(const T* values, const Arg* args, U n, U v, U p) {
  if (!n) return T::one();
  T z = values[args[0].index(v)];
  for (U j = 1; j < n; ++j) z = z.times(values[args[j].index(v)], p);
  return z;
}

// F(y) = fixed(y) * sum_t varying(y | (t << inputs)).
template<class T>
inline void stage(T* values, U dest, const Arg* args, U fixed, U varying,
                  U inputs, U local, U p) {
  const U count = 1u << inputs, end = count << local;
  for (U y = 0; y < count; ++y) {
    T total = product(values, args + fixed, varying, y, p);
    for (U v = y + count; v < end; v += count)
      total = total.plus(product(values, args + fixed, varying, v, p), p);
    if (fixed) total = product(values, args, fixed, y, p).times(total, p);
    values[dest + y] = total;
  }
}

extern "C" {
  // Return the largest absolute component for optional binary rescaling.
  double complex_stage(Complex* values, U dest, const Arg* args, U fixed, U varying,
                       U inputs, U local) {
    stage(values, dest, args, fixed, varying, inputs, local, 0);
    double peak = 0;
    for (U i = dest; i < dest + (1u << inputs); ++i) {
      const double a = __builtin_fabs(values[i].r), b = __builtin_fabs(values[i].i);
      if (!(a >= 0 && b >= 0)) return __builtin_inf();
      if (a > peak) peak = a;
      if (b > peak) peak = b;
    }
    return peak;
  }

  void integer_stage(Ring* values, U dest, const Arg* args, U fixed, U varying,
                     U inputs, U local, U p) {
    stage(values, dest, args, fixed, varying, inputs, local, p);
  }
}

static inline int ilogb64(double x) {
  Wide u;
  __builtin_memcpy(&u, &x, 8);
  return int((u >> 52) & 0x7ffULL) - 1023;
}

static inline double pow2_exact(int sh) {
  Wide u = Wide(1023 + sh) << 52;
  double s;
  __builtin_memcpy(&s, &u, 8);
  return s;
}

// L2-resident JB=64 panel-packed 4x4 real upper-triangular DGEMM micro-kernel (12 XMM regs, zero spills):
static void add_upper_panel_dgemm(double* __restrict C, const double* __restrict AT, const double* __restrict B,
                                  double* __restrict BP, int N, int k) {
  constexpr int JB = 64;
  constexpr int IB = 128;
  for (int j0 = 0; j0 < N; j0 += JB) {
    const int jw = (j0 + JB <= N) ? JB : (N - j0);
    for (int t = 0; t < k; ++t) {
      const double* __restrict src = B + Wide(t) * N + j0;
      double* __restrict dst = BP + t * JB;
      for (int jj = 0; jj < jw; ++jj) dst[jj] = src[jj];
    }
    const int iTotalEnd = j0 + jw - 1;
    for (int ib0 = 0; ib0 < iTotalEnd; ib0 += IB) {
      const int iEnd = (ib0 + IB < iTotalEnd) ? (ib0 + IB) : iTotalEnd;
      for (int i = ib0; i < iEnd; i += 4) {
        const int iMax = (i + 4 <= iEnd) ? 4 : (iEnd - i);
        const int jStart = (i + 4 > j0) ? ((i + 4 < j0 + jw) ? (i + 4) : (j0 + jw)) : j0;
        for (int r = 0; r < iMax; ++r) {
          const int ir = i + r;
          const int js = (ir + 1 > j0) ? (ir + 1) : j0;
          if (js >= jStart) continue;
          double* __restrict row = C + Wide(ir) * N;
          const double* __restrict ar = AT + ir * k;
          for (int j = js; j < jStart; ++j) {
            const int jj = j - j0;
            double s = 0.0;
            for (int t = 0; t < k; ++t) s += ar[t] * BP[t * JB + jj];
            row[j] += s;
          }
        }
        if (iMax < 4 || jStart >= j0 + jw) continue;
        double* __restrict r0 = C + Wide(i) * N;
        double* __restrict r1 = C + Wide(i + 1) * N;
        double* __restrict r2 = C + Wide(i + 2) * N;
        double* __restrict r3 = C + Wide(i + 3) * N;
        const double* __restrict a0 = AT + i * k;
        const double* __restrict a1 = AT + (i + 1) * k;
        const double* __restrict a2 = AT + (i + 2) * k;
        const double* __restrict a3 = AT + (i + 3) * k;
        int jj = jStart - j0;
        for (; jj + 3 < jw; jj += 4) {
          v128_t c00 = wasm_f64x2_splat(0.0), c01 = wasm_f64x2_splat(0.0);
          v128_t c10 = wasm_f64x2_splat(0.0), c11 = wasm_f64x2_splat(0.0);
          v128_t c20 = wasm_f64x2_splat(0.0), c21 = wasm_f64x2_splat(0.0);
          v128_t c30 = wasm_f64x2_splat(0.0), c31 = wasm_f64x2_splat(0.0);
          const double* __restrict bp = BP + jj;
          for (int t = 0; t < k; ++t, bp += JB) {
            const v128_t b0 = wasm_v128_load(bp), b1 = wasm_v128_load(bp + 2);
            v128_t va = wasm_f64x2_splat(a0[t]);
            c00 = wasm_f64x2_add(c00, wasm_f64x2_mul(va, b0)); c01 = wasm_f64x2_add(c01, wasm_f64x2_mul(va, b1));
            va = wasm_f64x2_splat(a1[t]);
            c10 = wasm_f64x2_add(c10, wasm_f64x2_mul(va, b0)); c11 = wasm_f64x2_add(c11, wasm_f64x2_mul(va, b1));
            va = wasm_f64x2_splat(a2[t]);
            c20 = wasm_f64x2_add(c20, wasm_f64x2_mul(va, b0)); c21 = wasm_f64x2_add(c21, wasm_f64x2_mul(va, b1));
            va = wasm_f64x2_splat(a3[t]);
            c30 = wasm_f64x2_add(c30, wasm_f64x2_mul(va, b0)); c31 = wasm_f64x2_add(c31, wasm_f64x2_mul(va, b1));
          }
          const int j = j0 + jj;
          wasm_v128_store(r0 + j,     wasm_f64x2_add(wasm_v128_load(r0 + j),     c00));
          wasm_v128_store(r0 + j + 2, wasm_f64x2_add(wasm_v128_load(r0 + j + 2), c01));
          wasm_v128_store(r1 + j,     wasm_f64x2_add(wasm_v128_load(r1 + j),     c10));
          wasm_v128_store(r1 + j + 2, wasm_f64x2_add(wasm_v128_load(r1 + j + 2), c11));
          wasm_v128_store(r2 + j,     wasm_f64x2_add(wasm_v128_load(r2 + j),     c20));
          wasm_v128_store(r2 + j + 2, wasm_f64x2_add(wasm_v128_load(r2 + j + 2), c21));
          wasm_v128_store(r3 + j,     wasm_f64x2_add(wasm_v128_load(r3 + j),     c30));
          wasm_v128_store(r3 + j + 2, wasm_f64x2_add(wasm_v128_load(r3 + j + 2), c31));
        }
        for (; jj < jw; ++jj) {
          const int j = j0 + jj;
          for (int r = 0; r < 4; ++r) {
            const int ir = i + r;
            const double* __restrict ar = AT + ir * k;
            double s = 0.0;
            for (int t = 0; t < k; ++t) s += ar[t] * BP[t * JB + jj];
            C[Wide(ir) * N + j] += s;
          }
        }
      }
    }
  }
}

extern "C" {
  // Reconstruct exact row m of T_current = T_base + sum_{t=0}^{k-1} (X[t]*Y[t]^T - Y[t]*X[t]^T) from upper-triangular T_base:
  void wy_get_row(const double* __restrict Tre, const double* __restrict Tim,
                  const double* __restrict Xr, const double* __restrict Xi,
                  const double* __restrict Yr, const double* __restrict Yi,
                  int N, int k, int m,
                  double* __restrict outR, double* __restrict outI) {
    const Wide mN = Wide(m) * N;
    for (int j = 0; j < m; ++j) {
      const Wide idx = Wide(j) * N + m;
      outR[j] = -Tre[idx];
      outI[j] = -Tim[idx];
    }
    outR[m] = 0.0;
    outI[m] = 0.0;
    for (int j = m + 1; j < N; ++j) {
      outR[j] = Tre[mN + j];
      outI[j] = Tim[mN + j];
    }
    for (int t = 0; t < k; ++t) {
      const Wide tN = Wide(t) * N;
      const double xmr = Xr[tN + m], xmi = Xi[tN + m];
      const double ymr = Yr[tN + m], ymi = Yi[tN + m];
      if (xmr == 0.0 && xmi == 0.0 && ymr == 0.0 && ymi == 0.0) continue;
      const double* __restrict yr = Yr + tN;
      const double* __restrict yi = Yi + tN;
      const double* __restrict xr = Xr + tN;
      const double* __restrict xi = Xi + tN;
      for (int j = 0; j < N; ++j) {
        outR[j] += (xmr * yr[j] - xmi * yi[j]) - (ymr * xr[j] - ymi * xi[j]);
        outI[j] += (xmr * yi[j] + xmi * yr[j]) - (ymr * xi[j] + ymi * xr[j]);
      }
    }
    outR[m] = 0.0;
    outI[m] = 0.0;
  }

  // Decouple mode m from all k buffered rank-2 updates and write newRow into upper-triangular T_base:
  void wy_set_row(double* __restrict Tre, double* __restrict Tim,
                  double* __restrict Xr, double* __restrict Xi,
                  double* __restrict Yr, double* __restrict Yi,
                  int N, int k, int m,
                  const double* __restrict inR, const double* __restrict inI) {
    for (int t = 0; t < k; ++t) {
      const Wide idx = Wide(t) * N + m;
      Xr[idx] = 0.0; Xi[idx] = 0.0;
      Yr[idx] = 0.0; Yi[idx] = 0.0;
    }
    const Wide mN = Wide(m) * N;
    for (int j = 0; j < m; ++j) {
      const Wide idx = Wide(j) * N + m;
      Tre[idx] = -inR[j];
      Tim[idx] = -inI[j];
    }
    Tre[mN + m] = 0.0;
    Tim[mN + m] = 0.0;
    for (int j = m + 1; j < N; ++j) {
      Tre[mN + j] = inR[j];
      Tim[mN + j] = inI[j];
    }
  }

  // Direct sparse upper-triangular rank-2 skew-symmetric update when active support k is small:
  void wy_sparse_skew(double* __restrict Tre, double* __restrict Tim,
                      const double* __restrict xR, const double* __restrict xI,
                      const double* __restrict yR, const double* __restrict yI,
                      const int* __restrict nz, int k, int N) {
    for (int ia = 0; ia < k; ++ia) {
      const int i = nz[ia];
      const double xir = xR[i], xii = xI[i], yir = yR[i], yii = yI[i];
      double* __restrict rowR = Tre + Wide(i) * N;
      double* __restrict rowI = Tim + Wide(i) * N;
      for (int ib = ia + 1; ib < k; ++ib) {
        const int j = nz[ib];
        const double yjr = yR[j], yji = yI[j], xjr = xR[j], xji = xI[j];
        rowR[j] += (xir * yjr - xii * yji) - (yir * xjr - yii * xji);
        rowI[j] += (xir * yji + xii * yjr) - (yir * xji + yii * xjr);
      }
    }
  }

  // Pack k buffered rank-2 pairs (X, Y) of length N into 4k-wide real DGEMM panels and flush into upper-triangular T_base:
  void wy_flush_panel(double* __restrict Tre, double* __restrict Tim,
                      const double* __restrict Xr, const double* __restrict Xi,
                      const double* __restrict Yr, const double* __restrict Yi,
                      double* __restrict ATr, double* __restrict Br,
                      double* __restrict ATi, double* __restrict Bi,
                      double* __restrict BP, int N, int k) {
    if (k <= 0) return;
    const int k4 = 4 * k;
    // Pack Br, Bi [k4 * N] and ATr, ATi [N * k4]:
    for (int t = 0; t < k; ++t) {
      const Wide tN = Wide(t) * N;
      const int c0 = 4 * t, c1 = c0 + 1, c2 = c0 + 2, c3 = c0 + 3;
      double* __restrict br0 = Br + Wide(c0) * N, * __restrict br1 = Br + Wide(c1) * N;
      double* __restrict br2 = Br + Wide(c2) * N, * __restrict br3 = Br + Wide(c3) * N;
      double* __restrict bi0 = Bi + Wide(c0) * N, * __restrict bi1 = Bi + Wide(c1) * N;
      double* __restrict bi2 = Bi + Wide(c2) * N, * __restrict bi3 = Bi + Wide(c3) * N;
      for (int i = 0; i < N; ++i) {
        const double xr = Xr[tN + i], xi = Xi[tN + i], yr = Yr[tN + i], yi = Yi[tN + i];
        // Re: [xr, -xi, -yr, yi] . [yr, yi, xr, xi]
        ATr[Wide(i) * k4 + c0] = xr;  ATr[Wide(i) * k4 + c1] = -xi;
        ATr[Wide(i) * k4 + c2] = -yr; ATr[Wide(i) * k4 + c3] = yi;
        br0[i] = yr; br1[i] = yi; br2[i] = xr; br3[i] = xi;
        // Im: [xr, xi, -yr, -yi] . [yi, yr, xi, xr]
        ATi[Wide(i) * k4 + c0] = xr;  ATi[Wide(i) * k4 + c1] = xi;
        ATi[Wide(i) * k4 + c2] = -yr; ATi[Wide(i) * k4 + c3] = -yi;
        bi0[i] = yi; bi1[i] = yr; bi2[i] = xi; bi3[i] = xr;
      }
    }
    add_upper_panel_dgemm(Tre, ATr, Br, BP, N, k4);
    add_upper_panel_dgemm(Tim, ATi, Bi, BP, N, k4);
  }

  // Exact upper-triangular complex Pfaffian (with partial Schur-complement limitK <= N):
  // Writes [pfRe, pfIm, scaleExp] into outPf[0..2].
  void spinor_pfaffian(double* __restrict Ar, double* __restrict Ai,
                       int* __restrict nzK, int N, int limitK,
                       double* __restrict outPf) {
    if (N == 0 || limitK == 0) { outPf[0] = 1.0; outPf[1] = 0.0; outPf[2] = 0.0; return; }
    if ((N & 1) || (limitK & 1)) { outPf[0] = 0.0; outPf[1] = 0.0; outPf[2] = 0.0; return; }
    double pfRe = 1.0, pfIm = 0.0;
    int scaleExp = 0;
    for (int k = 0; k < limitK; k += 2) {
      const Wide kN = Wide(k) * N;
      const int k1 = k + 1;
      const Wide k1N = Wide(k1) * N;
      int piv = k1;
      double best2 = 0.0;
      for (int p = k1; p < limitK; ++p) {
        const double vr = Ar[kN + p], vi = Ai[kN + p];
        const double m2 = vr * vr + vi * vi;
        if (m2 > best2) { best2 = m2; piv = p; }
      }
      if (best2 < 1e-300) { outPf[0] = 0.0; outPf[1] = 0.0; outPf[2] = 0.0; return; }
      if (piv != k1) {
        pfRe = -pfRe; pfIm = -pfIm;
        const Wide pivN = Wide(piv) * N;
        double tr = Ar[kN + k1]; Ar[kN + k1] = Ar[kN + piv]; Ar[kN + piv] = tr;
        double ti = Ai[kN + k1]; Ai[kN + k1] = Ai[kN + piv]; Ai[kN + piv] = ti;
        Ar[k1N + piv] = -Ar[k1N + piv];
        Ai[k1N + piv] = -Ai[k1N + piv];
        for (int t = k1 + 1; t < piv; ++t) {
          const Wide tN = Wide(t) * N;
          tr = Ar[k1N + t]; Ar[k1N + t] = -Ar[tN + piv]; Ar[tN + piv] = -tr;
          ti = Ai[k1N + t]; Ai[k1N + t] = -Ai[tN + piv]; Ai[tN + piv] = -ti;
        }
        for (int j = piv + 1; j < N; ++j) {
          tr = Ar[k1N + j]; Ar[k1N + j] = Ar[pivN + j]; Ar[pivN + j] = tr;
          ti = Ai[k1N + j]; Ai[k1N + j] = Ai[pivN + j]; Ai[pivN + j] = ti;
        }
      }
      const double pr = Ar[kN + k1], pi = Ai[kN + k1];
      const double nr = pfRe * pr - pfIm * pi, ni = pfRe * pi + pfIm * pr;
      pfRe = nr; pfIm = ni;
      const double ar = __builtin_fabs(pfRe), ai = __builtin_fabs(pfIm);
      const double mag = ar > ai ? ar : ai;
      if (mag > 0.0) {
        const int ex = ilogb64(mag);
        if (ex < -200 || ex > 200) {
          const double sc = pow2_exact(-ex);
          pfRe *= sc; pfIm *= sc; scaleExp += ex;
        }
      }
      const double invD = 1.0 / (pr * pr + pi * pi);
      int cnt = 0;
      for (int j = k + 2; j < N; ++j) {
        if (Ar[kN + j] != 0.0 || Ai[kN + j] != 0.0 || Ar[k1N + j] != 0.0 || Ai[k1N + j] != 0.0) {
          nzK[cnt++] = j;
        }
      }
      const double* __restrict rkR = Ar + kN,   * __restrict rkI = Ai + kN;
      const double* __restrict rk1R = Ar + k1N, * __restrict rk1I = Ai + k1N;
      if (cnt * 2 > (N - k - 2)) {
        // Dense tail: unit-stride SIMD128 elimination!
        for (int ia = 0; ia < cnt; ++ia) {
          const int i = nzK[ia];
          const double aik_r = -rkR[i], aik_i = -rkI[i];
          const double aik1_r = -rk1R[i], aik1_i = -rk1I[i];
          const double q0r = (aik_r * pr + aik_i * pi) * invD, q0i = (aik_i * pr - aik_r * pi) * invD;
          const double q1r = (aik1_r * pr + aik1_i * pi) * invD, q1i = (aik1_i * pr - aik1_r * pi) * invD;
          double* __restrict riR = Ar + Wide(i) * N;
          double* __restrict riI = Ai + Wide(i) * N;
          const v128_t vq0r = wasm_f64x2_splat(q0r), vq0i = wasm_f64x2_splat(q0i);
          const v128_t vq1r = wasm_f64x2_splat(q1r), vq1i = wasm_f64x2_splat(q1i);
          int j = i + 1;
          for (; j + 1 < N; j += 2) {
            const v128_t vk1r = wasm_v128_load(rk1R + j), vk1i = wasm_v128_load(rk1I + j);
            const v128_t vkr  = wasm_v128_load(rkR + j),  vki  = wasm_v128_load(rkI + j);
            const v128_t dr = wasm_f64x2_sub(
              wasm_f64x2_sub(wasm_f64x2_mul(vq0r, vk1r), wasm_f64x2_mul(vq0i, vk1i)),
              wasm_f64x2_sub(wasm_f64x2_mul(vq1r, vkr),  wasm_f64x2_mul(vq1i, vki)));
            const v128_t di = wasm_f64x2_sub(
              wasm_f64x2_add(wasm_f64x2_mul(vq0r, vk1i), wasm_f64x2_mul(vq0i, vk1r)),
              wasm_f64x2_add(wasm_f64x2_mul(vq1r, vki),  wasm_f64x2_mul(vq1i, vkr)));
            wasm_v128_store(riR + j, wasm_f64x2_add(wasm_v128_load(riR + j), dr));
            wasm_v128_store(riI + j, wasm_f64x2_add(wasm_v128_load(riI + j), di));
          }
          for (; j < N; ++j) {
            const double ak1j_r = rk1R[j], ak1j_i = rk1I[j];
            const double akj_r = rkR[j], akj_i = rkI[j];
            riR[j] += (q0r * ak1j_r - q0i * ak1j_i) - (q1r * akj_r - q1i * akj_i);
            riI[j] += (q0r * ak1j_i + q0i * ak1j_r) - (q1r * akj_i + q1i * akj_r);
          }
        }
      } else {
        for (int ia = 0; ia < cnt; ++ia) {
          const int i = nzK[ia];
          const double aik_r = -rkR[i], aik_i = -rkI[i];
          const double aik1_r = -rk1R[i], aik1_i = -rk1I[i];
          const double q0r = (aik_r * pr + aik_i * pi) * invD, q0i = (aik_i * pr - aik_r * pi) * invD;
          const double q1r = (aik1_r * pr + aik1_i * pi) * invD, q1i = (aik1_i * pr - aik1_r * pi) * invD;
          double* __restrict riR = Ar + Wide(i) * N;
          double* __restrict riI = Ai + Wide(i) * N;
          for (int ib = ia + 1; ib < cnt; ++ib) {
            const int j = nzK[ib];
            const double ak1j_r = rk1R[j], ak1j_i = rk1I[j];
            const double akj_r = rkR[j], akj_i = rkI[j];
            riR[j] += (q0r * ak1j_r - q0i * ak1j_i) - (q1r * akj_r - q1i * akj_i);
            riI[j] += (q0r * ak1j_i + q0i * ak1j_r) - (q1r * akj_i + q1i * akj_r);
          }
        }
      }
    }
    outPf[0] = pfRe;
    outPf[1] = pfIm;
    outPf[2] = double(scaleExp);
  }

  // SIMD128 F_2 Heisenberg joint-phase butterfly evaluator:
  // Executes all mLen parity-coupled steps in one native Wasm pass using f64x2 SIMD + hardware i32.popcnt.
  // stepMeta layout per step j (6 x uint32): [test, jump, free, createHalf, consumeHalf, changeSign(0 => +1, 1 => -1)]
  void joint_phase_eval(double* __restrict data,
                        const U* __restrict stepMeta,
                        const double* __restrict stepCos,
                        const double* __restrict stepSinRI,
                        int mLen) {
    data[0] = 1.0;
    data[1] = 0.0;
    const v128_t zero = wasm_f64x2_splat(0.0);
    for (int j = 0; j < mLen; ++j) {
      const U* __restrict meta = stepMeta + j * 6;
      const U test = meta[0];
      const U jump = meta[1];
      const U freeMask = meta[2];
      const Wide createOff = Wide(meta[3]) * 2;
      const Wide consumeOff = Wide(meta[4]) * 2;
      const bool negChange = meta[5] != 0;

      const v128_t vc = wasm_f64x2_splat(stepCos[j]);
      const double re = stepSinRI[j * 2];
      const double im = stepSinRI[j * 2 + 1];
      const v128_t vPosR = wasm_f64x2_splat(re);
      const v128_t vPosZ = wasm_f64x2_make(-im, im);
      const v128_t vNegR = wasm_f64x2_splat(-re);
      const v128_t vNegZ = wasm_f64x2_make(im, -im);

      U i = 0;
      do {
        const Wide u = Wide(i) * 2;
        const Wide v = Wide(i ^ jump) * 2;
        const v128_t a = wasm_v128_load(data + u);
        const v128_t d = wasm_v128_load(data + v);
        const v128_t b = consumeOff ? wasm_v128_load(data + u + consumeOff) : zero;
        const v128_t e = consumeOff ? wasm_v128_load(data + v + consumeOff) : zero;

        const bool odd = (__builtin_popcount(i & test) & 1) != 0;
        const v128_t vr = odd ? vNegR : vPosR;
        const v128_t vz = odd ? vNegZ : vPosZ;

        const v128_t dm = wasm_f64x2_sub(d, e);
        const v128_t dmSwap = wasm_i64x2_shuffle(dm, dm, 1, 0);
        v128_t uRot = wasm_f64x2_add(wasm_f64x2_mul(vr, dm), wasm_f64x2_mul(vz, dmSwap));
        if (negChange) uRot = wasm_f64x2_neg(uRot);

        const v128_t am = wasm_f64x2_sub(a, b);
        const v128_t amSwap = wasm_i64x2_shuffle(am, am, 1, 0);
        const v128_t vRot = wasm_f64x2_add(wasm_f64x2_mul(vr, am), wasm_f64x2_mul(vz, amSwap));

        const v128_t ap = wasm_f64x2_mul(vc, wasm_f64x2_add(a, b));
        const v128_t dp = wasm_f64x2_mul(vc, wasm_f64x2_add(d, e));

        if (createOff) {
          wasm_v128_store(data + u, ap);
          wasm_v128_store(data + v, dp);
          wasm_v128_store(data + u + createOff, uRot);
          wasm_v128_store(data + v + createOff, vRot);
        } else {
          wasm_v128_store(data + u, wasm_f64x2_add(ap, uRot));
          wasm_v128_store(data + v, wasm_f64x2_add(dp, vRot));
        }
        i = (i - freeMask) & freeMask;
      } while (i);
    }
  }
}
