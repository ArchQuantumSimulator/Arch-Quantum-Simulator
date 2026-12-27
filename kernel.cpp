// Arch's local stage evaluator. Compiled freestanding for WebAssembly.
// Inputs are one scalar equation's narrowed XOR maps and coefficient pairs.
// Each call writes only one F(y) stage. The JS driver chooses the memory
// budget, outer parity assignments and (for integer arithmetic) moduli.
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
