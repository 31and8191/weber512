#pragma once

#include <algorithm>
#include <cassert>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>
#include <mpfr.h>
#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <flint/acb.h>
#include <flint/acb_calc.h>
#include <flint/arb_calc.h>

namespace bounded {
// Arb's parallel execution requires thread-safe builds of both dependencies.
// In particular, MPFR decimal formatting uses shared caches when TLS is absent.
inline bool parallel_safe() {
#if FLINT_USES_TLS
  return mpfr_buildopt_tls_p() != 0;
#else
  return false;
#endif
}

inline int arithmetic_threads(const int requested) {
  assert(requested > 0);
  return parallel_safe() ? requested : 1;
}

// FLINT's C API requires mutable output pointers. They are confined to owned
// temporaries here; inputs to project functions are values or const references.
class ball {
  arb_t value;
public:
  const slong bits;
  explicit ball(const long n = 0, const slong precision = 128): bits(precision) {
    arb_init(value);
    arb_set_si(value,n);
  }
  ball(const ball &other): bits(other.bits) { arb_init(value); arb_set(value,other.value); }
  ball(ball &&other) noexcept: bits(other.bits) { arb_init(value); arb_swap(value,other.value); }
  ball &operator=(const ball &other) {
    assert(bits == other.bits);
    arb_set(value,other.value);
    return *this;
  }
  ~ball() { arb_clear(value); }
  arb_ptr out() { return value; }
  arb_srcptr get() const { return value; }
  static ball from_double(const double n, const slong bits) {
    ball result(0,bits); arb_set_d(result.out(),n); return result;
  }
  bool finite() const { return arb_is_finite(value); }
  bool positive() const { return arb_is_positive(value); }
  double upper() const {
    arf_t endpoint; arf_init(endpoint);
    arb_get_ubound_arf(endpoint,value,bits);
    const double result = arf_get_d(endpoint,ARF_RND_CEIL);
    arf_clear(endpoint); return result;
  }
  std::string endpoint(const bool upper) const {
    arf_t endpoint; arf_init(endpoint);
    if (upper) arb_get_ubound_arf(endpoint,value,bits);
    else arb_get_lbound_arf(endpoint,value,bits);
    mpfr_t number; mpfr_init2(number,bits);
    arf_get_mpfr(number,endpoint,upper ? MPFR_RNDU : MPFR_RNDD);
    char text[128];
    mpfr_snprintf(text,sizeof(text),upper ? "%.20RUg" : "%.20RDg",number);
    mpfr_clear(number); arf_clear(endpoint);
    return text;
  }
  std::string str() const { return "["+endpoint(false)+", "+endpoint(true)+"]"; }
};
#define CN_BALL_BINARY(symbol, function) \
inline ball operator symbol(const ball &a, const ball &b) { \
  assert(a.bits == b.bits); ball result(0,a.bits); \
  function(result.out(),a.get(),b.get(),a.bits); return result; \
} \
inline ball operator symbol(const ball &a, const long b) { return a symbol ball(b,a.bits); } \
inline ball operator symbol(const long a, const ball &b) { return ball(a,b.bits) symbol b; }
CN_BALL_BINARY(+,arb_add)
CN_BALL_BINARY(-,arb_sub)
CN_BALL_BINARY(*,arb_mul)
CN_BALL_BINARY(/,arb_div)
#undef CN_BALL_BINARY
#define CN_BALL_UNARY(name, function) \
inline ball name(const ball &a) { ball result(0,a.bits); \
  function(result.out(),a.get(),a.bits); return result; }
CN_BALL_UNARY(exp,arb_exp)
CN_BALL_UNARY(log,arb_log)
CN_BALL_UNARY(sqrt,arb_sqrt)
CN_BALL_UNARY(cosh,arb_cosh)
#undef CN_BALL_UNARY
inline ball abs(const ball &a) {
  ball result(0,a.bits); arb_abs(result.out(),a.get()); return result;
}
inline ball pi(const slong bits) { ball result(0,bits); arb_const_pi(result.out(),bits); return result; }
inline ball euler(const slong bits) { ball result(0,bits); arb_const_euler(result.out(),bits); return result; }

// Enclose [0,u] without assuming a floating-point conversion is exact.
inline ball zero_to(const ball &u) {
  assert(u.positive());
  const ball half = u/2;
  ball result = half;
  arb_add_error(result.out(),half.get());
  return result;
}
}
