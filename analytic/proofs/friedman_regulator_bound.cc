#include "../bounded.h"
#include <fstream>
#include <iostream>
#include <map>
#include <gsl/gsl_sf_psi.h>

struct prime_block {
  const long multiplicity;
  const bounded::ball log_prime;
};

struct parameters {
  const long degree;
  const bounded::ball log_argument;
  const bounded::ball contour;
  const std::vector<prime_block> primes;
};

// The mutable output is required by the FLINT C API; parameters are immutable.
void euler_log(acb_ptr out,const acb_t z,const parameters &p,const slong bits) {
  acb_zero(out);
  acb_t term;
  acb_init(term);
  for (const auto &block:p.primes) {
    acb_mul_arb(term,z,block.log_prime.get(),bits);
    acb_mul_si(term,term,-2,bits); acb_exp(term,term,bits);
    acb_neg(term,term); acb_log1p(term,term,bits);
    acb_mul_si(term,term,block.multiplicity,bits);
    acb_sub(out,out,term,bits);
  }
  acb_clear(term);
}

// Mutable pointers are required by acb_calc's C callback ABI; context is read-only.
int integrand(acb_ptr out,const acb_t t,void *context,const slong order,const slong bits) {
  if (order > 1) return 1;
  const auto &p = *static_cast<const parameters*>(context);
  acb_t z,value,weight;
  acb_init(z); acb_init(value); acb_init(weight);
  acb_mul_onei(z,t);
  arb_add(acb_realref(z),acb_realref(z),p.contour.get(),bits);
  if (!arb_is_positive(acb_realref(z))) {
    acb_indeterminate(out);
    acb_clear(z); acb_clear(value); acb_clear(weight);
    return 0;
  }
  acb_gamma(value,z,bits);
  acb_pow_ui(value,value,p.degree,bits);
  acb_mul_arb(weight,z,p.log_argument.get(),bits);
  acb_neg(weight,weight); acb_exp(weight,weight,bits);
  acb_mul(value,value,weight,bits);
  acb_mul_ui(weight,z,4,bits); acb_sub_ui(weight,weight,1,bits);
  acb_mul(out,value,weight,bits);
  if (!p.primes.empty()) {
    euler_log(weight,z,p,bits); acb_exp(weight,weight,bits);
    acb_mul(out,out,weight,bits);
  }
  acb_clear(z); acb_clear(value); acb_clear(weight);
  return 0;
}

int main(int argc,char **argv) try {
  if (argc < 3 || argc > 8) throw std::runtime_error("usage: friedman_regulator_bound degree discriminant [bits=256 [accepted_primes [maximum=1e9 [bins=512 [principal_ideal_norms]]]]]");
  const long degree = std::stol(argv[1]);
  const slong bits = argc > 3 ? std::stol(argv[3]) : 256;
  if (degree < 2 || degree > 512 || bits < 128 || bits > 4096)
    throw std::runtime_error("invalid degree or precision");
  bounded::ball D(0,bits);
  if (arb_set_str(D.out(),argv[2],bits) || !D.positive()) throw std::runtime_error("invalid discriminant");
  const auto pi = bounded::pi(bits);
  std::vector<prime_block> primes;
  long prime_count = 0;
  if (argc > 4) {
    const long maximum = argc > 5 ? std::stol(argv[5]) : 1000000000;
    const long bins = argc > 6 ? std::stol(argv[6]) : 512;
    if (maximum < 2 || bins < 1 || bins > 100000)
      throw std::runtime_error("invalid prime cutoff or bin count");
    std::ifstream input(argv[4]);
    if (!input) throw std::runtime_error("cannot open prime list");
    struct group { long count=0,minimum=0,maximum=0; };
    std::map<long,group> groups;
    long prime=0,last=0;
    while (input >> prime) {
      if (prime <= last || prime < 2) throw std::runtime_error("invalid sorted prime list");
      last = prime;
      if (prime > maximum) continue;
      auto &group = groups[long(bins*std::log(double(prime))/std::log(double(maximum)))];
      if (!group.count) group.minimum = prime;
      group.maximum = prime; ++group.count; ++prime_count;
    }
    if (!input.eof()) throw std::runtime_error("malformed prime list");
    for (const auto &[index,group]:groups) {
      bounded::ball range(0,bits);
      arb_union(range.out(),bounded::ball(group.minimum,bits).get(),bounded::ball(group.maximum,bits).get(),bits);
      primes.push_back({degree*group.count,bounded::log(range)});
    }
  }
  long ideal_generator_count = 0;
  if (argc > 7) {
    std::ifstream input(argv[7]);
    if (!input) throw std::runtime_error("cannot open principal ideal list");
    long norm=0,multiplicity=0,last=0;
    while (input >> norm) {
      if (!(input >> multiplicity) || norm <= last || norm < 2 || multiplicity < 1 || multiplicity > degree)
        throw std::runtime_error("invalid principal ideal norm or multiplicity");
      // The caller certifies distinct prime ideals with these norms, disjoint
      // from the completely split rational-prime factors supplied above.
      last = norm;
      primes.push_back({multiplicity,bounded::log(bounded::ball(norm,bits))});
      ideal_generator_count += multiplicity;
    }
    if (!input.eof()) throw std::runtime_error("malformed principal ideal list");
  }
  const auto log_argument = degree*bounded::log(pi)-bounded::log(D);
  bounded::ball contour = bounded::ball(1,bits)/3;
  if (!primes.empty()) {
    // This floating point search only chooses the contour. The final contour
    // is an exact rational; every integral and tail is enclosed independently.
    const auto derivative = [&](const double c) {
      double result = gsl_sf_psi(c)-log_argument.upper()/degree;
      for (const auto &block:primes) {
        const double log_p = block.log_prime.upper();
        result -= 2*(double(block.multiplicity)/degree)*log_p/std::expm1(2*c*log_p);
      }
      return result;
    };
    double lower = .26,upper = .9;
    for (int step = 0; step < 50; ++step) {
      const double middle = (lower+upper)/2;
      if (derivative(middle) < 0) lower = middle; else upper = middle;
    }
    contour = bounded::ball(std::lround(1000000*(lower+upper)/2),bits)/1000000;
  }
  parameters p{degree,log_argument,contour,primes};
  acb_t a,b,result;
  acb_init(a); acb_init(b); acb_init(result);
  constexpr long cutoff = 8,k = 8;
  acb_zero(a); acb_set_si(b,cutoff);
  const slong goal = primes.empty() ? bits/3 : 3;
  mag_t tolerance; mag_init(tolerance); mag_set_ui_2exp_si(tolerance,1,-goal);
  acb_calc_integrate_opt_t options; acb_calc_integrate_opt_init(options);
  options->eval_limit = 200000; options->depth_limit = 80;
  // The C integration API requires a void*; the callback never mutates p.
  const int status = acb_calc_integrate(result,integrand,&p,a,b,goal,tolerance,options,bits);
  if (status != ARB_CALC_SUCCESS || !acb_is_finite(result))
    throw std::runtime_error("rigorous Mellin integration failed");
  bounded::ball real(0,bits),gamma(0,bits),power(0,bits),scale(1,bits);
  arb_set(real.out(),acb_realref(result));
  const auto c = p.contour;
  arb_gamma(gamma.out(),(c+k).get(),bits);
  arb_pow_ui(power.out(),gamma.get(),degree,bits);
  bounded::ball decay(0,bits);
  arb_pow_ui(decay.out(),bounded::ball(cutoff,bits).get(),k*degree-2,bits);
  // Recurrence and Euler's integral give |Gamma(c+it)| <= Gamma(c+k)/t^k.
  // For t>=8 and c>=1/4, |4(c+it)-1| <= (4*c+3)*t.
  bounded::ball euler_bound(1,bits);
  if (!primes.empty()) {
    acb_set_arb(a,c.get()); euler_log(result,a,p,bits);
    arb_exp(euler_bound.out(),acb_realref(result),bits);
  }
  const auto tail = bounded::exp((0-c)*p.log_argument)*power*(4*c+3)*euler_bound/
                    (decay*(k*degree-2));
  arb_add_error(real.out(),tail.get());
  arb_mul_2exp_si(scale.out(),scale.get(),degree);
  const auto g = real/(scale*pi);
  std::cout << "degree=" << degree << " bits=" << bits
            << " prime_count=" << prime_count << " ideal_generator_count=" << ideal_generator_count
            << " blocks=" << primes.size()
            << "\ncontour=" << contour.str()
            << "\ng=" << g.str() << "\ntwice_kernel_sum=" << (2*g).str()
            << "\nunnormalized_integral_tail_upper=" << tail.endpoint(true) << '\n' << std::flush;
  mag_clear(tolerance); acb_clear(a); acb_clear(b); acb_clear(result);
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n'; return 1;
}
