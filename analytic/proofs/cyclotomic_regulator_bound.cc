#include "../bounded.h"
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-parameter"
#include <flint/acb_dirichlet.h>
#pragma GCC diagnostic pop
#include <iostream>
#include <map>
#include <numeric>

int main(int argc,char **argv) try {
  if (argc < 2)
    throw std::runtime_error("usage: cyclotomic_regulator_bound m [target=505] [bits=256 [subgroup_generators...]]");
  const long m = std::stol(argv[1]);
  const long target = argc > 2 ? std::stol(argv[2]) : 505;
  const slong bits = argc > 3 ? std::stol(argv[3]) : 256;
  if (m < 3 || m > 10000 || target < 1 || bits < 128 || bits > 4096)
    throw std::runtime_error("invalid conductor, target or precision");
  std::vector<ulong> generators;
  for (int i=4; i<argc; ++i) {
    const long generator = std::stol(argv[i]);
    if (generator < 1 || generator >= m || std::gcd(generator,m) != 1)
      throw std::runtime_error("invalid unit subgroup generator");
    generators.push_back(static_cast<ulong>(generator));
  }
  dirichlet_group_t group;
  if (!dirichlet_group_init(group,m)) throw std::runtime_error("character group initialization failed");
  dirichlet_char_t character;
  dirichlet_char_init(character,group);
  dirichlet_char_one(character,group);
  acb_t product,value,s;
  acb_init(product); acb_init(value); acb_init(s);
  acb_one(product); acb_one(s);
  fmpz_t discriminant;
  fmpz_init(discriminant); fmpz_one(discriminant);
  std::map<ulong,long> conductors;
  long degree = 0;
  for (ulong index = 0; index < dirichlet_group_size(group); ++index) {
    dirichlet_char_index(character,group,index);
    if (dirichlet_parity_char(group,character)) continue;
    if (std::ranges::any_of(generators,[&](const ulong generator) {
      return dirichlet_chi(group,character,generator) != 0;
    })) continue;
    ++degree;
    const auto f = dirichlet_conductor_char(group,character);
    ++conductors[f];
    fmpz_mul_ui(discriminant,discriminant,f);
    if (f == 1) continue;
    dirichlet_group_t primitive_group;
    dirichlet_subgroup_init(primitive_group,group,f);
    dirichlet_char_t primitive;
    dirichlet_char_init(primitive,primitive_group);
    dirichlet_char_lower(primitive,primitive_group,character,group);
    assert(dirichlet_conductor_char(primitive_group,primitive) == f);
    acb_dirichlet_l(value,s,primitive_group,primitive,bits);
    if (!acb_is_finite(value)) throw std::runtime_error("nonfinite L-value");
    acb_mul(product,product,value,bits);
    dirichlet_char_clear(primitive); dirichlet_group_clear(primitive_group);
  }
  assert(degree > 0 && dirichlet_group_size(group) % degree == 0);
  assert(!generators.empty() || 2*degree == static_cast<long>(dirichlet_group_size(group)));
  if (!arb_contains_zero(acb_imagref(product)) || !arb_is_positive(acb_realref(product)))
    throw std::runtime_error("residue is not enclosed as positive real");
  bounded::ball D(0,bits),residue(0,bits),scale(1,bits);
  arb_set_fmpz(D.out(),discriminant);
  arb_set(residue.out(),acb_realref(product));
  arb_mul_2exp_si(scale.out(),scale.get(),degree-1);
  const auto hR = bounded::sqrt(D)*residue/scale;
  const auto required = hR/target;
  const auto generic = bounded::ball(62,bits)/10000*
                       bounded::exp(bounded::ball(738*degree,bits)/1000);
  const auto ratio = required/generic;
  char *digits = fmpz_get_str(nullptr,10,discriminant);
  std::cout << "m=" << m << " degree=" << degree << " bits=" << bits
            << "\ndiscriminant=" << digits << '\n';
  flint_free(digits);
  for (const auto generator:generators) std::cout << "subgroup_generator=" << generator << '\n';
  for (const auto &[f,count]:conductors) std::cout << "conductor " << f << " count " << count << '\n';
  std::cout << "residue=" << residue.str() << "\nhR=" << hR.str()
            << "\nrequired_regulator=" << required.str()
            << "\nfriedman_generic_regulator_lower=" << generic.str()
            << "\nrequired_over_generic=" << ratio.str()
            << "\ngeneric_class_number_upper=" << (hR/generic).str() << '\n' << std::flush;
  fmpz_clear(discriminant); acb_clear(product); acb_clear(value); acb_clear(s);
  dirichlet_char_clear(character); dirichlet_group_clear(group);
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n'; return 1;
}
