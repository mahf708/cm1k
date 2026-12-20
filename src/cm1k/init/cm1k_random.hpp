#ifndef CM1K_RANDOM_HPP
#define CM1K_RANDOM_HPP

#include "share/cm1k_types.hpp"

#include <array>
#include <cstdint>

namespace cm1k {

// The sequence that the Fortran's random_number gives after init3d.F has set
// its fixed seed, when compiled with gfortran (xoshiro256**, gfortran 7 and
// later; other compilers have other generators). init3d.F draws the numbers
// of the whole domain on every rank; skip() reaches any position in the
// sequence at a cost that does not depend on the distance, so each rank draws
// only its own.
class FortranRandom {
public:
  // Seeded as in init3d.F. member = 1, 2, ...: as oracle/cm1seed.patch does for
  // CM1_SEED_MEMBER, for ensembles; 0: the stock model.
  explicit FortranRandom(int member = 0);
  std::uint64_t next_bits();
  Real next();                        // random_number(rand): 0 <= rand < 1
  std::uint64_t position() const { return m_pos; }   // numbers drawn so far

  // A jump of fixed length, as a 256 x 256 matrix over GF(2) (the state
  // update is linear). Costs about 0.1 ms per bit of `n` to build and well
  // under a microsecond to apply.
  class Jump {
  public:
    explicit Jump(std::uint64_t n);
  private:
    friend class FortranRandom;
    std::uint64_t m_n;
    std::array<std::array<std::uint64_t, 4>, 256> m_col;   // image of each state bit
  };
  void skip(const Jump& j);
  void skip(std::uint64_t n) { if (n > 0) skip(Jump(n)); }

private:
  std::array<std::uint64_t, 4> m_s{};
  std::uint64_t m_pos = 0;
};

} // namespace cm1k

#endif
