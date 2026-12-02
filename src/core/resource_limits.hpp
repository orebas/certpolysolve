#pragma once
#include <flint/flint.h>
#include <algorithm>
#include <climits>
#include <cstdint>
#include <concepts>
#include <limits>
#include <stdexcept>

namespace certpolysolve::detail::resources {
inline constexpr uint64_t unlimited = UINT64_MAX;
// WORD_MAX is FLINT's exact-precision sentinel, not a working precision.
inline constexpr uint64_t precision_max = static_cast<uint64_t>(WORD_MAX) - 1;
// The most working bits a FLINT function that adds its own guard bits is given (_acb_vec_unit_roots, acb_root_ui):
// a quarter of WORD_MAX leaves room for any guard, and no number at even 2^60 bits fits in memory, so refusing above
// it changes no computation that could run. At 2^63 - 2 bits FLINT's precision wrapped negative (29 November 2026).
inline constexpr slong flint_precision_max = WORD_MAX / 4;
// The most bits an exact integer can have here. GMP keeps an integer's size in limbs in an int (mpz_t's _mp_size and
// _mp_alloc), and FLINT's fmpz is a GMP integer past a word, so an integer of more than INT_MAX limbs cannot be formed:
// asking for one ends the process inside GMP or FLINT (an overflow trap, SIGFPE; an abort; or a crash on a wrapped
// size) instead of returning an error. A value that would need one is refused before any of it is formed. Below this,
// an allocation that fails still ends the process inside FLINT, as everywhere (docs/api.md, "FLINT, GMP and the host").
inline constexpr uint64_t representable_integer_bits = static_cast<uint64_t>(INT_MAX) * FLINT_BITS;
inline constexpr uint64_t add(uint64_t a, uint64_t b, uint64_t limit = unlimited) {
    return a > limit || b > limit - a ? limit : a + b;
}
inline constexpr uint64_t multiply(uint64_t a, uint64_t b, uint64_t limit = unlimited) {
    return b && a > limit / b ? limit : a * b;
}
template <std::integral T> uint64_t nonnegative(T value) {
    if constexpr (std::signed_integral<T>)
        if (value < 0) throw std::invalid_argument("negative size or working precision");
    return static_cast<uint64_t>(value);
}
template <std::integral A, std::integral B> slong precision_sum(A a, B b) {
    return static_cast<slong>(add(nonnegative(a), nonnegative(b), precision_max));
}
template <std::integral A, std::integral B> slong precision_product(A a, B b) {
    return static_cast<slong>(multiply(nonnegative(a), nonnegative(b), precision_max));
}
// A precision rounded up to the limbs it occupies: arithmetic at that many bits costs no more.
template <std::integral A> slong whole_limbs(A bits) {
    return precision_product(add(nonnegative(bits), FLINT_BITS - 1, precision_max) / FLINT_BITS, FLINT_BITS);
}
inline bool charge(uint64_t &remaining, uint64_t amount) {
    if (amount > remaining) return false;
    remaining -= amount;
    return true;
}
// Saturated estimates must still be refused at a representability boundary.
inline bool storage_fits(uint64_t estimate, uint64_t allowance) {
    return estimate != unlimited && estimate <= allowance &&
           estimate <= static_cast<uint64_t>(std::numeric_limits<ptrdiff_t>::max());
}
} // namespace certpolysolve::detail::resources
