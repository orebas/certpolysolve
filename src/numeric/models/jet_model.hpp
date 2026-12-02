#pragma once
// A local model of p made from its own coefficients at one point (input_jet_model): the Taylor polynomial of p of a
// given order about the point, in the coordinate of a disc there, and Taylor's remainder on the disc as the model's
// error. Where a ring's models (piecewise_models.cpp) come from a transform that makes every chart of the ring at
// once from the ring's band, this one is made alone, from every coefficient, for one disc: order + 1 passes over
// the coefficients at the caller's precision, whatever the other charts are. A study's piece
// (PiecewiseRootState::Impl::cluster_jets), with its own test (tests/test_jet_model.cpp).
#include "core/raii.hpp"
#include "numeric/models/root_model.hpp"
#include <optional>
#include <vector>

namespace certpolysolve::detail {
// The model of p(z) = sum_j coefficients[j] z^j on the disc |z - center| <= 2^radius_log2:
//
//     p(center + 2^radius_log2 w) / 2^scale = polynomial(w) + error(w),   |w| <= 1,
//
// with polynomial(w) = sum_{t <= K} (p^(t)(center) / t!) 2^(t radius_log2 - scale) w^t, K = min(order, degree),
// every coefficient a ball that holds its exact value, and |error(w)| <= |w|^(K+1) E <= E. The band is the whole
// polynomial and nothing is divided out (lower_index 0, upper_index the degree, divisor_shift 0), so a count or a
// certificate on this model is one of p itself. `scale` is chosen here, a power of two that brings the largest
// coefficient near one; the centre must be an exact finite point and the radius is a power of two, so that the
// change of coordinate is exact.
//
// What is proved, and how (the derivations are beside the code):
// - the coefficients: Horner's rule with K + 1 accumulators on midpoints, each accumulator's distance from its
//   exact value carried as a disc radius (DiskPolynomialEvaluator's rule for the value and the derivative, for
//   any order);
// - E: Taylor's formula with the integral remainder, |R_K(h)| <= |h|^(K+1) max |p^(K+1)| / (K+1)! on the segment,
//   and the maximum of |p^(K+1)| / (K+1)! on the disc bounded by sum_j C(j, K+1) |a_j| (|center| + radius)^(j-K-1).
//   The remainder vanishes to order K + 1 at w = 0, so by the maximum principle it is at most |w|^(K+1) E inside
//   (taylor_error_order = K + 1 tells root_model_error so).
//
// Throws std::invalid_argument for an inexact or non-finite centre, an order below one or fewer than two
// coefficients. The cost is (K + 1)(degree + 1) complex multiplications and additions at `precision`.
RootModel input_jet_model(ConstComplexBallView coefficients, const acb_t center, slong radius_log2, slong order,
                          slong precision);
// The same model from balls that already hold the Taylor coefficients p^(k)(center) / k!, k = 0 .. K
// (taylor.size() = K + 1, K from one to the degree), however they were computed: the change to the chart's
// coordinate, the scale and the remainder are this function's, and input_jet_model ends in it. For a caller with
// a faster evaluator of the derivatives than Horner's rule a term at a time (the piecewise state's jet source,
// which uses the block evaluator of the source finisher).
RootModel jet_model_from_taylor(ConstComplexBallView coefficients, const acb_t center, slong radius_log2,
                                std::vector<ComplexBall> taylor);

// What the sizes of a model's coefficients say about the roots nearest its centre: a guide for choosing the next
// disc, never a proof. The points (t, log2 |a_t|) have an upper hull (Newton's polygon); between two of its
// vertices t' < t'' lie t'' - t' roots of the model's polynomial of modulus about 2^-(slope of that edge), within a
// factor that depends on how far apart the groups are. The innermost group that stands apart is reported: the first
// vertex k >= 1 whose roots lie inside the unit disc and whose next edge is at least `least_gap_log2` further out
// (in log2 of the modulus).
// - `count`: k, the roots of the model's polynomial nearer the centre than the gap;
// - `radius_log2`: log2 of the modulus of the outermost of them, about (the last edge up to k), at most 0;
// - `gap_log2`: how much further the next roots are, in log2 (infinite where the polygon ends at k);
// - `resolved`: whether every coefficient the answer rests on is known to better than a bit (a ball whose radius
//   is below half its midpoint's size): where it is not, the model's precision is too low to say, and the caller
//   raises it rather than trusting the group;
// - `order_limited`: whether the model's error, taken as one more coefficient of order K + 1, lies on the polygon
//   before the gap: the order is then too low to say.
// Nothing where no such vertex exists (no root of the polynomial stands apart inside the disc).
struct JetGroup {
    slong count = 0;
    double radius_log2 = 0, gap_log2 = 0;
    bool resolved = false, order_limited = false;
};
std::optional<JetGroup> innermost_group(const RootModel &model, double least_gap_log2);
// The centre of the group's roots in the chart's coordinate, to first order: -a_(k-1) / (k a_k), the mean of the
// k roots of the polynomial a_0 + ... + a_k w^k (the roots further out move it by about their share of the
// logarithmic derivative, which the caller's next model, centred there, corrects). Nothing where a_k's ball holds
// zero.
std::optional<ComplexBall> group_centre(const RootModel &model, slong count, slong precision);

// A bounded center proposal in normalized coordinates. Newton on g^(m−1)
// is exact for the mean of a degree-m polynomial in one step. External roots,
// rounding and the source remainder make it only a proposal for a source jet.
// Each returned iterate is strictly in the supplied parent disk.
std::optional<ComplexBall> group_derivative_centre(const RootModel &model, slong count, const RealBall &fraction,
                                                  unsigned max_steps, slong precision, uint64_t &evaluations);

// What to do next with a disc, from its model's innermost group (a guide, as the group is): use this model; or
// make another with more bits (the group's coefficients are not known) or of higher order (the gap rests on the
// model's error); or make another on a disc moved to the group's centre and sized to it. The disc is moved where
// the group's centre is off the disc's by a quarter of the group's apparent radius or more (that radius is then
// mostly the offset), and shrunk where the group lies within 2^small_log2 of the disc: to 2^fill_log2 times the
// group's apparent radius, so that after a move and a shrink the group fills about 2^-fill_log2 of its disc.
// `offset` is the new centre in this model's coordinate (given for Move where the centre moves); `radius_change`
// what to add to the disc's radius_log2 (Move only; it may be positive after a move from the group's edge, and the
// caller keeps the disc within its first one).
enum class JetAdvice { Use, Move, MoreBits, HigherOrder };
struct JetNext {
    JetAdvice advice = JetAdvice::Use;
    std::optional<JetGroup> group;
    std::optional<ComplexBall> offset;
    slong radius_change = 0;
};
JetNext next_jet(const RootModel &model, slong precision, double least_gap_log2, double small_log2, slong fill_log2,
                 bool order_can_grow);
} // namespace certpolysolve::detail
