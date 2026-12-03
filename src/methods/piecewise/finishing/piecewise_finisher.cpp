// PiecewiseRootState::Impl's source finisher (the class: piecewise_state.hpp): at a batch boundary, owned roots
// refined by Newton steps on the input itself (begin_finishing, advance_finisher, observe_finisher), each finished
// owner marked (mark_finished_owner). Design: docs/piecewise-root-certification.md (the finisher).
#include "methods/piecewise/piecewise_state.hpp"
#include "methods/piecewise/finishing/piecewise_finisher_source.hpp"
#include "core/heuristics.hpp"
#include "core/resource_limits.hpp"
#include <algorithm>
#include <array>
#include <cmath>


namespace certpolysolve::detail {
bool PiecewiseRootState::Impl::owner_finished(size_t id) const {
    return id < accurate_owner.size() && accurate_owner[id];
}
void PiecewiseRootState::Impl::mark_finished_owner(const Root &proof) {
    if (!config.source_finisher || !ownership || proof.count != 1) return;
    StageTimer timer(stats.finisher_ns);
    const auto id = ownership->identifying(proof);
    if (!id) return;
    accurate_owner.resize(std::max(accurate_owner.size(), *id + 1), false);
    accurate_owner[*id] = true;
    unfinished_owners.erase(*id);
}
// PiecewiseRootConfig::finisher_binary64: whether the compensated tier is known to give no certificate for this
// owner where its candidate now is, and the binary64 point nearest a candidate, where the tier
// evaluates.
std::array<double, 2> PiecewiseRootState::Impl::tier_point(size_t candidate) const {
    return {arf_to_binary64(arb_midref(acb_realref(carried[candidate].value())), ARF_RND_NEAR),
            arf_to_binary64(arb_midref(acb_imagref(carried[candidate].value())), ARF_RND_NEAR)};
}
bool PiecewiseRootState::Impl::tier_declined(size_t owner, size_t candidate) const {
    const auto *last = tier_refusals.last_point(owner);
    return last && *last == tier_point(candidate);
}
// What the ball path is taken to cost a root at this precision: the pilot's measured work, or before any pilot the
// least a certificate takes, a Newton step's evaluation of the input and its derivative and the certificate's own
// (the measured work on sqrt(binomial) coefficients of degree 1,000 at 245 bits was 1.09 times that, 20 November
// 2026).
double PiecewiseRootState::Impl::ball_work_a_root() const {
    return marginal_pilot_work > 0 ? marginal_pilot_work :
        piecewise_work_factors.finisher * 4 * static_cast<double>(length) * operation_weight(precision);
}
// A cohort at a batch boundary waits for the round's first certificate (`covered`); the cohort at a round's end
// (PiecewiseRootConfig::finisher_round_end) does not, since a round whose charts isolate every root and certify
// none to the goal, as at 16 model bits on coefficients 1/sqrt(k!), is the one its owners most need it in.
void PiecewiseRootState::Impl::begin_finishing(double next_work, const cps_options &o, bool round_end) {
    if (!config.source_finisher || !ownership || !(next_work > 0) ||
        o.cancelled() || finishing || (!covered && !round_end) || supplied) return;
    StageTimer total_timer(stats.finisher_ns);
    StageTimer admission_timer(stats.finisher_admission_ns);
    const PiecewiseWork work_before = stats.work;
    struct Ledger {
        PiecewiseRootStatistics &stats; const PiecewiseWork &before;
        ~Ledger() { PiecewiseWork spent = stats.work; spent -= before; stats.finishing_work += spent; }
    } ledger{stats, work_before};
    if (failed_finisher_precision == precision && failed_finisher_covered == covered &&
        failed_finisher_improvements == stats.candidate_improvements) return;
    if (finisher_precision != precision) {
        finisher_precision = precision;
        finisher_source.reset();
        pilot_work = marginal_pilot_work = 0;
        tier_asked = false;
        ball_stalled.clear();
        tier_refusals.clear();
    }
    Finishing task;
    task.budget = next_work;
    const double walk_before = stats.work.walk;
    for (auto it = unfinished_owners.begin(); it != unfinished_owners.end();) {
        const size_t id = *it;
        stats.work.walk += 1;
        if (!ownership->active(id) || owner_finished(id)) { it = unfinished_owners.erase(it); continue; }
        ++it;
        const size_t candidate = owner_candidate[id];
        if (candidate < carried.size() && owner_of(candidate) == id &&
            ownership->contains(id, carried[candidate].value())) task.owners.emplace_back(id, candidate);
    }
    if (task.owners.empty()) return;
    // Source preparation is charged once to the pilot's batch, not once
    // per root in its extrapolation. Check its structural
    // storage estimate before copying the owned coefficient representation.
    // Bound the source snapshot, block polynomial/derivative, powers and
    // cached second-derivative magnitudes conservatively per coefficient.
    const size_t complex_values = 4;
    const size_t mantissas = 12;
    const auto coefficient_bytes = resources::add(sizeof(Coefficient) + complex_values * sizeof(acb_struct),
        resources::multiply(static_cast<uint64_t>(precision) / 8 + 1, mantissas));
    if (!resources::storage_fits(resources::multiply(length, coefficient_bytes), o.temporary_bytes)) {
        ++stats.finisher_refusals;
        return;
    }
    task.spent = task.admission = piecewise_work_factors.walk * (stats.work.walk - walk_before);
    if (task.spent >= task.budget) { ++stats.finisher_refusals; return; }
    if (config.finisher_binary64 && tier_asked) {
        // With the compensated tier, once it has answered at this precision, a cohort has two passes
        // (advance_finisher): the tier's, then the ball path's on the owners the tier left. It forms where either
        // has something to do: the tier an owner whose candidate is not where the tier last gave nothing, or the
        // ball path a pass that its estimate admits.
        bool fresh = false;
        size_t ball = 0;
        for (const auto &[id, candidate] : task.owners) {
            fresh = fresh || !tier_declined(id, candidate);
            ball += !(id < ball_stalled.size() && ball_stalled[id]);
        }
        if (!fresh && (!ball || task.spent + ball_work_a_root() * static_cast<double>(ball) > task.budget)) {
            ++stats.finisher_refusals;
            observe_finisher(task, "refused-estimate");
            return;
        }
    } else if (marginal_pilot_work > 0 &&
               task.spent + marginal_pilot_work * static_cast<double>(task.owners.size()) > task.budget) {
        ++stats.finisher_refusals;
        observe_finisher(task, "refused-estimate");
        return;
    }
    task.pass = config.finisher_binary64 ? Finishing::Pass::Tier : Finishing::Pass::Plain;
    finishing = std::move(task);
    ++stats.finisher_attempts;
    observe_finisher(*finishing, "admitted");
}
void PiecewiseRootState::Impl::observe_finisher(const Finishing &task, const char *phase, double step, bool certificate) const {
    if (!config.observe_finisher) return;
    PiecewiseFinisherEvent event;
    event.source = config.diagnostic_source_id;
    event.arithmetic_bits = static_cast<uint64_t>(precision);
    event.covered = covered;
    event.owners = task.owners.size();
    event.position = task.position;
    event.budget = task.budget;
    event.spent = task.spent;
    event.pilot = pilot_work;
    event.preparation = task.preparation;
    event.admission = task.admission;
    event.marginal_pilot = marginal_pilot_work;
    event.step = step;
    event.certificate = certificate;
    config.observe_finisher(event, phase);
}
bool PiecewiseRootState::Impl::admit_source_certificate(PiecewiseSourceCertificate certificate, size_t owner) {
    if (!finisher_source || !certificate.belongs_to(*finisher_source))
        throw std::logic_error("piecewise certificate belongs to another source");
    const Root &proof = certificate.proof();
    if (proof.count != 1 || !ownership->identifies(owner, proof) || index.overlaps(proof, result.roots))
        return false;
    if (covered >= static_cast<uint64_t>(result.degree))
        throw std::logic_error("original-source finisher exceeds input degree");
    index.insert(proof, result.roots.size());
    result.roots.push_back(std::move(certificate).release());
    ++covered;
    ++stats.certificates;
    ++stats.finisher_certificates;
    accurate_owner[owner] = true;
    unfinished_owners.erase(owner);
    if (!guards.insert(ownership->proof(owner), result.roots.back()))
        guards.insert(result.roots.back(), result.roots.back());
    publish_reflection();
    return true;
}
// One step of the cohort. Without the compensated tier (Pass::Plain) a cohort is what it always was: the ball path
// on each owner in turn, the first certificate at a precision the pilot whose work, taken for every owner, admits
// or refuses the cohorts after it.
//
// With the tier (PiecewiseRootConfig::finisher_binary64) a cohort has two passes.
// - The tier's (Pass::Tier): each owner is asked about once, at its candidate; its rectangle is admitted as the
//   ball certificate's is. Where the tier gave nothing for the owner at this very point before
//   the answer is taken as known and nothing is evaluated. An owner without a certificate is left for the second
//   pass.
// - The ball path's (Pass::Ball), on the owners left that it has not failed to move at this precision
//   (ball_stalled), under the rule it always had, all or none: it runs where its work a root (ball_work_a_root),
//   taken for every such owner, is within what the cohort has left, and ends where it makes no progress on an
//   owner. After its first Newton step moved a candidate the tier is asked once more, there: it takes a step and
//   a smaller circle of its own and can prove what the ball certificate at that point did not (20 November 2026,
//   on 19 inputs of the corpus where the tier leaves owners: without that ask the counted work was the same to
//   0.5% more on 16 of them, and 1.0, 2.5 and 5.3% more on three).
// So the tier changes which owners are left to the ball path, and never the rule the ball path runs by. Until the
// tier has answered at this precision (tier_asked: never, for an input it cannot hold or a goal beyond it) no owner
// is left for a second pass: the ball path runs on each owner in the first, in every respect as in Pass::Plain.
//
// An ask that declines costs the pass its look-ahead made with a group's, 4 units a coefficient, and a try made
// alone 20; a ball step, two evaluations of the input at the round's precision, about 133 at 245 bits.
void PiecewiseRootState::Impl::advance_finisher(const cps_options &o) {
    if (!finishing || o.cancelled()) return;
    StageTimer step_timer(stats.finisher_ns);
    const PiecewiseWork ledger_before = stats.work;
    struct Ledger {
        PiecewiseRootStatistics &stats; const PiecewiseWork &before;
        ~Ledger() { PiecewiseWork spent = stats.work; spent -= before; stats.finishing_work += spent; }
    } ledger{stats, ledger_before};
    const double work_before = counted_work(stats.work);
    const double preparation_before = stats.work.finisher_preparation;
    const double tier_before = stats.work.finisher_machine;
    auto &task = *finishing;
    const bool use_ball_windows = config.finisher_ball_overflow_window && round_end_cohort &&
        model_bits == piecewise_initial_model_bits && o.goal == CPS_ROOT_APPROXIMATION && o.bits == 53 && o.absolute_tolerance.zero() &&
        !o.real_only && !o.region.set() && !o.program_lift_factor && !o.staged_goal;
    using Pass = Finishing::Pass;
    bool stop = false, no_progress = false, new_certificate = false, tier_certificate = false;
    const auto step = [&] {
        if (task.position == task.owners.size()) { stop = true; return; }
        const auto [owner, candidate] = task.owners[task.position];
        if (!ownership->active(owner) || owner_of(candidate) != owner || owner_finished(owner)) {
            ++task.position;
            return;
        }
        if (!finisher_source) {
            StageTimer preparation(stats.finisher_preparation_ns);
            finisher_source = std::make_unique<PiecewiseFinisherSource>(
                std::vector<Coefficient>(input.coefficients.begin(),
                    input.coefficients.begin() + static_cast<ptrdiff_t>(length)), stats,
                config.finisher_binary64 && config.finisher_windows,
                config.finisher_preparation_measured ? PiecewiseFinisherSource::measured_preparation_operations :
                                                       PiecewiseFinisherSource::established_preparation_operations,
                config.finisher_jet_order, config.finisher_smaller_rectangle);
        }
        if (task.turn_position != task.position) {
            task.turn_position = task.position;
            task.turns = 0;
        }
        const unsigned turn = task.turns++;
        // A turn that a cancellation stops before the candidate has moved is taken again when the solve goes
        // on: the same turn, so that an owner whose first turn it was is still asked as one, and left for the
        // ball path's pass where the tier declines it.
        const auto cancelled_unmoved = [&] {
            if (!o.cancelled()) return false;
            task.turns = turn;
            return true;
        };
        // The tier: on an owner's first turn of the tier's pass, and on the turn after the ball path's first
        // Newton step (in either pass: in the tier's, the ball path runs on an owner only while the tier has
        // never answered).
        if (task.pass != Pass::Plain && (turn == 1 || (task.pass == Pass::Tier && turn == 0))) {
            if (tier_declined(owner, candidate)) {
                ++stats.finisher_binary64_known;
            } else {
                const CompensatedAhead *ahead = nullptr;
                if (task.pass == Pass::Tier) {
                    if (task.position < task.ahead_first || task.position >= task.ahead_first + task.ahead.size()) {
                        // The next group of owners, looked ahead together and charged then: the first owner alone,
                        // then 4, 16 and heuristics::compensated_ahead_points, so that a cohort its budget stops
                        // has looked ahead at few owners for nothing. An owner that has left the cohort since
                        // costs its evaluation for nothing; its turn skips it as before. One whose answer is
                        // known is not looked at (look_ahead_binary64 makes nothing for the zero point).
                        task.ahead_group = !task.ahead_group ? 1 : task.ahead_group == 1 ? 4 :
                            std::min<size_t>(4 * task.ahead_group, heuristics::compensated_ahead_points);
                        const size_t count = std::min(task.ahead_group, task.owners.size() - task.position);
                        const ComplexBall none;
                        std::vector<acb_srcptr> points(count);
                        for (size_t k = 0; k < count; ++k) {
                            const auto [id, c] = task.owners[task.position + k];
                            points[k] = tier_declined(id, c) ? none.value() : carried[c].value();
                        }
                        task.ahead_first = task.position;
                        finisher_source->look_ahead_binary64(points, o, precision, task.ahead);
                        if (cancelled_unmoved()) return;
                    }
                    ahead = &task.ahead[task.position - task.ahead_first];
                }
                const uint64_t asked_before = stats.finisher_binary64_asked;
                const uint64_t proved_before = stats.finisher_binary64_proved;
                auto binary64 = finisher_source->certify_binary64(carried[candidate].value(), o, precision, ahead);
                if (cancelled_unmoved()) return;
                tier_asked = tier_asked || stats.finisher_binary64_asked != asked_before;
                if (binary64 && admit_source_certificate(std::move(*binary64), owner)) {
                    ++stats.finisher_binary64_certificates;
                    ++task.position;
                    task.last_correction = std::numeric_limits<double>::infinity();
                    new_certificate = tier_certificate = true;
                    return;
                }
                // What the tier itself did not prove here it will not prove here again: remembered at this point.
                // A rectangle it proved that was not admitted is not remembered, since admission depends on the
                // owner's region and on the roots held, which change without the candidate moving.
                if (tier_asked && stats.finisher_binary64_proved == proved_before) {
                    const bool overflow = use_ball_windows &&
                        finisher_source->whole_range_failure(ahead, carried[candidate].value(), precision);
                    if (overflow) ++stats.whole_range_refusals;
                    tier_refusals.remember(owner, tier_point(candidate), overflow);
                }
            }
            if (task.pass == Pass::Tier && turn == 0 && tier_asked) {
                task.left.push_back(task.owners[task.position]);
                ++task.position;
                return;
            }
        }
        // Only replace the current ordinary ball turn. The first successful
        // ball trial remains available to measure the price used for all later
        // admission. A window never counts as that pilot.
        if (use_ball_windows && task.pass == Pass::Ball && turn == 0 && marginal_pilot_work > 0 &&
            tier_refusals.last_overflowed(owner) && tier_declined(owner, candidate)) {
            const double allowance = task.budget - task.spent - ball_work_a_root();
            const auto admit = [&](PiecewiseSourceCertificate proof) {
                return admit_source_certificate(std::move(proof), owner);
            };
            if (finisher_source->try_ball_window(carried[candidate].value(), o, precision, allowance, admit)) {
                ++task.position;
                task.last_correction = std::numeric_limits<double>::infinity();
                new_certificate = tier_certificate = true;
                return;
            }
            if (cancelled_unmoved()) return;
        }
        ComplexBall value, derivative, correction, proposal;
        if (!finisher_source->evaluate(value.value(), derivative.value(), carried[candidate].value(), precision) ||
            acb_contains_zero(derivative.value())) { no_progress = true; return; }
        if (cancelled_unmoved()) return;
        acb_div(correction.value(), value.value(), derivative.value(), precision);
        acb_sub(proposal.value(), carried[candidate].value(), correction.value(), precision);
        acb_get_mid(proposal.value(), proposal.value());
        if (!acb_is_finite(proposal.value()) || !ownership->contains(owner, proposal.value())) {
            no_progress = true;
            return;
        }
        const bool moved = !acb_equal(proposal.value(), carried[candidate].value());
        carried[candidate] = proposal;
        auto certificate = finisher_source->certify(proposal.value(),o,precision);
        if (o.cancelled()) return;
        if (certificate && admit_source_certificate(std::move(*certificate), owner)) {
            ++task.position;
            task.last_correction = std::numeric_limits<double>::infinity();
            new_certificate = true;
            return;
        }
        Magnitude magnitude;
        acb_get_mag(magnitude.value(), correction.value());
        const double level = std::ceil(mag_get_d_log2_approx(magnitude.value()));
        no_progress = !moved || !(level < task.last_correction);
        task.last_correction = level;
    };
    const size_t position_before = task.position;
    step();
    // The ball path's pass made no progress on an owner: the pass ends, as a cohort that makes no progress always
    // did, and the owner is remembered and left out of the passes after (without the tier no cohort forms until a
    // root is certified or a candidate improves; here the tier's pass must go on forming, and the next pass
    // begins at another owner).
    if (no_progress && task.pass == Pass::Ball) {
        const size_t owner = task.owners[task.position].first;
        if (ball_stalled.size() <= owner) ball_stalled.resize(owner + 1, false);
        ball_stalled[owner] = true;
        no_progress = false;
        stop = true;
        ++stats.finisher_ball_stalled;
    }
    const double spent = counted_work(stats.work) - work_before;
    const double prepared = piecewise_work_factors.finisher_preparation *
                            (stats.work.finisher_preparation - preparation_before);
    const double asked = piecewise_work_factors.finisher_machine * (stats.work.finisher_machine - tier_before);
    task.spent += spent;
    task.preparation += prepared;
    task.tier += asked;
    // The ball path's own work on the owner this step was on.
    task.owner_ball += spent - prepared - asked;
    // The pilot is the ball path's first certificate at this precision. A certificate of the tier's is never one:
    // it says nothing of what the ball path costs a root.
    if (new_certificate && !tier_certificate && !(pilot_work > 0)) {
        pilot_work = task.spent;
        // The total pilot remains observable. Only its per-root work is extrapolated; all setup still consumes the
        // actual batch budget. In the ball path's own pass that work is what the ball path spent on this owner:
        // the cohort has by then paid for the tier's passes, and may have for ball steps on owners that the tier
        // then certified where they had moved to.
        const double setup = task.admission + task.preparation + task.tier;
        marginal_pilot_work = task.pass == Pass::Ball && task.owner_ball > 0 ? task.owner_ball :
                              pilot_work > setup ? pilot_work - setup : pilot_work;
        // Keep the pilot's valid certificate even if the extrapolated
        // remaining work loses against completing the suspended model batch.
        if (marginal_pilot_work * static_cast<double>(task.owners.size() - task.position) + task.spent >
            task.budget) { stop = true; ++stats.finisher_refusals; }
        observe_finisher(task, "pilot", spent, new_certificate);
    }
    if (task.position != position_before) task.owner_ball = 0;
    if (no_progress) {
        failed_finisher_precision = precision;
        failed_finisher_covered = covered;
        failed_finisher_improvements = stats.candidate_improvements;
    }
    // The tier's pass is over and has left owners: the ball path's pass, where its estimate admits it.
    if (task.pass == Pass::Tier && task.position == task.owners.size() && !task.left.empty() && !stop &&
        !no_progress && task.spent < task.budget) {
        const size_t left = task.left.size();
        std::erase_if(task.left, [&](const auto &entry) {
            return entry.first < ball_stalled.size() && ball_stalled[entry.first];
        });
        task.pass = Pass::Ball;
        task.owners = std::move(task.left);
        task.left.clear();
        task.position = 0;
        task.turn_position = std::numeric_limits<size_t>::max();
        task.ahead.clear();
        task.ahead_first = task.ahead_group = 0;
        task.last_correction = std::numeric_limits<double>::infinity();
        stats.finisher_ball_passed_over += left - task.owners.size();
        if (!task.owners.empty() &&
            task.spent + ball_work_a_root() * static_cast<double>(task.owners.size()) > task.budget) {
            ++stats.finisher_refusals;
            stats.finisher_ball_passed_over += task.owners.size();
            observe_finisher(task, "ball-refused", spent, new_certificate);
            stop = true;
        } else if (!task.owners.empty()) {
            observe_finisher(task, "ball-pass", spent, new_certificate);
        }
    }
    if (no_progress || stop || task.position == task.owners.size() || task.spent >= task.budget) {
        observe_finisher(task, no_progress ? "no-progress" : stop ? "stopped" :
            task.position == task.owners.size() ? "cohort-finished" : "budget-spent", spent, new_certificate);
        finishing.reset();
    }
}

} // namespace certpolysolve::detail
