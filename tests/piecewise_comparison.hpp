#pragma once
// Comparison of all classified numerical counters. Timers are
// deliberately separate; no numerical field is
// dropped merely because the total weighted cost happens to agree.
#include "methods/piecewise/piecewise_roots.hpp"

namespace piecewise_comparison {
namespace d = certpolysolve::detail;
inline bool bookkeeping(uint64_t d::PiecewiseRootStatistics::*field) {
    using S = d::PiecewiseRootStatistics;
    constexpr uint64_t S::*excluded[] = {
        &S::certification_ns, &S::cluster_jet_ns, &S::coefficient_preparation_ns,
        &S::construction_ns, &S::core_proposal_setup_ns, &S::deduplication_ns,
        &S::deflation_ns, &S::diagnostic_ns, &S::fft_execution_ns, &S::fft_fixed_ns,
        &S::fft_setup_ns, &S::final_certificate_ns, &S::finisher_admission_ns,
        &S::finisher_binary64_ns, &S::finisher_ns, &S::finisher_preparation_ns,
        &S::local_count_ns, &S::local_solve_ns, &S::machine_ns, &S::model_assembly_ns,
        &S::ownership_ns, &S::polish_error_bound_ns, &S::polish_evaluation_ns,
        &S::polish_ns, &S::preprocessing_ns,
        &S::seed_certificate_ns, &S::setup_ns, &S::taylor_rows_ns
    };
    return std::find(std::begin(excluded), std::end(excluded), field) != std::end(excluded);
}
template<class Visit> void counters(const d::PiecewiseRootStatistics &s, Visit visit) {
    // combine visits each operation kind; it does not change this source.
    d::PiecewiseWork temporary;
    temporary.combine(s.work, [&](double &, double value) { visit(value); });
    temporary.combine(s.finishing_work, [&](double &, double value) { visit(value); });
    for (const auto field : d::statistics::piecewise_sum_fields)
        if (!bookkeeping(field)) visit(s.*field);
    for (const auto field : d::statistics::piecewise_max_fields) visit(s.*field);
    for (const auto field : d::statistics::piecewise_local_fields) visit(s.*field);
    for (const auto field : d::statistics::chart_sum_fields) visit(s.certificate.*field);
    for (const auto field : d::statistics::chart_local_fields) visit(s.certificate.*field);
    for (const auto field : d::statistics::model_error_sum_fields) visit(s.certificate.model_error.*field);
    for (auto value : s.certificate.round_shortfall_log2) visit(value);
}
inline bool same(const d::PiecewiseRootStatistics &a, const d::PiecewiseRootStatistics &b) {
    bool equal = a.work == b.work && a.finishing_work == b.finishing_work;
    // Keep uint64 counters exact; converting them to double can hide differences.
    for (const auto field : d::statistics::piecewise_sum_fields)
        if (!bookkeeping(field)) equal &= a.*field == b.*field;
    for (const auto field : d::statistics::piecewise_max_fields) equal &= a.*field == b.*field;
    for (const auto field : d::statistics::piecewise_local_fields) equal &= a.*field == b.*field;
    for (const auto field : d::statistics::chart_sum_fields) equal &= a.certificate.*field == b.certificate.*field;
    for (const auto field : d::statistics::chart_local_fields) equal &= a.certificate.*field == b.certificate.*field;
    for (const auto field : d::statistics::model_error_sum_fields)
        equal &= a.certificate.model_error.*field == b.certificate.model_error.*field;
    return equal && a.certificate.round_shortfall_log2 == b.certificate.round_shortfall_log2;
}
inline bool same(const cps_result &a, const cps_result &b) {
    if (a.goal_met != b.goal_met || a.complete != b.complete || a.degree != b.degree ||
        a.termination != b.termination || a.work_bits != b.work_bits || a.goal != b.goal ||
        a.progress.work_units_this_call != b.progress.work_units_this_call ||
        a.statistics_v2.work_units != b.statistics_v2.work_units || a.roots.size() != b.roots.size()) return false;
    for (size_t i = 0; i < a.roots.size(); ++i) {
        const auto &x = a.roots[i], &y = b.roots[i];
        if (!acb_equal(x.box.value(), y.box.value()) || x.count != y.count || x.multiplicity != y.multiplicity ||
            x.realness != y.realness || x.certificate != y.certificate) return false;
        for (size_t k = 0; k < 4; ++k)
            if (!arf_equal(x.endpoints[k].value(), y.endpoints[k].value())) return false;
    }
    return true;
}
} // namespace piecewise_comparison
