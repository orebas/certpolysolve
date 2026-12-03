#include "solve/prepared_piecewise.hpp"
#include "certify/chart_certificate.hpp"
#include "winding_math.hpp"
#include "piecewise_comparison.hpp"
#include <certpolysolve/certpolysolve.hpp>
#include <iostream>
using namespace certpolysolve::detail;
namespace r = reference;
static DensePolynomial polynomial(const std::vector<r::Complex> &roots) {
    DensePolynomial result;
    for(const auto &c:r::from_roots(roots)) {
        Coefficient value;value.real=Number(c.real.str());value.imag=Number(c.imag.str());
        result.coefficients.push_back(std::move(value));
    }
    return result;
}
static std::vector<r::Complex> planted(bool real, bool conjugates) {
    std::vector<r::Complex> roots{{-2},{3}};
    const auto gap=r::power2(-100);
    for(unsigned k=0;k<8;++k) {
        const r::Complex z(1+k*gap,real?r::Rational(0):r::Rational(1));
        roots.push_back(z);
        if(conjugates) roots.emplace_back(z.real,-z.imag);
    }
    return roots;
}
static void check(const std::vector<Root> &proofs,const std::vector<r::Complex> &roots,bool accurate,uint64_t bits,
                  bool complete=false) {
    std::vector<r::Rectangle> boxes;
    uint64_t covered=0;
    for(const auto &proof:proofs) {
        std::array<r::Rational,4> ends;
        for(size_t k=0;k<4;++k) ends[k]=r::dyadic(proof.endpoints[k].mantissa_text(),proof.endpoints[k].exponent_text());
        r::Rectangle box{ends[0],ends[1],ends[2],ends[3],proof.count};
        uint64_t count=0;
        for(const auto &root:roots) count+=(box.real_lower<=root.real && root.real<=box.real_upper &&
            box.imag_lower<=root.imag && root.imag<=box.imag_upper);
        r::require(count==proof.count,"cluster certificate disagrees with exact root count");
        covered+=count;
        if(accurate) r::check_accuracy(box,static_cast<int>(bits));
        boxes.push_back(box);
    }
    r::check_disjoint(boxes);
    if(complete) r::require(covered==roots.size(),"complete answer missed an exact planted root");
}
static cps_options options() {
    cps_options o;o.goal=CPS_ROOT_APPROXIMATION;o.bits=53;o.work_units=1000000;o.work_units_default=false;
    o.max_work_bits=16384;o.deadline=std::chrono::steady_clock::now()+std::chrono::seconds(60);
    return o;
}
int main() {
    certpolysolve::ThreadScope scope;
    try {
        {
            RootModel model;
            acb_one(model.center.value());
            arb_one(model.radius.value());
            acb_poly_set_coeff_si(model.polynomial.value(), 64, 1);
            RealBall tiny;
            arb_set_si(tiny.value(), -1);
            arb_mul_2exp_si(tiny.value(), tiny.value(), -100);
            ComplexBall coefficient, point;
            acb_set_arb(coefficient.value(), tiny.value());
            acb_poly_set_coeff_acb(model.polynomial.value(), 0, coefficient.value());
            acb_one(point.value());
            acb_mul_2exp_si(point.value(), point.value(), -3);
            auto o = options();
            Root proof;
            CertificateJet shared;
            certify_root_model(proof, model, point.value(), o, 256, nullptr, nullptr,
                               nullptr, nullptr, 0, false, nullptr, &shared);
            const auto short_jet = shared.jet;
            r::require(short_jet.size() == 4, "cancellation fixture did not cache its short jet");
            struct Polls { unsigned calls = 0, stop = 3; } polls;
            o.cancel = [](void *data) {
                auto &p = *static_cast<Polls *>(data);
                return static_cast<int>(++p.calls >= p.stop);
            };
            o.cancel_data = &polls;
            r::require(!certify_root_model(proof, model, point.value(), o, 256, nullptr, nullptr,
                nullptr, nullptr, 64, false, nullptr, &shared) && polls.calls == polls.stop,
                "long jet formation did not stop at its inner checkpoint");
            r::require(shared.jet.size() == short_jet.size(), "partial long jet entered the cache");
            for (size_t j = 0; j < short_jet.size(); ++j)
                r::require(acb_equal(shared.jet[j].value(), short_jet[j].value()),
                           "interrupted formation changed the valid cached jet");
            o.cancel = nullptr;
            o.cancel_data = nullptr;
            CertificateJet fresh;
            Root fresh_proof;
            const bool resumed = certify_root_model(proof, model, point.value(), o, 256, nullptr, nullptr,
                nullptr, nullptr, 64, false, nullptr, &shared);
            const bool original = certify_root_model(fresh_proof, model, point.value(), o, 256, nullptr, nullptr,
                nullptr, nullptr, 64, false, nullptr, &fresh);
            r::require(resumed == original && shared.jet.size() == 65 && fresh.jet.size() == 65,
                       "resuming long jet formation changed its result or length");
            for (size_t j = 0; j < fresh.jet.size(); ++j)
                r::require(acb_equal(shared.jet[j].value(), fresh.jet[j].value()),
                           "resuming long jet formation changed a coefficient");
            polls = {};
            o.cancel = [](void *data) {
                auto &p = *static_cast<Polls *>(data);
                return static_cast<int>(++p.calls >= p.stop);
            };
            o.cancel_data = &polls;
            r::require(!certify_root_model(proof, model, point.value(), o, 256, nullptr, nullptr,
                nullptr, nullptr, 64, false, nullptr, &shared) && polls.calls == polls.stop,
                "cached full-jet comparisons did not stop at their inner checkpoint");
        }
        {
            auto o=options();o.goal=CPS_ROOT_ACCURACY;o.bits=120;
            auto a=maintained_piecewise_config();a.regime_exit=false;a.counted_cluster_certificate=false;auto b=a;b.counted_cluster_certificate=true;
            const auto e=r::power2(-48);
            const auto p=polynomial({{1-e},{1+e},{-2,1},{-2,-1}});
            PreparedPiecewiseState original(p,a),enabled(p,b);
            const auto before=original.advance(o),after=enabled.advance(o);
            r::require(before.goal_met && piecewise_comparison::same(before,after) &&
                piecewise_comparison::same(original.statistics(),enabled.statistics()),
                "individual-root query changed answers or counters under the counted-only switch");
        }
        // Independently generated exact coefficients, transformed with outward
        // arithmetic: the full source model has no omitted analytic tail.
        for(bool real : {false,true}) {
            const auto roots=planted(real,false);const auto source=polynomial(roots);auto o=options();
            RootModel model;acb_set_si(model.center.value(),1);
            if(!real) arb_one(acb_imagref(model.center.value()));
            arb_one(model.radius.value());arb_mul_2exp_si(model.radius.value(),model.radius.value(),-2);
            ComplexPolynomial p;
            for(size_t j=0;j<source.coefficients.size();++j) {
                ComplexBall c;source.coefficients[j].enclose(c.value(),512);
                acb_poly_set_coeff_acb(p.value(),static_cast<slong>(j),c.value());
            }
            acb_poly_taylor_shift(model.polynomial.value(),p.value(),model.center.value(),512);
            for(slong j=0;j<acb_poly_length(model.polynomial.value());++j)
                acb_mul_2exp_si(model.polynomial.value()->coeffs+j,model.polynomial.value()->coeffs+j,-2*j);
            ComplexBall zero;Root proof;bool excluded=false;
            r::require(!certify_root_model(proof,model,zero.value(),o,512,nullptr,nullptr,nullptr,nullptr,0,false,nullptr,nullptr,&excluded),
                       "cubic unexpectedly counted eight roots");
            r::require(!excluded,"lower-term exclusion rejected a valid higher count");
            r::require(certify_root_model(proof,model,zero.value(),o,512,nullptr,nullptr,nullptr,nullptr,8) && proof.count==8,
                       "eight-term source certificate did not prove the tight cluster");
            check({proof},roots,true,o.bits);
            auto individual=o;individual.goal=CPS_ROOT_ACCURACY;
            r::require(!certify_root_model(proof,model,zero.value(),individual,512,nullptr,nullptr,nullptr,nullptr,8),
                       "long jet changed the individual-root contract");
            // At the largest offset the source displacement is 1/256 of
            // the real control's half-width. For eight roots, the leading
            // competing term costs at most 8*(sqrt(2)^7)/256 < 0.36.
            for(slong offset : {-68,-66,-64}) {
                ComplexBall point;acb_one(point.value());acb_mul_2exp_si(point.value(),point.value(),offset);
                const bool cubic=certify_root_model(proof,model,point.value(),o,512,nullptr,nullptr,nullptr,nullptr,
                    0,false,nullptr,nullptr,&excluded);
                const bool full=certify_root_model(proof,model,point.value(),o,512,nullptr,nullptr,nullptr,nullptr,8);
                r::require(!cubic && full && proof.count==8 && !excluded,
                           "off-center higher count was excluded or lost");
                check({proof},roots,true,o.bits);
            }
        }
        {
            RootModel model;acb_one(model.center.value());arb_one(model.radius.value());
            acb_poly_set_coeff_si(model.polynomial.value(),0,1);
            acb_poly_set_coeff_si(model.polynomial.value(),1,1);
            acb_poly_set_coeff_si(model.polynomial.value(),8,1);
            Root proof;ComplexBall zero;auto o=options();bool excluded=false;
            r::require(!certify_root_model(proof,model,zero.value(),o,512,nullptr,nullptr,nullptr,nullptr,
                0,false,nullptr,nullptr,&excluded) && excluded,
                "constant-dominated rectangle did not exclude higher counts");
        }
        // F(w)=w^j(1+w^(8-j)) has exactly j roots in a tiny box at zero;
        // its other roots have modulus one. The constant is zero, so only
        // the new lower-term test can exclude higher counts. A deliberately
        // loose source bound prevents the short certificate from succeeding.
        // Common scalar changes must not change this negative evidence.
        for (slong j : {1, 2, 3}) for (slong scale : {-300, 0, 300}) {
            RootModel model;
            acb_one(model.center.value());
            arb_one(model.radius.value());
            ComplexBall coefficient;
            acb_one(coefficient.value());
            acb_mul_2exp_si(coefficient.value(), coefficient.value(), scale);
            acb_poly_set_coeff_acb(model.polynomial.value(), j, coefficient.value());
            acb_poly_set_coeff_acb(model.polynomial.value(), 8, coefficient.value());
            arb_one(model.error.value());
            arb_mul_2exp_si(model.error.value(), model.error.value(), scale);
            Root proof;
            ComplexBall zero;
            bool excluded = false;
            const auto o = options();
            r::require(!certify_root_model(proof, model, zero.value(), o, 512, nullptr,
                nullptr, nullptr, nullptr, 0, false, nullptr, nullptr, &excluded) && excluded,
                "a lower-order term failed to exclude impossible higher counts");
        }
        // A low sufficient order in a large model: at w=1/2,
        // F(w)=2^-200(w-1/2)+(w-1/2)^64. The other 63 roots are at distance
        // 2^(-200/63)>1/16, while the requested box is much smaller. The
        // cubic integral tail obscures the tiny linear term; order 7 suffices.
        // Offset the candidate by 2^-60 so the constant stops the cubic's
        // shrinking loop before that loose tail becomes useful. The root
        // still lies well inside the initial requested box.
        {
            RootModel model;
            acb_one(model.center.value());
            arb_one(model.radius.value());
            ComplexPolynomial unshifted;
            acb_poly_set_coeff_si(unshifted.value(), 64, 1);
            ComplexBall tiny, offset, point;
            acb_one(tiny.value()); acb_mul_2exp_si(tiny.value(), tiny.value(), -200);
            acb_poly_set_coeff_acb(unshifted.value(), 1, tiny.value());
            acb_one(point.value()); acb_mul_2exp_si(point.value(), point.value(), -1);
            acb_neg(offset.value(), point.value());
            acb_poly_taylor_shift(model.polynomial.value(), unshifted.value(), offset.value(), 512);
            ComplexBall displacement;
            acb_one(displacement.value()); acb_mul_2exp_si(displacement.value(), displacement.value(), -60);
            acb_add(point.value(), point.value(), displacement.value(), 512);
            const auto o = options();
            Root proof;
            bool excluded = false;
            CertificateJet jet;
            r::require(!certify_root_model(proof, model, point.value(), o, 512, nullptr,
                nullptr, nullptr, nullptr, 0, false, nullptr, &jet, &excluded) && !excluded,
                "short jet did not expose the low-order retry fixture");
            r::require(certify_root_model(proof, model, point.value(), o, 512, nullptr,
                nullptr, nullptr, nullptr, 7, false, nullptr, &jet, &excluded) && proof.count == 1,
                "small sufficient prefix did not prove the singleton in a degree-64 model");
            const r::Rational center = r::Rational(3)/2;
            for (size_t k = 0; k < 4; ++k) {
                const auto endpoint = r::dyadic(proof.endpoints[k].mantissa_text(), proof.endpoints[k].exponent_text());
                const r::Rational delta = endpoint - (k < 2 ? center : r::Rational(0));
                r::require(delta > -r::power2(-5) && delta < r::power2(-5),
                    "fixture rectangle can reach an exterior root");
            }
            check({proof}, {{center}}, true, o.bits, true);
        }
        // An uncertain constant stays on the full predicate's RHS even if
        // its absolute lower bound is zero. No longer jet at this precision
        // can certify the tiny box; clearing the uncertainty recovers count 8.
        // The original short/full Horner prefix must also agree bit for bit.
        for (slong scale : {-300, 0, 300}) {
            RootModel model;
            acb_one(model.center.value());
            arb_one(model.radius.value());
            ComplexBall leading, uncertain, zero;
            acb_one(leading.value());
            acb_mul_2exp_si(leading.value(), leading.value(), scale);
            arb_add_error_2exp_si(acb_realref(uncertain.value()), scale - 100);
            acb_poly_set_coeff_acb(model.polynomial.value(), 8, leading.value());
            acb_poly_set_coeff_acb(model.polynomial.value(), 0, uncertain.value());
            Root proof;
            CertificateJet short_jet, full_jet;
            bool excluded = false;
            const auto o = options();
            r::require(!certify_root_model(proof, model, zero.value(), o, 512, nullptr,
                nullptr, nullptr, nullptr, 0, false, nullptr, &short_jet, &excluded) && excluded,
                "constant enclosure failed to exclude an impossible full-jet test");
            r::require(!certify_root_model(proof, model, zero.value(), o, 512, nullptr,
                nullptr, nullptr, nullptr, 8, false, nullptr, &full_jet),
                "full jet overcame an unchanged dominating constant enclosure");
            for (size_t j = 0; j < short_jet.jet.size(); ++j)
                r::require(acb_equal(short_jet.jet[j].value(), full_jet.jet[j].value()),
                    "longer Horner jet changed a short prefix enclosure");
            acb_poly_set_coeff_si(model.polynomial.value(), 0, 0);
            r::require(certify_root_model(proof, model, zero.value(), o, 512, nullptr,
                nullptr, nullptr, nullptr, 8) && proof.count == 8,
                "removing the uncertain constant did not recover the exact count");
        }
        for(const auto kind : {0,1,2}) {
            const auto roots=planted(kind==1,kind==2);auto o=options();
            auto config=maintained_piecewise_config();config.regime_exit=false;config.counted_cluster_certificate=true;
            PreparedPiecewiseState state(polynomial(roots),config);
            const auto answer=state.advance(o);check(answer.roots,roots,answer.goal_met,o.bits,answer.complete);
            r::require(answer.goal_met,"counted-certificate end-to-end control did not finish");
            const auto &stats=state.statistics();
            std::cout<<"kind="<<kind<<" attempts="<<stats.cluster_certificate_attempts
                <<" proofs="<<stats.cluster_certificate_proofs<<" rounds="<<stats.rounds<<'\n';
            r::require(stats.cluster_certificate_proofs>0,"counted control did not exercise the retry");
            if(kind==0) {
                PreparedPiecewiseState paused(polynomial(roots),config);auto slice=o;slice.work_units=1;
                cps_result resumed;uint64_t spent=0;
                do {
                    resumed=paused.advance(slice);spent+=resumed.progress.work_units_this_call;
                    check(resumed.roots,roots,resumed.goal_met,o.bits,resumed.complete);
                } while(!resumed.goal_met && resumed.termination==CPS_WORK_LIMIT &&
                        resumed.progress.work_units_this_call && spent<o.work_units && !slice.cancelled());
                resumed.progress.work_units_this_call=spent;
                r::require(piecewise_comparison::same(answer,resumed) &&
                    piecewise_comparison::same(stats,paused.statistics()),
                    "slicing counted certification changed answers or numerical work");
            }
            o.bits=120;o.goal=CPS_ROOT_ACCURACY;o.deadline=std::chrono::steady_clock::now()+std::chrono::seconds(60);
            const auto individual=state.advance(o);check(individual.roots,roots,individual.goal_met,o.bits,individual.complete);
            r::require(individual.goal_met,"counted parent could not refine to individual roots");
            for(const auto &root:individual.roots) r::require(root.count==1,"individual goal retained a cluster");
        }
    } catch(const std::exception &e) {std::cerr<<e.what()<<'\n';return 1;}
}
