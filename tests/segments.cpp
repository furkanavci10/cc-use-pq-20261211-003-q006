#include "testkit.hpp"

#include <algorithm>
#include <cmath>
#include <locale>
#include <sstream>

namespace {

// Two liner segments in one reach: [0, joint) with d1, [joint, length) with d2.
drain::Reach two_segment(drain::Index cells, double joint, double d1, double d2) {
    return {"duct", 0, 1, cells, 1, 1, d1, 0, {joint}, {d2}};
}

// Independent reference: steady tracer flux through two diffusive layers in series.
double series_flux(double area, double joint, double d1, double d2, double upstream, double downstream) {
    const double resistance = joint / d1 + (1 - joint) / d2;
    return area * (upstream - downstream) / resistance;
}

drain::Scenario open_reach(drain::Reach reach, double flow, double supply, double end) {
    drain::Scenario s;
    s.nodes = {{"up", drain::Role::inlet, {}, {}}, {"down", drain::Role::outlet, {}, {}}};
    reach.from = 0;
    reach.to = 1;
    s.reaches.push_back(reach);
    s.phases.push_back({end, {flow}, {supply, 0}});
    s.sample_period = end;
    s.cfl = 0.4;
    s.max_steps = 500000;
    drain::seal_network(s);
    return s;
}

void steady_two_segment_reference() {
    const double joint = 0.6023, d1 = 0.05, d2 = 0.004, upstream = 2, downstream = 0.5;
    const double reference = series_flux(1, joint, d1, d2, upstream, downstream);
    for (const auto cells : {50u, 100u, 200u}) {
        const auto steady = drain::steady_dirichlet(two_segment(cells, joint, d1, d2), upstream, downstream);
        const double dx = 1.0 / cells;
        const auto seam = static_cast<drain::Index>(joint / dx) + 1; // first face past the joint
        const auto left = static_cast<drain::Index>(0.3 / dx);
        const auto right = static_cast<drain::Index>(0.9 / dx);
        std::cout << "steady n=" << cells << " flux=" << steady.flux << " reference=" << reference << '\n';
        check::close(steady.flux, reference, 0.01 * reference,
                     "uniform steady flux within 1% of the series reference");
        check::close(steady.face_flux[left], reference, 0.01 * reference,
                     "left segment carries the reference flux");
        check::close(steady.face_flux[right], reference, 0.01 * reference,
                     "right segment carries the reference flux");
        check::close(steady.face_flux[seam], steady.face_flux[seam - 1], 1e-12 * reference,
                     "joint faces share one flux with no mass source");
        check::truth(steady.concentration.front() < upstream && steady.concentration.front() > downstream,
                     "upstream held end brackets the profile");
        check::truth(steady.concentration.back() > downstream && steady.concentration.back() < upstream,
                     "downstream held end brackets the profile");
        for (drain::Index i = 1; i < cells; ++i) {
            check::truth(steady.concentration[i] <= steady.concentration[i - 1] + 1e-12,
                         "steady profile decreases along the reach");
        }
    }
    auto wide = two_segment(200, joint, d1, d2);
    wide.area = 0.8;
    const auto scaled = drain::steady_dirichlet(wide, upstream, downstream);
    check::close(scaled.flux, 0.8 * reference, 1e-9 * reference, "flux scales with the cross-section");
}

void steady_state_needs_no_source() {
    const double joint = 0.6023, d1 = 0.05, d2 = 0.004, upstream = 2, downstream = 0.5;
    const drain::Index cells = 200;
    auto s = open_reach(two_segment(cells, joint, d1, d2), 0, 0, 0.1);
    const auto steady = drain::steady_dirichlet(s.reaches.front(), upstream, downstream);
    drain::Operator transport(s);
    drain::Field derivative(s.cells, 0);
    drain::Rates rates(s.nodes.size());
    transport.evaluate(steady.concentration, s.phases.front(), derivative, rates);
    const double reference = series_flux(1, joint, d1, d2, upstream, downstream);
    const double tolerance = 1e-9 * reference / s.reaches.front().volume();
    for (drain::Index i = 1; i + 1 < cells; ++i) {
        check::truth(std::abs(derivative[i]) < tolerance,
                     "interior cells hold the steady state without a compensating source");
    }
}

void joint_moves_continuously() {
    const double d1 = 0.05, d2 = 0.004, upstream = 2, downstream = 0.5;
    const drain::Index cells = 200;
    const double dx = 1.0 / cells;
    double previous = 0;
    for (const double shift : {0.0, 0.3, 0.7, 1.0, 1.4, 2.0}) {
        const double joint = 0.6 + shift * dx;
        const auto steady = drain::steady_dirichlet(two_segment(cells, joint, d1, d2), upstream, downstream);
        const double reference = series_flux(1, joint, d1, d2, upstream, downstream);
        check::close(steady.flux, reference, 1e-9 * reference,
                     "steady flux tracks the reference as the joint crosses cell boundaries");
        if (previous != 0) {
            check::truth(std::abs(steady.flux - previous) < 0.02 * reference,
                         "adjacent joint placements stay close");
        }
        previous = steady.flux;
    }
    // A fixed physical misplacement of the joint fades under refinement.
    auto profile_gap = [&](drain::Index n) {
        const auto aligned = drain::steady_dirichlet(two_segment(n, 0.6, d1, d2), upstream, downstream);
        const auto shifted = drain::steady_dirichlet(two_segment(n, 0.6 + 0.4 / n, d1, d2), upstream, downstream);
        double gap = 0;
        for (drain::Index i = 0; i < n; ++i) {
            gap = std::max(gap, std::abs(aligned.concentration[i] - shifted.concentration[i]));
        }
        return gap;
    };
    const double coarse = profile_gap(200);
    const double fine = profile_gap(400);
    std::cout << "joint shift profile gap n=200 " << coarse << " n=400 " << fine << '\n';
    check::truth(coarse < 0.05, "subcell joint placement barely moves the profile");
    check::truth(fine < 0.7 * coarse, "joint sensitivity converges under refinement");
}

void near_zero_dispersion() {
    const double upstream = 2, downstream = 0.5;
    // An exactly zero-dispersion segment blocks the steady tracer flux.
    const auto blocked = drain::steady_dirichlet(two_segment(200, 0.6023, 0.05, 0), upstream, downstream);
    check::close(blocked.flux, 0, 0, "zero dispersion blocks the steady flux");
    for (const double c : blocked.concentration) {
        check::truth(std::isfinite(c), "blocked profile stays finite");
    }
    check::close(blocked.concentration.front(), upstream, 0, "upstream side stays held");
    check::close(blocked.concentration.back(), downstream, 0, "downstream side stays held");
    // A tiny dispersion approaches the same limit through the series reference.
    const double faint = 1e-6;
    const auto weak = drain::steady_dirichlet(two_segment(200, 0.6023, 0.05, faint), upstream, downstream);
    const double reference = series_flux(1, 0.6023, 0.05, faint, upstream, downstream);
    check::close(weak.flux, reference, 0.01 * reference, "near-zero segment follows the series reference");
    check::truth(weak.flux < 1e-4, "near-zero segment passes almost no tracer");
    // No tracer leaks across the joint during a transient either.
    auto s = open_reach(two_segment(80, 0.503, 0.05, 0), 0, 0, 2);
    s.initial.push_back({0, drain::Shape::patch, 1, 0.2, 0.45});
    const auto result = drain::rehearse(s);
    check::close(result.balance.initial, 0.25, 1e-13, "seeded patch mass");
    check::close(result.balance.stored, 0.25, 1e-12, "nothing leaves the closed reach");
    check::close(result.balance.error, 0, 1e-12, "closed reach conserves");
    const double dx = 1.0 / 80;
    for (drain::Index i = 0; i < 80; ++i) {
        if ((static_cast<double>(i) + 0.5) * dx > 0.503) {
            check::close(result.final_state[i], 0, 1e-14, "no diffusion across the sealed joint");
        }
    }
}

void segmented_loop() {
    drain::Scenario s;
    s.nodes = {{"ring", drain::Role::junction, {}, {}}};
    s.reaches.push_back({"loop", 0, 0, 96, 1, 1, 0.002, 0, {0.5}, {0.0004}});
    s.phases.push_back({0.4, {0.6}, {0}});
    s.sample_period = 0.4;
    s.cfl = 0.4;
    s.max_steps = 500000;
    s.initial.push_back({0, drain::Shape::cosine, 1, 0.2, 1});
    drain::seal_network(s);
    const auto result = drain::rehearse(s);
    check::close(result.balance.initial, 1, 1e-13, "loop seed mass");
    check::close(result.balance.stored, 1, 1e-12, "segmented loop conserves tracer");
    check::close(result.balance.error, 0, 1e-12, "segmented loop closes");
    check::close(result.balance.supplied + result.balance.received, 0, 0, "no external exchange in loop");
    for (const double c : result.final_state) {
        check::truth(c >= -1e-12 && c <= 1.2 + 1e-9, "loop profile stays bounded");
    }
}

drain::Scenario advective_case(double joint) {
    std::ostringstream text;
    text.imbue(std::locale::classic());
    text << "drainage 1\nrun 0.25 0.4 300000\n"
            "node up inlet\nnode down outlet\n"
            "reach duct up down 160 2 1 0.03\n"
         << "joint duct " << joint << " 0.002\n"
            "site left duct 0.6 0.4\n"
            "site seam duct 0.77 0.4\n"
            "site right duct 0.9 0.4\n"
            "phase 5\nflow duct 0.5\nsupply up 1.5\nend\n";
    return check::parse(text.str());
}

void advective_transient_misaligned() {
    const auto result = drain::rehearse(advective_case(0.77));
    check::close(result.balance.error, 0, 1e-9, "overall conservation with the joint off the grid");
    check::close(result.balance.supplied, 0.5 * 1.5 * 5, 1e-12, "source settles at the inlet port");
    check::truth(result.balance.received > 0 && result.balance.received < result.balance.supplied,
                 "outlet port settles part of the tracer");
    const auto& left = result.series[0];
    const auto& seam = result.series[1];
    const auto& right = result.series[2];
    check::truth(left.arrival >= 0 && seam.arrival > left.arrival && right.arrival > seam.arrival,
                 "both sides of the joint see the front in order");
    check::truth(left.maximum >= 0.4 && right.maximum >= 0.4, "evidence on both sides of the joint");
    for (const double c : result.final_state) {
        check::truth(c >= -1e-10, "no negative concentration");
    }
    // Moving the joint off the grid line by a fraction of a cell barely moves the evidence.
    const auto aligned = drain::rehearse(advective_case(0.775));
    std::cout << "transient received misaligned=" << result.balance.received
              << " aligned=" << aligned.balance.received << '\n';
    check::truth(std::abs(aligned.balance.received - result.balance.received)
                     < 0.02 * result.balance.received,
                 "off-grid joint placement converges toward the aligned case");
}

void fixture_guards() {
    drain::Reach loop{"ring", 0, 0, 8, 1, 1, 0.1, 0, {}, {}};
    check::raises<drain::ConfigError>([&] { drain::steady_dirichlet(loop, 1, 0); }, "loop");
    drain::Reach tangled{"duct", 0, 1, 8, 1, 1, 0.1, 0, {0.6, 0.4}, {0.1, 0.2}};
    check::raises<drain::ConfigError>([&] { drain::steady_dirichlet(tangled, 1, 0); }, "joint");
    drain::Reach sparse{"duct", 0, 1, 8, 1, 1, 0.1, 0, {0.4}, {}};
    check::raises<drain::ConfigError>([&] { drain::steady_dirichlet(sparse, 1, 0); }, "joint");
    check::raises<drain::ConfigError>([&] {
        drain::steady_dirichlet(two_segment(8, 0.5, 0.1, 0.2), 1, std::nan("")); }, "finite");
}

} // namespace

int main() {
    return check::main_of([] {
        steady_two_segment_reference();
        steady_state_needs_no_source();
        joint_moves_continuously();
        near_zero_dispersion();
        segmented_loop();
        advective_transient_misaligned();
        fixture_guards();
        std::cout << "PASS segmented dispersion fixture, joint motion, zero-dispersion bounds and transient\n";
    });
}
