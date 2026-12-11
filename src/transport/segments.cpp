#include "drain/engine.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace drain {
namespace {

double harmonic(double a, double b) {
    return a + b == 0 ? 0 : 2 * a * b / (a + b);
}

void check_geometry(const Reach& reach) {
    if (reach.cells < 1 || !std::isfinite(reach.length) || !(reach.length > 0)
        || !std::isfinite(reach.area) || !(reach.area > 0)) {
        throw ConfigError("dispersion segments require a positive reach geometry");
    }
    if (!std::isfinite(reach.dispersion) || reach.dispersion < 0
        || reach.joints.size() != reach.joint_dispersion.size()) {
        throw ConfigError("joint list does not match the segment dispersion list");
    }
    double seam = 0;
    for (Index j = 0; j < reach.joints.size(); ++j) {
        if (!std::isfinite(reach.joints[j]) || !(reach.joints[j] > seam)
            || !(reach.joints[j] < reach.length) || !std::isfinite(reach.joint_dispersion[j])
            || reach.joint_dispersion[j] < 0) {
            throw ConfigError("joint positions must strictly increase inside the reach");
        }
        seam = reach.joints[j];
    }
}

} // namespace

Field cell_dispersion(const Reach& reach) {
    check_geometry(reach);
    Field cells(reach.cells, reach.dispersion);
    if (reach.joints.empty()) {
        return cells;
    }
    const double dx = reach.width();
    // Sub-cell slivers below this share are roundoff, not physical liner.
    const double sliver = 1e-9 * dx;
    for (Index i = 0; i < reach.cells; ++i) {
        const double left = static_cast<double>(i) * dx;
        const double right = left + dx;
        // Series resistance of the segments overlapping this cell.
        double resistance = 0;
        bool blocked = false;
        for (Index seg = 0; seg <= reach.joints.size() && !blocked; ++seg) {
            const double seg_left = seg == 0 ? 0 : reach.joints[seg - 1];
            const double seg_right = seg == reach.joints.size() ? reach.length : reach.joints[seg];
            const double d = seg == 0 ? reach.dispersion : reach.joint_dispersion[seg - 1];
            const double overlap = std::min(right, seg_right) - std::max(left, seg_left);
            if (overlap > sliver) {
                if (d == 0) {
                    blocked = true;
                } else {
                    resistance += overlap / d;
                }
            }
        }
        cells[i] = blocked ? 0 : dx / resistance;
    }
    return cells;
}

Field face_dispersion(const Reach& reach) {
    const Field cell = cell_dispersion(reach);
    Field faces(reach.cells + 1);
    const bool loop = reach.from == reach.to;
    faces[0] = loop ? harmonic(cell.front(), cell.back()) : cell.front();
    for (Index f = 1; f < reach.cells; ++f) {
        faces[f] = harmonic(cell[f - 1], cell[f]);
    }
    faces[reach.cells] = loop ? faces[0] : cell.back();
    return faces;
}

SteadyState steady_dirichlet(const Reach& reach, double upstream, double downstream) {
    if (reach.from == reach.to) {
        throw ConfigError("a closed loop has no ends to hold at fixed concentration");
    }
    if (!std::isfinite(upstream) || !std::isfinite(downstream)) {
        throw ConfigError("held concentrations must be finite");
    }
    const Field faces = face_dispersion(reach);
    const Index n = reach.cells;
    const double dx = reach.width();
    // Face resistances: half a cell at the held ends, one cell width inside.
    Field resistance(n + 1);
    double total = 0;
    Index first_blocked = n + 1;
    for (Index f = 0; f <= n; ++f) {
        const double distance = (f == 0 || f == n) ? dx / 2 : dx;
        if (faces[f] == 0) {
            if (first_blocked > n) {
                first_blocked = f;
            }
            resistance[f] = std::numeric_limits<double>::infinity();
        } else {
            resistance[f] = distance / faces[f];
            total += resistance[f];
        }
    }
    SteadyState steady;
    // A zero-dispersion segment blocks the steady tracer flux entirely; the held
    // difference then localizes at the first blocked face.
    steady.flux = first_blocked <= n ? 0
        : reach.area * (upstream - downstream) / total;
    steady.face_flux.assign(n + 1, steady.flux);
    steady.concentration.resize(n);
    double value = upstream;
    for (Index i = 0; i < n; ++i) {
        if (first_blocked <= n) {
            value = i < first_blocked ? upstream : downstream;
        } else {
            value -= steady.flux / reach.area * resistance[i];
        }
        steady.concentration[i] = value;
    }
    return steady;
}

} // namespace drain
