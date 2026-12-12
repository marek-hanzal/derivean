#pragma once
#include "world-cut/fn/CarriedCut.hpp"
#include "world-layout/schema/MaterialPatch.hpp"
#include <numeric>

namespace derivean::world {

// Moments in the material frame. Neither the absolute planetary origin nor a
// spatial partition participates in the parallel-axis calculation.
inline bool visitPatchMoments(const MaterialPatch& patch, const auto& visit) {
    if (patch.cut) {
        auto cut = *patch.cut;
        for (const auto* fill : {&patch.fill, &patch.other}) {
            const auto moments = cutMoments(cut, patch.edgeMeters);
            if (!moments || !(moments->volumeCubicMeters > 0.)) {
                return false;
            }
            visit(*fill, addVectors(patch.centerInFrameMeters, moments->centerMeters), *moments);
            cut.inside = !cut.inside;
        }
        return true;
    }
    const auto& bounds = patch.boundsMeters;
    const auto middle = [&](unsigned axis) {
        return std::midpoint(bounds.lower[axis], bounds.upper[axis]);
    };
    const auto moment = [&](unsigned axis) {
        const double length = bounds.upper[axis] - bounds.lower[axis];
        return length * length / 12.;
    };
    CutMoments moments{patch.occupiedCubicMeters, {middle(0), middle(1), middle(2)}};
    moments.inertiaPerKilogram = {
        {{moment(1) + moment(2), 0., 0.}, {0., moment(0) + moment(2), 0.}, {0., 0., moment(0) + moment(1)}}};
    visit(patch.fill, moments.centerMeters, moments);
    return true;
}
} // namespace derivean::world
