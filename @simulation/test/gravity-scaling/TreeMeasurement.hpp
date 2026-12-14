#pragma once
#include "gravity-scaling/StudyTiming.hpp"
#include "gravity-tree/fn/IntegrateGravityTree.hpp"

namespace derivean::simulation::test::gravityScaling {
using gravity::GravityMethod;

inline GravityMechanics measureMethod(const gravity::GravityView& field, GravityMethod method, bool deformed) {
    const bool direct = method == GravityMethod::Direct;
    gravity::GravityStatistics statistics{};
    auto mechanics = measure(direct ? "direct" : "automatic", 1, [&] {
        return checked(gravity::integrateGravityTree(field, method, statistics));
    });
    std::cout << "selfInteractions=" << statistics.selfInteractions << " directPairs=" << statistics.directPairs
              << " mutualInteractions=" << statistics.mutualInteractions
              << " representedPairs=" << statistics.representedPairs
              << " reusedInteractions=" << statistics.reusedInteractions
              << " repeatedGeometryPeakBytes=" << statistics.repeatedGeometryPeakBytes << '\n';
    const auto count = field->massesKilograms.size();
    if (statistics.selfInteractions != count ||
        statistics.directPairs + statistics.representedPairs != count * (count - 1) / 2 ||
        statistics.mutualInteractions > statistics.representedPairs ||
        (statistics.mutualInteractions == 0) != (statistics.representedPairs == 0) ||
        (direct && statistics.representedPairs != 0) || ((direct || deformed) && statistics.reusedInteractions != 0)) {
        throw std::runtime_error("Invalid interaction accounting");
    }
    checkBalance(mechanics, field);
    return mechanics;
}

inline GravityMechanics compareMethods(const gravity::GravityView& field, double widthMeters, bool deformed) {
    const auto direct = measureMethod(field, GravityMethod::Direct, deformed);
    auto automatic = measureMethod(field, GravityMethod::Automatic, deformed);
    std::cout << "automatic versus direct ";
    checkVolumes(direct, automatic, widthMeters, Change::original, 1e-4);
    return automatic;
}
} // namespace derivean::simulation::test::gravityScaling
