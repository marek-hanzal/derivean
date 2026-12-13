#pragma once

#include "SimulationTestSupport.hpp"
#include "world-terrain-balance/fn/RiftTransfer.hpp"

#include <cmath>

namespace derivean::simulation::test {

inline void checkRiftTipVolumes(int& failures, world::TerrainRift rift, double planetRadiusMeters) {
    // At x = 0 the displaced opening cancels half the uplift. The 4 m
    // step on a 24 m flank leaves a triangle of signed area -48 m².
    constexpr double centralArea = -48.;
    const auto centre = [](double angle) {
        return world::Vector3Double{0., std::sin(angle), std::cos(angle)};
    };
    constexpr double radius = 100.;
    rift.halfLengthMeters = 65.;
    rift.tipLengthMeters = 30.;
    const auto edge = [&](world::Vector3Double first, world::Vector3Double second) {
        return world::riftEdgeVolumeCubicMeters(rift, radius, first, second);
    };
    // Place polygon vertices at the apex and both slope changes of
    // each tip. Each right-hand triangle has one meridian (zero flux),
    // a side outside the taper, and the centre traversed in reverse.
    // The projected outer arc bows beyond the straight chord because
    // positive transverse distance is concave in the strike angle.
    for (double side : {-1., 1.}) {
        const auto apex = centre(side * 0.65);
        const auto shoulder = centre(side * 0.35);
        const double radial = std::sqrt(1. - 0.25 * 0.25);
        const world::Vector3Double corner{0.25, radial * shoulder.coordinateY, radial * shoulder.coordinateZ};
        const double stock = side * (edge(shoulder, corner) + edge(corner, apex) + edge(apex, shoulder));
        // Integral of k² is T/3. Allow roundoff on three arcs at the
        // full 6,240 m³ scale, including the coincident endpoints.
        requireSimulationNear(failures, side < 0. ? "Negative tip triangle" : "Positive tip triangle", stock,
                              -centralArea * 10., 1.e-10, "m³");
    }

    rift.tipLengthMeters = rift.halfLengthMeters;
    const auto first = centre(-1.5);
    const auto second = centre(1.45);
    requireSimulationNear(failures, "Two tips meeting at the centre of a broad arc", edge(first, second),
                          centralArea * 130. / 3., 1.e-10, "m³");
    requireSimulationCondition(failures, edge(first, second) == -edge(second, first),
                               "Both owners agree exactly across the split arc");
    rift.halfLengthMeters = rift.tipLengthMeters = 1.e-6;
    // Allow 0.1 nm uncertainty in cutting a one micrometre tip out of a
    // planetary edge. Its centre transfer is still one third of the slab.
    requireSimulationNear(failures, "One micrometre taper on a planetary arc",
                          world::riftEdgeVolumeCubicMeters(rift, planetRadiusMeters, centre(0.), centre(0.02)),
                          centralArea * 1.e-6 / 3., -centralArea * 1.e-10, "m³");
}

} // namespace derivean::simulation::test
