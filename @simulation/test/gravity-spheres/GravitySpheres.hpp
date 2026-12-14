#pragma once
#include "gravity-spheres/SphereGeometry.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-index/schema/SpatialLayout.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <stdexcept>

namespace derivean::simulation::test::gravitySpheres {
enum class Configuration { alongX, alongY, movePositiveOnly };
inline constexpr double offsetMeters = 1'000'000;
inline constexpr world::Vector3Double probeMeters{offsetMeters, offsetMeters, 0};
inline constexpr double ironPressurePascals = 1e9;
inline constexpr double ironTemperatureKelvin = 2100;

inline world::SpatialLayout sphereLayout() {
    constexpr double limitMeters = 2 * offsetMeters;
    return {{{-limitMeters, -limitMeters, -limitMeters}, {limitMeters, limitMeters, limitMeters}},
            offsetMeters / 2,
            1'000'000};
}

// Negative sphere first. Derive the inventory once on X before turning any corners, so point identity,
// kilograms and internal joules survive both imposed displacements exactly.
inline std::vector<world::MaterialPointInput> ironSpheres(Configuration configuration, unsigned refinement = 0) {
    const auto iron = thermodynamics::evaluateAtPressureAndTemperature(
        std::array{world::ComponentMass{thermodynamics::ironComponent, 1}}, std::array{thermodynamics::ironLaw()},
        ironPressurePascals, ironTemperatureKelvin);
    if (!iron) {
        throw std::runtime_error("Iron sphere inventory: " + iron.error().reason);
    }
    const auto volumes = sphereVolumes(offsetMeters / 2, refinement, Shape::solid);
    std::vector<world::MaterialPointInput> points;
    points.reserve(2 * volumes.size());
    for (double sign : {-1.0, 1.0}) {
        for (auto extent : volumes) {
            for (auto& corner : extent.cornersMeters) {
                corner.coordinateX += sign * offsetMeters;
            }
            const double massKilograms = iron->densityKilogramsPerCubicMeter * materialVolumeCubicMeters(extent);
            if (configuration == Configuration::alongY ||
                (configuration == Configuration::movePositiveOnly && sign > 0)) {
                for (auto& corner : extent.cornersMeters) {
                    corner = {-corner.coordinateY, corner.coordinateX, corner.coordinateZ};
                }
            }
            points.push_back({extent,
                              {{thermodynamics::ironComponent, massKilograms}},
                              massKilograms * iron->internalEnergyJoules,
                              {}});
        }
    }
    return points;
}
} // namespace derivean::simulation::test::gravitySpheres
