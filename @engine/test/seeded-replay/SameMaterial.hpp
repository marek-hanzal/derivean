#pragma once
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include <algorithm>

namespace derivean::engine::test::seededReplay {
inline bool sameMaterial(const simulation::thermodynamics::ThermodynamicState& left,
                         const simulation::thermodynamics::ThermodynamicState& right) {
    const auto sameComponent = [](const auto& left, const auto& right) {
        return left.component == right.component && left.solidMassKilograms == right.solidMassKilograms &&
               left.liquidMassKilograms == right.liquidMassKilograms &&
               left.solidVolumeCubicMeters == right.solidVolumeCubicMeters &&
               left.liquidVolumeCubicMeters == right.liquidVolumeCubicMeters &&
               left.specificInternalEnergyJoulesPerKilogram == right.specificInternalEnergyJoulesPerKilogram;
    };
    return left.purpose == right.purpose && left.pressurePascals == right.pressurePascals &&
           left.temperatureKelvin == right.temperatureKelvin &&
           left.densityKilogramsPerCubicMeter == right.densityKilogramsPerCubicMeter &&
           left.volumeCubicMeters == right.volumeCubicMeters &&
           left.internalEnergyJoules == right.internalEnergyJoules &&
           left.specificEntropyJoulesPerKilogramKelvin == right.specificEntropyJoulesPerKilogramKelvin &&
           std::ranges::equal(left.components, right.components, sameComponent);
}
} // namespace derivean::engine::test::seededReplay
