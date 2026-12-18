#pragma once

#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <bit>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::test {

[[nodiscard]] inline bool areDoublesBitwiseEqual(double firstValue, double secondValue) noexcept {
    return std::bit_cast<std::uint64_t>(firstValue) == std::bit_cast<std::uint64_t>(secondValue);
}

[[nodiscard]] inline bool areFloatsBitwiseEqual(float firstValue, float secondValue) noexcept {
    return std::bit_cast<std::uint32_t>(firstValue) == std::bit_cast<std::uint32_t>(secondValue);
}

[[nodiscard]] inline bool areDoubleSpansBitwiseEqual(std::span<const double> firstValues,
                                                     std::span<const double> secondValues) noexcept {
    if (firstValues.size() != secondValues.size()) {
        return false;
    }
    for (std::size_t elementIndex = 0U; elementIndex < firstValues.size(); ++elementIndex) {
        if (!areDoublesBitwiseEqual(firstValues[elementIndex], secondValues[elementIndex])) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool areFloatSpansBitwiseEqual(std::span<const float> firstValues,
                                                    std::span<const float> secondValues) noexcept {
    if (firstValues.size() != secondValues.size()) {
        return false;
    }
    for (std::size_t elementIndex = 0U; elementIndex < firstValues.size(); ++elementIndex) {
        if (!areFloatsBitwiseEqual(firstValues[elementIndex], secondValues[elementIndex])) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool areVector3DoubleSpansBitwiseEqual(
    std::span<const core::Vector3Double> firstVectors, std::span<const core::Vector3Double> secondVectors) noexcept {
    if (firstVectors.size() != secondVectors.size()) {
        return false;
    }
    for (std::size_t elementIndex = 0U; elementIndex < firstVectors.size(); ++elementIndex) {
        if (!areDoublesBitwiseEqual(firstVectors[elementIndex].coordinateX, secondVectors[elementIndex].coordinateX) ||
            !areDoublesBitwiseEqual(firstVectors[elementIndex].coordinateY, secondVectors[elementIndex].coordinateY) ||
            !areDoublesBitwiseEqual(firstVectors[elementIndex].coordinateZ, secondVectors[elementIndex].coordinateZ)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool areMaterialFieldsBitwiseEqual(const world::MaterialFields& firstFields,
                                                        const world::MaterialFields& secondFields) noexcept {
    if (firstFields.revision != secondFields.revision ||
        firstFields.radialLayerCount != secondFields.radialLayerCount ||
        !areDoublesBitwiseEqual(firstFields.coreInnerRadiusMeters, secondFields.coreInnerRadiusMeters) ||
        firstFields.columnIndexByCell != secondFields.columnIndexByCell ||
        firstFields.layerIndexByCell != secondFields.layerIndexByCell ||
        firstFields.componentOffsets != secondFields.componentOffsets ||
        firstFields.components.size() != secondFields.components.size()) {
        return false;
    }
    for (std::size_t entryIndex = 0U; entryIndex < firstFields.components.size(); ++entryIndex) {
        if (firstFields.components[entryIndex].component != secondFields.components[entryIndex].component ||
            !areDoublesBitwiseEqual(firstFields.components[entryIndex].kilograms,
                                    secondFields.components[entryIndex].kilograms)) {
            return false;
        }
    }
    return areDoubleSpansBitwiseEqual(firstFields.surfaceRadiusMeters, secondFields.surfaceRadiusMeters) &&
           areDoubleSpansBitwiseEqual(firstFields.innerRadiusMeters, secondFields.innerRadiusMeters) &&
           areDoubleSpansBitwiseEqual(firstFields.outerRadiusMeters, secondFields.outerRadiusMeters) &&
           areDoubleSpansBitwiseEqual(firstFields.volumeCubicMeters, secondFields.volumeCubicMeters) &&
           areDoubleSpansBitwiseEqual(firstFields.internalEnergyJoules, secondFields.internalEnergyJoules) &&
           areVector3DoubleSpansBitwiseEqual(firstFields.centroidMeters, secondFields.centroidMeters) &&
           areVector3DoubleSpansBitwiseEqual(firstFields.momentumKilogramMetersPerSecond,
                                             secondFields.momentumKilogramMetersPerSecond);
}

[[nodiscard]] inline bool areThermodynamicStatesBitwiseEqual(
    std::span<const thermodynamics::ThermodynamicState> firstStates,
    std::span<const thermodynamics::ThermodynamicState> secondStates) noexcept {
    if (firstStates.size() != secondStates.size()) {
        return false;
    }
    for (std::size_t stateIndex = 0U; stateIndex < firstStates.size(); ++stateIndex) {
        const auto& first = firstStates[stateIndex];
        const auto& second = secondStates[stateIndex];
        if (first.purpose != second.purpose || !areDoublesBitwiseEqual(first.pressurePascals, second.pressurePascals) ||
            !areDoublesBitwiseEqual(first.temperatureKelvin, second.temperatureKelvin) ||
            !areDoublesBitwiseEqual(first.densityKilogramsPerCubicMeter, second.densityKilogramsPerCubicMeter) ||
            !areDoublesBitwiseEqual(first.volumeCubicMeters, second.volumeCubicMeters) ||
            !areDoublesBitwiseEqual(first.internalEnergyJoules, second.internalEnergyJoules) ||
            !areDoublesBitwiseEqual(first.specificEntropyJoulesPerKilogramKelvin,
                                    second.specificEntropyJoulesPerKilogramKelvin) ||
            first.components.size() != second.components.size()) {
            return false;
        }
        for (std::size_t componentIndex = 0U; componentIndex < first.components.size(); ++componentIndex) {
            const auto& firstPhase = first.components[componentIndex];
            const auto& secondPhase = second.components[componentIndex];
            if (firstPhase.component != secondPhase.component ||
                !areDoublesBitwiseEqual(firstPhase.solidMassKilograms, secondPhase.solidMassKilograms) ||
                !areDoublesBitwiseEqual(firstPhase.liquidMassKilograms, secondPhase.liquidMassKilograms) ||
                !areDoublesBitwiseEqual(firstPhase.solidVolumeCubicMeters, secondPhase.solidVolumeCubicMeters) ||
                !areDoublesBitwiseEqual(firstPhase.liquidVolumeCubicMeters, secondPhase.liquidVolumeCubicMeters) ||
                !areDoublesBitwiseEqual(firstPhase.specificInternalEnergyJoulesPerKilogram,
                                        secondPhase.specificInternalEnergyJoulesPerKilogram)) {
                return false;
            }
        }
    }
    return true;
}

[[nodiscard]] inline bool areCrustalSurfaceStatesBitwiseEqual(
    const crustalSurface::CrustalSurfaceState& firstSurface,
    const crustalSurface::CrustalSurfaceState& secondSurface) noexcept {
    if (!(firstSurface == secondSurface)) {
        return false;
    }
    for (std::uint32_t layerIndex = 0U; layerIndex < crustalSurface::crustalStratigraphyLayerCount; ++layerIndex) {
        if (!areFloatSpansBitwiseEqual(firstSurface.layerThicknessMeters[layerIndex],
                                       secondSurface.layerThicknessMeters[layerIndex])) {
            return false;
        }
    }
    for (std::size_t layerIndex = 0U; layerIndex < crustalSurface::crustalStratigraphyLayerCount; ++layerIndex) {
        if (!areFloatSpansBitwiseEqual(firstSurface.layerBoundWaterMassPerSquareMeter[layerIndex],
                                       secondSurface.layerBoundWaterMassPerSquareMeter[layerIndex])) {
            return false;
        }
    }
    return areFloatSpansBitwiseEqual(firstSurface.surfaceElevationMeters, secondSurface.surfaceElevationMeters) &&
           areFloatSpansBitwiseEqual(firstSurface.plateVelocityEastMetersPerSecond,
                                     secondSurface.plateVelocityEastMetersPerSecond) &&
           areFloatSpansBitwiseEqual(firstSurface.plateVelocityNorthMetersPerSecond,
                                     secondSurface.plateVelocityNorthMetersPerSecond) &&
           areFloatSpansBitwiseEqual(firstSurface.plasticDamage, secondSurface.plasticDamage) &&
           areFloatSpansBitwiseEqual(firstSurface.strainRateInvariantPerSecond,
                                     secondSurface.strainRateInvariantPerSecond) &&
           areFloatSpansBitwiseEqual(firstSurface.surfaceSkinTemperatureKelvin,
                                     secondSurface.surfaceSkinTemperatureKelvin) &&
           areFloatSpansBitwiseEqual(firstSurface.thermalLithosphereThicknessMeters,
                                     secondSurface.thermalLithosphereThicknessMeters) &&
           areFloatSpansBitwiseEqual(firstSurface.depletedMantleKeelThicknessMeters,
                                     secondSurface.depletedMantleKeelThicknessMeters);
}

} // namespace derivean::simulation::test
