#pragma once
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-thermal/fn/ReadThermalVolume.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <utility>

namespace derivean::simulation::test::spatialThermalControl {
using thermodynamics::ComponentLaw;
using thermodynamics::EvaluationPurpose;
using thermodynamics::MaterialEquationOfState;
using thermodynamics::ThermodynamicState;

constexpr std::uint32_t firstComponent = 31;
constexpr std::uint32_t secondComponent = 59;
constexpr world::SpatialLayout layout{{{-10, -10, -10}, {10, 10, 10}}, 5, 1024};
constexpr world::SpaceBox wholeBox{{-6, -1, -1}, {6, 2, 3}};

// Synthetic compressible control laws with pressure-independent melting bands for exact spatial clipping checks.
inline constexpr MaterialEquationOfState firstEquation{
    .component = firstComponent,
    .solidus = {.referenceTemperatureKelvin = 1750.0, .pressureScalePascals = 0.0, .exponent = 0.0},
    .liquidus = std::nullopt,
    .meltingBandKelvin = 100.0,
    .specificHeatCapacityJoulesPerKilogramKelvin = 1000.0,
    .latentHeatOfFusionJoulesPerKilogram = 400000.0,
    .referenceDensityKilogramsPerCubicMeter = 0.125,
    .referenceBulkModulusPascals = 10.0e6,
    .bulkModulusPressureDerivative = 0.0,
    .thermalExpansionCoefficientPerKelvin = 0.0,
    .meltingExpansionFraction = 0.0,
    .referenceTemperatureKelvin = 300.0,
    .maximumPressurePascals = 20.0e6,
    .maximumTemperatureKelvin = 3000.0,
};

inline constexpr MaterialEquationOfState secondEquation{
    .component = secondComponent,
    .solidus = {.referenceTemperatureKelvin = 2250.0, .pressureScalePascals = 0.0, .exponent = 0.0},
    .liquidus = std::nullopt,
    .meltingBandKelvin = 100.0,
    .specificHeatCapacityJoulesPerKilogramKelvin = 2000.0,
    .latentHeatOfFusionJoulesPerKilogram = 500000.0,
    .referenceDensityKilogramsPerCubicMeter = 0.25,
    .referenceBulkModulusPascals = 10.0e6,
    .bulkModulusPressureDerivative = 0.0,
    .thermalExpansionCoefficientPerKelvin = 0.0,
    .meltingExpansionFraction = 0.0,
    .referenceTemperatureKelvin = 300.0,
    .maximumPressurePascals = 20.0e6,
    .maximumTemperatureKelvin = 3000.0,
};

inline constexpr std::array laws{thermodynamics::makeMaterialComponentLaw<firstEquation>(),
                                 thermodynamics::makeMaterialComponentLaw<secondEquation>()};

constexpr world::MaterialVolume tetrahedron(double endMeters) {
    return {{{{0, 0, 0}, {endMeters, 0, 0}, {0, 2, 0}, {0, 0, 3}}}};
}

inline double exactControlPressurePascals(double massFirst, double massSecond, double volumeCubicMeters) {
    const double uncompressedVolume = massFirst / firstEquation.referenceDensityKilogramsPerCubicMeter +
                                      massSecond / secondEquation.referenceDensityKilogramsPerCubicMeter;
    return firstEquation.referenceBulkModulusPascals * std::log(uncompressedVolume / volumeCubicMeters);
}

inline ThermodynamicState recover(const world::MaterialPointInput& point) {
    auto recovered = thermodynamics::recoverFromVolumeAndEnergy(point.components, laws, 6, point.internalEnergyJoules);
    if (!recovered) {
        throw std::runtime_error(recovered.error().reason);
    }
    return std::move(*recovered);
}
} // namespace derivean::simulation::test::spatialThermalControl
