#pragma once
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-thermal/fn/ReadThermalVolume.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <utility>

namespace derivean::simulation::test::spatialThermalControl {
using thermodynamics::ComponentEquilibrium;
using thermodynamics::ComponentLaw;
using thermodynamics::EvaluationPurpose;
using thermodynamics::PhaseProperties;
using thermodynamics::TemperatureRange;
using thermodynamics::ThermodynamicError;
using thermodynamics::ThermodynamicState;

constexpr std::uint32_t firstComponent = 31;
constexpr std::uint32_t secondComponent = 59;
constexpr world::SpatialLayout layout{{{-10, -10, -10}, {10, 10, 10}}, 5, 1024};
constexpr world::SpaceBox wholeBox{{-6, -1, -1}, {6, 2, 3}};

template <bool second> constexpr ComponentLaw law() {
    // Synthetic compressible branches defined in docs/spatial-thermal.md.
    return {second ? secondComponent : firstComponent,
            1e6,
            4e6,
            -4e6,
            [](double, EvaluationPurpose) -> std::expected<TemperatureRange, ThermodynamicError> {
                return TemperatureRange{1000, 3000, {second ? 2300.0 : 1800.0}};
            },
            [](double pressure, double temperature,
               EvaluationPurpose) -> std::expected<ComponentEquilibrium, ThermodynamicError> {
                constexpr double meltingKelvin = second ? 2300 : 1800;
                constexpr double latentJoulesPerKilogram = second ? 500000 : 400000;
                constexpr double heatCapacity = second ? 2000 : 1000;
                const double pressureOffset = pressure / 1e6 - 2;
                const double volume = (second ? 4 : 6) - pressureOffset;
                const double energy =
                    1e6 * pressureOffset * (2 + 0.5 * pressureOffset) + heatCapacity * (temperature - 1800);
                const double entropy = heatCapacity * std::log(temperature / 1800);
                const PhaseProperties solid{0, volume, 0, energy, entropy};
                const PhaseProperties liquid{1, 0, volume, energy + latentJoulesPerKilogram,
                                             entropy + latentJoulesPerKilogram / meltingKelvin};
                if (temperature == meltingKelvin) {
                    return ComponentEquilibrium{solid, liquid};
                }
                return ComponentEquilibrium{temperature < meltingKelvin ? solid : liquid};
            }};
}

constexpr std::array laws{law<false>(), law<true>()};

constexpr world::MaterialVolume tetrahedron(double endMeters) {
    return {{{{0, 0, 0}, {endMeters, 0, 0}, {0, 2, 0}, {0, 0, 3}}}};
}

inline ThermodynamicState recover(const world::MaterialPointInput& point) {
    auto recovered = thermodynamics::recoverFromVolumeAndEnergy(point.components, laws, 6, point.internalEnergyJoules);
    if (!recovered) {
        throw std::runtime_error(recovered.error().reason);
    }
    return std::move(*recovered);
}
} // namespace derivean::simulation::test::spatialThermalControl
