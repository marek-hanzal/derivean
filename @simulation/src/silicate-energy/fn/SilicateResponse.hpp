#pragma once

#include "interior/fn/MantleThermodynamics.hpp"
#include "magma/constant/InitialSilicate.hpp"
#include "silicate-energy/fn/Compression.hpp"
#include "silicate-energy/schema/SilicateResponse.hpp"
#include <optional>

namespace derivean::simulation::magma {

[[nodiscard]] inline double meltEnergy(double temperature, double compression) noexcept {
    return liquidusEnthalpyJoulesPerKilogram + compression +
           interior::constantVolumeHeatCapacityJoulesPerKilogramKelvin * (temperature - referenceLiquidusKelvin);
}

[[nodiscard]] inline double responseDeterminant(const SilicateResponse& response) noexcept {
    return response.volumeTemperature * response.energyPressure - response.volumePressure * response.energyTemperature;
}

[[nodiscard]] std::optional<SilicateResponse> silicateResponse(double pressure, double temperature, double fraction,
                                                               double densityEstimate) noexcept;

} // namespace derivean::simulation::magma
