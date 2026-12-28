#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"

#include <array>
#include <cstdint>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Explicit physical controls for bidirectional exchange between a coupled surface-flow grid,
// atmospheric precipitation, and the porous StratifiedMatterVolume.
struct PorousSurfaceCouplingParameters {
    bool enableRainfallInfiltration = true;
    bool enableSurfaceFlowInfiltration = true;
    bool enableLateralBankImbibition = true;
    bool enablePerchedSpringSeepage = true;
    bool enableSpringMouthMineralPrecipitation = true;
    bool enableSpringMouthMeltSolidification = true;

    double precipitationFluxMetersPerSecond = 0.0;
    std::uint32_t precipitationCarrierFluidRowIndex = 0U;
    double precipitationTemperatureKelvin = defaultAmbientAirTemperatureKelvin;
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>
        precipitationSoluteConcentrationsKilogramsPerCubicMeter{};

    double ambientAirTemperatureKelvin = defaultAmbientAirTemperatureKelvin;
    double springSeepageMinimumSaturationFraction = defaultSpringSeepageMinimumSaturationFraction;
    double springMouthExposureExchangeScale = defaultSpringMouthExposureExchangeScale;
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
