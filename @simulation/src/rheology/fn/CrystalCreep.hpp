#pragma once

#include "chemistry/constant/StandardState.hpp"
#include "rheology/schema/SilicateLoad.hpp"
#include "rheology/schema/SilicateResponse.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::simulation::rheology {

// Paul et al. (2024), equations 1–4, tables 1–2 (M5). Diffusion and
// dislocation act in parallel at the same stress. This describes creep
// of the identified assemblage only, without yielding or grain evolution.
[[nodiscard]] inline SilicateResponse crystalCreep(const SilicateLoad& load) noexcept {
    if (load.crystalAssemblage != CrystalAssemblage::BridgmaniteFerropericlase || !load.grainDiameterMeters) {
        return {};
    }
    constexpr double activationJoulesPerMole = 370000.;
    constexpr double referenceStressPascals = 1.e6;
    constexpr double stressExponent = 3.5;
    const double activationCubicMetersPerMole = 3.6e-6 * std::exp(-load.pressurePascals / 200.e9);
    const double thermalExponent =
        ((activationJoulesPerMole + load.pressurePascals * activationCubicMetersPerMole) / load.temperatureKelvin -
         activationJoulesPerMole / 1800.) /
        chemistry::gasConstantJoulesPerMoleKelvin;
    const double referenceViscosity = 1.e21 * std::exp(thermalExponent);
    const double grainRatio = *load.grainDiameterMeters / 100.e-6;
    const double diffusionViscosity = referenceViscosity * grainRatio * grainRatio * grainRatio;
    if (!(diffusionViscosity > 0.) || !std::isfinite(diffusionViscosity)) {
        return {};
    }

    SilicateResponse response;
    response.creepViscosityUpperBoundPascalSeconds = diffusionViscosity;
    if (!load.shearRatePerSecond) {
        return response;
    }
    const double rate = *load.shearRatePerSecond;
    if (rate == 0.) {
        response.effectiveViscosityPascalSeconds = diffusionViscosity;
        response.shearStressPascals = 0.;
        return response;
    }

    // Each mechanism alone bounds the common stress from above. After
    // scaling by the smaller bound, the sum of rates is monotone on [0,1].
    const double diffusionBound = std::abs(rate) * diffusionViscosity;
    const double dislocationBound =
        referenceStressPascals *
        std::pow(std::abs(rate) * (referenceViscosity / referenceStressPascals), 1. / stressExponent);
    const double stressScale = std::min(diffusionBound, dislocationBound);
    if (!(stressScale > 0.) || !std::isfinite(diffusionBound) || !std::isfinite(dislocationBound)) {
        return response;
    }
    const double diffusionWeight = stressScale / diffusionBound;
    const double dislocationWeight = stressScale / dislocationBound;
    double lower = 0.;
    double upper = 1.;
    while (true) {
        const double estimate = std::midpoint(lower, upper);
        if (estimate == lower || estimate == upper) {
            break;
        }
        const double rateRatio = estimate * diffusionWeight + std::pow(estimate * dislocationWeight, stressExponent);
        if (rateRatio < 1.) {
            lower = estimate;
        } else {
            upper = estimate;
        }
    }

    const double stress = std::copysign(stressScale * upper, rate);
    const double viscosity = stress / rate;
    if (viscosity > 0. && std::isfinite(viscosity)) {
        response.effectiveViscosityPascalSeconds = viscosity;
        response.shearStressPascals = stress;
    }
    return response;
}

} // namespace derivean::simulation::rheology
