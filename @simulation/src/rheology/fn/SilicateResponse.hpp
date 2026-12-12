#pragma once

#include "rheology/fn/CrystalCreep.hpp"
#include "rheology/fn/Suspension.hpp"
#include "rheology/fn/UltramaficViscosity.hpp"

namespace derivean::simulation::rheology {

[[nodiscard]] inline SilicateResponse evaluateSilicateResponse(const SilicateLoad& load) noexcept {
    const auto invalidLengthOrTension = [](std::optional<double> measurement) {
        return measurement && (!std::isfinite(*measurement) || *measurement <= 0.);
    };
    if (!std::isfinite(load.pressurePascals) || load.pressurePascals < 0. || !std::isfinite(load.temperatureKelvin) ||
        load.temperatureKelvin <= 0. || !(load.crystalVolumeFraction >= 0. && load.crystalVolumeFraction <= 1.) ||
        !(load.bubbleVolumeFraction >= 0. && load.bubbleVolumeFraction <= 1. - load.crystalVolumeFraction) ||
        (load.shearRatePerSecond && !std::isfinite(*load.shearRatePerSecond)) ||
        invalidLengthOrTension(load.grainDiameterMeters) || invalidLengthOrTension(load.bubbleRadiusMeters) ||
        invalidLengthOrTension(load.surfaceTensionNewtonsPerMeter)) {
        return {};
    }
    if (load.crystalVolumeFraction == 1.) {
        return crystalCreep(load);
    }
    if (load.bubbleVolumeFraction == 1. - load.crystalVolumeFraction) {
        return {};
    }
    SilicateResponse response = ultramaficViscosity(load);
    evaluateSuspension(load, response);
    return response;
}

} // namespace derivean::simulation::rheology
