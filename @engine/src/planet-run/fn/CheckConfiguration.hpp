#pragma once

#include "planet-columns/fn/PlanetColumnInitialization.hpp"
#include "planet-run/constant/InitialPointCount.hpp"
#include "planet-run/fn/AgeYears.hpp"
#include "planet-run/schema/Configuration.hpp"

#include <expected>
#include <string>

namespace derivean::engine::planetRun {

using CommandResult = std::expected<void, std::string>;

[[nodiscard]] inline simulation::planetColumns::PlanetParameters toPlanetParameters(
    const Configuration& configuration) noexcept {
    return simulation::planetColumns::PlanetParameters{
        .seed = configuration.seed,
        .subdivisionLevel = configuration.surfaceRefinements,
        .totalMassKilograms = configuration.massKilograms,
        .ironMassFraction = configuration.ironMassFraction,
        .initialPotentialTemperatureKelvin = configuration.potentialTemperatureKelvin,
        .mixingAmplitude = configuration.mixingAmplitude,
        .enableAtmosphere = configuration.enableAtmosphere,
        .enableBiosphere = configuration.enableBiosphere,
    };
}

[[nodiscard]] inline CommandResult checkConfiguration(Configuration configuration) {
    if (const auto age = ageYears(configuration.targetStep, configuration.stepCount); !age) {
        return std::unexpected(age.error());
    }
    if (configuration.surfaceRefinements < minimumSubdivisionLevel() ||
        configuration.surfaceRefinements > maximumSubdivisionLevel()) {
        return std::unexpected("Unsupported subdivision level. Choose between 1 and 7");
    }
    return simulation::planetColumns::validatePlanetParameters(toPlanetParameters(configuration));
}

} // namespace derivean::engine::planetRun
