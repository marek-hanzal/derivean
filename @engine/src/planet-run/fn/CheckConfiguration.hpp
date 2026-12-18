#pragma once

#include "planet-initialization/fn/InitializePlanet.hpp"
#include "planet-run/constant/InitialPointCount.hpp"
#include "planet-run/fn/AgeYears.hpp"
#include "planet-run/schema/Configuration.hpp"

namespace derivean::engine::planetRun {

using CommandResult = std::expected<void, std::string>;

[[nodiscard]] inline CommandResult checkConfiguration(Configuration configuration) {
    if (const auto age = ageYears(configuration.targetStep, configuration.stepCount); !age) {
        return std::unexpected(age.error());
    }
    if (configuration.surfaceRefinements < minimumSubdivisionLevel() ||
        configuration.surfaceRefinements > maximumSubdivisionLevel()) {
        return std::unexpected("Unsupported subdivision level. Choose between 1 and 7");
    }
    if (!(configuration.mixingAmplitude >= 0.0 && configuration.mixingAmplitude <= 1.0)) {
        return std::unexpected("Mixing amplitude must be in [0, 1]");
    }
    if (!simulation::planetInitialization::isValidPhysicsStageValue(
            static_cast<std::uint64_t>(configuration.physicsStage))) {
        return std::unexpected("Unsupported physics stage. Choose between 0 and 6");
    }
    simulation::planetInitialization::PlanetInitializationConfiguration initConfiguration{
        .seed = configuration.seed,
        .subdivisionLevel = configuration.surfaceRefinements,
        .radialLayerCount = defaultRadialLayerCount,
        .massKilograms = configuration.massKilograms,
        .ironMassFraction = configuration.ironMassFraction,
        .silicateMassFraction =
            1.0 - configuration.ironMassFraction - simulation::planetInitialization::defaultPlanetarySulfurMassFraction,
        .sulfurMassFraction = simulation::planetInitialization::defaultPlanetarySulfurMassFraction,
        .potentialTemperatureKelvin = configuration.potentialTemperatureKelvin,
        .mixingAmplitude = configuration.mixingAmplitude,
    };
    return simulation::planetInitialization::validateInitializationConfiguration(initConfiguration);
}

} // namespace derivean::engine::planetRun
