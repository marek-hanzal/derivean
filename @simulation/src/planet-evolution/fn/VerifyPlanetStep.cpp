#include "planet-evolution/fn/VerifyPlanetStep.hpp"

#include "crustal-tectonics/fn/VerifyTectonicsConservation.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "radial-mechanics/constant/RadialMechanicsConstants.hpp"
#include "thermal-evolution/constant/ThermalEvolutionConstants.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <utility>

namespace derivean::simulation::planetEvolution {

std::expected<void, std::string> verifyPlanetStep(const world::MaterialFields& beforeFields,
                                                  const PlanetStepResult& step) {
    const auto& afterFields = step.planet.fields;
    const auto cellCount = world::cellCount(beforeFields);
    if (world::cellCount(afterFields) != cellCount || step.planet.states.size() != cellCount ||
        afterFields.internalEnergyJoules.size() != cellCount || beforeFields.internalEnergyJoules.size() != cellCount) {
        return std::unexpected("Planet step columns do not match the candidate material fields");
    }
    if (afterFields.revision != beforeFields.revision + 1U) {
        return std::unexpected("Planet step did not advance material revision by exactly one");
    }
    if (beforeFields.momentumKilogramMetersPerSecond != afterFields.momentumKilogramMetersPerSecond) {
        return std::unexpected("Planet step violated momentum conservation");
    }
    if (!std::ranges::all_of(afterFields.internalEnergyJoules, [](double energy) {
            return std::isfinite(energy) && energy > 0.0;
        })) {
        return std::unexpected("Planet step produced invalid internal energy");
    }

    const auto& radial = step.radialLedger;
    const auto& first = step.firstHalfThermalLedger;
    const auto& second = step.secondHalfThermalLedger;
    const auto& tectonics = step.planet.ledger;
    const auto& surface = step.surfaceFlowLedger;
    std::array<matter::ExternalFamilyMassDelta, 4U> externalMass{};
    const auto externalCount = crustalTectonics::collectExternalImpactorFamilyMassDeltas(
        tectonics.externalImpactorMetallicMassKilograms, tectonics.externalImpactorSilicateMassKilograms,
        tectonics.externalImpactorVolatileMassKilograms, tectonics.externalImpactorHydrousMassKilograms, externalMass);

    // Keep both signs for the expected change and all magnitudes for the rounding scale.
    const std::array contributionsJoules{first.solarEnergyInputJoules,
                                         second.solarEnergyInputJoules,
                                         first.radiogenicEnergyInputJoules,
                                         second.radiogenicEnergyInputJoules,
                                         first.tidalEnergyInputJoules,
                                         second.tidalEnergyInputJoules,
                                         -first.radiatedEnergyOutputJoules,
                                         -second.radiatedEnergyOutputJoules,
                                         radial.gravitationalSettlingHeatingJoules,
                                         radial.pressureVolumeWorkJoules,
                                         tectonics.viscousDissipationEnergyJoules,
                                         tectonics.pressureVolumeWorkJoules,
                                         tectonics.externalImpactThermalEnergyJoules,
                                         surface.viscousDissipationEnergyJoules};
    double expectedJoules = 0.0;
    double magnitudeJoules = 0.0;
    for (double contribution : contributionsJoules) {
        expectedJoules += contribution;
        magnitudeJoules += std::abs(contribution);
    }
    const auto balance = crustalTectonics::verifyTectonicsConservation(
        "Planet step", beforeFields, afterFields, thermodynamics::defaultComponentLaws(), expectedJoules,
        magnitudeJoules, radialMechanics::defaultSpeciesMassConservationRelativeTolerance,
        thermalEvolution::defaultEnergyBalanceRelativeTolerance,
        std::span<const matter::ExternalFamilyMassDelta>(externalMass.data(), externalCount));
    if (!balance) {
        return std::unexpected(balance.error());
    }

    // Opposite errors in the thermal halves must never cancel into an accepted interval.
    for (const auto& [phase, residual] :
         {std::pair{"First thermal half", first.balanceResidualJoules},
          std::pair{"Second thermal half", second.balanceResidualJoules},
          std::pair{"Combined thermal", first.balanceResidualJoules + second.balanceResidualJoules},
          std::pair{"Radial mechanics", radial.balanceResidualJoules},
          std::pair{"Convection and tectonics", tectonics.balanceResidualJoules}}) {
        if (!std::isfinite(residual) || std::abs(residual) > balance->energyToleranceJoules) {
            return std::unexpected(std::format("{} failed energy balance (residual {:.3e} J, tolerance {:.3e} J)",
                                               phase, residual, balance->energyToleranceJoules));
        }
    }
    return {};
}

} // namespace derivean::simulation::planetEvolution
