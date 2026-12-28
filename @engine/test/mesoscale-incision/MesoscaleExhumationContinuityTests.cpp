#include "mesoscale-incision/fn/BuildPorousPermeabilityField.hpp"
#include "mesoscale-incision/fn/EvaluateHorizonMaterialProperties.hpp"
#include "mesoscale-incision/fn/SolveMesoscaleIncisionTile.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::engine::test {

// Verifies [P2-1]: stripping the final 1 mm of an overlying permeable veneer above a fractured horizon produces
// continuous hydraulic conductivity (no 10x step jump across horizon exhumation).
[[nodiscard]] bool verifyFractureConductivityExhumationContinuity() {
    using namespace derivean::engine::mesoscaleIncision;

    MesoscaleIncisionParameters parameters{};
    parameters.coreSideCells = 4U;
    parameters.apronCells = 1U;
    parameters.nodeSpacingMeters = 16.0;

    StratifiedHorizonProfile profile{};
    profile.horizonCount = 3U;
    // Horizon 0: deep tight sealing base.
    profile.horizons[0U] = StratifiedHorizonDescriptor{
        .fineClasticMassPerAreaKilogramsPerSquareMeter = 2.5e5,
        .porosityFraction = 0.02F,
        .cementationFraction = 0.85F,
    };
    // Horizon 1: 40 m fractured competent bedrock layer.
    profile.horizons[1U] = StratifiedHorizonDescriptor{
        .maficSilicateMassPerAreaKilogramsPerSquareMeter = 4.0e4,
        .felsicSilicateMassPerAreaKilogramsPerSquareMeter = 6.5e4,
        .porosityFraction = 0.05F,
        .cementationFraction = 0.85F,
        .brittleDamageFraction = 0.05F,
    };
    // Horizon 2: thin overlying permeable coarse cover whose final 1 mm is eroded across the contact.
    profile.horizons[2U] = StratifiedHorizonDescriptor{
        .coarseClasticMassPerAreaKilogramsPerSquareMeter = 4.5e4,
        .porosityFraction = 0.28F,
        .cementationFraction = 0.25F,
    };

    const double thickness0 = computeStratifiedHorizonThicknessMeters(profile.horizons[0U]);
    const double thickness1 = computeStratifiedHorizonThicknessMeters(profile.horizons[1U]);
    const double contactElevationMeters = 500.0;
    profile.baseElevationMeters = contactElevationMeters - (thickness0 + thickness1);

    const auto evaluateConductivityAtElevation = [&](double surfaceElevationMeters) -> double {
        DifferentialIncisionTile tile = createDifferentialIncisionTile(
            parameters, glm::dvec3{0.0, 1.0, 0.0}, glm::dvec3{1.0, 0.0, 0.0}, surfaceElevationMeters);
        tile.horizonProfiles = {profile};
        tile.nodeProfileIndices.assign(tile.surfaceElevationMeters.size(), 0U);
        for (auto& structural : tile.structuralEvaluations) {
            structural.crushedZoneDamageAddition = 0.65;
        }
        buildPorousPermeabilityField(tile, parameters);
        const std::size_t centerIndex = (tile.gridSide / 2U) * tile.gridSide + (tile.gridSide / 2U);
        return tile.permeabilityField.effectiveHorizontalConductivityMetersPerSecond[centerIndex];
    };

    const double conductivityBeforeStripping = evaluateConductivityAtElevation(contactElevationMeters + 0.001);
    const double conductivityAfterStripping = evaluateConductivityAtElevation(contactElevationMeters - 0.001);
    const double relativeJump = std::abs(conductivityAfterStripping - conductivityBeforeStripping) /
                                std::max(conductivityBeforeStripping, 1.0e-18);

    if (!(conductivityBeforeStripping > 0.0 && conductivityAfterStripping > 0.0 && relativeJump < 1.0e-2)) {
        std::printf("[MesoscaleExhumation] FAIL: K_before=%.4e K_after=%.4e relJump=%.3e\n",
                    conductivityBeforeStripping, conductivityAfterStripping, relativeJump);
        return false;
    }
    std::printf("[mesoscale-exhumation] K_before=%.3e K_after=%.3e relJump=%.3e PASS\n", conductivityBeforeStripping,
                conductivityAfterStripping, relativeJump);
    return true;
}

} // namespace derivean::engine::test
