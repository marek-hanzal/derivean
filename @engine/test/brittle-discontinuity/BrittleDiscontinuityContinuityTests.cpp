#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/fn/EvaluateBrittleDiscontinuityField.hpp"
#include "brittle-discontinuity/fn/EvaluateContinuumFoldsAndIntrusions.hpp"
#include "brittle-discontinuity/fn/EvaluateOkadaDiscontinuity.hpp"
#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>

namespace derivean::engine::test {

[[nodiscard]] bool verifyBrittleDiscontinuityParameterContinuity() {
    using namespace derivean::engine::brittleDiscontinuity;

    // Locate an active macro shell site so parameter sweeps cross genuine active discontinuities and intrusions.
    const std::uint64_t macroSeed = defaultStructuralSeed ^ macroShearLatticeSeedSalt;
    glm::dvec3 activeShearOrigin = glm::normalize(glm::dvec3{0.2, 0.96, 0.19});
    bool foundShearSite = false;
    for (std::int64_t offsetZ = -3; offsetZ <= 3 && !foundShearSite; ++offsetZ) {
        for (std::int64_t offsetY = 38; offsetY <= 42 && !foundShearSite; ++offsetY) {
            const StructuralShellSite site = evaluateStructuralShellSite(
                0, offsetY, offsetZ, macroShearLatticeSpacingMeters, referencePlanetRadiusMeters, macroSeed);
            if (site.isOnSphericalShell && extractNormalizedUnitSample(site.deterministicHashBits, 48U) <= 0.48) {
                // Probe ~90 m off the discontinuity center: off the surface step yet inside the crushed-zone halo.
                activeShearOrigin = glm::normalize(site.originUnitDirection + glm::dvec3{1.2e-5, 0.0, 8.0e-6});
                foundShearSite = true;
            }
        }
    }

    const std::uint64_t intrusionSeed = defaultStructuralSeed ^ intrusionLatticeSeedSalt;
    glm::dvec3 activeIntrusionOrigin = activeShearOrigin;
    double intrusionSpawnSelector = 0.25;
    bool foundIntrusionSite = false;
    for (std::int64_t offsetZ = -3; offsetZ <= 3 && !foundIntrusionSite; ++offsetZ) {
        for (std::int64_t offsetY = 195; offsetY <= 203 && !foundIntrusionSite; ++offsetY) {
            const StructuralShellSite site = evaluateStructuralShellSite(
                0, offsetY, offsetZ, intrusionLatticeSpacingMeters, referencePlanetRadiusMeters, intrusionSeed);
            const double selector = extractNormalizedUnitSample(site.deterministicHashBits, 48U);
            if (site.isOnSphericalShell && selector > 0.14 && selector < 0.44) {
                activeIntrusionOrigin = site.originUnitDirection;
                intrusionSpawnSelector = selector;
                foundIntrusionSite = true;
            }
        }
    }
    if (!foundShearSite || !foundIntrusionSite) {
        std::printf("[BrittleDiscontinuity] FAIL: could not locate shell sites for continuity sweep\n");
        return false;
    }

    TectonicStrainRegimeInput baseInput{};
    baseInput.crustMaterialOriginDirection = activeShearOrigin;
    baseInput.elevationMeters = 250.0;
    baseInput.referenceDatumElevationMeters = 0.0;
    baseInput.planetRadiusMeters = referencePlanetRadiusMeters;
    baseInput.worldSeed = defaultStructuralSeed;
    baseInput.principalStrikeUnitDirection = glm::dvec3{1.0, 0.0, 0.0};
    baseInput.strikeCoherenceFraction = 0.85;
    baseInput.signedHorizontalConvergencePerSecond = 1.5e-15;
    baseInput.shearStrainRatePerSecond = 0.5e-15;
    baseInput.brittleDamageFraction = 0.55;
    baseInput.meltIntrusionPotentialFraction = 0.0;

    const StructuralFieldEvaluation activeShearCheck = evaluateBrittleDiscontinuityField(baseInput);
    TectonicStrainRegimeInput highMeltInput = baseInput;
    highMeltInput.crustMaterialOriginDirection = activeIntrusionOrigin;
    highMeltInput.meltIntrusionPotentialFraction = 0.85;
    const StructuralFieldEvaluation activeIntrusionCheck = evaluateBrittleDiscontinuityField(highMeltInput);
    if (!(glm::length(activeShearCheck.totalMaterialDisplacementMeters) > 50.0 &&
          activeShearCheck.crushedZoneDamageAddition > 0.10 &&
          activeIntrusionCheck.intrusionBody.intrusionOccupancyFraction > 0.25)) {
        std::printf("[BrittleDiscontinuity] FAIL: continuity probes not active (u=%.2f m dmg=%.3f occ=%.3f)\n",
                    glm::length(activeShearCheck.totalMaterialDisplacementMeters),
                    activeShearCheck.crushedZoneDamageAddition,
                    activeIntrusionCheck.intrusionBody.intrusionOccupancyFraction);
        return false;
    }

    double maximumDisplacementStepMeters = 0.0;
    double maximumDamageStep = 0.0;
    double maximumOccupancyStep = 0.0;

    const auto checkContinuousPair = [&](const TectonicStrainRegimeInput& firstInput,
                                         const TectonicStrainRegimeInput& secondInput) noexcept {
        const StructuralFieldEvaluation firstEvaluation = evaluateBrittleDiscontinuityField(firstInput);
        const StructuralFieldEvaluation secondEvaluation = evaluateBrittleDiscontinuityField(secondInput);
        maximumDisplacementStepMeters =
            std::max(maximumDisplacementStepMeters, glm::length(secondEvaluation.totalMaterialDisplacementMeters -
                                                                firstEvaluation.totalMaterialDisplacementMeters));
        maximumDamageStep = std::max(maximumDamageStep, std::abs(secondEvaluation.crushedZoneDamageAddition -
                                                                 firstEvaluation.crushedZoneDamageAddition));
        maximumOccupancyStep =
            std::max(maximumOccupancyStep, std::abs(secondEvaluation.intrusionBody.intrusionOccupancyFraction -
                                                    firstEvaluation.intrusionBody.intrusionOccupancyFraction));
    };

    constexpr double tinyStep = 1.0e-6;
    // 1. brittleDamageFraction crossing 0.08 activation threshold.
    for (int stepIndex = -4; stepIndex < 4; ++stepIndex) {
        TectonicStrainRegimeInput first = baseInput;
        TectonicStrainRegimeInput second = baseInput;
        first.brittleDamageFraction = 0.08 + static_cast<double>(stepIndex) * tinyStep;
        second.brittleDamageFraction = 0.08 + static_cast<double>(stepIndex + 1) * tinyStep;
        checkContinuousPair(first, second);
    }

    // 2. signedHorizontalConvergencePerSecond crossing 0.0 at both low and high shear.
    for (const double shearMultiplier : {0.06, 1.50}) {
        for (int stepIndex = -4; stepIndex < 4; ++stepIndex) {
            TectonicStrainRegimeInput first = baseInput;
            TectonicStrainRegimeInput second = baseInput;
            first.shearStrainRatePerSecond = shearMultiplier * referenceShearStrainRatePerSecond;
            second.shearStrainRatePerSecond = first.shearStrainRatePerSecond;
            first.signedHorizontalConvergencePerSecond =
                static_cast<double>(stepIndex) * tinyStep * referenceConvergenceRatePerSecond;
            second.signedHorizontalConvergencePerSecond =
                static_cast<double>(stepIndex + 1) * tinyStep * referenceConvergenceRatePerSecond;
            checkContinuousPair(first, second);
        }
    }

    // 3. shearStrainRatePerSecond crossing 0.15 and 1.25 * |convergence|.
    for (const double targetShearMultiplier : {0.15, 1.25 * 1.5}) {
        for (int stepIndex = -4; stepIndex < 4; ++stepIndex) {
            TectonicStrainRegimeInput first = baseInput;
            TectonicStrainRegimeInput second = baseInput;
            first.shearStrainRatePerSecond =
                (targetShearMultiplier + static_cast<double>(stepIndex) * tinyStep) * referenceShearStrainRatePerSecond;
            second.shearStrainRatePerSecond = (targetShearMultiplier + static_cast<double>(stepIndex + 1) * tinyStep) *
                                              referenceShearStrainRatePerSecond;
            checkContinuousPair(first, second);
        }
    }

    // 4. meltIntrusionPotentialFraction crossing 0.02 and exact spawn threshold of activeIntrusionOrigin.
    const double exactSpawnMeltPotential = (intrusionSpawnSelector - 0.12) / 0.36;
    for (const double targetMelt : {0.02, exactSpawnMeltPotential}) {
        for (int stepIndex = -4; stepIndex < 4; ++stepIndex) {
            TectonicStrainRegimeInput first = baseInput;
            first.crustMaterialOriginDirection = activeIntrusionOrigin;
            TectonicStrainRegimeInput second = first;
            first.meltIntrusionPotentialFraction =
                std::clamp(targetMelt + static_cast<double>(stepIndex) * tinyStep, 0.0, 1.0);
            second.meltIntrusionPotentialFraction =
                std::clamp(targetMelt + static_cast<double>(stepIndex + 1) * tinyStep, 0.0, 1.0);
            checkContinuousPair(first, second);
        }
    }

    // 5. Okada I_5 small-scale principal-branch atan2 symmetry across tiny |alongStrikeMeters| = 1e-11 m.
    const double dipRadians = 60.0 * degreesToRadiansFactor;
    const DiscontinuityDisplacementSample positiveSmallStrike =
        evaluateOkadaHalfSpaceDisplacement(1.0e-11, 2.0e-2, 1.5e-2, dipRadians, 2.0e-2, 1.0e-2, 0.25, 1.0, 1.0, 0.0);
    const DiscontinuityDisplacementSample negativeSmallStrike =
        evaluateOkadaHalfSpaceDisplacement(-1.0e-11, 2.0e-2, 1.5e-2, dipRadians, 2.0e-2, 1.0e-2, 0.25, 1.0, 1.0, 0.0);
    const double smallScaleContinuityError =
        glm::length(positiveSmallStrike.worldDisplacementMeters - negativeSmallStrike.worldDisplacementMeters);

    if (!(maximumDisplacementStepMeters < 1.0e-2 && maximumDamageStep < 1.0e-4 && maximumOccupancyStep < 1.0e-4 &&
          std::isfinite(smallScaleContinuityError) && smallScaleContinuityError < 1.0e-6)) {
        std::printf("[BrittleDiscontinuity] FAIL: continuity maxDu=%.3e maxDmg=%.3e maxOcc=%.3e okadaI5=%.3e\n",
                    maximumDisplacementStepMeters, maximumDamageStep, maximumOccupancyStep, smallScaleContinuityError);
        return false;
    }
    std::printf("[brittle-continuity] maxDu=%.3e m maxDmg=%.3e maxOcc=%.3e okadaI5=%.3e PASS\n",
                maximumDisplacementStepMeters, maximumDamageStep, maximumOccupancyStep, smallScaleContinuityError);
    return true;
}

} // namespace derivean::engine::test
