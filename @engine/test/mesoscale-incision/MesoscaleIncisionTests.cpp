#include "mesoscale-incision/MesoscaleIncisionTests.hpp"

#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"
#include "mesoscale-incision/fn/EvaluateHorizonMaterialProperties.hpp"
#include "mesoscale-incision/fn/SolveMesoscaleIncisionTile.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>

namespace derivean::engine::test {

[[nodiscard]] bool verifyMesoscaleSeepageAndWorkQueueDeterminism();
[[nodiscard]] bool verifyMesoscaleSignoriniCatchmentAndCoupling();
[[nodiscard]] bool verifyFractureConductivityExhumationContinuity();
[[nodiscard]] bool verifySteepHumidReliefMultigridConvergenceAndDeterminism();

namespace {

using namespace derivean::engine::mesoscaleIncision;

[[nodiscard]] StratifiedHorizonDescriptor makeCoarseHorizon(double targetThicknessMeters, float porosity,
                                                            float cementation, float brittleDamage) noexcept {
    const double solidDensity = constituentMaterialPropertyTable[2U].solidGrainDensityKilogramsPerCubicMeter;
    StratifiedHorizonDescriptor horizon{};
    horizon.coarseClasticMassPerAreaKilogramsPerSquareMeter =
        targetThicknessMeters * (1.0 - static_cast<double>(porosity)) * solidDensity;
    horizon.porosityFraction = porosity;
    horizon.cementationFraction = cementation;
    horizon.brittleDamageFraction = brittleDamage;
    horizon.fabricCoherenceFraction = 0.6f;
    return horizon;
}

[[nodiscard]] StratifiedHorizonDescriptor makeFineHorizon(double targetThicknessMeters, float porosity,
                                                          float cementation, float brittleDamage) noexcept {
    const double solidDensity = constituentMaterialPropertyTable[3U].solidGrainDensityKilogramsPerCubicMeter;
    StratifiedHorizonDescriptor horizon{};
    horizon.fineClasticMassPerAreaKilogramsPerSquareMeter =
        targetThicknessMeters * (1.0 - static_cast<double>(porosity)) * solidDensity;
    horizon.porosityFraction = porosity;
    horizon.cementationFraction = cementation;
    horizon.brittleDamageFraction = brittleDamage;
    horizon.fabricCoherenceFraction = 0.4f;
    return horizon;
}

[[nodiscard]] StratifiedHorizonDescriptor makeFelsicHorizon(double targetThicknessMeters,
                                                            float brittleDamage) noexcept {
    const double solidDensity = constituentMaterialPropertyTable[1U].solidGrainDensityKilogramsPerCubicMeter;
    StratifiedHorizonDescriptor horizon{};
    horizon.felsicSilicateMassPerAreaKilogramsPerSquareMeter = targetThicknessMeters * 0.995 * solidDensity;
    horizon.porosityFraction = 0.005f;
    horizon.cementationFraction = 1.0f;
    horizon.brittleDamageFraction = brittleDamage;
    horizon.fabricCoherenceFraction = 0.85f;
    return horizon;
}

[[nodiscard]] bool verifyKozenyCarmanAndSnowPermeability() {
    const StratifiedHorizonDescriptor coarsePorous = makeCoarseHorizon(40.0, 0.26f, 0.30f, 0.0f);
    const StratifiedHorizonDescriptor fineTight = makeFineHorizon(40.0, 0.05f, 0.65f, 0.0f);
    const StratifiedHorizonDescriptor intactCrystalline = makeFelsicHorizon(80.0, 0.0f);
    const StratifiedHorizonDescriptor fracturedCrystalline = makeFelsicHorizon(80.0, 0.72f);

    const EvaluatedHorizonProperties coarseProperties = evaluateStratifiedHorizonProperties(
        coarsePorous, glm::dvec3{0.0, 1.0, 0.0}, glm::dvec3{1.0, 0.0, 0.0}, 0.0, 0.0, 0.0,
        defaultCarrierFluidDensityKilogramsPerCubicMeter, defaultCarrierFluidDynamicViscosityPascalSeconds,
        defaultSurfaceGravityMetersPerSecondSquared);
    const EvaluatedHorizonProperties fineProperties = evaluateStratifiedHorizonProperties(
        fineTight, glm::dvec3{0.0, 1.0, 0.0}, glm::dvec3{1.0, 0.0, 0.0}, 0.0, 0.0, 0.0,
        defaultCarrierFluidDensityKilogramsPerCubicMeter, defaultCarrierFluidDynamicViscosityPascalSeconds,
        defaultSurfaceGravityMetersPerSecondSquared);
    const EvaluatedHorizonProperties intactProperties = evaluateStratifiedHorizonProperties(
        intactCrystalline, glm::dvec3{0.0, 1.0, 0.0}, glm::dvec3{1.0, 0.0, 0.0}, 0.0, 0.0, 0.0,
        defaultCarrierFluidDensityKilogramsPerCubicMeter, defaultCarrierFluidDynamicViscosityPascalSeconds,
        defaultSurfaceGravityMetersPerSecondSquared);
    const EvaluatedHorizonProperties fracturedProperties = evaluateStratifiedHorizonProperties(
        fracturedCrystalline, glm::dvec3{0.0, 1.0, 0.0}, glm::dvec3{1.0, 0.0, 0.0}, 0.0, 0.0, 0.0,
        defaultCarrierFluidDensityKilogramsPerCubicMeter, defaultCarrierFluidDynamicViscosityPascalSeconds,
        defaultSurfaceGravityMetersPerSecondSquared);

    // Exact analytical Kozeny-Carman check using the stored float-precision porosity/cementation values.
    const double storedPorosity = static_cast<double>(coarsePorous.porosityFraction);
    const double storedCementation = static_cast<double>(coarsePorous.cementationFraction);
    const double connectedPorosity = storedPorosity * (1.0 - cementationPoreThroatOcclusionFactor * storedCementation);
    const double grainDiameter = constituentMaterialPropertyTable[2U].characteristicGrainDiameterMeters;
    const double expectedMatrixPermeability =
        (connectedPorosity * connectedPorosity * connectedPorosity * grainDiameter * grainDiameter) /
        (kozenyCarmanSphericalConstant * (1.0 - connectedPorosity) * (1.0 - connectedPorosity));
    const double relativeKozenyError =
        std::abs(coarseProperties.matrixPermeabilitySquareMeters - expectedMatrixPermeability) /
        expectedMatrixPermeability;

    if (!(std::abs(coarseProperties.thicknessMeters - 40.0) < 1.0e-9 && relativeKozenyError < 1.0e-12 &&
          coarseProperties.horizontalFracturePermeabilitySquareMeters == 0.0 &&
          coarseProperties.matrixPermeabilitySquareMeters > fineProperties.matrixPermeabilitySquareMeters * 1.0e5 &&
          intactProperties.horizontalFracturePermeabilitySquareMeters == 0.0 &&
          fracturedProperties.horizontalFracturePermeabilitySquareMeters >
              intactProperties.effectiveHorizontalPermeabilitySquareMeters * 1.0e6)) {
        std::printf("[MesoscaleIncision] FAIL: Kozeny-Carman / Snow permeability check (err=%.3e)\n",
                    relativeKozenyError);
        return false;
    }
    std::printf("[mesoscale-permeability] kozenyErr=%.3e coarseOverFine=%.2e fracOverIntact=%.2e PASS\n",
                relativeKozenyError,
                coarseProperties.matrixPermeabilitySquareMeters /
                    std::max(fineProperties.matrixPermeabilitySquareMeters, 1.0e-30),
                fracturedProperties.horizontalFracturePermeabilitySquareMeters /
                    std::max(intactProperties.effectiveHorizontalPermeabilitySquareMeters, 1.0e-30));
    return true;
}

[[nodiscard]] bool verifyDifferentialIncisionAndCuestaBenches() {
    MesoscaleIncisionParameters parameters{};
    parameters.coreSideCells = 32U;
    parameters.apronCells = 8U;
    parameters.nodeSpacingMeters = 16.0;
    parameters.evolutionStepCount = 14U;
    parameters.stepDurationYears = 30'000.0;
    parameters.enableShellLatticeDiscontinuities = false;
    parameters.enableSeepageSappingCoupling = false;

    const glm::dvec3 anchor = glm::normalize(glm::dvec3{0.3, 0.9, 0.3});
    DifferentialIncisionTile stratifiedTile = createDifferentialIncisionTile(parameters, anchor, {1.0, 0.0, 0.0}, 0.0);

    // Alternating competent and weak tilted horizons (+0.14 east dip) producing stepped benches and cuestas.
    StratifiedHorizonProfile alternatingProfile{};
    alternatingProfile.baseElevationMeters = 0.0;
    alternatingProfile.beddingDipGradientEast = 0.14;
    alternatingProfile.horizonCount = 6U;
    alternatingProfile.horizons[0U] = makeFelsicHorizon(35.0, 0.0f);
    alternatingProfile.horizons[1U] = makeFineHorizon(24.0, 0.18f, 0.12f, 0.0f);
    alternatingProfile.horizons[2U] = makeFelsicHorizon(18.0, 0.0f);
    alternatingProfile.horizons[3U] = makeFineHorizon(24.0, 0.18f, 0.12f, 0.0f);
    alternatingProfile.horizons[4U] = makeFelsicHorizon(18.0, 0.0f);
    alternatingProfile.horizons[5U] = makeFineHorizon(30.0, 0.18f, 0.12f, 0.0f);
    stratifiedTile.horizonProfiles.push_back(alternatingProfile);

    // Uniform control tile with homogeneous stratigraphy for direct morphological comparison.
    DifferentialIncisionTile uniformTile = stratifiedTile;
    StratifiedHorizonProfile uniformProfile{};
    uniformProfile.baseElevationMeters = 0.0;
    uniformProfile.horizonCount = 1U;
    uniformProfile.horizons[0U] = makeCoarseHorizon(220.0, 0.10f, 0.55f, 0.0f);
    uniformTile.horizonProfiles[0U] = uniformProfile;

    const std::uint32_t gridSide = stratifiedTile.gridSide;
    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowIndex * gridSide + columnIndex;
            const double eastFraction = static_cast<double>(columnIndex) / static_cast<double>(gridSide - 1U);
            const double centerOffset =
                std::abs(static_cast<double>(rowIndex) - 0.5 * static_cast<double>(gridSide - 1U));
            const double baseRamp = 180.0 - 95.0 * eastFraction + 0.35 * centerOffset;
            stratifiedTile.surfaceElevationMeters[nodeIndex] = baseRamp;
            uniformTile.surfaceElevationMeters[nodeIndex] = baseRamp;
            stratifiedTile.baseLevelElevationMeters[nodeIndex] = 20.0;
            uniformTile.baseLevelElevationMeters[nodeIndex] = 20.0;
            stratifiedTile.precipitationRateMetersPerSecond[nodeIndex] = 4.5e-8;
            uniformTile.precipitationRateMetersPerSecond[nodeIndex] = 4.5e-8;
            if (columnIndex == 1U && centerOffset < 2.5) {
                stratifiedTile.boundaryInflowDischargeCubicMetersPerSecond[nodeIndex] = 0.25;
                uniformTile.boundaryInflowDischargeCubicMetersPerSecond[nodeIndex] = 0.25;
            }
        }
    }

    solveMesoscaleIncisionTile(stratifiedTile, parameters);
    solveMesoscaleIncisionTile(uniformTile, parameters);

    const std::uint32_t centerRow = gridSide / 2U;
    double stratifiedStepCurvatureSum = 0.0;
    double uniformStepCurvatureSum = 0.0;
    std::array<std::uint8_t, maximumStratigraphicHorizonsPerColumn> horizonSeen{};
    for (std::uint32_t columnIndex = 4U; columnIndex + 4U < gridSide; ++columnIndex) {
        const std::uint32_t centerIndex = centerRow * gridSide + columnIndex;
        horizonSeen[stratifiedTile.exposedHorizonIndices[centerIndex]] = 1U;
        stratifiedStepCurvatureSum += std::abs(stratifiedTile.surfaceElevationMeters[centerIndex - 1U] -
                                               2.0 * stratifiedTile.surfaceElevationMeters[centerIndex] +
                                               stratifiedTile.surfaceElevationMeters[centerIndex + 1U]);
        uniformStepCurvatureSum += std::abs(uniformTile.surfaceElevationMeters[centerIndex - 1U] -
                                            2.0 * uniformTile.surfaceElevationMeters[centerIndex] +
                                            uniformTile.surfaceElevationMeters[centerIndex + 1U]);
    }
    std::uint32_t distinctExposedHorizons = 0U;
    for (const std::uint8_t seen : horizonSeen) {
        distinctExposedHorizons += seen;
    }

    if (!(stratifiedTile.relativeSolidVolumeBalanceError < 1.0e-10 &&
          uniformTile.relativeSolidVolumeBalanceError < 1.0e-10 && distinctExposedHorizons >= 3U &&
          stratifiedStepCurvatureSum > uniformStepCurvatureSum * 1.45)) {
        std::printf("[MesoscaleIncision] FAIL: bench/cuesta contrast (strat=%.3f unif=%.3f horiz=%u volErr=%.3e)\n",
                    stratifiedStepCurvatureSum, uniformStepCurvatureSum, distinctExposedHorizons,
                    stratifiedTile.relativeSolidVolumeBalanceError);
        return false;
    }
    std::printf("[mesoscale-incision] cuestaCurvature=%.2f/%.2f (%.2fx) horizons=%u solidVolErr=%.3e PASS\n",
                stratifiedStepCurvatureSum, uniformStepCurvatureSum,
                stratifiedStepCurvatureSum / std::max(uniformStepCurvatureSum, 1.0e-9), distinctExposedHorizons,
                stratifiedTile.relativeSolidVolumeBalanceError);
    return true;
}

} // namespace

bool checkMesoscaleIncision() {
    return verifyKozenyCarmanAndSnowPermeability() && verifyDifferentialIncisionAndCuestaBenches() &&
           verifyMesoscaleSeepageAndWorkQueueDeterminism() && verifyMesoscaleSignoriniCatchmentAndCoupling() &&
           verifyFractureConductivityExhumationContinuity() &&
           verifySteepHumidReliefMultigridConvergenceAndDeterminism();
}

} // namespace derivean::engine::test
