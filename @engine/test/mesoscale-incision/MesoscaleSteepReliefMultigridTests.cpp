#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"
#include "mesoscale-incision/fn/SolveMesoscaleIncisionTile.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::mesoscaleIncision;

[[nodiscard]] StratifiedHorizonDescriptor makeSteepReliefHorizon(std::size_t speciesSlot, double thicknessMeters,
                                                                 float porosity, float cementation,
                                                                 float brittleDamage) noexcept {
    const double solidDensity = constituentMaterialPropertyTable[speciesSlot].solidGrainDensityKilogramsPerCubicMeter;
    const double massPerArea = thicknessMeters * (1.0 - static_cast<double>(porosity)) * solidDensity;
    StratifiedHorizonDescriptor horizon{};
    if (speciesSlot == 1U) {
        horizon.felsicSilicateMassPerAreaKilogramsPerSquareMeter = massPerArea;
    } else if (speciesSlot == 2U) {
        horizon.coarseClasticMassPerAreaKilogramsPerSquareMeter = massPerArea;
    } else {
        horizon.fineClasticMassPerAreaKilogramsPerSquareMeter = massPerArea;
    }
    horizon.porosityFraction = porosity;
    horizon.cementationFraction = cementation;
    horizon.brittleDamageFraction = brittleDamage;
    horizon.fabricCoherenceFraction = 0.65f;
    return horizon;
}

[[nodiscard]] DifferentialIncisionTile buildSteepHumidProductionTile(const MesoscaleIncisionParameters& parameters) {
    const glm::dvec3 anchor = glm::normalize(glm::dvec3{0.42, 0.78, -0.46});
    DifferentialIncisionTile tile = createDifferentialIncisionTile(parameters, anchor, {1.0, 0.0, 0.0}, 1'600.0);

    // High-contrast dipping multi-layer stratigraphy matching steep +2,349 m humid upland relief (#585).
    StratifiedHorizonProfile dippingProfile{};
    dippingProfile.baseElevationMeters = 1'100.0;
    dippingProfile.beddingDipGradientEast = 0.14;
    dippingProfile.beddingDipGradientNorth = -0.10;
    dippingProfile.horizonCount = 5U;
    dippingProfile.horizons[0U] = makeSteepReliefHorizon(1U, 300.0, 0.008f, 0.96f, 0.12f);
    dippingProfile.horizons[1U] = makeSteepReliefHorizon(3U, 120.0, 0.04f, 0.72f, 0.04f);
    dippingProfile.horizons[2U] = makeSteepReliefHorizon(2U, 380.0, 0.28f, 0.22f, 0.18f);
    dippingProfile.horizons[3U] = makeSteepReliefHorizon(3U, 100.0, 0.05f, 0.68f, 0.05f);
    dippingProfile.horizons[4U] = makeSteepReliefHorizon(2U, 600.0, 0.26f, 0.25f, 0.24f);
    tile.horizonProfiles.push_back(dippingProfile);

    const std::uint32_t gridSide = tile.gridSide;
    const double halfGrid = 0.5 * static_cast<double>(gridSide - 1U);
    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        const double northNormalized = (static_cast<double>(rowIndex) - halfGrid) / halfGrid;
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const double eastNormalized = (static_cast<double>(columnIndex) - halfGrid) / halfGrid;
            const std::uint32_t nodeIndex = rowIndex * gridSide + columnIndex;
            const double radialDistance = std::hypot(eastNormalized, northNormalized);
            const double ridgeWave = 220.0 * std::sin(2.4 * eastNormalized) * std::cos(1.9 * northNormalized);
            const double incisedTrough = 260.0 * std::exp(-18.0 * (eastNormalized - 0.15 * northNormalized) *
                                                          (eastNormalized - 0.15 * northNormalized));
            const double elevationMeters = 2'349.0 - 680.0 * radialDistance + ridgeWave - incisedTrough;
            tile.surfaceElevationMeters[nodeIndex] = elevationMeters;
            tile.baseLevelElevationMeters[nodeIndex] = elevationMeters - 800.0;
            tile.precipitationRateMetersPerSecond[nodeIndex] = 6.5e-8;
        }
    }
    return tile;
}

[[nodiscard]] bool vectorsBitwiseEqual(const std::vector<double>& firstValues,
                                       const std::vector<double>& secondValues) noexcept {
    if (firstValues.size() != secondValues.size()) {
        return false;
    }
    for (std::size_t index = 0U; index < firstValues.size(); ++index) {
        if (std::bit_cast<std::uint64_t>(firstValues[index]) != std::bit_cast<std::uint64_t>(secondValues[index])) {
            return false;
        }
    }
    return true;
}

} // namespace

// Regression test [#585]: steep +2,349 m humid dipping high-contrast 152x152 production mesoscale tile must solve
// all 3 coupled evolution steps well under 150 ms with bounded finite heads, nonnegative saturated thickness, tight
// mass conservation, and 1T == 4T bitwise determinism.
bool verifySteepHumidReliefMultigridConvergenceAndDeterminism() {
    derivean::core::WorkQueue singleThreadQueue(1U);
    derivean::core::WorkQueue fourThreadQueue(4U);

    MesoscaleIncisionParameters singleThreadParameters{
        .coreSideCells = 120U,
        .apronCells = 16U,
        .nodeSpacingMeters = 16.29,
        .evolutionStepCount = 3U,
        .stepDurationYears = 30'000.0,
        .enableShellLatticeDiscontinuities = false,
        .enableSeepageSappingCoupling = true,
        .useFixedHeadOuterBoundary = true,
        .workQueue = &singleThreadQueue,
    };
    MesoscaleIncisionParameters fourThreadParameters = singleThreadParameters;
    fourThreadParameters.workQueue = &fourThreadQueue;

    DifferentialIncisionTile singleThreadTile = buildSteepHumidProductionTile(singleThreadParameters);
    DifferentialIncisionTile fourThreadTile = singleThreadTile;

    const auto startFourThread = std::chrono::steady_clock::now();
    solveMesoscaleIncisionTile(fourThreadTile, fourThreadParameters);
    const double fourThreadMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startFourThread).count();

    const auto startSingleThread = std::chrono::steady_clock::now();
    solveMesoscaleIncisionTile(singleThreadTile, singleThreadParameters);
    const double singleThreadMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startSingleThread).count();

    const SubsurfaceFluidTable& table = fourThreadTile.subsurfaceFluidTable;
    const PorousPermeabilityField& field = fourThreadTile.permeabilityField;
    bool allHeadsBoundedAndFinite = true;
    std::size_t activeNodeCount = 0U;
    for (std::size_t nodeIndex = 0U; nodeIndex < table.hydraulicHeadMeters.size(); ++nodeIndex) {
        const double headMeters = table.hydraulicHeadMeters[nodeIndex];
        const double thicknessMeters = table.saturatedThicknessMeters[nodeIndex];
        const double baseMeters = field.sealingBaseElevationMeters[nodeIndex];
        const double surfaceMeters = fourThreadTile.surfaceElevationMeters[nodeIndex];
        if (!std::isfinite(headMeters) || !std::isfinite(thicknessMeters) || thicknessMeters < 0.0) {
            allHeadsBoundedAndFinite = false;
            break;
        }
        if (field.activePermeableMask[nodeIndex] != 0U) {
            ++activeNodeCount;
            if (headMeters < baseMeters - 1.0e-9 || headMeters > surfaceMeters + 1.0e-9) {
                allHeadsBoundedAndFinite = false;
                break;
            }
        }
    }

    const bool elevationsBitExact =
        vectorsBitwiseEqual(singleThreadTile.surfaceElevationMeters, fourThreadTile.surfaceElevationMeters);
    const bool headsBitExact = vectorsBitwiseEqual(singleThreadTile.subsurfaceFluidTable.hydraulicHeadMeters,
                                                   fourThreadTile.subsurfaceFluidTable.hydraulicHeadMeters);
    const bool dischargesBitExact = vectorsBitwiseEqual(singleThreadTile.accumulatedDischargeCubicMetersPerSecond,
                                                        fourThreadTile.accumulatedDischargeCubicMetersPerSecond);
    const bool passed = activeNodeCount > 1'000U && allHeadsBoundedAndFinite && fourThreadMilliseconds < 150.0 &&
                        table.relativeMassBalanceError < 1.0e-3 &&
                        fourThreadTile.relativeSolidVolumeBalanceError < 1.0e-10 && elevationsBitExact &&
                        headsBitExact && dischargesBitExact;
    std::printf("[mesoscale-steep-585] 152x152 3-step: 4T=%.2f ms 1T=%.2f ms active=%zu fluidMassErr=%.3e "
                "solidVolErr=%.3e iters=%u bitExact=(z=%d,h=%d,q=%d) %s\n",
                fourThreadMilliseconds, singleThreadMilliseconds, activeNodeCount, table.relativeMassBalanceError,
                fourThreadTile.relativeSolidVolumeBalanceError, table.convergedOuterIterations,
                elevationsBitExact ? 1 : 0, headsBitExact ? 1 : 0, dischargesBitExact ? 1 : 0,
                passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::engine::test
