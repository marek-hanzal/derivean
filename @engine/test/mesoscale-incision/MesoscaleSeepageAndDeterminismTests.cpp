#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"
#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"
#include "mesoscale-incision/fn/SolveMesoscaleIncisionTile.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>

namespace derivean::engine::test {

namespace {

using namespace derivean::engine::mesoscaleIncision;
using namespace derivean::engine::brittleDiscontinuity;

[[nodiscard]] StratifiedHorizonDescriptor makeTestHorizon(std::size_t speciesSlot, double thicknessMeters,
                                                          float porosity, float cementation, float damage) noexcept {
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
    horizon.brittleDamageFraction = damage;
    horizon.fabricCoherenceFraction = 0.6f;
    return horizon;
}

[[nodiscard]] bool verifySubsurfaceMassBalanceAndOutcropSeepage() {
    MesoscaleIncisionParameters parameters{};
    parameters.coreSideCells = 32U;
    parameters.apronCells = 8U;
    parameters.nodeSpacingMeters = 16.0;
    parameters.evolutionStepCount = 0U;
    parameters.enableShellLatticeDiscontinuities = false;
    parameters.useFixedHeadOuterBoundary = false;

    const glm::dvec3 anchor = glm::normalize(glm::dvec3{0.0, 1.0, 0.0});
    DifferentialIncisionTile tile = createDifferentialIncisionTile(parameters, anchor, {1.0, 0.0, 0.0}, 0.0);

    // 60 m low-permeability sealing base (z = 0..60 m) overlain by 80 m high-permeability porous horizon (60..140 m).
    StratifiedHorizonProfile profile{};
    profile.baseElevationMeters = 0.0;
    profile.horizonCount = 2U;
    profile.horizons[0U] = makeTestHorizon(3U, 60.0, 0.04f, 0.70f, 0.0f);
    profile.horizons[1U] = makeTestHorizon(2U, 80.0, 0.28f, 0.25f, 0.0f);
    tile.horizonProfiles.push_back(profile);

    // Central incised valley down to z = 25 m intersecting the z = 60 m contact along both valley walls.
    const std::uint32_t gridSide = tile.gridSide;
    const double centerColumn = 0.5 * static_cast<double>(gridSide - 1U);
    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowIndex * gridSide + columnIndex;
            const double distanceFromAxis = std::abs(static_cast<double>(columnIndex) - centerColumn);
            double surfaceMeters = 125.0;
            if (distanceFromAxis <= 3.0) {
                surfaceMeters = 25.0;
            } else if (distanceFromAxis < 8.0) {
                surfaceMeters = 25.0 + 100.0 * ((distanceFromAxis - 3.0) / 5.0);
            }
            tile.surfaceElevationMeters[nodeIndex] = surfaceMeters;
            tile.precipitationRateMetersPerSecond[nodeIndex] = 2.0e-8;
        }
    }

    solveMesoscaleIncisionTile(tile, parameters);
    const SubsurfaceFluidTable sealedTable = tile.subsurfaceFluidTable;

    double outcropSeepageSum = 0.0;
    double valleyFloorSeepageSum = 0.0;
    double farPlateauSeepageSum = 0.0;
    double maximumSappingMultiplier = 1.0;
    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowIndex * gridSide + columnIndex;
            const SeepageFaceDischarge& face = sealedTable.seepageFaces[nodeIndex];
            const double distanceFromAxis = std::abs(static_cast<double>(columnIndex) - centerColumn);
            if (face.isActiveOutcropSeepage) {
                outcropSeepageSum += face.dischargeCubicMetersPerSecond;
                maximumSappingMultiplier = std::max(maximumSappingMultiplier, face.sappingErodibilityMultiplier);
            }
            if (tile.surfaceElevationMeters[nodeIndex] < 58.0) {
                valleyFloorSeepageSum += face.dischargeCubicMetersPerSecond;
            }
            if (distanceFromAxis > 14.0) {
                farPlateauSeepageSum += face.dischargeCubicMetersPerSecond;
            }
        }
    }
    const double outcropShare = outcropSeepageSum / std::max(sealedTable.totalSeepageCubicMetersPerSecond, 1.0e-18);

    // Fixed-head outer draining boundary: recharge == boundary outflow + seepage discharge.
    parameters.useFixedHeadOuterBoundary = true;
    solveMesoscaleIncisionTile(tile, parameters);
    const SubsurfaceFluidTable& drainingTable = tile.subsurfaceFluidTable;

    if (!(sealedTable.totalRechargeCubicMetersPerSecond > 0.0 && sealedTable.relativeMassBalanceError < 1.0e-5 &&
          outcropShare > 0.95 && valleyFloorSeepageSum == 0.0 && farPlateauSeepageSum == 0.0 &&
          maximumSappingMultiplier > 1.25 && drainingTable.relativeMassBalanceError < 1.0e-5 &&
          drainingTable.totalBoundaryOutflowCubicMetersPerSecond > 0.0 &&
          drainingTable.totalSeepageCubicMetersPerSecond > 0.0)) {
        std::printf("[MesoscaleIncision] FAIL: seepage sealedErr=%.3e drainErr=%.3e outcropShare=%.3f sapping=%.3f "
                    "floor=%.3e\n",
                    sealedTable.relativeMassBalanceError, drainingTable.relativeMassBalanceError, outcropShare,
                    maximumSappingMultiplier, valleyFloorSeepageSum);
        return false;
    }
    std::printf("[mesoscale-seepage] sealedErr=%.3e drainErr=%.3e outcropShare=%.4f sapping=%.2fx floor=%.1e PASS\n",
                sealedTable.relativeMassBalanceError, drainingTable.relativeMassBalanceError, outcropShare,
                maximumSappingMultiplier, valleyFloorSeepageSum);
    return true;
}

[[nodiscard]] bool verifyBitwiseWorkQueueDeterminism() {
    derivean::core::WorkQueue singleThreadQueue(1U);
    derivean::core::WorkQueue fourThreadQueue(4U);

    const glm::dvec3 anchor = glm::normalize(glm::dvec3{-0.5, 0.7, 0.51});
    const double dipRadians = 48.0 * degreesToRadiansFactor;
    glm::dvec3 strikeUnit{};
    glm::dvec3 upDipUnit{};
    glm::dvec3 upUnit{};
    buildRightHandedTangentBasis(anchor, glm::dvec3{0.7, 0.0, 0.7}, strikeUnit, upDipUnit, upUnit);
    const ShearDiscontinuityPlane plane{
        .centerOriginDirection = anchor,
        .strikeUnitDirection = strikeUnit,
        .upDipHorizontalUnitDirection = upDipUnit,
        .radialUpUnitDirection = upUnit,
        .referenceElevationMeters = 100.0,
        .strikeLengthMeters = 35'000.0,
        .downDipWidthMeters = 14'000.0,
        .lowerEdgeDepthMeters = 14'000.0 * std::sin(dipRadians),
        .dipAngleRadians = dipRadians,
        .strikeSlipMeters = 80.0,
        .dipSlipMeters = 300.0,
        .tensileOpeningMeters = 0.0,
        .poissonRatio = 0.25,
        .crushedZoneHalfWidthMeters = 110.0,
        .crushedZonePeakDamageFraction = 0.55,
        .supportPlateauRadiusMeters = macroShearPlateauRadiusMeters,
        .supportCutoffRadiusMeters = macroShearSupportRadiusMeters,
    };
    const std::array<ShearDiscontinuityPlane, 1U> planeSpan{plane};

    auto solveWithQueue = [&](derivean::core::WorkQueue* queue) {
        MesoscaleIncisionParameters parameters{};
        parameters.coreSideCells = 24U;
        parameters.apronCells = 6U;
        parameters.nodeSpacingMeters = 16.0;
        parameters.evolutionStepCount = 6U;
        parameters.stepDurationYears = 20'000.0;
        parameters.explicitDiscontinuityPlanes = planeSpan;
        parameters.workQueue = queue;

        DifferentialIncisionTile tile = createDifferentialIncisionTile(parameters, anchor, {1.0, 0.0, 0.0}, 100.0);
        tile.baseRegimeInput.signedHorizontalConvergencePerSecond = 1.5e-15;
        tile.baseRegimeInput.strikeCoherenceFraction = 0.8;
        tile.baseRegimeInput.brittleDamageFraction = 0.45;
        StratifiedHorizonProfile profile{};
        profile.baseElevationMeters = 0.0;
        profile.beddingDipGradientEast = 0.06;
        profile.horizonCount = 3U;
        profile.horizons[0U] = makeTestHorizon(3U, 55.0, 0.05f, 0.65f, 0.0f);
        profile.horizons[1U] = makeTestHorizon(2U, 45.0, 0.25f, 0.30f, 0.0f);
        profile.horizons[2U] = makeTestHorizon(1U, 35.0, 0.005f, 1.0f, 0.15f);
        tile.horizonProfiles.push_back(profile);

        for (std::uint32_t rowIndex = 0U; rowIndex < tile.gridSide; ++rowIndex) {
            for (std::uint32_t columnIndex = 0U; columnIndex < tile.gridSide; ++columnIndex) {
                const std::uint32_t nodeIndex = rowIndex * tile.gridSide + columnIndex;
                tile.surfaceElevationMeters[nodeIndex] =
                    135.0 - 1.4 * static_cast<double>(columnIndex) + 0.25 * static_cast<double>(rowIndex);
                tile.baseLevelElevationMeters[nodeIndex] = 20.0;
                tile.precipitationRateMetersPerSecond[nodeIndex] = 3.5e-8;
            }
        }
        solveMesoscaleIncisionTile(tile, parameters);
        return tile;
    };

    const DifferentialIncisionTile singleThreadTile = solveWithQueue(&singleThreadQueue);
    const DifferentialIncisionTile fourThreadTile = solveWithQueue(&fourThreadQueue);

    const auto doublesBitEqual = [](const std::vector<double>& firstValues,
                                    const std::vector<double>& secondValues) noexcept {
        if (firstValues.size() != secondValues.size()) {
            return false;
        }
        for (std::size_t valueIndex = 0U; valueIndex < firstValues.size(); ++valueIndex) {
            if (std::bit_cast<std::uint64_t>(firstValues[valueIndex]) !=
                std::bit_cast<std::uint64_t>(secondValues[valueIndex])) {
                return false;
            }
        }
        return true;
    };

    const bool elevationsBitExact =
        doublesBitEqual(singleThreadTile.surfaceElevationMeters, fourThreadTile.surfaceElevationMeters);
    const bool headsBitExact = doublesBitEqual(singleThreadTile.subsurfaceFluidTable.hydraulicHeadMeters,
                                               fourThreadTile.subsurfaceFluidTable.hydraulicHeadMeters);
    const bool dischargesBitExact = doublesBitEqual(singleThreadTile.accumulatedDischargeCubicMetersPerSecond,
                                                    fourThreadTile.accumulatedDischargeCubicMetersPerSecond);
    bool seepageBitExact = singleThreadTile.subsurfaceFluidTable.seepageFaces.size() ==
                           fourThreadTile.subsurfaceFluidTable.seepageFaces.size();
    for (std::size_t nodeIndex = 0U; seepageBitExact && nodeIndex < singleThreadTile.surfaceElevationMeters.size();
         ++nodeIndex) {
        const auto& firstFace = singleThreadTile.subsurfaceFluidTable.seepageFaces[nodeIndex];
        const auto& secondFace = fourThreadTile.subsurfaceFluidTable.seepageFaces[nodeIndex];
        if (std::bit_cast<std::uint64_t>(firstFace.dischargeCubicMetersPerSecond) !=
                std::bit_cast<std::uint64_t>(secondFace.dischargeCubicMetersPerSecond) ||
            firstFace.isActiveOutcropSeepage != secondFace.isActiveOutcropSeepage) {
            seepageBitExact = false;
        }
    }

    if (!(elevationsBitExact && headsBitExact && dischargesBitExact && seepageBitExact &&
          singleThreadTile.relativeSolidVolumeBalanceError < 1.0e-10)) {
        std::printf("[MesoscaleIncision] FAIL: 1T vs 4T bitwise determinism (z=%d h=%d q=%d s=%d)\n",
                    elevationsBitExact ? 1 : 0, headsBitExact ? 1 : 0, dischargesBitExact ? 1 : 0,
                    seepageBitExact ? 1 : 0);
        return false;
    }
    return true;
}

} // namespace

bool verifyMesoscaleSeepageAndWorkQueueDeterminism() {
    return verifySubsurfaceMassBalanceAndOutcropSeepage() && verifyBitwiseWorkQueueDeterminism();
}

} // namespace derivean::engine::test
