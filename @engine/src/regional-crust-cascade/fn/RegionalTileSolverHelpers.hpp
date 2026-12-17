#pragma once

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"
#include "regional-crust-cascade/fn/SampleRegionalCrustTile.hpp"
#include "regional-crust-cascade/fn/StepConservativeGravityCurrent.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

// Deterministic row-band dispatcher over a regional tile grid (identical execution order per cell across 1T and NT).
template <typename Body>
inline void runRegionalTileRowBatches(std::uint32_t rowCount, core::WorkQueue* workQueue, Body&& body) {
    constexpr std::uint32_t rowsPerBatch = 16U;
    const std::size_t batchCount = (static_cast<std::size_t>(rowCount) + rowsPerBatch - 1U) / rowsPerBatch;
    if (workQueue != nullptr && batchCount > 1U) {
        workQueue->runBatch(batchCount, [&](std::size_t batchIndex) noexcept {
            const std::uint32_t beginRow = static_cast<std::uint32_t>(batchIndex * rowsPerBatch);
            const std::uint32_t endRow = std::min(beginRow + rowsPerBatch, rowCount);
            body(beginRow, endRow);
        });
    } else {
        body(0U, rowCount);
    }
}

// Populates an exact zero-perturbation flat child tile inheriting its parent's uniform elevation.
inline void populateTriviallyFlatChildTile(const RegionalCrustTile& parentTile, RegionalCrustTile& tileOut) {
    constexpr std::size_t totalCells = regionalTileTotalCellCount;
    tileOut.isTriviallyFlat = true;
    tileOut.minimumElevationMeters = parentTile.minimumElevationMeters;
    tileOut.maximumElevationMeters = parentTile.maximumElevationMeters;
    tileOut.elevationMeters.assign(totalCells, parentTile.minimumElevationMeters);
    tileOut.intactElevationMeters.assign(totalCells, parentTile.minimumElevationMeters);
    tileOut.granularThicknessMeters.assign(totalCells, 0.0f);
    tileOut.rockDamage.assign(totalCells, 0.0f);
    tileOut.exhumationDepthMeters.assign(totalCells, 0.0f);
    tileOut.caprockCompetence.assign(totalCells, 0.75f);
    tileOut.ejectaOpacity.assign(totalCells, 0.0f);
    tileOut.ejectaExhumationDepthMeters.assign(totalCells, 0.0f);
    tileOut.principalAxisU.assign(totalCells, 1.0f);
    tileOut.principalAxisV.assign(totalCells, 0.0f);
    tileOut.principalAnisotropy.assign(totalCells, 0.0f);
}

// Prepares thermo-viscous solidification state for active mobile fluid cells across Stage A, Stage B, and Stage C.
[[nodiscard]] inline ThermoViscousSolidificationState prepareTileThermoViscousSolidification(
    RegionalCrustTile& tileInOut, float referenceAmbientSkinKelvin, float referenceSolidusKelvin,
    float referenceLiquidusKelvin, float referenceThermalEmissivity, double radiativeCoolingDurationSeconds,
    std::vector<float>& fluidTemperatureKelvinOut) {
    constexpr std::size_t totalCells = regionalTileTotalCellCount;
    const float eruptionKelvin =
        referenceSolidusKelvin + 0.85f * std::max(referenceLiquidusKelvin - referenceSolidusKelvin, 20.0f);
    fluidTemperatureKelvinOut.assign(totalCells, referenceAmbientSkinKelvin);
    if (tileInOut.quenchedCrustFraction.size() != totalCells) {
        tileInOut.quenchedCrustFraction.assign(totalCells, 0.0f);
    }
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        if (tileInOut.emplacedFluidThicknessMeters[cellIndex] > 1.0e-3f) {
            fluidTemperatureKelvinOut[cellIndex] = eruptionKelvin;
        }
    }
    return ThermoViscousSolidificationState{
        .ambientTemperatureKelvin = static_cast<double>(referenceAmbientSkinKelvin),
        .solidusTemperatureKelvin = static_cast<double>(referenceSolidusKelvin),
        .liquidusTemperatureKelvin = static_cast<double>(referenceLiquidusKelvin),
        .thermalEmissivity = static_cast<double>(referenceThermalEmissivity),
        .radiativeCoolingDurationSeconds = radiativeCoolingDurationSeconds,
        .intactElevationMetersInOut = &tileInOut.intactElevationMeters,
        .fluidTemperatureKelvinInOut = &fluidTemperatureKelvinOut,
        .quenchedCrustFractionInOut = &tileInOut.quenchedCrustFraction,
    };
}

// Finalizes active mobile-fluid and quenched-crust flags and releases empty optional vectors to keep tile memory tight.
inline void finalizeTileFluidAndQuenchedFlags(RegionalCrustTile& tileInOut, bool releaseEmptyMobileFluidVector) {
    constexpr std::size_t totalCells = regionalTileTotalCellCount;
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        if (tileInOut.quenchedCrustFraction[cellIndex] > 1.0e-4f) {
            tileInOut.hasQuenchedCrust = true;
        }
        if (tileInOut.emplacedFluidThicknessMeters[cellIndex] > 1.0e-3f) {
            tileInOut.hasMobileFluid = true;
        }
        if (tileInOut.hasQuenchedCrust && tileInOut.hasMobileFluid) {
            break;
        }
    }
    if (!tileInOut.hasQuenchedCrust) {
        tileInOut.quenchedCrustFraction.clear();
    }
    if (releaseEmptyMobileFluidVector && !tileInOut.hasMobileFluid) {
        tileInOut.emplacedFluidThicknessMeters.clear();
    }
}

struct ChildTileUpsampleCapabilities {
    bool parentHasIntact = false;
    bool parentHasImpactBreccia = false;
    bool parentHasQuenchedCrust = false;
    bool parentHasFluid = false;
};

// Allocates child tile structure-of-arrays buffers and detects optional parent breccia / fluid / quenched channels.
[[nodiscard]] inline ChildTileUpsampleCapabilities allocateChildTileUpsampleBuffers(const RegionalCrustTile& parentTile,
                                                                                    RegionalCrustTile& tileOut) {
    constexpr std::size_t totalCells = regionalTileTotalCellCount;
    const ChildTileUpsampleCapabilities capabilities{
        .parentHasIntact = parentTile.intactElevationMeters.size() == totalCells,
        .parentHasImpactBreccia = parentTile.hasImpactBreccia && parentTile.impactBrecciaDamage.size() == totalCells,
        .parentHasQuenchedCrust = parentTile.hasQuenchedCrust && parentTile.quenchedCrustFraction.size() == totalCells,
        .parentHasFluid = parentTile.hasMobileFluid && parentTile.emplacedFluidThicknessMeters.size() == totalCells,
    };
    tileOut.elevationMeters.resize(totalCells);
    tileOut.intactElevationMeters.resize(totalCells);
    tileOut.granularThicknessMeters.resize(totalCells);
    tileOut.rockDamage.resize(totalCells);
    tileOut.exhumationDepthMeters.resize(totalCells);
    tileOut.caprockCompetence.resize(totalCells);
    tileOut.ejectaOpacity.resize(totalCells);
    tileOut.ejectaExhumationDepthMeters.resize(totalCells);
    tileOut.principalAxisU.resize(totalCells);
    tileOut.principalAxisV.resize(totalCells);
    tileOut.principalAnisotropy.resize(totalCells);
    tileOut.hasAnyEjecta = parentTile.hasAnyEjecta;
    tileOut.hasImpactBreccia = capabilities.parentHasImpactBreccia;
    tileOut.hasQuenchedCrust = capabilities.parentHasQuenchedCrust;
    if (capabilities.parentHasImpactBreccia) {
        tileOut.impactBrecciaDamage.resize(totalCells);
    }
    if (capabilities.parentHasQuenchedCrust || capabilities.parentHasFluid) {
        tileOut.quenchedCrustFraction.assign(totalCells, 0.0f);
    }
    if (capabilities.parentHasFluid) {
        tileOut.emplacedFluidThicknessMeters.resize(totalCells);
    }
    return capabilities;
}

struct UpsampledChildCellResult {
    float mobileFluidMeters{0.0f};
    double radiantExcessFourthKelvin{0.0};
};

// Upsamples one child tile cell from its parent tile (recording equal-angle cell geometry and computing Fritsch-Carlson
// monotone bicubic intact bedrock elevation plus positivity-preserving bilinear state fields).
[[nodiscard]] inline UpsampledChildCellResult upsampleChildCellStateFromParent(
    const RegionalCrustTile& parentTile, const std::vector<float>& parentIntactGrid,
    const ChildTileUpsampleCapabilities& capabilities, const TileAxisTangents& axisTangents, std::uint8_t faceIndex,
    double coordinateStep, double planetRadiusMeters, std::uint32_t row, std::uint32_t column, double parentX,
    int baseY, float fractionY, float bilinearY, std::size_t parentRow0, std::size_t parentRow1, int maximumIndex,
    std::size_t childCellIndex, std::vector<core::Vector3Double>& unitDirectionsOut, std::vector<float>& spacingUOut,
    std::vector<float>& spacingVOut, std::vector<float>& cellAreaOut, RegionalCrustTile& tileOut,
    bool sampleRadiantConduit = false, double ambientFourthPower = 0.0) noexcept {
    const auto geometry = computeCubeSphereCellGeometryFromTangents(
        faceIndex, axisTangents.tangentU[column], axisTangents.derivativeU[column], axisTangents.tangentV[row],
        axisTangents.derivativeV[row], coordinateStep, planetRadiusMeters);
    unitDirectionsOut[childCellIndex] = geometry.unitDirection;
    spacingUOut[childCellIndex] = static_cast<float>(geometry.spacingMetersU);
    spacingVOut[childCellIndex] = static_cast<float>(geometry.spacingMetersV);
    cellAreaOut[childCellIndex] = static_cast<float>(geometry.spacingMetersU * geometry.spacingMetersV);

    const int baseX = static_cast<int>(std::floor(parentX));
    const float fractionX = static_cast<float>(parentX - static_cast<double>(baseX));
    const int indexX0 = std::clamp(baseX, 0, maximumIndex);
    const int indexX1 = std::min(indexX0 + 1, maximumIndex);
    const float bilinearX = std::clamp(fractionX, 0.0f, 1.0f);
    const std::size_t index00 = parentRow0 + static_cast<std::size_t>(indexX0);
    const std::size_t index10 = parentRow0 + static_cast<std::size_t>(indexX1);
    const std::size_t index01 = parentRow1 + static_cast<std::size_t>(indexX0);
    const std::size_t index11 = parentRow1 + static_cast<std::size_t>(indexX1);
    const float weight00 = (1.0f - bilinearX) * (1.0f - bilinearY);
    const float weight10 = bilinearX * (1.0f - bilinearY);
    const float weight01 = (1.0f - bilinearX) * bilinearY;
    const float weight11 = bilinearX * bilinearY;

    const auto readBilinear = [&](const std::vector<float>& grid) noexcept {
        return weight00 * grid[index00] + weight10 * grid[index10] + weight01 * grid[index01] +
               weight11 * grid[index11];
    };
    const float intactElevation = sampleMonotoneBicubicGrid(parentIntactGrid, baseX, baseY, fractionX, fractionY);
    const float granularMeters = std::max(0.0f, readBilinear(parentTile.granularThicknessMeters));
    float mobileFluidMeters = 0.0f;
    if (capabilities.parentHasFluid) {
        mobileFluidMeters = std::max(0.0f, readBilinear(parentTile.emplacedFluidThicknessMeters));
        tileOut.emplacedFluidThicknessMeters[childCellIndex] = mobileFluidMeters;
    }
    tileOut.intactElevationMeters[childCellIndex] = intactElevation;
    tileOut.granularThicknessMeters[childCellIndex] = granularMeters;
    tileOut.elevationMeters[childCellIndex] = intactElevation + granularMeters + mobileFluidMeters;
    tileOut.rockDamage[childCellIndex] = std::clamp(readBilinear(parentTile.rockDamage), 0.0f, 1.0f);
    if (capabilities.parentHasImpactBreccia) {
        tileOut.impactBrecciaDamage[childCellIndex] =
            std::clamp(readBilinear(parentTile.impactBrecciaDamage), 0.0f, 1.0f);
    }
    tileOut.exhumationDepthMeters[childCellIndex] = std::max(0.0f, readBilinear(parentTile.exhumationDepthMeters));
    tileOut.caprockCompetence[childCellIndex] = std::clamp(readBilinear(parentTile.caprockCompetence), 0.10f, 1.0f);
    tileOut.ejectaOpacity[childCellIndex] = std::clamp(readBilinear(parentTile.ejectaOpacity), 0.0f, 1.0f);
    tileOut.ejectaExhumationDepthMeters[childCellIndex] =
        std::max(0.0f, readBilinear(parentTile.ejectaExhumationDepthMeters));
    if (capabilities.parentHasQuenchedCrust) {
        tileOut.quenchedCrustFraction[childCellIndex] =
            std::clamp(readBilinear(parentTile.quenchedCrustFraction), 0.0f, 1.0f);
    }
    const float rawAxisU = readBilinear(parentTile.principalAxisU);
    const float rawAxisV = readBilinear(parentTile.principalAxisV);
    const float axisLength = std::hypot(rawAxisU, rawAxisV);
    tileOut.principalAxisU[childCellIndex] = axisLength > 1.0e-5f ? (rawAxisU / axisLength) : 1.0f;
    tileOut.principalAxisV[childCellIndex] = axisLength > 1.0e-5f ? (rawAxisV / axisLength) : 0.0f;
    tileOut.principalAnisotropy[childCellIndex] = std::clamp(readBilinear(parentTile.principalAnisotropy), 0.0f, 1.0f);
    double radiantExcessFourthKelvin = 0.0;
    if (sampleRadiantConduit) {
        const auto readExcessFourth = [&](std::size_t parentCell) noexcept -> double {
            const double kelvin = static_cast<double>(parentTile.radiantTemperatureOverrideKelvin[parentCell]);
            if (kelvin <= 1.0) {
                return 0.0;
            }
            const double squared = kelvin * kelvin;
            return std::max(0.0, squared * squared - ambientFourthPower);
        };
        radiantExcessFourthKelvin = static_cast<double>(weight00) * readExcessFourth(index00) +
                                    static_cast<double>(weight10) * readExcessFourth(index10) +
                                    static_cast<double>(weight01) * readExcessFourth(index01) +
                                    static_cast<double>(weight11) * readExcessFourth(index11);
    }
    return {mobileFluidMeters, radiantExcessFourthKelvin};
}

} // namespace derivean::engine::regionalCrustCascade
