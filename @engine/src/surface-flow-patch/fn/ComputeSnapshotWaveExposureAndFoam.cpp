#include "surface-flow-patch/fn/ComputeSnapshotWaveExposureAndFoam.hpp"

#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "frame-arena/service/ScopedFrameArenaCheckpoint.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "math/fn/Smoothstep.hpp"
#include "surface-flow-patch/fn/ComputeSnapshotWaveExposureCache.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

// Hasselmann (1980) symmetric 5-ray directional wave-energy spreading stencil and wet-only Neumann diffraction rate.
struct DirectionalSpreadingRay {
    double offsetAngleRadians = 0.0;
    float weight = 0.0f;
};

constexpr double degreesToRadians = std::numbers::pi / 180.0;
constexpr std::array<DirectionalSpreadingRay, 5U> hasselmannDirectionalRays{{
    {.offsetAngleRadians = -36.0 * degreesToRadians, .weight = 0.06f},
    {.offsetAngleRadians = -18.0 * degreesToRadians, .weight = 0.22f},
    {.offsetAngleRadians = 0.0, .weight = 0.44f},
    {.offsetAngleRadians = 18.0 * degreesToRadians, .weight = 0.22f},
    {.offsetAngleRadians = 36.0 * degreesToRadians, .weight = 0.06f},
}};
constexpr std::uint32_t neumannDiffractionPassCount = 2U;
constexpr float neumannDiffractionCoefficient = 0.12f;

constexpr double shallowSurfDepthLowerMeters = 0.40;
constexpr double shallowSurfDepthUpperMeters = 3.5;
constexpr double deepWaterBreakingOnsetSlope = 0.32;
constexpr double shallowWaterBreakingSlopeReduction = 0.18;
constexpr double deepWaterFullFoamSlope = 0.52;
constexpr double shallowWaterFullFoamSlopeReduction = 0.20;

void computeShallowWaterBreakingFoamField(surfaceExplorer::LocalSurfaceFlowSnapshot& snapshotInOut) {
    const std::uint32_t side = snapshotInOut.gridSideCells;
    const std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    const double inverseSpacing = 1.0 / std::max(snapshotInOut.cellSpacingMeters, 1.0e-3);
    auto& breakingFoam = snapshotInOut.breakingFoamFraction;
    breakingFoam.assign(cellCount, 0.0f);

    const auto wetNeighborSlope = [&](double centerElevation, std::size_t neighborIndex) noexcept -> double {
        return snapshotInOut.mobileDepthMeters[neighborIndex] > detail::wetConnectivityMinimumDepthMeters
                   ? (std::abs(snapshotInOut.surfaceElevationMeters[neighborIndex] - centerElevation) * inverseSpacing)
                   : 0.0;
    };
    for (std::uint32_t row = 0U; row < side; ++row) {
        for (std::uint32_t column = 0U; column < side; ++column) {
            const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
            const float depthMeters = snapshotInOut.mobileDepthMeters[cellIndex];
            if (!(depthMeters > detail::wetConnectivityMinimumDepthMeters)) {
                continue;
            }
            const double centerElevation = snapshotInOut.surfaceElevationMeters[cellIndex];
            const double maximumEastSlope =
                std::max(column > 0U ? wetNeighborSlope(centerElevation, cellIndex - 1U) : 0.0,
                         column + 1U < side ? wetNeighborSlope(centerElevation, cellIndex + 1U) : 0.0);
            const double maximumSouthSlope =
                std::max(row > 0U ? wetNeighborSlope(centerElevation, cellIndex - side) : 0.0,
                         row + 1U < side ? wetNeighborSlope(centerElevation, cellIndex + side) : 0.0);
            const double slopeMagnitude = std::hypot(maximumEastSlope, maximumSouthSlope);
            const double shallowFactor =
                1.0 - simulation::math::evaluateSmoothStep(shallowSurfDepthLowerMeters, shallowSurfDepthUpperMeters,
                                                           static_cast<double>(depthMeters));
            const double onsetSlope = deepWaterBreakingOnsetSlope - shallowWaterBreakingSlopeReduction * shallowFactor;
            const double fullFoamSlope = deepWaterFullFoamSlope - shallowWaterFullFoamSlopeReduction * shallowFactor;
            breakingFoam[cellIndex] =
                static_cast<float>(simulation::math::evaluateSmoothStep(onsetSlope, fullFoamSlope, slopeMagnitude));
        }
    }
}

} // namespace

void computeCardinalWaveExposureField(std::uint32_t gridSideCells,
                                      const std::vector<std::uint8_t>& connectedToOpenOcean, bool hasWaveDirection,
                                      double projectedEast, double projectedSouth, std::vector<float>& exposureOut) {
    const std::size_t cellCount = static_cast<std::size_t>(gridSideCells) * static_cast<std::size_t>(gridSideCells);
    exposureOut.assign(cellCount, 0.0f);
    if (gridSideCells < 2U || connectedToOpenOcean.size() < cellCount) {
        return;
    }
    if (!hasWaveDirection) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            exposureOut[cellIndex] = connectedToOpenOcean[cellIndex] != 0U ? 1.0f : 0.0f;
        }
        return;
    }

    const std::int32_t sideSigned = static_cast<std::int32_t>(gridSideCells);
    frameArena::LinearBumpArena& scratchArena = frameArena::acquireCurrentThreadScratchArena();
    const frameArena::ScopedFrameArenaCheckpoint scratchCheckpoint{scratchArena};
    auto rayEnergy = frameArena::makeFilledArenaVector<float>(scratchArena, cellCount, 0.0f);
    for (const DirectionalSpreadingRay& ray : hasselmannDirectionalRays) {
        const double cosineOffset = std::cos(ray.offsetAngleRadians);
        const double sineOffset = std::sin(ray.offsetAngleRadians);
        const double rayEast = projectedEast * cosineOffset - projectedSouth * sineOffset;
        const double raySouth = projectedEast * sineOffset + projectedSouth * cosineOffset;
        const double absoluteEast = std::abs(rayEast);
        const double absoluteSouth = std::abs(raySouth);
        const double normalization = std::max(absoluteEast + absoluteSouth, 1.0e-12);
        const float eastUpwindWeight = static_cast<float>(absoluteEast / normalization);
        const float southUpwindWeight = static_cast<float>(absoluteSouth / normalization);

        const std::int32_t columnStep = rayEast >= 0.0 ? 1 : -1;
        const std::int32_t rowStep = raySouth >= 0.0 ? 1 : -1;
        const std::int32_t columnBegin = columnStep > 0 ? 0 : (sideSigned - 1);
        const std::int32_t columnEnd = columnStep > 0 ? sideSigned : -1;
        const std::int32_t rowBegin = rowStep > 0 ? 0 : (sideSigned - 1);
        const std::int32_t rowEnd = rowStep > 0 ? sideSigned : -1;

        for (std::int32_t row = rowBegin; row != rowEnd; row += rowStep) {
            const std::int32_t upwindRow = row - rowStep;
            const bool upwindRowInBounds = upwindRow >= 0 && upwindRow < sideSigned;
            const std::size_t rowOffset = static_cast<std::size_t>(row) * gridSideCells;
            const std::size_t upwindRowOffset =
                upwindRowInBounds ? (static_cast<std::size_t>(upwindRow) * gridSideCells) : 0U;
            for (std::int32_t column = columnBegin; column != columnEnd; column += columnStep) {
                const std::size_t cellIndex = rowOffset + static_cast<std::size_t>(column);
                if (connectedToOpenOcean[cellIndex] == 0U) {
                    rayEnergy[cellIndex] = 0.0f;
                    continue;
                }
                const std::int32_t upwindColumn = column - columnStep;
                float energyCardinalEast = 1.0f;
                if (upwindColumn >= 0 && upwindColumn < sideSigned) {
                    const std::size_t upwindEastIndex = rowOffset + static_cast<std::size_t>(upwindColumn);
                    energyCardinalEast =
                        connectedToOpenOcean[upwindEastIndex] != 0U ? rayEnergy[upwindEastIndex] : 0.0f;
                }
                float energyCardinalSouth = 1.0f;
                if (upwindRowInBounds) {
                    const std::size_t upwindSouthIndex = upwindRowOffset + static_cast<std::size_t>(column);
                    energyCardinalSouth =
                        connectedToOpenOcean[upwindSouthIndex] != 0U ? rayEnergy[upwindSouthIndex] : 0.0f;
                }
                const float cellRayEnergy =
                    eastUpwindWeight * energyCardinalEast + southUpwindWeight * energyCardinalSouth;
                rayEnergy[cellIndex] = cellRayEnergy;
                exposureOut[cellIndex] += ray.weight * cellRayEnergy;
            }
        }
    }

    // Two wet-only homogeneous Neumann Jacobi diffraction passes produce smooth Sommerfeld penumbras around
    // headlands while strictly blocking zero-flux dry barriers from ever leaking wave energy across solid rock.
    auto diffractionScratch = frameArena::makeFilledArenaVector<float>(scratchArena, cellCount, 0.0f);
    for (std::uint32_t passIndex = 0U; passIndex < neumannDiffractionPassCount; ++passIndex) {
        for (std::uint32_t row = 0U; row < gridSideCells; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * gridSideCells;
            for (std::uint32_t column = 0U; column < gridSideCells; ++column) {
                const std::size_t cellIndex = rowOffset + column;
                if (connectedToOpenOcean[cellIndex] == 0U) {
                    diffractionScratch[cellIndex] = 0.0f;
                    continue;
                }
                const float centerExposure = exposureOut[cellIndex];
                float neighborDifferenceSum = 0.0f;
                if (column > 0U && connectedToOpenOcean[cellIndex - 1U] != 0U) {
                    neighborDifferenceSum += exposureOut[cellIndex - 1U] - centerExposure;
                }
                if (column + 1U < gridSideCells && connectedToOpenOcean[cellIndex + 1U] != 0U) {
                    neighborDifferenceSum += exposureOut[cellIndex + 1U] - centerExposure;
                }
                if (row > 0U && connectedToOpenOcean[cellIndex - gridSideCells] != 0U) {
                    neighborDifferenceSum += exposureOut[cellIndex - gridSideCells] - centerExposure;
                }
                if (row + 1U < gridSideCells && connectedToOpenOcean[cellIndex + gridSideCells] != 0U) {
                    neighborDifferenceSum += exposureOut[cellIndex + gridSideCells] - centerExposure;
                }
                diffractionScratch[cellIndex] =
                    std::clamp(centerExposure + neumannDiffractionCoefficient * neighborDifferenceSum, 0.0f, 1.0f);
            }
        }
        std::copy_n(diffractionScratch.data(), cellCount, exposureOut.data());
    }
}

void computeSnapshotWaveExposureAndFoam(const PatchOceanWaveForcingState& oceanWaveForcing,
                                        surfaceExplorer::LocalSurfaceFlowSnapshot& snapshotInOut,
                                        bool preservePrecomputedBreakingFoam) {
    if (snapshotInOut.fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water || snapshotInOut.gridSideCells < 2U ||
        !(snapshotInOut.cellSpacingMeters > 0.0)) {
        return;
    }
    const std::uint32_t side = snapshotInOut.gridSideCells;
    const std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    if (snapshotInOut.mobileDepthMeters.size() != cellCount ||
        snapshotInOut.surfaceElevationMeters.size() != cellCount) {
        return;
    }

    bool hasWaveDirection = false;
    double projectedEast = 0.0;
    double projectedSouth = 0.0;
    detail::resolveProjectedWaveDirection(oceanWaveForcing, snapshotInOut, hasWaveDirection, projectedEast,
                                          projectedSouth);

    thread_local detail::CachedWaveExposureTopology cache{};
    if (detail::matchesCachedWaveExposureTopology(cache, snapshotInOut, cellCount, hasWaveDirection, projectedEast,
                                                  projectedSouth)) {
        snapshotInOut.waveExposureFraction.assign(cache.waveExposureFraction.begin(), cache.waveExposureFraction.end());
    } else {
        detail::populateWaveExposureWetMask(snapshotInOut.mobileDepthMeters, cellCount, cache.wetMask);
        detail::computeOpenOceanConnectivityMaskFromWetMask(side, cache.wetMask, cache.connectedMask,
                                                            cache.frontierQueue);
        computeCardinalWaveExposureField(side, cache.connectedMask, hasWaveDirection, projectedEast, projectedSouth,
                                         snapshotInOut.waveExposureFraction);
        cache.valid = true;
        cache.gridSideCells = side;
        cache.cellSpacingMeters = snapshotInOut.cellSpacingMeters;
        cache.worldCrustSeed = snapshotInOut.worldCrustSeed;
        cache.centerDirectionUnit = snapshotInOut.centerDirectionUnit;
        cache.eastAxisUnit = snapshotInOut.eastAxisUnit;
        cache.southAxisUnit = snapshotInOut.southAxisUnit;
        cache.hasWaveDirection = hasWaveDirection;
        cache.projectedEast = projectedEast;
        cache.projectedSouth = projectedSouth;
        cache.waveExposureFraction.assign(snapshotInOut.waveExposureFraction.begin(),
                                          snapshotInOut.waveExposureFraction.end());
    }
    if (!preservePrecomputedBreakingFoam || snapshotInOut.breakingFoamFraction.size() != cellCount) {
        computeShallowWaterBreakingFoamField(snapshotInOut);
    }
    snapshotInOut.carriesObstacleAwareWaves = true;
}

} // namespace derivean::engine::surfaceFlowPatch
