// Cohesive GPU fluid test fixtures and bathymetry/frame-metric helpers (344 lines) shared exclusively by
// UnifiedGpuFluidGpuTests.cpp (#789, #724, #730).
#pragma once

#include "SurfaceLightingFixtures.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"
#include "deposited-voxel-grid/constant/DepositedVoxelGridConstants.hpp"
#include "deposited-voxel-grid/fn/DepositedVoxelChartProjection.hpp"
#include "deposited-voxel-grid/fn/InternalDepositedVoxelPatchIndex.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "seismic-mechanics/schema/LiveSeismicLedger.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"

#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <glm/vec3.hpp>
#include <memory>

namespace derivean::application::test {

inline constexpr double unifiedFluidTestPlanetRadiusMeters = 6'371'000.0;

struct ClearAtmosphereTestBundle {
    simulation::columnAtmosphere::PlanetAtmosphereState state{};
    render::world::AtmosphericOpticalUniforms optics{};
};

[[nodiscard]] inline ClearAtmosphereTestBundle buildClearEarthAtmosphereTestBundle() {
    using namespace simulation::columnAtmosphere;
    ClearAtmosphereTestBundle bundle{};
    const double area = earthReferenceSurfaceAreaSquareMeters;
    const double gravity = earthReferenceSurfaceGravityMetersPerSecondSquared;
    const double massPerBar = standardAtmospherePascals * (area / gravity);
    bundle.state.atmosphericNitrogenMassKilograms = 0.79 * massPerBar;
    bundle.state.atmosphericCarbonDioxideMassKilograms = 0.0004 * massPerBar;
    bundle.state.atmosphericWaterVaporMassKilograms = 0.012 * massPerBar;
    bundle.state.condensedSurfaceWaterMassKilograms = earthReferenceOceanMassKilograms;
    refreshDerivedAtmosphereState(bundle.state, gravity, area, 288.0, 0.08);
    bundle.optics = render::world::computeAtmosphericOpticalUniformsFromPlanet(
        bundle.state, earthReferenceSurfaceGravityMetersPerSecondSquared, 288.0);
    bundle.optics.cloudDeckAltitudeCoverageAndExtinction.z = 0.0f;
    bundle.optics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 0.0f;
    return bundle;
}

[[nodiscard]] inline engine::surfaceExplorer::SurfaceRelief buildUnifiedFluidPlanetaryWaterRelief(
    double seabedElevationMeters, float waterDepthMeters, glm::vec3 drySeabedAlbedoRgb,
    float significantWaveHeightMeters, float peakWavePeriodSeconds, std::uint64_t revision,
    glm::vec3 oceanWindDirectionWorld = {1.0f, 0.0f, 0.0f}, float waterSurfaceElevationMeters = 0.0f) {
    using namespace engine::surfaceExplorer;
    const auto grid = derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        2U, unifiedFluidTestPlanetRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = grid;
    planetary->planetSeed = 42U;
    planetary->referenceRadiusMeters = unifiedFluidTestPlanetRadiusMeters;
    planetary->interpolateDelaunay = true;
    planetary->cellElevationsMeters.assign(cellCount, seabedElevationMeters);
    planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(seabedElevationMeters));
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 288.15f);
    planetary->cellMatteAlbedoRgb.assign(cellCount, drySeabedAlbedoRgb);
    planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, waterDepthMeters);
    planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, waterSurfaceElevationMeters);
    planetary->hydrosphere.cellOceanSignificantWaveHeightMeters.assign(cellCount, significantWaveHeightMeters);
    planetary->hydrosphere.cellOceanPeakWavePeriodSeconds.assign(cellCount, peakWavePeriodSeconds);
    planetary->hydrosphere.cellOceanWindDirectionX.assign(cellCount, oceanWindDirectionWorld.x);
    planetary->hydrosphere.cellOceanWindDirectionY.assign(cellCount, oceanWindDirectionWorld.y);
    planetary->hydrosphere.cellOceanWindDirectionZ.assign(cellCount, oceanWindDirectionWorld.z);
    refreshPlanetarySurfaceReliefBounds(*planetary);

    SurfaceRelief relief{};
    relief.reference = makeSurfaceVoxelColumn(seabedElevationMeters);
    relief.planetaryCells = std::move(planetary);
    relief.sourceRunIdentity = 789U;
    relief.sourceMatterRevision = revision;
    relief.baseRevision = revision;
    relief.revision = revision;
    return relief;
}

[[nodiscard]] inline engine::surfaceExplorer::SurfaceRelief buildUnifiedFluidCustomBathymetryRelief(
    const engine::surfaceExplorer::SurfaceExplorer& centerExplorer, double cellSpacingMeters,
    std::uint32_t gridSideCells, float significantWaveHeightMeters, float peakWavePeriodSeconds,
    glm::vec3 oceanWindDirectionWorld, std::uint64_t revision,
    const std::function<void(double eastMeters, double southMeters, double& bedElevationMetersOut,
                             float& waterDepthMetersOut, float& waveExposureOut, glm::vec3& bedAlbedoRgbOut)>&
        evaluateCell) {
    using namespace engine::surfaceExplorer;
    using namespace engine::depositedVoxelGrid;
    constexpr double baseDeepSeabedMeters = -14.0;
    SurfaceRelief relief = buildUnifiedFluidPlanetaryWaterRelief(
        baseDeepSeabedMeters, static_cast<float>(-baseDeepSeabedMeters), {0.34f, 0.30f, 0.24f},
        significantWaveHeightMeters, peakWavePeriodSeconds, revision, oceanWindDirectionWorld, 0.0f);

    // Encode exact meter-scale sloping seabed & emergent sea-stack bathymetry via deposited talus columns so
    // ColumnContextClipmap receives genuine solid bed elevations and continuous shallow-water depth gradients.
    auto seismicLedger = std::make_shared<engine::seismicMechanics::LiveSeismicLedger>();
    seismicLedger->ledgerRevision = revision;
    DepositedVoxelChartPatch bathymetryPatch{};
    bathymetryPatch.chartUpUnit = centerExplorer.up;
    bathymetryPatch.chartEastUnit = centerExplorer.east;
    bathymetryPatch.chartSouthUnit = centerExplorer.south;
    bathymetryPatch.planetRadiusMeters = unifiedFluidTestPlanetRadiusMeters;

    const double halfExtentMeters = 0.5 * static_cast<double>(gridSideCells) * cellSpacingMeters;
    const std::int32_t minimumCellCoordinate =
        static_cast<std::int32_t>(std::floor(-halfExtentMeters * depositedVoxelCellsPerMeter));
    const std::int32_t maximumCellCoordinate =
        static_cast<std::int32_t>(std::ceil(halfExtentMeters * depositedVoxelCellsPerMeter)) - 1;
    bathymetryPatch.minimumCellX = minimumCellCoordinate;
    bathymetryPatch.maximumCellX = maximumCellCoordinate;
    bathymetryPatch.minimumCellY = minimumCellCoordinate;
    bathymetryPatch.maximumCellY = maximumCellCoordinate;

    bool needsExposureOverlay = false;
    const std::size_t estimatedColumns = static_cast<std::size_t>(maximumCellCoordinate - minimumCellCoordinate + 1) *
                                         static_cast<std::size_t>(maximumCellCoordinate - minimumCellCoordinate + 1);
    bathymetryPatch.columns.reserve(estimatedColumns / 2U + 64U);
    for (std::int32_t cellY = minimumCellCoordinate; cellY <= maximumCellCoordinate; ++cellY) {
        const double southMeters = (static_cast<double>(cellY) + 0.5) * depositedVoxelCellSizeMeters;
        for (std::int32_t cellX = minimumCellCoordinate; cellX <= maximumCellCoordinate; ++cellX) {
            const double eastMeters = (static_cast<double>(cellX) + 0.5) * depositedVoxelCellSizeMeters;
            double bedElevationMeters = baseDeepSeabedMeters;
            float waterDepthMeters = static_cast<float>(-baseDeepSeabedMeters);
            float waveExposure = 1.0f;
            glm::vec3 bedAlbedo{0.34f, 0.30f, 0.24f};
            evaluateCell(eastMeters, southMeters, bedElevationMeters, waterDepthMeters, waveExposure, bedAlbedo);
            if (waterDepthMeters > 0.02f && waveExposure < 0.99f) {
                needsExposureOverlay = true;
            }
            const double addedHeightMeters = bedElevationMeters - baseDeepSeabedMeters;
            if (addedHeightMeters > 0.05) {
                bathymetryPatch.columns.push_back(DepositedVoxelColumn{
                    .cellX = cellX,
                    .cellY = cellY,
                    .addedHeightMeters = static_cast<float>(addedHeightMeters),
                    .depositionTemperatureKelvin = 288.15f,
                    .ambientTemperatureKelvin = 288.15f,
                    .radiativeCoolingRateCoefficient = 0.0,
                    .matteAlbedoRgb = bedAlbedo,
                });
                bathymetryPatch.maximumAddedHeightMeters =
                    std::max(bathymetryPatch.maximumAddedHeightMeters, static_cast<float>(addedHeightMeters));
            }
        }
    }
    if (!bathymetryPatch.columns.empty()) {
        std::size_t slotCount = 64U;
        while (slotCount < bathymetryPatch.columns.size() * 2U) {
            slotCount <<= 1U;
        }
        bathymetryPatch.cellHashSlots.assign(slotCount, invalidDepositedVoxelColumnIndex);
        const std::size_t slotMask = slotCount - 1U;
        for (std::uint32_t columnIndex = 0U; columnIndex < static_cast<std::uint32_t>(bathymetryPatch.columns.size());
             ++columnIndex) {
            const auto& column = bathymetryPatch.columns[columnIndex];
            std::size_t slotIndex = static_cast<std::size_t>(hashDepositedVoxelCoordinateKey(
                                        packDepositedVoxelCoordinateKey(column.cellX, column.cellY))) &
                                    slotMask;
            while (bathymetryPatch.cellHashSlots[slotIndex] != invalidDepositedVoxelColumnIndex) {
                slotIndex = (slotIndex + 1U) & slotMask;
            }
            bathymetryPatch.cellHashSlots[slotIndex] = columnIndex;
        }
        engine::depositedVoxelGrid::detail::refreshDepositedVoxelPatchBounds(bathymetryPatch);
        static_cast<void>(seismicLedger->depositedTalusPatches.append(std::move(bathymetryPatch)));
        relief.liveSeismicEdits = std::move(seismicLedger);
    }

    if (needsExposureOverlay) {
        const double exposureSpacingMeters = std::max(cellSpacingMeters * 2.0, 4.0);
        const double exposureHalfExtentMeters = halfExtentMeters + 72.0;
        const std::uint32_t exposureGridSideCells = std::max(
            32U, static_cast<std::uint32_t>(std::ceil((2.0 * exposureHalfExtentMeters) / exposureSpacingMeters)));
        auto patch = std::make_shared<LocalSurfaceFlowSnapshot>();
        patch->fluidKind = SurfaceFlowFluidKind::Water;
        patch->centerDirectionUnit = centerExplorer.up;
        patch->eastAxisUnit = centerExplorer.east;
        patch->southAxisUnit = centerExplorer.south;
        patch->planetRadiusMeters = unifiedFluidTestPlanetRadiusMeters;
        patch->cellSpacingMeters = exposureSpacingMeters;
        patch->gridSideCells = exposureGridSideCells;
        patch->halfExtentMeters = 0.5 * static_cast<double>(exposureGridSideCells) * exposureSpacingMeters;
        patch->edgeBlendMarginMeters = 12.0;
        patch->minimumNormalDot = std::cos((patch->halfExtentMeters * 1.6) / unifiedFluidTestPlanetRadiusMeters);
        patch->sessionElapsedSeconds = 0.0;
        patch->patchRevision = revision;
        patch->hasActiveMobileFlow = true;
        patch->carriesObstacleAwareWaves = true;
        patch->initializedWithAmbientOceanWaves = true;

        const std::size_t cellCount =
            static_cast<std::size_t>(exposureGridSideCells) * static_cast<std::size_t>(exposureGridSideCells);
        patch->surfaceElevationMeters.assign(cellCount, 0.0);
        patch->mobileDepthMeters.assign(cellCount, 0.0f);
        patch->accretedBedThicknessMeters.assign(cellCount, 0.0f);
        patch->temperatureKelvin.assign(cellCount, 288.15f);
        patch->bulkTemperatureKelvin.assign(cellCount, 288.15f);
        patch->liquidMassFraction.assign(cellCount, 1.0f);
        patch->matteAlbedoRgb.assign(cellCount, glm::vec3{0.34f, 0.30f, 0.24f});
        patch->initialWaterMask.assign(cellCount, 0U);
        patch->waveExposureFraction.assign(cellCount, 0.0f);
        patch->breakingFoamFraction.assign(cellCount, 0.0f);
        patch->surfaceVelocityEastMetersPerSecond.assign(cellCount, 0.0f);
        patch->surfaceVelocitySouthMetersPerSecond.assign(cellCount, 0.0f);

        double minimumElevation = 1.0e9;
        double maximumElevation = -1.0e9;
        for (std::uint32_t row = 0U; row < exposureGridSideCells; ++row) {
            const double southMeters =
                (static_cast<double>(row) + 0.5) * exposureSpacingMeters - patch->halfExtentMeters;
            for (std::uint32_t column = 0U; column < exposureGridSideCells; ++column) {
                const double eastMeters =
                    (static_cast<double>(column) + 0.5) * exposureSpacingMeters - patch->halfExtentMeters;
                double bedElevationMeters = baseDeepSeabedMeters;
                float waterDepthMeters = static_cast<float>(-baseDeepSeabedMeters);
                float waveExposure = 1.0f;
                glm::vec3 bedAlbedo{0.34f, 0.30f, 0.24f};
                evaluateCell(eastMeters, southMeters, bedElevationMeters, waterDepthMeters, waveExposure, bedAlbedo);
                const std::size_t cellIndex = static_cast<std::size_t>(row) * exposureGridSideCells + column;
                const double surfaceElevation =
                    bedElevationMeters + static_cast<double>(std::max(waterDepthMeters, 0.0f));
                patch->surfaceElevationMeters[cellIndex] = surfaceElevation;
                patch->mobileDepthMeters[cellIndex] = std::max(waterDepthMeters, 0.0f);
                // Mark sheltered zero-exposure patch corners wet for exposure interpolation (dry cells remain dry via
                // solidBed > 0 and mobileDepthMeters == 0) so bilinear shoreline transitions never leak baseline
                // exposure.
                patch->initialWaterMask[cellIndex] = (waterDepthMeters > 0.02f || waveExposure < 0.01f) ? 1U : 0U;
                patch->waveExposureFraction[cellIndex] = std::clamp(waveExposure, 0.0f, 1.0f);
                patch->matteAlbedoRgb[cellIndex] = bedAlbedo;
                minimumElevation = std::min(minimumElevation, bedElevationMeters);
                maximumElevation = std::max(maximumElevation, surfaceElevation);
            }
        }
        patch->minimumElevationMeters = minimumElevation;
        patch->maximumElevationMeters = maximumElevation;
        relief.localFlow = std::move(patch);
    }

    relief.revision = revision;
    return relief;
}

[[nodiscard]] inline double measurePatchSpatialLuminanceContrast(const SDL_Surface& surface, int startColumn,
                                                                 int startRow, int width, int height) noexcept {
    const auto luminanceAt = [&](int column, int row) noexcept -> double {
        const auto* rowPixels = static_cast<const std::uint8_t*>(surface.pixels) + row * surface.pitch;
        return 0.2126 * static_cast<double>(rowPixels[column * 3 + 0]) +
               0.7152 * static_cast<double>(rowPixels[column * 3 + 1]) +
               0.0722 * static_cast<double>(rowPixels[column * 3 + 2]);
    };
    const int endRow = std::min(startRow + height, surface.h - 1);
    const int endColumn = std::min(startColumn + width, surface.w - 1);
    double gradientSum = 0.0;
    std::size_t sampleCount = 0U;
    for (int row = std::max(0, startRow); row < endRow; ++row) {
        for (int column = std::max(0, startColumn); column < endColumn; ++column) {
            const double center = luminanceAt(column, row);
            gradientSum +=
                std::abs(luminanceAt(column + 1, row) - center) + std::abs(luminanceAt(column, row + 1) - center);
            ++sampleCount;
        }
    }
    return sampleCount > 0U ? (gradientSum / static_cast<double>(sampleCount)) : 0.0;
}

[[nodiscard]] inline double measurePatchMeanAbsoluteRgbDelta(const SDL_Surface& first, const SDL_Surface& second,
                                                             int startColumn, int startRow, int width,
                                                             int height) noexcept {
    const int endRow = std::min({startRow + height, first.h, second.h});
    const int endColumn = std::min({startColumn + width, first.w, second.w});
    double deltaSum = 0.0;
    std::size_t sampleCount = 0U;
    for (int row = std::max(0, startRow); row < endRow; ++row) {
        const auto* firstRow = static_cast<const std::uint8_t*>(first.pixels) + row * first.pitch;
        const auto* secondRow = static_cast<const std::uint8_t*>(second.pixels) + row * second.pitch;
        for (int column = std::max(0, startColumn); column < endColumn; ++column) {
            for (int channel = 0; channel < 3; ++channel) {
                deltaSum += std::abs(static_cast<double>(firstRow[column * 3 + channel]) -
                                     static_cast<double>(secondRow[column * 3 + channel]));
            }
            sampleCount += 3U;
        }
    }
    return sampleCount > 0U ? (deltaSum / static_cast<double>(sampleCount)) : 255.0;
}

[[nodiscard]] inline double measurePatchMaximumRgbDelta(const SDL_Surface& first, const SDL_Surface& second,
                                                        int startColumn, int startRow, int width, int height) noexcept {
    const int endRow = std::min({startRow + height, first.h, second.h});
    const int endColumn = std::min({startColumn + width, first.w, second.w});
    double maximumDelta = 0.0;
    for (int row = std::max(0, startRow); row < endRow; ++row) {
        const auto* firstRow = static_cast<const std::uint8_t*>(first.pixels) + row * first.pitch;
        const auto* secondRow = static_cast<const std::uint8_t*>(second.pixels) + row * second.pitch;
        for (int column = std::max(0, startColumn); column < endColumn; ++column) {
            for (int channel = 0; channel < 3; ++channel) {
                maximumDelta = std::max(maximumDelta, std::abs(static_cast<double>(firstRow[column * 3 + channel]) -
                                                               static_cast<double>(secondRow[column * 3 + channel])));
            }
        }
    }
    return maximumDelta;
}

[[nodiscard]] inline PresentedFrame::Surface renderUnifiedFluidFrame(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, const render::world::SpaceSkyLayout& skyLayout,
    const ClearAtmosphereTestBundle& atmosphere, render::world::PlanetSurfaceDrawOptions options,
    std::uint32_t widthPixels = 320U, std::uint32_t heightPixels = 200U) {
    options.allowStaggeredClipmapReset = false;
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.blueNoiseDitherFrameIndexOverride = 0U;
    options.surfaceAtmosphericPressureScale = 1.0f;
    options.atmosphericScaleHeightMeters = static_cast<float>(atmosphere.state.scaleHeightMeters);
    options.atmosphericOptics = atmosphere.optics;
    options.depthTargetWidthPixels = widthPixels;
    options.depthTargetHeightPixels = heightPixels;
    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
    if (depthTarget == nullptr) {
        return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
    }
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
    auto image = readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                              [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                  return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer,
                                                       unifiedFluidTestPlanetRadiusMeters, aspectRatio, skyLayout,
                                                       &relief, options);
                              });
    renderer.finishSubmission(static_cast<bool>(image));
    return image;
}

} // namespace derivean::application::test
