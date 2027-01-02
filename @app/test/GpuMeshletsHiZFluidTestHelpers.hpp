#pragma once

#include "SurfaceLightingFixtures.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "runner/fn/ReadGpuImage.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <memory>

namespace derivean::application::test {

constexpr double gpuMeshletsTestPlanetRadiusMeters = 6'371'000.0;

struct SurfaceFrameComparison {
    double meanAbsoluteChannelDifference = 255.0;
    std::size_t largeDivergencePixelCount = 0U;
};

[[nodiscard]] inline render::world::PlanetSurfaceDrawOptions makeClearDaylightDrawOptions() {
    using namespace simulation::columnAtmosphere;
    const double area = earthReferenceSurfaceAreaSquareMeters;
    const double gravity = earthReferenceSurfaceGravityMetersPerSecondSquared;
    const double massPerBar = standardAtmospherePascals * (area / gravity);
    PlanetAtmosphereState atmosphereState{};
    atmosphereState.atmosphericNitrogenMassKilograms = 0.79 * massPerBar;
    atmosphereState.atmosphericCarbonDioxideMassKilograms = 0.0004 * massPerBar;
    atmosphereState.atmosphericWaterVaporMassKilograms = 0.012 * massPerBar;
    atmosphereState.condensedSurfaceWaterMassKilograms = earthReferenceOceanMassKilograms;
    refreshDerivedAtmosphereState(atmosphereState, gravity, area, 288.0, 0.08);
    auto clearOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(atmosphereState, gravity, 288.0);
    clearOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.0f;
    clearOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 0.0f;

    render::world::PlanetSurfaceDrawOptions options{};
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.surfaceAtmosphericPressureScale =
        static_cast<float>(atmosphereState.surfacePressurePascals / standardAtmospherePascals);
    options.atmosphericScaleHeightMeters = static_cast<float>(atmosphereState.scaleHeightMeters);
    options.atmosphericOptics = clearOptics;
    return options;
}

[[nodiscard]] inline PresentedFrame::Surface renderSurfaceAtResolution(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, const render::world::SpaceSkyLayout& skyLayout,
    const render::world::PlanetSurfaceDrawOptions& options, std::uint32_t widthPixels, std::uint32_t heightPixels) {
    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
    if (depthTarget == nullptr) {
        return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
    }
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
    auto frame = readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                              [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                  return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer,
                                                       gpuMeshletsTestPlanetRadiusMeters, aspectRatio, skyLayout,
                                                       &relief, options);
                              });
    renderer.finishSubmission(static_cast<bool>(frame));
    if (frame && !options.allowProgressiveChunkStreaming &&
        (renderer.liveMesoSurfaceTilePool().hasInFlightReadbacks() ||
         renderer.sparseSignedDistanceRenderer().hasPendingCollisionReadback())) {
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        renderer.pollCompletedReadbacks();
    }
    return frame;
}

[[nodiscard]] inline SurfaceFrameComparison compareSurfaceFrames(const SDL_Surface& first, const SDL_Surface& second,
                                                                 double divergenceThreshold = 20.0) noexcept {
    SurfaceFrameComparison comparison{};
    if (first.w != second.w || first.h != second.h) {
        comparison.largeDivergencePixelCount = static_cast<std::size_t>(first.w) * static_cast<std::size_t>(first.h);
        return comparison;
    }
    double channelDifferenceSum = 0.0;
    const std::size_t pixelCount = static_cast<std::size_t>(first.w) * static_cast<std::size_t>(first.h);
    for (int row = 0; row < first.h; ++row) {
        const auto* firstRow = static_cast<const std::uint8_t*>(first.pixels) + row * first.pitch;
        const auto* secondRow = static_cast<const std::uint8_t*>(second.pixels) + row * second.pitch;
        for (int column = 0; column < first.w; ++column) {
            const int offset = column * 3;
            const double deltaRed =
                std::abs(static_cast<double>(firstRow[offset + 0]) - static_cast<double>(secondRow[offset + 0]));
            const double deltaGreen =
                std::abs(static_cast<double>(firstRow[offset + 1]) - static_cast<double>(secondRow[offset + 1]));
            const double deltaBlue =
                std::abs(static_cast<double>(firstRow[offset + 2]) - static_cast<double>(secondRow[offset + 2]));
            channelDifferenceSum += deltaRed + deltaGreen + deltaBlue;
            if (std::max({deltaRed, deltaGreen, deltaBlue}) > divergenceThreshold) {
                ++comparison.largeDivergencePixelCount;
            }
        }
    }
    comparison.meanAbsoluteChannelDifference =
        pixelCount > 0U ? (channelDifferenceSum / static_cast<double>(pixelCount * 3U)) : 0.0;
    return comparison;
}

[[nodiscard]] inline engine::surfaceExplorer::SurfaceRelief buildRuggedPlanetaryRelief(std::uint64_t revision,
                                                                                       bool attachForegroundRidge) {
    using namespace engine::surfaceExplorer;
    const auto grid = derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        2U, gpuMeshletsTestPlanetRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = grid;
    planetary->planetSeed = 617U;
    planetary->referenceRadiusMeters = gpuMeshletsTestPlanetRadiusMeters;
    planetary->cellElevationsMeters.assign(cellCount, 12.0);
    planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(12.0));
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 288.0f);
    planetary->cellMatteAlbedoRgb.assign(cellCount, {0.34f, 0.29f, 0.24f});
    planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 0.0f);
    planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
    planetary->processFields.valid = true;
    planetary->processFields.hasActiveMultiscaleLandforms = true;
    planetary->processFields.cellTopographicReliefSlope.assign(cellCount, 0.55f);
    planetary->processFields.cellCoarseSiliciclasticThicknessMeters.assign(cellCount, 420.0f);
    planetary->processFields.cellSedimentLithificationFraction.assign(cellCount, 0.85f);
    refreshPlanetarySurfaceReliefBounds(*planetary);

    SurfaceRelief relief{};
    relief.reference = makeSurfaceVoxelColumn(12.0);
    relief.planetaryCells = std::move(planetary);
    relief.sourceRunIdentity = 617U;
    relief.sourceMatterRevision = revision;
    relief.baseRevision = revision;
    relief.revision = revision;

    if (attachForegroundRidge) {
        const auto anchorExplorer = makeTestSurfaceExplorer(true, 45.0, 0.0, -0.20);
        const auto ridgeSynthetic = buildSyntheticSurfaceRelief(
            anchorExplorer, gpuMeshletsTestPlanetRadiusMeters, 4.0, 128U, revision,
            [](double eastMeters, double southMeters, double& elevationMetersOut, float& temperatureKelvinOut,
               glm::vec3& matteAlbedoOut) {
                const double nearRidge =
                    55.0 * std::exp(-((eastMeters - 90.0) * (eastMeters - 90.0)) / (2.0 * 24.0 * 24.0));
                const double farRidge =
                    70.0 * std::exp(-((eastMeters - 210.0) * (eastMeters - 210.0)) / (2.0 * 32.0 * 32.0));
                const double waveVariation = 10.0 * std::sin(southMeters * 0.045);
                elevationMetersOut = 12.0 + nearRidge + farRidge + waveVariation;
                temperatureKelvinOut = 288.0f;
                matteAlbedoOut = {0.34f, 0.29f, 0.24f};
            });
        relief.localFlow = ridgeSynthetic.localFlow;
    }
    return relief;
}

[[nodiscard]] inline engine::surfaceExplorer::SurfaceRelief buildFluidClassificationRelief(
    std::uint64_t revision, bool consolidatedFrozenLakeWithDryShore) {
    using namespace engine::surfaceExplorer;
    const auto grid = derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        2U, gpuMeshletsTestPlanetRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = grid;
    planetary->planetSeed = 618U;
    planetary->referenceRadiusMeters = gpuMeshletsTestPlanetRadiusMeters;

    if (consolidatedFrozenLakeWithDryShore) {
        planetary->cellElevationsMeters.assign(cellCount, -4.0);
        planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(-4.0));
        planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 256.0f);
        planetary->cellMatteAlbedoRgb.assign(cellCount, {0.26f, 0.24f, 0.22f});
        planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 4.0f);
        planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
        planetary->hydrosphere.cellSurfaceIceFraction.assign(cellCount, 0.96f);
        planetary->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, 1.8f);
    } else {
        planetary->cellElevationsMeters.assign(cellCount, -80.0);
        planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(-80.0));
        planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 271.0f);
        planetary->cellMatteAlbedoRgb.assign(cellCount, {0.10f, 0.11f, 0.13f});
        planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 80.0f);
        planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
        planetary->hydrosphere.cellSurfaceIceFraction.assign(cellCount, 0.42f);
        planetary->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, 0.8f);
    }
    refreshPlanetarySurfaceReliefBounds(*planetary);

    SurfaceRelief relief{};
    relief.reference = makeSurfaceVoxelColumn(0.0);
    relief.planetaryCells = std::move(planetary);
    relief.sourceRunIdentity = 618U;
    relief.sourceMatterRevision = revision;
    relief.baseRevision = revision;
    relief.revision = revision;

    if (consolidatedFrozenLakeWithDryShore) {
        const auto anchorExplorer = makeTestSurfaceExplorer(true, 18.0, 0.5 * std::numbers::pi, -0.35);
        auto patch = std::make_shared<LocalSurfaceFlowSnapshot>();
        patch->centerDirectionUnit = anchorExplorer.up;
        patch->eastAxisUnit = anchorExplorer.east;
        patch->southAxisUnit = anchorExplorer.south;
        patch->planetRadiusMeters = gpuMeshletsTestPlanetRadiusMeters;
        patch->cellSpacingMeters = 2.0;
        patch->gridSideCells = 64U;
        patch->halfExtentMeters = 64.0;
        patch->edgeBlendMarginMeters = 4.0;
        patch->minimumNormalDot = std::cos(100.0 / gpuMeshletsTestPlanetRadiusMeters);
        patch->patchRevision = revision;
        patch->fluidKind = SurfaceFlowFluidKind::Water;
        patch->hasActiveMobileFlow = true;
        const std::size_t flowCells = 64U * 64U;
        patch->surfaceElevationMeters.resize(flowCells, 6.0);
        patch->temperatureKelvin.resize(flowCells, 256.0f);
        patch->liquidMassFraction.resize(flowCells, 0.0f);
        patch->mobileDepthMeters.resize(flowCells, 0.0f);
        patch->accretedBedThicknessMeters.resize(flowCells, 0.0f);
        patch->matteAlbedoRgb.resize(flowCells, {0.26f, 0.24f, 0.22f});
        for (std::uint32_t row = 0U; row < 64U; ++row) {
            const double southMeters = (static_cast<double>(row) + 0.5) * 2.0 - 64.0;
            for (std::uint32_t column = 0U; column < 64U; ++column) {
                const double eastMeters = (static_cast<double>(column) + 0.5) * 2.0 - 64.0;
                const double distanceFromLakeCenter = std::hypot(eastMeters - 28.0, southMeters);
                const std::size_t cellIndex = static_cast<std::size_t>(row) * 64U + column;
                if (distanceFromLakeCenter < 22.0) {
                    patch->surfaceElevationMeters[cellIndex] = 0.0;
                    patch->mobileDepthMeters[cellIndex] = 4.0f;
                }
            }
        }
        patch->minimumElevationMeters = -4.0;
        patch->maximumElevationMeters = 6.0;
        relief.localFlow = std::move(patch);
    }
    return relief;
}

} // namespace derivean::application::test
