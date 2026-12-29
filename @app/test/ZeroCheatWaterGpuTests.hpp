#pragma once

#include "SurfaceLightingFixtures.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"

#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <numbers>

namespace derivean::application::test {

// Verifies all Krok 2 zero-cheat water shader contracts end-to-end on the real GPU renderer:
//   1. Zero static fake surf foam on BOTH a calm shallow beach (0.40 m depth) AND a calm vertical cliff wall
//      (shorelineContactOcclusion > 0.25) when breakingFoam == 0 under active H_s = 2.2 m ocean forcing (matching
//      the zero-wave baseline), while authoritative breakingFoam = 0.90 renders bright Koepke whitecap foam.
//   2. Zero micro-capillary ripple animation on a calm sheltered cove (exposure == 0, velocity == 0) in 1-bar air
//      across time (exact 0.0 temporal RGB delta), contrasting with animated windy open-ocean micro-capillary waves.
//   3. Active surfaceLightingClipmap upwind terrain sheltering attenuates far-field JONSWAP waves behind a coastal
//      headland strictly outside the 128 m SWE disk (with zero optical sun shadow confounding), while an active SWE
//      open-ocean patch carrying +1.0 m raised wave crests in Ring 0 never self-shelters downwind far-field waves.
[[nodiscard]] inline bool verifyZeroCheatWaterAndClipmapShelteringContract(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::columnAtmosphere;
    constexpr double planetRadiusMeters = 6'371'000.0;

    const double area = earthReferenceSurfaceAreaSquareMeters;
    const double gravity = earthReferenceSurfaceGravityMetersPerSecondSquared;
    const double massPerBar = standardAtmospherePascals * (area / gravity);
    PlanetAtmosphereState earthOneBarState{};
    earthOneBarState.atmosphericNitrogenMassKilograms = 0.79 * massPerBar;
    earthOneBarState.atmosphericCarbonDioxideMassKilograms = 0.0004 * massPerBar;
    earthOneBarState.atmosphericWaterVaporMassKilograms = 0.012 * massPerBar;
    earthOneBarState.condensedSurfaceWaterMassKilograms = earthReferenceOceanMassKilograms;
    refreshDerivedAtmosphereState(earthOneBarState, gravity, area, 288.0, 0.08);
    auto clearEarthOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(
        earthOneBarState, earthReferenceSurfaceGravityMetersPerSecondSquared, 288.0);
    clearEarthOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.0f;
    clearEarthOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 0.0f;

    const auto grid =
        derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, planetRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;

    const auto buildPlanetaryWaterRelief =
        [&](double seabedElevationMeters, float waterDepthMeters, glm::vec3 drySeabedAlbedoRgb,
            float significantWaveHeightMeters, float peakWavePeriodSeconds, std::uint64_t revision,
            std::size_t dryCliffNeighborIndex = std::numeric_limits<std::size_t>::max(),
            double dryCliffElevationMeters = 6.0, glm::vec3 oceanWindDirectionWorld = {1.0f, 0.0f, 0.0f}) {
            auto planetary = std::make_shared<PlanetarySurfaceRelief>();
            planetary->grid = grid;
            planetary->planetSeed = 42U;
            planetary->referenceRadiusMeters = planetRadiusMeters;
            planetary->interpolateDelaunay = (dryCliffNeighborIndex == std::numeric_limits<std::size_t>::max());
            planetary->cellElevationsMeters.assign(cellCount, seabedElevationMeters);
            planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(seabedElevationMeters));
            planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 288.0f);
            planetary->cellMatteAlbedoRgb.assign(cellCount, drySeabedAlbedoRgb);
            planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, waterDepthMeters);
            planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
            planetary->hydrosphere.cellOceanSignificantWaveHeightMeters.assign(cellCount, significantWaveHeightMeters);
            planetary->hydrosphere.cellOceanPeakWavePeriodSeconds.assign(cellCount, peakWavePeriodSeconds);
            planetary->hydrosphere.cellOceanWindDirectionX.assign(cellCount, oceanWindDirectionWorld.x);
            planetary->hydrosphere.cellOceanWindDirectionY.assign(cellCount, oceanWindDirectionWorld.y);
            planetary->hydrosphere.cellOceanWindDirectionZ.assign(cellCount, oceanWindDirectionWorld.z);
            if (dryCliffNeighborIndex < cellCount) {
                planetary->cellElevationsMeters[dryCliffNeighborIndex] = dryCliffElevationMeters;
                planetary->cellColumns[dryCliffNeighborIndex] = makeSurfaceVoxelColumn(dryCliffElevationMeters);
                planetary->hydrosphere.cellWaterDepthMeters[dryCliffNeighborIndex] = 0.0f;
                planetary->hydrosphere.cellOceanSignificantWaveHeightMeters[dryCliffNeighborIndex] = 0.0f;
                planetary->hydrosphere.cellOceanPeakWavePeriodSeconds[dryCliffNeighborIndex] = 0.0f;
            }
            refreshPlanetarySurfaceReliefBounds(*planetary);
            SurfaceRelief relief{};
            relief.reference = makeSurfaceVoxelColumn(seabedElevationMeters);
            relief.planetaryCells = std::move(planetary);
            relief.sourceRunIdentity = 94U;
            relief.sourceMatterRevision = revision;
            relief.baseRevision = revision;
            relief.revision = revision;
            return relief;
        };

    const auto renderClearEarthWaterFrame = [&](const SurfaceExplorer& explorer, const SurfaceRelief& relief,
                                                const render::world::SpaceSkyLayout& skyLayout) {
        constexpr std::uint32_t widthPixels = 320U;
        constexpr std::uint32_t heightPixels = 200U;
        SurfaceChunkStream stream{};
        updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);
        render::world::PlanetSurfaceDrawOptions options{};
        options.exposureAdaptationDeltaSeconds = 0.0f;
        options.surfaceAtmosphericPressureScale = 1.0f;
        options.atmosphericScaleHeightMeters = static_cast<float>(earthOneBarState.scaleHeightMeters);
        options.atmosphericOptics = clearEarthOptics;
        SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
        const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
        auto image =
            readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                         [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                             return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer, stream,
                                                  planetRadiusMeters, aspectRatio, skyLayout, &relief, options);
                         });
        renderer.finishSubmission(static_cast<bool>(image));
        return image;
    };

    const auto measureHorizontalContrast = [](const SDL_Surface& surface, int startColumn, int startRow, int width,
                                              int height) noexcept -> double {
        double gradientSum = 0.0;
        std::size_t sampleCount = 0U;
        const auto readLuminance = [&](int column, int row) noexcept -> double {
            const auto* rowPixels = static_cast<const std::uint8_t*>(surface.pixels) + row * surface.pitch;
            return 0.2126 * static_cast<double>(rowPixels[column * 3 + 0]) +
                   0.7152 * static_cast<double>(rowPixels[column * 3 + 1]) +
                   0.0722 * static_cast<double>(rowPixels[column * 3 + 2]);
        };
        const int endRow = std::min(startRow + height, surface.h - 1);
        const int endColumn = std::min(startColumn + width, surface.w - 1);
        for (int row = std::max(0, startRow); row < endRow; ++row) {
            for (int column = std::max(0, startColumn); column < endColumn; ++column) {
                const double center = readLuminance(column, row);
                gradientSum += std::abs(readLuminance(column + 1, row) - center) +
                               std::abs(readLuminance(column, row + 1) - center);
                ++sampleCount;
            }
        }
        return sampleCount > 0U ? (gradientSum / static_cast<double>(sampleCount)) : 0.0;
    };

    const auto measureMaximumPatchRgbDelta = [](const SDL_Surface& first, const SDL_Surface& second, int startColumn,
                                                int startRow, int width, int height) noexcept -> double {
        double maximumDelta = 0.0;
        const int endRow = std::min({startRow + height, first.h, second.h});
        const int endColumn = std::min({startColumn + width, first.w, second.w});
        for (int row = std::max(0, startRow); row < endRow; ++row) {
            const auto* firstRow = static_cast<const std::uint8_t*>(first.pixels) + row * first.pitch;
            const auto* secondRow = static_cast<const std::uint8_t*>(second.pixels) + row * second.pitch;
            for (int column = std::max(0, startColumn); column < endColumn; ++column) {
                for (int channel = 0; channel < 3; ++channel) {
                    const double delta = std::abs(static_cast<double>(firstRow[column * 3 + channel]) -
                                                  static_cast<double>(secondRow[column * 3 + channel]));
                    maximumDelta = std::max(maximumDelta, delta);
                }
            }
        }
        return maximumDelta;
    };

    const auto attachShallowWaterFlowPatch =
        [&](SurfaceRelief baseRelief, const SurfaceExplorer& patchCenterExplorer, double cellSpacingMeters,
            std::uint32_t gridSideCells, double sessionElapsedSeconds, float waterDepthMeters, float exposureValue,
            float foamValue, std::uint64_t revision,
            std::size_t dryCliffNeighborIndex = std::numeric_limits<std::size_t>::max(),
            double waterSurfaceElevationMeters = 0.0, double dryCliffElevationMeters = 6.0) {
            auto patch = std::make_shared<LocalSurfaceFlowSnapshot>();
            patch->fluidKind = SurfaceFlowFluidKind::Water;
            patch->centerDirectionUnit = patchCenterExplorer.up;
            patch->eastAxisUnit = patchCenterExplorer.east;
            patch->southAxisUnit = patchCenterExplorer.south;
            patch->planetRadiusMeters = planetRadiusMeters;
            patch->cellSpacingMeters = cellSpacingMeters;
            patch->gridSideCells = gridSideCells;
            patch->halfExtentMeters = 0.5 * static_cast<double>(gridSideCells) * cellSpacingMeters;
            patch->edgeBlendMarginMeters = 16.0;
            patch->minimumNormalDot = std::cos((patch->halfExtentMeters * 1.6) / planetRadiusMeters);
            patch->sessionElapsedSeconds = sessionElapsedSeconds;
            patch->patchRevision = revision;
            patch->hasActiveMobileFlow = true;
            patch->carriesObstacleAwareWaves = true;
            patch->initializedWithAmbientOceanWaves = true;
            const std::size_t patchCellCount =
                static_cast<std::size_t>(gridSideCells) * static_cast<std::size_t>(gridSideCells);
            patch->surfaceElevationMeters.assign(patchCellCount, waterSurfaceElevationMeters);
            patch->mobileDepthMeters.assign(patchCellCount, waterDepthMeters);
            patch->temperatureKelvin.assign(patchCellCount, 288.0f);
            patch->bulkTemperatureKelvin.assign(patchCellCount, 288.0f);
            patch->liquidMassFraction.assign(patchCellCount, 1.0f);
            patch->matteAlbedoRgb.assign(patchCellCount, glm::vec3{0.06f, 0.06f, 0.06f});
            patch->initialWaterMask.assign(patchCellCount, 1U);
            patch->waveExposureFraction.assign(patchCellCount, exposureValue);
            patch->breakingFoamFraction.assign(patchCellCount, foamValue);
            patch->surfaceVelocityEastMetersPerSecond.assign(patchCellCount, 0.0f);
            patch->surfaceVelocitySouthMetersPerSecond.assign(patchCellCount, 0.0f);
            if (dryCliffNeighborIndex < cellCount) {
                const auto& dryCellRaw = grid->cellDirections[dryCliffNeighborIndex];
                const glm::dvec3 dryCellDirection =
                    glm::normalize(glm::dvec3{dryCellRaw.coordinateX, dryCellRaw.coordinateY, dryCellRaw.coordinateZ});
                const auto& wetCellRaw = grid->cellDirections[0U];
                const glm::dvec3 wetCellDirection =
                    glm::normalize(glm::dvec3{wetCellRaw.coordinateX, wetCellRaw.coordinateY, wetCellRaw.coordinateZ});
                for (std::uint32_t row = 0U; row < gridSideCells; ++row) {
                    const double southMeters =
                        (static_cast<double>(row) + 0.5) * cellSpacingMeters - patch->halfExtentMeters;
                    for (std::uint32_t column = 0U; column < gridSideCells; ++column) {
                        const double eastMeters =
                            (static_cast<double>(column) + 0.5) * cellSpacingMeters - patch->halfExtentMeters;
                        const glm::dvec3 cellDirection =
                            glm::normalize(patchCenterExplorer.up + (eastMeters * patchCenterExplorer.east +
                                                                     southMeters * patchCenterExplorer.south) /
                                                                        planetRadiusMeters);
                        if (glm::dot(cellDirection, dryCellDirection) >= glm::dot(cellDirection, wetCellDirection)) {
                            const std::size_t index = static_cast<std::size_t>(row) * gridSideCells + column;
                            patch->surfaceElevationMeters[index] = dryCliffElevationMeters;
                            patch->mobileDepthMeters[index] = 0.0f;
                            patch->initialWaterMask[index] = 0U;
                            patch->breakingFoamFraction[index] = 0.0f;
                            patch->waveExposureFraction[index] = 0.0f;
                        }
                    }
                }
            }
            patch->minimumElevationMeters = waterSurfaceElevationMeters;
            patch->maximumElevationMeters = (dryCliffNeighborIndex < cellCount)
                                                ? std::max(dryCliffElevationMeters, waterSurfaceElevationMeters)
                                                : waterSurfaceElevationMeters;
            baseRelief.localFlow = std::move(patch);
            baseRelief.revision = revision;
            return baseRelief;
        };

    const auto lowEastSunSky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.94, 0.34, 0.0}));
    const auto originExplorer = makeTestSurfaceExplorer(true, 10.0, 0.0, -1.25, {0.0, 0.0});

    // 1a. Zero static fake surf foam on a calm shallow beach (0.40 m depth, H_s = 2.2 m, breakingFoam = 0).
    const auto shallowBeachNoWavesBase =
        buildPlanetaryWaterRelief(-0.40, 0.40f, {0.06f, 0.06f, 0.06f}, 0.0f, 0.0f, 9800U);
    const auto shallowBeachWavyBase = buildPlanetaryWaterRelief(-0.40, 0.40f, {0.06f, 0.06f, 0.06f}, 2.2f, 8.0f, 9801U);
    const auto calmBeachNoWavesRelief =
        attachShallowWaterFlowPatch(shallowBeachNoWavesBase, originExplorer, 2.0, 64U, 0.0, 0.40f, 1.0f, 0.0f, 9802U);
    const auto calmBeachWavyForcingRelief =
        attachShallowWaterFlowPatch(shallowBeachWavyBase, originExplorer, 2.0, 64U, 0.0, 0.40f, 1.0f, 0.0f, 9803U);
    const auto activeSurfBeachRelief =
        attachShallowWaterFlowPatch(shallowBeachWavyBase, originExplorer, 2.0, 64U, 0.0, 0.40f, 1.0f, 0.90f, 9804U);

    // 1b. Zero static fake surf foam on a calm vertical +6 m cliff wall abutting 4 m deep ocean (breakingFoam = 0).
    const glm::dvec3 wetCellDirection{grid->cellDirections[0U].coordinateX, grid->cellDirections[0U].coordinateY,
                                      grid->cellDirections[0U].coordinateZ};
    std::size_t cliffNeighborCellIndex = 1U;
    double bestNeighborDot = -2.0;
    for (std::size_t candidateIndex = 1U; candidateIndex < cellCount; ++candidateIndex) {
        const glm::dvec3 candidateDirection{grid->cellDirections[candidateIndex].coordinateX,
                                            grid->cellDirections[candidateIndex].coordinateY,
                                            grid->cellDirections[candidateIndex].coordinateZ};
        const double alignment = glm::dot(wetCellDirection, candidateDirection);
        if (alignment > bestNeighborDot) {
            bestNeighborDot = alignment;
            cliffNeighborCellIndex = candidateIndex;
        }
    }
    const glm::dvec3 dryCellDirection{grid->cellDirections[cliffNeighborCellIndex].coordinateX,
                                      grid->cellDirections[cliffNeighborCellIndex].coordinateY,
                                      grid->cellDirections[cliffNeighborCellIndex].coordinateZ};
    const glm::dvec3 cliffMidpointDirection = glm::normalize(wetCellDirection + dryCellDirection);
    SurfaceExplorer cliffCenterExplorer{};
    const glm::dvec3 towardCliffTangent =
        glm::normalize(dryCellDirection - glm::dot(dryCellDirection, cliffMidpointDirection) * cliffMidpointDirection);
    cliffCenterExplorer.up = cliffMidpointDirection;
    cliffCenterExplorer.east = towardCliffTangent;
    cliffCenterExplorer.south = glm::normalize(glm::cross(cliffCenterExplorer.up, cliffCenterExplorer.east));
    cliffCenterExplorer.flying = true;
    cliffCenterExplorer.altitudeMeters = 12.0;
    cliffCenterExplorer.yawRadians = 0.5 * std::numbers::pi;
    cliffCenterExplorer.pitchRadians = -1.20;
    cliffCenterExplorer.chartMeters = {-3.0, 0.0};
    const auto cliffSunSky =
        makeDirectionalSunSkyLayout(glm::normalize(cliffCenterExplorer.up * 0.45 - cliffCenterExplorer.east * 0.89));

    const auto cliffNoWavesBase =
        buildPlanetaryWaterRelief(-4.0, 4.0f, {0.06f, 0.06f, 0.06f}, 0.0f, 0.0f, 9805U, cliffNeighborCellIndex);
    const auto cliffWavyBase =
        buildPlanetaryWaterRelief(-4.0, 4.0f, {0.06f, 0.06f, 0.06f}, 2.2f, 8.0f, 9806U, cliffNeighborCellIndex);
    const auto calmCliffNoWavesRelief = attachShallowWaterFlowPatch(
        cliffNoWavesBase, cliffCenterExplorer, 2.0, 64U, 0.0, 4.0f, 1.0f, 0.0f, 9807U, cliffNeighborCellIndex);
    const auto calmCliffWavyForcingRelief = attachShallowWaterFlowPatch(
        cliffWavyBase, cliffCenterExplorer, 2.0, 64U, 0.0, 4.0f, 1.0f, 0.0f, 9808U, cliffNeighborCellIndex);
    const auto activeSurfCliffRelief = attachShallowWaterFlowPatch(cliffWavyBase, cliffCenterExplorer, 2.0, 64U, 0.0,
                                                                   4.0f, 1.0f, 0.90f, 9809U, cliffNeighborCellIndex);

    const auto calmBeachNoWavesFrame =
        renderClearEarthWaterFrame(originExplorer, calmBeachNoWavesRelief, lowEastSunSky);
    const auto calmBeachWavyFrame =
        renderClearEarthWaterFrame(originExplorer, calmBeachWavyForcingRelief, lowEastSunSky);
    const auto activeSurfBeachFrame = renderClearEarthWaterFrame(originExplorer, activeSurfBeachRelief, lowEastSunSky);
    const auto calmCliffNoWavesFrame =
        renderClearEarthWaterFrame(cliffCenterExplorer, calmCliffNoWavesRelief, cliffSunSky);
    const auto calmCliffWavyFrame =
        renderClearEarthWaterFrame(cliffCenterExplorer, calmCliffWavyForcingRelief, cliffSunSky);
    const auto activeSurfCliffFrame =
        renderClearEarthWaterFrame(cliffCenterExplorer, activeSurfCliffRelief, cliffSunSky);
    if (!calmBeachNoWavesFrame || !calmBeachWavyFrame || !activeSurfBeachFrame || !calmCliffNoWavesFrame ||
        !calmCliffWavyFrame || !activeSurfCliffFrame) {
        return false;
    }
    const auto calmBeachNoWavesPatch = measureSurfacePatchColor(*calmBeachNoWavesFrame, 80, 60, 160, 80);
    const auto calmBeachWavyPatch = measureSurfacePatchColor(*calmBeachWavyFrame, 80, 60, 160, 80);
    const auto activeBeachPatch = measureSurfacePatchColor(*activeSurfBeachFrame, 80, 60, 160, 80);
    const auto calmCliffNoWavesPatch = measureSurfacePatchColor(*calmCliffNoWavesFrame, 80, 100, 160, 70);
    const auto calmCliffWavyPatch = measureSurfacePatchColor(*calmCliffWavyFrame, 80, 100, 160, 70);
    const auto activeCliffPatch = measureSurfacePatchColor(*activeSurfCliffFrame, 80, 100, 160, 70);
    const bool zeroFakeSurfFoamPassed =
        std::abs(calmBeachWavyPatch.meanLuminance - calmBeachNoWavesPatch.meanLuminance) < 4.0 &&
        activeBeachPatch.meanLuminance > calmBeachWavyPatch.meanLuminance + 30.0 &&
        std::abs(calmCliffWavyPatch.meanLuminance - calmCliffNoWavesPatch.meanLuminance) < 4.0 &&
        activeCliffPatch.meanLuminance > calmCliffWavyPatch.meanLuminance + 20.0;

    // 2. Zero micro-capillary ripple on a calm sheltered cove (exposure == 0, velocity == 0) in 1-bar air across time.
    //    Camera pitches -0.95 rad from 6 m inside a 128 m SWE patch so 100% of viewport pixels lie inside 0..15 m
    //    (zero far-field horizon waves or HDR bloom bleed), isolating applySubVoxelAtmosphericMicroCapillaryWavelets.
    const auto shelteredCoveBase =
        buildPlanetaryWaterRelief(-2000.0, 2000.0f, {0.10f, 0.09f, 0.08f}, 2.2f, 8.0f, 9810U);
    const auto shelteredCoveTimeZeroRelief =
        attachShallowWaterFlowPatch(shelteredCoveBase, originExplorer, 2.0, 128U, 0.0, 2000.0f, 0.0f, 0.0f, 9811U);
    const auto shelteredCoveTimeThreeFiveRelief =
        attachShallowWaterFlowPatch(shelteredCoveBase, originExplorer, 2.0, 128U, 3.5, 2000.0f, 0.0f, 0.0f, 9812U);
    const auto exposedOpenOceanTimeZeroRelief =
        attachShallowWaterFlowPatch(shelteredCoveBase, originExplorer, 2.0, 128U, 0.0, 2000.0f, 1.0f, 0.0f, 9813U);
    const auto exposedOpenOceanTimeThreeFiveRelief =
        attachShallowWaterFlowPatch(shelteredCoveBase, originExplorer, 2.0, 128U, 3.5, 2000.0f, 1.0f, 0.0f, 9814U);
    const auto nearCoveExplorer = makeTestSurfaceExplorer(true, 6.0, 0.5 * std::numbers::pi, -0.95, {0.0, 0.0});
    const auto coveGlintSunSky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.58, 0.81, 0.0}));
    const auto shelteredTimeZeroFrame =
        renderClearEarthWaterFrame(nearCoveExplorer, shelteredCoveTimeZeroRelief, coveGlintSunSky);
    const auto shelteredTimeThreeFiveFrame =
        renderClearEarthWaterFrame(nearCoveExplorer, shelteredCoveTimeThreeFiveRelief, coveGlintSunSky);
    const auto exposedTimeZeroFrame =
        renderClearEarthWaterFrame(nearCoveExplorer, exposedOpenOceanTimeZeroRelief, coveGlintSunSky);
    const auto exposedTimeThreeFiveFrame =
        renderClearEarthWaterFrame(nearCoveExplorer, exposedOpenOceanTimeThreeFiveRelief, coveGlintSunSky);
    if (!shelteredTimeZeroFrame || !shelteredTimeThreeFiveFrame || !exposedTimeZeroFrame ||
        !exposedTimeThreeFiveFrame) {
        return false;
    }
    const double shelteredNearTemporalDelta =
        measureMaximumPatchRgbDelta(*shelteredTimeZeroFrame, *shelteredTimeThreeFiveFrame, 60, 60, 200, 110);
    const double shelteredNearContrast = measureHorizontalContrast(*shelteredTimeZeroFrame, 60, 60, 200, 110);
    const double exposedNearTemporalDelta =
        measureMaximumPatchRgbDelta(*exposedTimeZeroFrame, *exposedTimeThreeFiveFrame, 60, 60, 200, 110);
    const double exposedNearContrast = measureHorizontalContrast(*exposedTimeZeroFrame, 60, 60, 200, 110);
    const bool zeroShelteredMicroCapillaryPassed = shelteredNearTemporalDelta == 0.0 &&
                                                   exposedNearTemporalDelta > 4.0 &&
                                                   exposedNearContrast > shelteredNearContrast * 1.4;

    // 3. Active surfaceLightingClipmap upwind terrain sheltering behind a coastal headland strictly outside 128 m.
    //    Wind blows East (+X) so upwind is West (-X). The +35 m headland sits West of the camera at [-120, +120] m,
    //    completely behind the camera at east = 135 m looking East (+X) toward the East Sun (zero optical shadow!).
    const auto farOceanControlRelief =
        buildPlanetaryWaterRelief(-2000.0, 2000.0f, {0.10f, 0.09f, 0.08f}, 2.5f, 8.5f, 9815U);
    const auto headlandCenterExplorer = makeTestSurfaceExplorer(true, 18.0, 0.5 * std::numbers::pi, -0.14, {0.0, 0.0});
    auto shelteredHeadlandRelief = buildSyntheticSurfaceRelief(
        headlandCenterExplorer, planetRadiusMeters, 2.0, 128U, 9816U,
        [](double, double, double& elevationMetersOut, float& temperatureKelvinOut, glm::vec3& matteAlbedoOut) {
            elevationMetersOut = 35.0;
            temperatureKelvinOut = 288.0f;
            matteAlbedoOut = {0.20f, 0.19f, 0.18f};
        });
    if (shelteredHeadlandRelief.localFlow) {
        auto headlandFlow = std::make_shared<LocalSurfaceFlowSnapshot>(*shelteredHeadlandRelief.localFlow);
        headlandFlow->accretedBedThicknessMeters.assign(headlandFlow->surfaceElevationMeters.size(), 35.0f);
        shelteredHeadlandRelief.localFlow = std::move(headlandFlow);
    }
    shelteredHeadlandRelief.planetaryCells = farOceanControlRelief.planetaryCells;
    const auto activeWaveCrestOpenOceanRelief =
        attachShallowWaterFlowPatch(farOceanControlRelief, headlandCenterExplorer, 2.0, 128U, 0.0, 2001.0f, 1.0f, 0.0f,
                                    9817U, std::numeric_limits<std::size_t>::max(), 1.0);

    const auto leewardOceanCameraExplorer =
        makeTestSurfaceExplorer(true, 18.0, 0.5 * std::numbers::pi, -0.14, {135.0, 0.0});
    const auto unshelteredFarOceanFrame =
        renderClearEarthWaterFrame(leewardOceanCameraExplorer, farOceanControlRelief, lowEastSunSky);
    const auto shelteredFarOceanFrame =
        renderClearEarthWaterFrame(leewardOceanCameraExplorer, shelteredHeadlandRelief, lowEastSunSky);
    const auto activeWaveCrestFarOceanFrame =
        renderClearEarthWaterFrame(leewardOceanCameraExplorer, activeWaveCrestOpenOceanRelief, lowEastSunSky);
    if (!unshelteredFarOceanFrame || !shelteredFarOceanFrame || !activeWaveCrestFarOceanFrame) {
        return false;
    }
    const double unshelteredFarWaveContrast = measureHorizontalContrast(*unshelteredFarOceanFrame, 80, 108, 160, 64);
    const double shelteredFarWaveContrast = measureHorizontalContrast(*shelteredFarOceanFrame, 80, 108, 160, 64);
    const double activeWaveCrestFarContrast =
        measureHorizontalContrast(*activeWaveCrestFarOceanFrame, 80, 108, 160, 64);
    const bool clipmapUpwindShelteringPassed =
        unshelteredFarWaveContrast > 3.0 && shelteredFarWaveContrast < unshelteredFarWaveContrast * 0.45 &&
        std::abs(activeWaveCrestFarContrast - unshelteredFarWaveContrast) <= unshelteredFarWaveContrast * 0.15 + 0.5 &&
        activeWaveCrestFarContrast > shelteredFarWaveContrast * 2.0;

    // 4. Seamless Pass-2 (32 m) <-> Pass-1 (64 m) coastal leeward bay continuity: anchor a +35 m dry upwind headland
    //    strictly West (east <= 0 m) of a deep (-2,000 m) leeward bay with wind blowing East away from the cliff and
    //    an active calm SWE patch over [0, +128] m. Verify BOTH low-altitude far-bay continuity (Alt 18 m across
    //    32 m <-> 64 m) AND elevated inside-SWE continuity (Alt 265 m where 64 m Pass-1 chunks sit inside 0..128 m
    //    and rely on alwaysEvaluateClipmapShelter == true to stay calm instead of jumping to choppy exposure = 1.0).
    const glm::dvec3 bayAwayFromCliffEast =
        glm::normalize(wetCellDirection - glm::dot(wetCellDirection, cliffMidpointDirection) * cliffMidpointDirection);
    SurfaceExplorer leewardBayExplorer{};
    leewardBayExplorer.up = cliffMidpointDirection;
    leewardBayExplorer.east = bayAwayFromCliffEast;
    leewardBayExplorer.south = glm::normalize(glm::cross(leewardBayExplorer.up, leewardBayExplorer.east));
    leewardBayExplorer.flying = true;
    leewardBayExplorer.altitudeMeters = 18.0;
    leewardBayExplorer.yawRadians = 0.5 * std::numbers::pi;
    leewardBayExplorer.pitchRadians = -0.14;
    leewardBayExplorer.chartMeters = {15.0, 0.0};
    const auto leewardBaySunSky =
        makeDirectionalSunSkyLayout(glm::normalize(leewardBayExplorer.up * 0.34 + leewardBayExplorer.east * 0.94));

    const auto leewardBayPlanetaryBase = buildPlanetaryWaterRelief(
        -2000.0, 2000.0f, {0.10f, 0.09f, 0.08f}, 2.5f, 8.5f, 9818U, cliffNeighborCellIndex, 35.0,
        glm::vec3{static_cast<float>(bayAwayFromCliffEast.x), static_cast<float>(bayAwayFromCliffEast.y),
                  static_cast<float>(bayAwayFromCliffEast.z)});
    const auto leewardShallowWaterBayRelief =
        attachShallowWaterFlowPatch(leewardBayPlanetaryBase, leewardBayExplorer, 2.0, 128U, 0.0, 2000.0f, 0.0f, 0.0f,
                                    9819U, cliffNeighborCellIndex, 0.0, 35.0);
    const auto leewardShallowWaterBayFrame =
        renderClearEarthWaterFrame(leewardBayExplorer, leewardShallowWaterBayRelief, leewardBaySunSky);

    SurfaceExplorer elevatedLeewardBayExplorer = leewardBayExplorer;
    elevatedLeewardBayExplorer.altitudeMeters = 265.0;
    elevatedLeewardBayExplorer.pitchRadians = -0.95;
    elevatedLeewardBayExplorer.chartMeters = {36.0, 0.0};
    const auto elevatedLeewardBayFrame =
        renderClearEarthWaterFrame(elevatedLeewardBayExplorer, leewardShallowWaterBayRelief, leewardBaySunSky);
    if (!leewardShallowWaterBayFrame || !elevatedLeewardBayFrame) {
        return false;
    }
    const double leewardPassOneContrast = measureHorizontalContrast(*leewardShallowWaterBayFrame, 80, 108, 160, 64);
    const auto measureVerticalSeamSpikes = [](const SDL_Surface& frame, int startRow, int endRow,
                                              double& maximumLuminanceSpikeOut, double& maximumBlueSpikeOut,
                                              int& peakRowOut) {
        std::vector<double> rowLuminances(static_cast<std::size_t>(endRow - startRow), 0.0);
        std::vector<double> rowBlues(static_cast<std::size_t>(endRow - startRow), 0.0);
        for (int row = startRow; row < endRow; ++row) {
            const auto strip = measureSurfacePatchColor(frame, 60, row, 200, 1);
            rowLuminances[static_cast<std::size_t>(row - startRow)] = strip.meanLuminance;
            rowBlues[static_cast<std::size_t>(row - startRow)] = strip.meanBlue;
        }
        for (std::size_t index = 2U; index + 2U < rowLuminances.size(); ++index) {
            const double neighborLuminance = 0.5 * (rowLuminances[index - 2U] + rowLuminances[index + 2U]);
            const double neighborBlue = 0.5 * (rowBlues[index - 2U] + rowBlues[index + 2U]);
            const double luminanceSpike = std::abs(rowLuminances[index] - neighborLuminance);
            if (luminanceSpike > maximumLuminanceSpikeOut) {
                maximumLuminanceSpikeOut = luminanceSpike;
                peakRowOut = startRow + static_cast<int>(index);
            }
            maximumBlueSpikeOut = std::max(maximumBlueSpikeOut, std::abs(rowBlues[index] - neighborBlue));
        }
    };
    double maximumSeamLuminanceSpike = 0.0;
    double maximumSeamBlueSpike = 0.0;
    int lowPeakRow = 0;
    measureVerticalSeamSpikes(*leewardShallowWaterBayFrame, 104, 180, maximumSeamLuminanceSpike, maximumSeamBlueSpike,
                              lowPeakRow);
    double elevatedSeamLuminanceSpike = 0.0;
    double elevatedSeamBlueSpike = 0.0;
    int elevatedPeakRow = 0;
    measureVerticalSeamSpikes(*elevatedLeewardBayFrame, 60, 175, elevatedSeamLuminanceSpike, elevatedSeamBlueSpike,
                              elevatedPeakRow);
    const bool leewardPassTwoToPassOneSeamPassed = leewardPassOneContrast < unshelteredFarWaveContrast * 0.45 &&
                                                   maximumSeamLuminanceSpike < 3.5 && maximumSeamBlueSpike < 4.5 &&
                                                   elevatedSeamLuminanceSpike < 3.5 && elevatedSeamBlueSpike < 4.5;

    // 5. Sunlit -31.7 m coastal shelf Pass-2 -> Pass-1 handoff (180..276 m) with light breeze (H_s = 0.12 m):
    //    submerged seabed must NOT self-shadow against the flat 0 m transparent water surface in
    //    surfaceLightingClipmap, and Pass-2 -> Pass-1 handoff must stay smooth with zero dark bottle-green arc.
    const auto sunlitShelfRelief = buildPlanetaryWaterRelief(-31.7, 31.7f, {0.22f, 0.20f, 0.16f}, 0.12f, 4.0f, 9820U);
    const auto sunlitShelfExplorer = makeTestSurfaceExplorer(true, 110.0, 0.5 * std::numbers::pi, -0.45, {0.0, 0.0});
    const auto sunlitShelfSky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.35, 0.90, 0.25}));
    const auto sunlitShelfFrame = renderClearEarthWaterFrame(sunlitShelfExplorer, sunlitShelfRelief, sunlitShelfSky);
    if (!sunlitShelfFrame) {
        return false;
    }
    const auto sunlitShelfPatch = measureSurfacePatchColor(*sunlitShelfFrame, 60, 70, 200, 90);
    double shelfHandoffLuminanceSpike = 0.0;
    double shelfHandoffBlueSpike = 0.0;
    int shelfPeakRow = 0;
    measureVerticalSeamSpikes(*sunlitShelfFrame, 65, 175, shelfHandoffLuminanceSpike, shelfHandoffBlueSpike,
                              shelfPeakRow);
    const bool sunlitCoastalShelfHandoffPassed = sunlitShelfPatch.meanBlue > 20.0 &&
                                                 sunlitShelfPatch.meanLuminance > 15.0 &&
                                                 shelfHandoffLuminanceSpike < 3.5 && shelfHandoffBlueSpike < 6.0;

    // 6. Early-epoch 92-bar steam-atmosphere deep ocean (2,353.59 m) with active 16 m-capped dynamic SWE patch and
    //    volumetric-eligible processFields: must emit 0 abyssal volumetric bricks and render seamlessly with zero
    //    128 m/288 m staircase jumps, zero curved viewport-refraction arc, zero 4% edge strips, and zero corner slits.
    PlanetAtmosphereState earlySteamAtmosphereState{};
    earlySteamAtmosphereState.atmosphericCarbonDioxideMassKilograms = 56.0 * massPerBar;
    earlySteamAtmosphereState.atmosphericWaterVaporMassKilograms = 35.0 * massPerBar;
    earlySteamAtmosphereState.atmosphericNitrogenMassKilograms = 1.65 * massPerBar;
    earlySteamAtmosphereState.condensedSurfaceWaterMassKilograms = earthReferenceOceanMassKilograms;
    refreshDerivedAtmosphereState(earlySteamAtmosphereState, gravity, area, 576.0, 0.08);
    auto earlySteamOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(
        earlySteamAtmosphereState, earthReferenceSurfaceGravityMetersPerSecondSquared, 576.0);
    earlySteamOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.0f;
    earlySteamOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 0.0f;

    auto earlyDeepOceanBase = buildPlanetaryWaterRelief(-2353.59, 2353.59f, {0.20f, 0.17f, 0.14f}, 0.0f, 0.0f, 9821U);
    auto earlyDeepPlanetary = std::make_shared<PlanetarySurfaceRelief>(*earlyDeepOceanBase.planetaryCells);
    earlyDeepPlanetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 576.0f);
    earlyDeepPlanetary->processFields.valid = true;
    earlyDeepPlanetary->processFields.hasAtmosphere = true;
    earlyDeepPlanetary->processFields.hasSurfaceHydrosphere = true;
    earlyDeepPlanetary->processFields.referenceBaseElevationMeters = 0.0;
    earlyDeepPlanetary->processFields.deformation.felsicSilicateFraction.assign(cellCount, 0.40f);
    earlyDeepPlanetary->processFields.deformation.crustalThicknessMeters.assign(cellCount, 28'000.0f);
    earlyDeepPlanetary->processFields.deformation.maximumIncidentEdgeDamage.assign(cellCount, 0.25f);
    earlyDeepPlanetary->processFields.deformation.signedConvergencePerSecond.assign(cellCount, 0.0f);
    earlyDeepPlanetary->processFields.deformation.deviatoricShearRatePerSecond.assign(cellCount, 0.0f);
    earlyDeepPlanetary->processFields.deformation.principalStrikeEast.assign(cellCount, 0.0f);
    earlyDeepPlanetary->processFields.deformation.principalStrikeNorth.assign(cellCount, 1.0f);
    earlyDeepPlanetary->processFields.deformation.scarpPolarityCrossStrike.assign(cellCount, 1.0f);
    earlyDeepPlanetary->processFields.deformation.topographicGradientEast.assign(cellCount, 0.0f);
    earlyDeepPlanetary->processFields.deformation.topographicGradientNorth.assign(cellCount, 0.0f);
    earlyDeepPlanetary->processFields.cellSoilThicknessMeters.assign(cellCount, 0.80f);
    earlyDeepPlanetary->processFields.cellTopographicReliefSlope.assign(cellCount, 0.02f);
    earlyDeepPlanetary->processFields.drainage.budykoAridityIndex.assign(cellCount, 1.0f);
    earlyDeepPlanetary->processFields.drainage.runoffDischargeCubicMetersPerSecond.assign(cellCount, 0.0f);
    earlyDeepPlanetary->processFields.surfaceWind.windSpeedTenMetersPerSecond.assign(cellCount, 4.0f);
    earlyDeepPlanetary->processFields.surfaceWind.windEastMetersPerSecond.assign(cellCount, 4.0f);
    earlyDeepPlanetary->processFields.surfaceWind.windNorthMetersPerSecond.assign(cellCount, 0.0f);
    earlyDeepOceanBase.planetaryCells = std::move(earlyDeepPlanetary);

    const auto earlyOceanZeroMeterExplorer =
        makeTestSurfaceExplorer(false, 0.0, 0.5 * std::numbers::pi, -0.22, {0.0, 0.0});
    const auto earlyOceanTwentyMeterExplorer =
        makeTestSurfaceExplorer(true, 20.0, 0.5 * std::numbers::pi, -0.25, {0.0, 0.0});
    auto earlyDeepOceanFlowRelief = attachShallowWaterFlowPatch(earlyDeepOceanBase, earlyOceanZeroMeterExplorer, 2.0,
                                                                128U, 0.0, 16.0f, 1.0f, 0.0f, 9822U);
    if (earlyDeepOceanFlowRelief.localFlow) {
        auto mutableFlow = std::make_shared<LocalSurfaceFlowSnapshot>(*earlyDeepOceanFlowRelief.localFlow);
        mutableFlow->temperatureKelvin.assign(mutableFlow->temperatureKelvin.size(), 576.0f);
        mutableFlow->bulkTemperatureKelvin.assign(mutableFlow->bulkTemperatureKelvin.size(), 576.0f);
        earlyDeepOceanFlowRelief.localFlow = std::move(mutableFlow);
    }
    const auto earlyNoonSunSky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.25, 0.96, 0.10}));
    const auto renderEarlySteamOceanFrame = [&](const SurfaceExplorer& explorer,
                                                render::world::SurfaceFlashlightMode flashlightMode) {
        constexpr std::uint32_t widthPixels = 320U;
        constexpr std::uint32_t heightPixels = 200U;
        SurfaceChunkStream stream{};
        updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);
        render::world::PlanetSurfaceDrawOptions options{};
        options.exposureAdaptationDeltaSeconds = 0.0f;
        options.flashlightMode = flashlightMode;
        options.surfaceAtmosphericPressureScale =
            static_cast<float>(earlySteamAtmosphereState.surfacePressurePascals / standardAtmospherePascals);
        options.atmosphericScaleHeightMeters = static_cast<float>(earlySteamAtmosphereState.scaleHeightMeters);
        options.atmosphericOptics = earlySteamOptics;
        SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
        const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
        auto image = readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                                  [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                      return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer,
                                                           stream, planetRadiusMeters, aspectRatio, earlyNoonSunSky,
                                                           &earlyDeepOceanFlowRelief, options);
                                  });
        renderer.finishSubmission(static_cast<bool>(image));
        return image;
    };

    const auto earlyFloodZeroMeterFrame =
        renderEarlySteamOceanFrame(earlyOceanZeroMeterExplorer, render::world::SurfaceFlashlightMode::Flood);
    const std::size_t earlyAbyssalVolumetricBricksZeroMeters =
        renderer.terrainTileManager().activeVolumetricTileCount();
    const std::size_t earlyAbyssalVolumetricChunksZeroMeters =
        renderer.terrainTileManager().activeVolumetricTileCount();
    const auto earlyOffZeroMeterFrame =
        renderEarlySteamOceanFrame(earlyOceanZeroMeterExplorer, render::world::SurfaceFlashlightMode::Off);
    const auto earlyFloodTwentyMeterFrame =
        renderEarlySteamOceanFrame(earlyOceanTwentyMeterExplorer, render::world::SurfaceFlashlightMode::Flood);
    const std::size_t earlyAbyssalVolumetricBricksTwentyMeters =
        renderer.terrainTileManager().activeVolumetricTileCount();
    if (!earlyFloodZeroMeterFrame || !earlyOffZeroMeterFrame || !earlyFloodTwentyMeterFrame) {
        return false;
    }

    const auto measureHorizontalColumnSeamSpikes = [](const SDL_Surface& frame, int startColumn, int endColumn,
                                                      int startRow, int endRow, double& maximumLuminanceSpikeOut,
                                                      double& maximumBlueSpikeOut) {
        std::vector<double> columnLuminances(static_cast<std::size_t>(endColumn - startColumn), 0.0);
        std::vector<double> columnBlues(static_cast<std::size_t>(endColumn - startColumn), 0.0);
        for (int column = startColumn; column < endColumn; ++column) {
            const auto strip = measureSurfacePatchColor(frame, column, startRow, 1, endRow - startRow);
            columnLuminances[static_cast<std::size_t>(column - startColumn)] = strip.meanLuminance;
            columnBlues[static_cast<std::size_t>(column - startColumn)] = strip.meanBlue;
        }
        for (std::size_t index = 2U; index + 2U < columnLuminances.size(); ++index) {
            const double neighborLuminance = 0.5 * (columnLuminances[index - 2U] + columnLuminances[index + 2U]);
            const double neighborBlue = 0.5 * (columnBlues[index - 2U] + columnBlues[index + 2U]);
            maximumLuminanceSpikeOut =
                std::max(maximumLuminanceSpikeOut, std::abs(columnLuminances[index] - neighborLuminance));
            maximumBlueSpikeOut = std::max(maximumBlueSpikeOut, std::abs(columnBlues[index] - neighborBlue));
        }
    };

    double earlyFloodZeroMeterLuminanceSpike = 0.0;
    double earlyFloodZeroMeterBlueSpike = 0.0;
    double earlyOffZeroMeterLuminanceSpike = 0.0;
    double earlyOffZeroMeterBlueSpike = 0.0;
    double earlyFloodTwentyMeterLuminanceSpike = 0.0;
    double earlyFloodTwentyMeterBlueSpike = 0.0;
    int earlyFloodZeroMeterPeakRow = 0;
    int earlyOffZeroMeterPeakRow = 0;
    int earlyFloodTwentyMeterPeakRow = 0;
    measureVerticalSeamSpikes(*earlyFloodZeroMeterFrame, 105, 195, earlyFloodZeroMeterLuminanceSpike,
                              earlyFloodZeroMeterBlueSpike, earlyFloodZeroMeterPeakRow);
    measureVerticalSeamSpikes(*earlyOffZeroMeterFrame, 105, 195, earlyOffZeroMeterLuminanceSpike,
                              earlyOffZeroMeterBlueSpike, earlyOffZeroMeterPeakRow);
    measureVerticalSeamSpikes(*earlyFloodTwentyMeterFrame, 105, 195, earlyFloodTwentyMeterLuminanceSpike,
                              earlyFloodTwentyMeterBlueSpike, earlyFloodTwentyMeterPeakRow);

    double earlyEdgeLuminanceSpike = 0.0;
    double earlyEdgeBlueSpike = 0.0;
    measureHorizontalColumnSeamSpikes(*earlyFloodZeroMeterFrame, 2, 42, 125, 190, earlyEdgeLuminanceSpike,
                                      earlyEdgeBlueSpike);
    measureHorizontalColumnSeamSpikes(*earlyFloodZeroMeterFrame, 278, 318, 125, 190, earlyEdgeLuminanceSpike,
                                      earlyEdgeBlueSpike);
    double earlyCornerLuminanceSpike = 0.0;
    double earlyCornerBlueSpike = 0.0;
    measureHorizontalColumnSeamSpikes(*earlyFloodTwentyMeterFrame, 2, 42, 168, 198, earlyCornerLuminanceSpike,
                                      earlyCornerBlueSpike);
    measureHorizontalColumnSeamSpikes(*earlyFloodTwentyMeterFrame, 278, 318, 168, 198, earlyCornerLuminanceSpike,
                                      earlyCornerBlueSpike);

    const bool earlySteamAbyssalOceanPassed =
        earlyAbyssalVolumetricBricksZeroMeters == 0U && earlyAbyssalVolumetricChunksZeroMeters == 0U &&
        earlyAbyssalVolumetricBricksTwentyMeters == 0U && earlyFloodZeroMeterLuminanceSpike < 3.0 &&
        earlyFloodZeroMeterBlueSpike < 3.5 && earlyOffZeroMeterLuminanceSpike < 3.0 &&
        earlyOffZeroMeterBlueSpike < 3.5 && earlyFloodTwentyMeterLuminanceSpike < 3.0 &&
        earlyFloodTwentyMeterBlueSpike < 3.5 && earlyEdgeLuminanceSpike < 3.0 && earlyEdgeBlueSpike < 3.5 &&
        earlyCornerLuminanceSpike < 3.0 && earlyCornerBlueSpike < 3.5;

    // 7. Low-altitude grazing shallow shelf (Alt 1.6 m, pitch -0.10 rad, 20 m depth) + volumetric submerged shelf
    //    (55 m depth, processFields.valid = true): verify exact perspective-correct homogeneous clip-space refraction
    //    foreshortening emits zero bottom-edge curved arc across rows 105..198 and volumetric-to-heightfield seabed
    //    stays seamless without dry-rock edge-wear lifting.
    const auto grazingShallowShelfRelief =
        buildPlanetaryWaterRelief(-20.0, 20.0f, {0.32f, 0.28f, 0.22f}, 0.0f, 0.0f, 9823U);
    const auto grazingShallowShelfExplorer =
        makeTestSurfaceExplorer(true, 1.6, 0.5 * std::numbers::pi, -0.10, {0.0, 0.0});
    const auto grazingShallowShelfFrame =
        renderClearEarthWaterFrame(grazingShallowShelfExplorer, grazingShallowShelfRelief, sunlitShelfSky);

    auto volumetricSubmergedShelfRelief =
        buildPlanetaryWaterRelief(-55.0, 55.0f, {0.22f, 0.20f, 0.16f}, 0.0f, 0.0f, 9824U);
    auto volumetricShelfPlanetary =
        std::make_shared<PlanetarySurfaceRelief>(*volumetricSubmergedShelfRelief.planetaryCells);
    volumetricShelfPlanetary->processFields = earlyDeepOceanBase.planetaryCells->processFields;
    volumetricSubmergedShelfRelief.planetaryCells = std::move(volumetricShelfPlanetary);
    const auto volumetricShelfExplorer = makeTestSurfaceExplorer(true, 40.0, 0.5 * std::numbers::pi, -0.30, {0.0, 0.0});
    const auto volumetricShelfFrame =
        renderClearEarthWaterFrame(volumetricShelfExplorer, volumetricSubmergedShelfRelief, sunlitShelfSky);
    const std::size_t volumetricShelfBrickCount = renderer.terrainTileManager().activeTileCount();
    if (!grazingShallowShelfFrame || !volumetricShelfFrame) {
        return false;
    }
    double grazingShallowLuminanceSpike = 0.0;
    double grazingShallowBlueSpike = 0.0;
    int grazingShallowPeakRow = 0;
    measureVerticalSeamSpikes(*grazingShallowShelfFrame, 105, 198, grazingShallowLuminanceSpike,
                              grazingShallowBlueSpike, grazingShallowPeakRow);
    double volumetricShelfLuminanceSpike = 0.0;
    double volumetricShelfBlueSpike = 0.0;
    int volumetricShelfPeakRow = 0;
    measureVerticalSeamSpikes(*volumetricShelfFrame, 90, 195, volumetricShelfLuminanceSpike, volumetricShelfBlueSpike,
                              volumetricShelfPeakRow);
    const bool grazingShallowAndVolumetricShelfPassed =
        grazingShallowLuminanceSpike < 3.0 && grazingShallowBlueSpike < 3.5 && volumetricShelfBrickCount > 0U &&
        volumetricShelfLuminanceSpike < 3.0 && volumetricShelfBlueSpike < 3.5;

    std::printf(
        "[surface-lighting] zero-cheat-water beachL=(noWave=%.1f calmWavy=%.1f surf=%.1f) "
        "cliffL=(noWave=%.1f calmWavy=%.1f surf=%.1f) | "
        "shelteredCapillary=(maxDelta=%.2f contrast=%.2f) exposedCapillary=(maxDelta=%.1f contrast=%.2f) | "
        "clipmapShelter=(unshelteredContrast=%.2f activeCrestContrast=%.2f shelteredContrast=%.2f) | "
        "leewardPass2To1=(pass1Contrast=%.2f lowSeamL=%.2f@r%d lowSeamB=%.2f elevSeamL=%.2f@r%d elevSeamB=%.2f) | "
        "shelf31mHandoff=(meanRGB=%.1f,%.1f,%.1f L=%.1f spikeL=%.2f@r%d spikeB=%.2f) | "
        "earlySteam92bar=(volBricks=%zu,%zu volChunks=%zu flood0m=%.2f/%.2f@r%d off0m=%.2f/%.2f@r%d "
        "flood20m=%.2f/%.2f@r%d edge=%.2f/%.2f corner=%.2f/%.2f) | "
        "grazingShelf20m=(%.2f/%.2f@r%d) volShelf55m=(bricks=%zu %.2f/%.2f@r%d)\n",
        calmBeachNoWavesPatch.meanLuminance, calmBeachWavyPatch.meanLuminance, activeBeachPatch.meanLuminance,
        calmCliffNoWavesPatch.meanLuminance, calmCliffWavyPatch.meanLuminance, activeCliffPatch.meanLuminance,
        shelteredNearTemporalDelta, shelteredNearContrast, exposedNearTemporalDelta, exposedNearContrast,
        unshelteredFarWaveContrast, activeWaveCrestFarContrast, shelteredFarWaveContrast, leewardPassOneContrast,
        maximumSeamLuminanceSpike, lowPeakRow, maximumSeamBlueSpike, elevatedSeamLuminanceSpike, elevatedPeakRow,
        elevatedSeamBlueSpike, sunlitShelfPatch.meanRed, sunlitShelfPatch.meanGreen, sunlitShelfPatch.meanBlue,
        sunlitShelfPatch.meanLuminance, shelfHandoffLuminanceSpike, shelfPeakRow, shelfHandoffBlueSpike,
        earlyAbyssalVolumetricBricksZeroMeters, earlyAbyssalVolumetricBricksTwentyMeters,
        earlyAbyssalVolumetricChunksZeroMeters, earlyFloodZeroMeterLuminanceSpike, earlyFloodZeroMeterBlueSpike,
        earlyFloodZeroMeterPeakRow, earlyOffZeroMeterLuminanceSpike, earlyOffZeroMeterBlueSpike,
        earlyOffZeroMeterPeakRow, earlyFloodTwentyMeterLuminanceSpike, earlyFloodTwentyMeterBlueSpike,
        earlyFloodTwentyMeterPeakRow, earlyEdgeLuminanceSpike, earlyEdgeBlueSpike, earlyCornerLuminanceSpike,
        earlyCornerBlueSpike, grazingShallowLuminanceSpike, grazingShallowBlueSpike, grazingShallowPeakRow,
        volumetricShelfBrickCount, volumetricShelfLuminanceSpike, volumetricShelfBlueSpike, volumetricShelfPeakRow);
    return zeroFakeSurfFoamPassed && zeroShelteredMicroCapillaryPassed && clipmapUpwindShelteringPassed &&
           leewardPassTwoToPassOneSeamPassed && sunlitCoastalShelfHandoffPassed && earlySteamAbyssalOceanPassed &&
           grazingShallowAndVolumetricShelfPassed;
}

} // namespace derivean::application::test
