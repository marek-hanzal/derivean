// Cohesive ocean Fresnel reflection, translucent shelf visibility, and aerial exposure GPU test suite (438 lines).
#pragma once

#include "SurfaceLightingFixtures.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"
#include "planet-surface/fn/EvaluatePlanetSurfaceExposure.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::test {

[[nodiscard]] inline bool verifyOceanFresnelAndOvercastExposureContract(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::columnAtmosphere;
    constexpr double planetRadiusMeters = 6'371'000.0;

    const auto makeAtmosphere = [](double nitrogenBars, double carbonDioxideBars, double waterVaporBars,
                                   double surfaceTemperatureKelvin) noexcept {
        const double area = earthReferenceSurfaceAreaSquareMeters;
        const double gravity = earthReferenceSurfaceGravityMetersPerSecondSquared;
        const double massPerBar = standardAtmospherePascals * (area / gravity);
        PlanetAtmosphereState state{};
        state.atmosphericNitrogenMassKilograms = nitrogenBars * massPerBar;
        state.atmosphericCarbonDioxideMassKilograms = carbonDioxideBars * massPerBar;
        state.atmosphericWaterVaporMassKilograms = waterVaporBars * massPerBar;
        state.condensedSurfaceWaterMassKilograms = earthReferenceOceanMassKilograms;
        refreshDerivedAtmosphereState(state, gravity, area, surfaceTemperatureKelvin, 0.08);
        return state;
    };

    const auto buildDeepOceanOrRockRelief = [&](bool asLiquidWater, std::uint64_t revision,
                                                float significantWaveHeightMeters = 0.0f,
                                                float peakWavePeriodSeconds = 0.0f, float waterDepthMeters = 2000.0f,
                                                glm::vec3 drySeabedAlbedoRgb = {0.10f, 0.09f, 0.08f},
                                                float seaIceFraction = 0.0f, float seaIceThicknessMeters = 0.0f) {
        const auto grid =
            derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, planetRadiusMeters);
        const std::size_t cellCount = grid->totalCellCount;
        auto planetary = std::make_shared<PlanetarySurfaceRelief>();
        planetary->grid = grid;
        planetary->planetSeed = 42U;
        planetary->referenceRadiusMeters = planetRadiusMeters;
        const double bedElevationMeters = asLiquidWater ? -static_cast<double>(waterDepthMeters) : 0.0;
        planetary->cellElevationsMeters.assign(cellCount, bedElevationMeters);
        planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(bedElevationMeters));
        planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, seaIceFraction > 0.0f ? 269.0f : 300.0f);
        planetary->cellMatteAlbedoRgb.assign(
            cellCount,
            asLiquidWater ? drySeabedAlbedoRgb : evaluatePopeFryWaterAlbedoRgb(drySeabedAlbedoRgb, waterDepthMeters));
        if (asLiquidWater) {
            planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, waterDepthMeters);
            planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
            if (seaIceFraction > 0.0f && seaIceThicknessMeters > 0.0f) {
                planetary->hydrosphere.cellSurfaceIceFraction.assign(cellCount, seaIceFraction);
                planetary->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, seaIceThicknessMeters);
            }
            if (significantWaveHeightMeters > 0.0f && peakWavePeriodSeconds > 0.1f) {
                planetary->hydrosphere.cellOceanSignificantWaveHeightMeters.assign(cellCount,
                                                                                   significantWaveHeightMeters);
                planetary->hydrosphere.cellOceanPeakWavePeriodSeconds.assign(cellCount, peakWavePeriodSeconds);
                planetary->hydrosphere.cellOceanWindDirectionX.assign(cellCount, 1.0f);
                planetary->hydrosphere.cellOceanWindDirectionY.assign(cellCount, 0.0f);
                planetary->hydrosphere.cellOceanWindDirectionZ.assign(cellCount, 0.0f);
            }
        }
        refreshPlanetarySurfaceReliefBounds(*planetary);
        SurfaceRelief relief{};
        relief.reference = makeSurfaceVoxelColumn(0.0);
        relief.planetaryCells = std::move(planetary);
        relief.sourceRunIdentity = 88U;
        relief.sourceMatterRevision = revision;
        relief.baseRevision = revision;
        relief.revision = revision;
        return relief;
    };

    const auto oceanRelief = buildDeepOceanOrRockRelief(true, 9101U);
    const auto matteRockControlRelief = buildDeepOceanOrRockRelief(false, 9102U);
    const auto farFieldWavyOceanRelief = buildDeepOceanOrRockRelief(true, 9103U, 2.2f, 8.0f);
    const auto shallowClearShelfRelief =
        buildDeepOceanOrRockRelief(true, 9104U, 0.0f, 0.0f, 2.0f, {0.42f, 0.36f, 0.28f});
    const auto polarSeaIceKeelRelief =
        buildDeepOceanOrRockRelief(true, 9105U, 0.0f, 0.0f, 2000.0f, {0.10f, 0.09f, 0.08f}, 0.55f, 2.5f);
    const PlanetAtmosphereState vacuumState{};
    const auto earthOneBarState = makeAtmosphere(0.79, 0.0004, 0.012, 288.0);
    const auto venus92BarState = makeAtmosphere(0.91, 86.0, 5.0, 460.0);
    const auto vacuumOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(
        vacuumState, earthReferenceSurfaceGravityMetersPerSecondSquared, 0.0);
    auto clearEarthOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(
        earthOneBarState, earthReferenceSurfaceGravityMetersPerSecondSquared, 288.0);
    clearEarthOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.0f;
    clearEarthOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 0.0f;
    const auto venus92Optics = render::world::computeAtmosphericOpticalUniformsFromPlanet(
        venus92BarState, earthReferenceSurfaceGravityMetersPerSecondSquared, 460.0);

    const auto renderOceanFrame =
        [&](const SurfaceExplorer& explorer, const SurfaceRelief& relief,
            const render::world::SpaceSkyLayout& skyLayout, const PlanetAtmosphereState& atmosphereState,
            const render::world::AtmosphericOpticalUniforms& optics, float& exposureScaleOut,
            render::world::SurfaceFlashlightMode flashlightMode = render::world::SurfaceFlashlightMode::Off) {
            constexpr std::uint32_t widthPixels = 320U;
            constexpr std::uint32_t heightPixels = 200U;
            render::world::PlanetSurfaceDrawOptions options{};
            options.flashlightMode = flashlightMode;
            options.exposureAdaptationDeltaSeconds = 0.0f;
            options.surfaceAtmosphericPressureScale =
                static_cast<float>(atmosphereState.surfacePressurePascals / standardAtmospherePascals);
            options.atmosphericScaleHeightMeters = static_cast<float>(atmosphereState.scaleHeightMeters);
            options.atmosphericOptics = optics;
            const auto view = readSurfaceExplorerView(explorer, planetRadiusMeters, &relief);
            const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
            exposureScaleOut = render::world::evaluatePlanetSurfaceCameraExposure(
                explorer, view, glm::cross(view.right, view.look), planetRadiusMeters,
                std::tan(31.0f * std::numbers::pi_v<float> / 180.0f), aspectRatio, skyLayout, &relief, options);
            SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
            auto image =
                readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                             [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                 return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer,
                                                      planetRadiusMeters, aspectRatio, skyLayout, &relief, options);
                             });
            renderer.finishSubmission(static_cast<bool>(image));
            return image;
        };

    const auto daySun42Sky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.74, 0.67, 0.0}));
    const auto lowEastSun20Sky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.94, 0.34, 0.0}));
    const auto deepNightSky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.0, -0.80, 0.60}));
    const auto moonlitEastNightSky = makeNightMoonSkyLayout(
        glm::normalize(glm::dvec3{0.92, 0.39, 0.0}), glm::normalize(glm::dvec3{-0.92, -0.39, 0.0}), 90'000'000.0);

    // Looking East (+X) across water toward horizon (Alt 2.0 m, pitch -0.06 rad places horizon ~row 91, water
    // 105..195).
    const auto grazingEastExplorer = makeTestSurfaceExplorer(true, 2.0, 0.5 * std::numbers::pi, -0.06);
    const auto grazingNorthExplorer = makeTestSurfaceExplorer(true, 2.0, 0.0, -0.06);
    const auto elevatedHorizonEastExplorer = makeTestSurfaceExplorer(true, 15.0, 0.5 * std::numbers::pi, -0.08);
    const auto steepNadirExplorer = makeTestSurfaceExplorer(true, 10.0, 0.0, -1.25);
    const auto straightDownFlashlightExplorer = makeTestSurfaceExplorer(true, 10.0, 0.0, -1.52);

    float exposureVenus92Ocean = 0.0f, exposureVenus92Rock = 0.0f, exposureVenus92Night = 0.0f;
    float exposureEarthAway = 0.0f, exposureEarthGlint = 0.0f, exposureEarthNadir = 0.0f, exposureVacuumRock = 0.0f;
    float exposureNightExtra = 0.0f;
    const auto venus92OceanFrame = renderOceanFrame(grazingNorthExplorer, oceanRelief, daySun42Sky, venus92BarState,
                                                    venus92Optics, exposureVenus92Ocean);
    const auto venus92MatteControlFrame = renderOceanFrame(grazingNorthExplorer, matteRockControlRelief, daySun42Sky,
                                                           venus92BarState, venus92Optics, exposureVenus92Rock);
    const auto venus92NightFrame = renderOceanFrame(grazingNorthExplorer, oceanRelief, deepNightSky, venus92BarState,
                                                    venus92Optics, exposureVenus92Night);
    const auto earth1BarMatteControlFrame =
        renderOceanFrame(grazingNorthExplorer, matteRockControlRelief, lowEastSun20Sky, earthOneBarState,
                         clearEarthOptics, exposureEarthAway);
    const auto earth1BarAwayFrame = renderOceanFrame(grazingNorthExplorer, oceanRelief, lowEastSun20Sky,
                                                     earthOneBarState, clearEarthOptics, exposureEarthAway);
    const auto earth1BarGlintFrame = renderOceanFrame(grazingEastExplorer, oceanRelief, lowEastSun20Sky,
                                                      earthOneBarState, clearEarthOptics, exposureEarthGlint);
    const auto earth1BarNadirFrame = renderOceanFrame(steepNadirExplorer, oceanRelief, lowEastSun20Sky,
                                                      earthOneBarState, clearEarthOptics, exposureEarthNadir);
    const auto vacuumRockAwayFrame = renderOceanFrame(grazingNorthExplorer, matteRockControlRelief, lowEastSun20Sky,
                                                      vacuumState, vacuumOptics, exposureVacuumRock);
    const auto vacuumRockSunwardFrame = renderOceanFrame(grazingEastExplorer, matteRockControlRelief, lowEastSun20Sky,
                                                         vacuumState, vacuumOptics, exposureVacuumRock);
    const auto nightFlashlightWaterFrame =
        renderOceanFrame(straightDownFlashlightExplorer, oceanRelief, deepNightSky, earthOneBarState, clearEarthOptics,
                         exposureNightExtra, render::world::SurfaceFlashlightMode::Pocket);
    const auto nightFlashlightMatteFrame =
        renderOceanFrame(straightDownFlashlightExplorer, matteRockControlRelief, deepNightSky, earthOneBarState,
                         clearEarthOptics, exposureNightExtra, render::world::SurfaceFlashlightMode::Pocket);
    const auto moonlessNightEarthFrame = renderOceanFrame(grazingNorthExplorer, oceanRelief, deepNightSky,
                                                          earthOneBarState, clearEarthOptics, exposureNightExtra);
    const auto moonlitAwayEarthFrame = renderOceanFrame(grazingNorthExplorer, oceanRelief, moonlitEastNightSky,
                                                        earthOneBarState, clearEarthOptics, exposureNightExtra);
    const auto moonlitGlintEarthFrame = renderOceanFrame(grazingEastExplorer, oceanRelief, moonlitEastNightSky,
                                                         earthOneBarState, clearEarthOptics, exposureNightExtra);
    const auto elevatedCalmHorizonFrame = renderOceanFrame(elevatedHorizonEastExplorer, oceanRelief, lowEastSun20Sky,
                                                           earthOneBarState, clearEarthOptics, exposureNightExtra);
    const auto elevatedWavyHorizonFrame =
        renderOceanFrame(elevatedHorizonEastExplorer, farFieldWavyOceanRelief, lowEastSun20Sky, earthOneBarState,
                         clearEarthOptics, exposureNightExtra);
    const auto shallowDayNadirFrame = renderOceanFrame(steepNadirExplorer, shallowClearShelfRelief, daySun42Sky,
                                                       earthOneBarState, clearEarthOptics, exposureNightExtra);
    const auto shallowGrazing75Frame =
        renderOceanFrame(makeTestSurfaceExplorer(true, 2.0, 0.0, -0.26), shallowClearShelfRelief, daySun42Sky,
                         earthOneBarState, clearEarthOptics, exposureNightExtra);
    const auto shallowGrazing80Frame =
        renderOceanFrame(makeTestSurfaceExplorer(true, 2.0, 0.0, -0.175), shallowClearShelfRelief, daySun42Sky,
                         earthOneBarState, clearEarthOptics, exposureNightExtra);
    const auto shallowGrazingSeamFrame =
        renderOceanFrame(makeTestSurfaceExplorer(true, 35.0, 0.0, -0.22), shallowClearShelfRelief, daySun42Sky,
                         earthOneBarState, clearEarthOptics, exposureNightExtra);
    const auto shallowVenus92Frame = renderOceanFrame(steepNadirExplorer, shallowClearShelfRelief, daySun42Sky,
                                                      venus92BarState, venus92Optics, exposureNightExtra);
    const auto deepDayNadirFrame = renderOceanFrame(steepNadirExplorer, oceanRelief, daySun42Sky, earthOneBarState,
                                                    clearEarthOptics, exposureNightExtra);
    const auto nightFlashlightShallowFrame =
        renderOceanFrame(straightDownFlashlightExplorer, shallowClearShelfRelief, deepNightSky, earthOneBarState,
                         clearEarthOptics, exposureNightExtra, render::world::SurfaceFlashlightMode::Flood);
    const auto nightFlashlightDeepFloodFrame =
        renderOceanFrame(straightDownFlashlightExplorer, oceanRelief, deepNightSky, earthOneBarState, clearEarthOptics,
                         exposureNightExtra, render::world::SurfaceFlashlightMode::Flood);
    const auto polarSeaIceFrame = renderOceanFrame(grazingNorthExplorer, polarSeaIceKeelRelief, daySun42Sky,
                                                   earthOneBarState, clearEarthOptics, exposureNightExtra);

    // Verify SDR fallback (no opaque copy extent, including non-flat atmospheric sky) and offset sub-viewport draw.
    bool sdrAndSubViewportDrawsSucceeded = true;
    double sdrSkyUpperLuminance = 0.0;
    double sdrSkyHorizonLuminance = 0.0;
    {
        render::world::PlanetSurfaceDrawOptions subViewportOptions{};
        subViewportOptions.exposureAdaptationDeltaSeconds = 0.0f;
        subViewportOptions.surfaceAtmosphericPressureScale = 1.0f;
        subViewportOptions.atmosphericScaleHeightMeters = static_cast<float>(earthOneBarState.scaleHeightMeters);
        subViewportOptions.atmosphericOptics = clearEarthOptics;
        subViewportOptions.depthTargetWidthPixels = 320U;
        subViewportOptions.depthTargetHeightPixels = 200U;
        subViewportOptions.viewport = SDL_Rect{40, 24, 160, 100};
        SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(320U, 200U);
        const auto subViewportFrame =
            readGpuImage(graphicsDevice, 320U, 200U, {0.0f, 0.0f, 0.0f, 1.0f},
                         [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                             return renderer.draw(commands, colorTarget, depthTarget, skyTextures, steepNadirExplorer,
                                                  planetRadiusMeters, 1.6f, daySun42Sky, &shallowClearShelfRelief,
                                                  subViewportOptions);
                         });
        renderer.finishSubmission(static_cast<bool>(subViewportFrame));
        const double subViewportLuminance =
            subViewportFrame ? measureSurfacePatchColor(*subViewportFrame, 60, 44, 120, 60).meanLuminance : 0.0;
        // Exercise end-to-end SDR fallback when device depth extent is 0 (no prepareDepthTarget & no explicit extent),
        // covering both water rendering and a sky-visible pitch asserting non-flat zenith-to-horizon sky contrast.
        render::device::GraphicsDevice sdrDevice;
        render::world::PlanetSurfaceRenderer sdrRenderer;
        render::world::SpaceSkyTextures sdrSkyTextures;
        PresentedFrame::Surface sdrFrame{nullptr, SDL_DestroySurface};
        PresentedFrame::Surface sdrSkyFrame{nullptr, SDL_DestroySurface};
        if (sdrDevice.initialize(nullptr) && sdrRenderer.initialize(sdrDevice) &&
            sdrSkyTextures.initialize(sdrDevice)) {
            const SDL_GPUTextureCreateInfo standaloneDepthDescription{
                .type = SDL_GPU_TEXTURETYPE_2D,
                .format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT,
                .usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER,
                .width = 160U,
                .height = 100U,
                .layer_count_or_depth = 1U,
                .num_levels = 1U,
                .sample_count = SDL_GPU_SAMPLECOUNT_1,
            };
            SDL_GPUTexture* standaloneDepth =
                SDL_CreateGPUTexture(sdrDevice.deviceHandle(), &standaloneDepthDescription);
            render::world::PlanetSurfaceDrawOptions sdrFallbackOptions = subViewportOptions;
            sdrFallbackOptions.depthTargetWidthPixels = 0U;
            sdrFallbackOptions.depthTargetHeightPixels = 0U;
            sdrFallbackOptions.viewport = std::nullopt;
            if (standaloneDepth != nullptr) {
                sdrFrame =
                    readGpuImage(sdrDevice, 160U, 100U, {0.0f, 0.0f, 0.0f, 1.0f},
                                 [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                     return sdrRenderer.draw(commands, colorTarget, standaloneDepth, sdrSkyTextures,
                                                             steepNadirExplorer, planetRadiusMeters, 1.6f, daySun42Sky,
                                                             &shallowClearShelfRelief, sdrFallbackOptions);
                                 });
                sdrRenderer.finishSubmission(static_cast<bool>(sdrFrame));
                const auto sdrSkyExplorer = makeTestSurfaceExplorer(true, 20.0, 0.0, 0.45);
                sdrSkyFrame = readGpuImage(
                    sdrDevice, 160U, 100U, {0.0f, 0.0f, 0.0f, 1.0f},
                    [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                        return sdrRenderer.draw(commands, colorTarget, standaloneDepth, sdrSkyTextures, sdrSkyExplorer,
                                                planetRadiusMeters, 1.6f, daySun42Sky, nullptr, sdrFallbackOptions);
                    });
                sdrRenderer.finishSubmission(static_cast<bool>(sdrSkyFrame));
                SDL_ReleaseGPUTexture(sdrDevice.deviceHandle(), standaloneDepth);
            }
        }
        sdrSkyTextures.release();
        sdrRenderer.release();
        sdrDevice.shutdown();
        bool sdrSkyContrastValid = false;
        if (sdrSkyFrame != nullptr) {
            const auto sdrSkyUpperPatch = measureSurfacePatchColor(*sdrSkyFrame, 40, 6, 80, 12);
            const auto sdrSkyHorizonPatch = measureSurfacePatchColor(*sdrSkyFrame, 40, 74, 80, 12);
            sdrSkyUpperLuminance = sdrSkyUpperPatch.meanLuminance;
            sdrSkyHorizonLuminance = sdrSkyHorizonPatch.meanLuminance;
            sdrSkyContrastValid = sdrSkyUpperPatch.meanLuminance > 30.0 &&
                                  sdrSkyUpperPatch.meanBlue > sdrSkyUpperPatch.meanRed * 1.15 &&
                                  sdrSkyHorizonPatch.meanLuminance > sdrSkyUpperPatch.meanLuminance + 15.0;
        }
        sdrAndSubViewportDrawsSucceeded = (subViewportFrame != nullptr) && (subViewportLuminance > 25.0) &&
                                          (sdrFrame != nullptr) && sdrSkyContrastValid;
    }
    if (!venus92OceanFrame || !venus92MatteControlFrame || !venus92NightFrame || !earth1BarMatteControlFrame ||
        !earth1BarAwayFrame || !earth1BarGlintFrame || !earth1BarNadirFrame || !vacuumRockAwayFrame ||
        !vacuumRockSunwardFrame || !nightFlashlightWaterFrame || !nightFlashlightMatteFrame ||
        !moonlessNightEarthFrame || !moonlitAwayEarthFrame || !moonlitGlintEarthFrame || !elevatedCalmHorizonFrame ||
        !elevatedWavyHorizonFrame || !shallowDayNadirFrame || !shallowGrazing75Frame || !shallowGrazing80Frame ||
        !shallowGrazingSeamFrame || !shallowVenus92Frame || !deepDayNadirFrame || !nightFlashlightShallowFrame ||
        !nightFlashlightDeepFloodFrame || !polarSeaIceFrame) {
        return false;
    }

    const auto measurePatchRowSlopeContrast = [](const SDL_Surface& surface, int startColumn, int startRow, int width,
                                                 int height) noexcept -> double {
        double gradientSum = 0.0;
        std::size_t sampleCount = 0U;
        const auto readPixelLuminance = [&](int column, int row) noexcept -> double {
            const auto* rowPixels = static_cast<const std::uint8_t*>(surface.pixels) + row * surface.pitch;
            return 0.2126 * static_cast<double>(rowPixels[column * 3 + 0]) +
                   0.7152 * static_cast<double>(rowPixels[column * 3 + 1]) +
                   0.0722 * static_cast<double>(rowPixels[column * 3 + 2]);
        };
        const int endRow = std::min(startRow + height, surface.h - 1);
        const int endColumn = std::min(startColumn + width, surface.w - 1);
        for (int row = std::max(0, startRow); row < endRow; ++row) {
            for (int column = std::max(0, startColumn); column < endColumn; ++column) {
                const double center = readPixelLuminance(column, row);
                gradientSum += std::abs(readPixelLuminance(column + 1, row) - center) +
                               std::abs(readPixelLuminance(column, row + 1) - center);
                ++sampleCount;
            }
        }
        return sampleCount > 0U ? (gradientSum / static_cast<double>(sampleCount)) : 0.0;
    };
    const double calmFarHorizonContrast = measurePatchRowSlopeContrast(*elevatedCalmHorizonFrame, 96, 108, 128, 36);
    const double wavyFarHorizonContrast = measurePatchRowSlopeContrast(*elevatedWavyHorizonFrame, 96, 108, 128, 36);
    const auto shallowDayNadir = measureSurfacePatchColor(*shallowDayNadirFrame, 80, 80, 160, 60);
    const auto shallowGrazing75 = measureSurfacePatchColor(*shallowGrazing75Frame, 80, 120, 160, 48);
    const auto shallowGrazing80 = measureSurfacePatchColor(*shallowGrazing80Frame, 80, 120, 160, 48);
    const auto shallowGrazingSeam = measureSurfacePatchColor(*shallowGrazingSeamFrame, 80, 72, 160, 26);
    const auto shallowVenus92 = measureSurfacePatchColor(*shallowVenus92Frame, 80, 80, 160, 60);
    const auto deepDayNadir = measureSurfacePatchColor(*deepDayNadirFrame, 80, 80, 160, 60);
    const auto shallowFlashlightOffSpecular = measureSurfacePatchColor(*nightFlashlightShallowFrame, 120, 150, 80, 36);
    const auto deepFlashlightOffSpecular = measureSurfacePatchColor(*nightFlashlightDeepFloodFrame, 120, 150, 80, 36);
    const auto polarSeaIceSurface = measureSurfacePatchColor(*polarSeaIceFrame, 80, 118, 160, 62);

    const auto venus92HorizonWater = measureSurfacePatchColor(*venus92OceanFrame, 80, 104, 160, 26);
    const auto venus92ForegroundWater = measureSurfacePatchColor(*venus92OceanFrame, 80, 150, 160, 40);
    const auto venus92MatteRock = measureSurfacePatchColor(*venus92MatteControlFrame, 80, 150, 160, 40);
    const auto venus92NightWater = measureSurfacePatchColor(*venus92NightFrame, 80, 110, 160, 70);
    const auto earth1BarMatteGrazing = measureSurfacePatchColor(*earth1BarMatteControlFrame, 80, 108, 160, 40);
    const auto earth1BarGrazingWater = measureSurfacePatchColor(*earth1BarAwayFrame, 80, 108, 160, 40);
    const auto earth1BarGlintWater = measureSurfacePatchColor(*earth1BarGlintFrame, 110, 112, 100, 48);
    const auto earth1BarNadirWater = measureSurfacePatchColor(*earth1BarNadirFrame, 80, 80, 160, 60);
    const auto vacuumRockAway = measureSurfacePatchColor(*vacuumRockAwayFrame, 80, 130, 160, 50);
    const auto vacuumRockSunward = measureSurfacePatchColor(*vacuumRockSunwardFrame, 80, 130, 160, 50);
    const auto flashlightWaterHotspot = measureSurfacePatchColor(*nightFlashlightWaterFrame, 144, 84, 32, 32);
    const auto flashlightWaterOffSpecular = measureSurfacePatchColor(*nightFlashlightWaterFrame, 120, 150, 80, 36);
    const auto flashlightMatteCenter = measureSurfacePatchColor(*nightFlashlightMatteFrame, 144, 84, 32, 32);
    const auto moonlessNightWater = measureSurfacePatchColor(*moonlessNightEarthFrame, 80, 108, 160, 40);
    const auto moonlitAwayWater = measureSurfacePatchColor(*moonlitAwayEarthFrame, 80, 108, 160, 40);
    const auto moonlitGlintWater = measureSurfacePatchColor(*moonlitGlintEarthFrame, 110, 112, 100, 48);

    const bool venus92WarmAndVisible =
        exposureVenus92Ocean > 1.75f &&
        exposureVenus92Ocean <= render::world::maximumOvercastDaylightCameraExposureScale + 1.0e-4f &&
        venus92HorizonWater.meanLuminance > 38.0 && venus92ForegroundWater.meanLuminance > 9.0 &&
        venus92HorizonWater.meanLuminance > venus92ForegroundWater.meanLuminance + 8.0 &&
        venus92HorizonWater.meanRed > venus92HorizonWater.meanGreen &&
        venus92HorizonWater.meanGreen > venus92HorizonWater.meanBlue &&
        venus92ForegroundWater.meanLuminance > venus92MatteRock.meanLuminance + 6.0;
    const bool earth1BarBlueAndGlint =
        std::abs(exposureEarthAway - render::world::nominalCameraExposureScale) < 1.0e-4f &&
        std::abs(exposureEarthGlint - render::world::nominalCameraExposureScale) < 1.0e-4f &&
        earth1BarGrazingWater.meanLuminance > 18.0 &&
        earth1BarGrazingWater.meanLuminance > earth1BarMatteGrazing.meanLuminance + 15.0 &&
        earth1BarGrazingWater.meanBlue > earth1BarGrazingWater.meanRed * 1.15 &&
        earth1BarGrazingWater.meanLuminance > earth1BarNadirWater.meanLuminance + 10.0 &&
        earth1BarGlintWater.meanLuminance > earth1BarGrazingWater.meanLuminance + 25.0;
    const bool nightStaysDark = std::abs(exposureVenus92Night - render::world::nominalCameraExposureScale) < 1.0e-4f &&
                                venus92NightWater.meanLuminance < 8.0;
    const bool vacuumDryRockMatte =
        std::abs(exposureVacuumRock - render::world::nominalCameraExposureScale) < 1.0e-4f &&
        std::abs(vacuumRockSunward.meanLuminance - vacuumRockAway.meanLuminance) < 2.0;
    const bool flashlightWaterPhysical =
        flashlightWaterOffSpecular.meanBlue < 25.0 && flashlightWaterOffSpecular.meanLuminance < 15.0 &&
        flashlightWaterHotspot.meanLuminance > flashlightMatteCenter.meanLuminance + 25.0 &&
        flashlightWaterHotspot.meanLuminance > flashlightWaterOffSpecular.meanLuminance + 25.0;
    const bool moonlitOceanReflections = moonlitAwayWater.meanLuminance > moonlessNightWater.meanLuminance + 0.5 &&
                                         moonlitGlintWater.meanLuminance > moonlitAwayWater.meanLuminance + 8.0;
    const bool farFieldGpuWavesActive =
        wavyFarHorizonContrast > calmFarHorizonContrast * 2.2 && wavyFarHorizonContrast > 3.0;
    // Phase 2 true 3D transparent water: shallow 2 m sand shelf transmits turquoise seabed under Sun AND handheld
    // flashlight, stays continuous across 75-80 deg grazing angles and 92-bar thick atmospheres, while deep 2 km ocean
    // stays dark abyssal blue off-specular; polar sea ice renders cleanly over water without halo or normal corruption.
    const bool shallowTransparentSeabedVisible =
        shallowDayNadir.meanLuminance > deepDayNadir.meanLuminance + 25.0 &&
        shallowDayNadir.meanGreen > shallowDayNadir.meanRed + 15.0 &&
        std::abs(shallowGrazing75.meanLuminance - shallowGrazing80.meanLuminance) < 28.0 &&
        shallowGrazingSeam.meanGreen > shallowGrazingSeam.meanRed + 8.0 && shallowGrazingSeam.meanLuminance > 35.0 &&
        shallowVenus92.meanLuminance < 95.0 &&
        shallowFlashlightOffSpecular.meanLuminance > deepFlashlightOffSpecular.meanLuminance + 15.0 &&
        shallowFlashlightOffSpecular.meanGreen > shallowFlashlightOffSpecular.meanRed + 10.0 &&
        polarSeaIceSurface.meanLuminance > 15.0 && sdrAndSubViewportDrawsSucceeded;

    std::printf(
        "[surface-lighting] ocean-fresnel-exposure venus92Exp=%.3f venus92Hor=(%.1f,%.1f,%.1f L=%.1f) "
        "venus92Fg=(%.1f,%.1f,%.1f L=%.1f) matteRockFgL=%.1f | earth1BarExp=%.3f "
        "matteGrazingL=%.1f grazing=(%.1f,%.1f,%.1f L=%.1f) nadirL=%.1f glint=(%.1f,%.1f,%.1f L=%.1f) | "
        "nightExp=%.3f nightL=%.2f | vacRockAwayL=%.1f vacRockSunL=%.1f | "
        "flashlightHotL=%.1f flashlightOff=(%.1f,%.1f,%.1f L=%.1f) matteFlashL=%.1f | "
        "moonlessL=%.2f moonAwayL=%.2f moonGlintL=%.1f | farWaveContrast=%.2f calmContrast=%.2f | "
        "shallowNadir=(%.1f,%.1f,%.1f L=%.1f) shallow75L=%.1f shallow80L=%.1f shallowV92L=%.1f deepNadirL=%.1f "
        "shallowFlash=(%.1f,%.1f,%.1f L=%.1f) deepFlashL=%.1f polarIceL=%.1f sdrSubVp=%d "
        "sdrSky=(upperL=%.1f horL=%.1f)\n",
        exposureVenus92Ocean, venus92HorizonWater.meanRed, venus92HorizonWater.meanGreen, venus92HorizonWater.meanBlue,
        venus92HorizonWater.meanLuminance, venus92ForegroundWater.meanRed, venus92ForegroundWater.meanGreen,
        venus92ForegroundWater.meanBlue, venus92ForegroundWater.meanLuminance, venus92MatteRock.meanLuminance,
        exposureEarthAway, earth1BarMatteGrazing.meanLuminance, earth1BarGrazingWater.meanRed,
        earth1BarGrazingWater.meanGreen, earth1BarGrazingWater.meanBlue, earth1BarGrazingWater.meanLuminance,
        earth1BarNadirWater.meanLuminance, earth1BarGlintWater.meanRed, earth1BarGlintWater.meanGreen,
        earth1BarGlintWater.meanBlue, earth1BarGlintWater.meanLuminance, exposureVenus92Night,
        venus92NightWater.meanLuminance, vacuumRockAway.meanLuminance, vacuumRockSunward.meanLuminance,
        flashlightWaterHotspot.meanLuminance, flashlightWaterOffSpecular.meanRed, flashlightWaterOffSpecular.meanGreen,
        flashlightWaterOffSpecular.meanBlue, flashlightWaterOffSpecular.meanLuminance,
        flashlightMatteCenter.meanLuminance, moonlessNightWater.meanLuminance, moonlitAwayWater.meanLuminance,
        moonlitGlintWater.meanLuminance, wavyFarHorizonContrast, calmFarHorizonContrast, shallowDayNadir.meanRed,
        shallowDayNadir.meanGreen, shallowDayNadir.meanBlue, shallowDayNadir.meanLuminance,
        shallowGrazing75.meanLuminance, shallowGrazing80.meanLuminance, shallowVenus92.meanLuminance,
        deepDayNadir.meanLuminance, shallowFlashlightOffSpecular.meanRed, shallowFlashlightOffSpecular.meanGreen,
        shallowFlashlightOffSpecular.meanBlue, shallowFlashlightOffSpecular.meanLuminance,
        deepFlashlightOffSpecular.meanLuminance, polarSeaIceSurface.meanLuminance,
        sdrAndSubViewportDrawsSucceeded ? 1 : 0, sdrSkyUpperLuminance, sdrSkyHorizonLuminance);
    return venus92WarmAndVisible && earth1BarBlueAndGlint && nightStaysDark && vacuumDryRockMatte &&
           flashlightWaterPhysical && moonlitOceanReflections && farFieldGpuWavesActive &&
           shallowTransparentSeabedVisible;
}

} // namespace derivean::application::test
