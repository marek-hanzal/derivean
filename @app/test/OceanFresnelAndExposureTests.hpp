#pragma once

#include "SurfaceLightingFixtures.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"
#include "planet-surface/fn/EvaluatePlanetSurfaceExposure.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-walls/schema/SurfaceChunkContinuousGrid.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/BlendHeightfieldChunkTransition.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::test {

[[nodiscard]] inline bool verifyWaterPackingAndWallSuppressionUnitChecks() {
    using namespace render::world;
    using namespace engine::surfaceExplorer;

    // 1. Safe-float 2-bit liquid water packing preserves bit-identity at 0.0 and stays strictly finite normal float.
    const glm::vec3 sampleAlbedo{0.015f, 0.054f, 0.145f};
    const float dryPacked = packSurfaceMatteAlbedoToSafeFloat(sampleAlbedo, 0.0f);
    const float defaultPacked = packSurfaceMatteAlbedoToSafeFloat(sampleAlbedo);
    const float oneThirdPacked = packSurfaceMatteAlbedoToSafeFloat(sampleAlbedo, 1.0f / 3.0f);
    const float twoThirdsPacked = packSurfaceMatteAlbedoToSafeFloat(sampleAlbedo, 2.0f / 3.0f);
    const float openWaterPacked = packSurfaceMatteAlbedoToSafeFloat(sampleAlbedo, 1.0f);
    const bool safeFloatValid =
        dryPacked == defaultPacked && std::isnormal(dryPacked) && dryPacked > 0.0f && std::isnormal(oneThirdPacked) &&
        oneThirdPacked > 0.0f && std::isnormal(twoThirdsPacked) && twoThirdsPacked > 0.0f &&
        std::isnormal(openWaterPacked) && openWaterPacked > 0.0f && !isPackedSurfacePureLiquidWater(dryPacked) &&
        !isPackedSurfacePureLiquidWater(twoThirdsPacked) && isPackedSurfacePureLiquidWater(openWaterPacked) &&
        std::abs(unpackSurfaceLiquidWaterFractionFromSafeFloat(oneThirdPacked) - (1.0f / 3.0f)) < 1.0e-5f &&
        std::abs(unpackSurfaceLiquidWaterFractionFromSafeFloat(twoThirdsPacked) - (2.0f / 3.0f)) < 1.0e-5f &&
        std::abs(unpackSurfaceLiquidWaterFractionFromSafeFloat(openWaterPacked) - 1.0f) < 1.0e-5f &&
        glm::length(unpackSurfaceMatteAlbedoFromSafeFloat(openWaterPacked) - sampleAlbedo) < 0.004f;

    // 2. Wavy pure-water Mixed chunk emits 0 interior vertical stair walls while identical dry-rock chunk emits walls,
    // and a solid-vs-water boundary extends solid walls cleanly beneath the wave trough.
    SampledChunkCells wavyWaterCells{};
    SampledChunkCells wavyRockCells{};
    SampledChunkCells shorelineCells{};
    SurfaceChunkContinuousGrid continuousGrid{};
    continuousGrid.spacingMeters = 0.25f;
    constexpr std::size_t side = cellsPerSurfaceChunkSide;
    for (std::size_t row = 0U; row < side; ++row) {
        for (std::size_t column = 0U; column < side; ++column) {
            const double waveElevation = 0.65 * std::sin(0.55 * static_cast<double>(column));
            const std::size_t index = row * side + column;
            wavyWaterCells[index] = SampledSurfaceCell{
                .column = makeSurfaceVoxelColumn(waveElevation),
                .surfaceTemperatureKelvin = 300.0f,
                .matteAlbedoRgb = sampleAlbedo,
                .packedMatteAlbedo = openWaterPacked,
            };
            wavyRockCells[index] = SampledSurfaceCell{
                .column = makeSurfaceVoxelColumn(waveElevation),
                .surfaceTemperatureKelvin = 300.0f,
                .matteAlbedoRgb = sampleAlbedo,
                .packedMatteAlbedo = dryPacked,
            };
            const bool isShoreRock = column < 8U;
            shorelineCells[index] = SampledSurfaceCell{
                .column = makeSurfaceVoxelColumn(isShoreRock ? 0.0 : -0.04),
                .surfaceTemperatureKelvin = 300.0f,
                .matteAlbedoRgb = isShoreRock ? glm::vec3{0.18f, 0.16f, 0.14f} : sampleAlbedo,
                .packedMatteAlbedo =
                    isShoreRock ? packSurfaceMatteAlbedoToSafeFloat({0.18f, 0.16f, 0.14f}, 0.0f) : openWaterPacked,
            };
        }
    }
    for (std::size_t row = 0U; row < heightfieldVerticesPerSide; ++row) {
        for (std::size_t column = 0U; column < heightfieldVerticesPerSide; ++column) {
            continuousGrid.cornerElevationsMeters[row * heightfieldVerticesPerSide + column] =
                column < 8U ? 0.0f : -0.10f;
        }
    }
    const std::array<SurfaceChunkBorderLine, 4U> emptyBorders{};
    CachedSurfaceChunkGeometry waterBaked{}, rockBaked{}, shoreBaked{};
    const glm::vec4 chunk{0.0f, 0.0f, 4.0f, 0.0f};
    bakeSampledSurfaceChunk(waterBaked, chunk, wavyWaterCells, emptyBorders, 6'371'000.0, {}, &continuousGrid);
    bakeSampledSurfaceChunk(rockBaked, chunk, wavyRockCells, emptyBorders, 6'371'000.0, {}, &continuousGrid);
    bakeSampledSurfaceChunk(shoreBaked, chunk, shorelineCells, emptyBorders, 6'371'000.0, {}, &continuousGrid);
    const bool wallsContractValid = waterBaked.wallWords.empty() && !rockBaked.wallWords.empty() &&
                                    !shoreBaked.wallWords.empty() && shoreBaked.wallWords[1U].x <= -0.24f;

    // 3. Heightfield LOD transition blending smoothly interpolates BOTH linear RGB albedo and liquidWaterFraction.
    std::vector<glm::vec4> sourceHeightfield(heightfieldSurfaceChunkDrawWords, glm::vec4{0.0f});
    std::vector<glm::vec4> targetHeightfield(heightfieldSurfaceChunkDrawWords, glm::vec4{0.0f});
    constexpr std::size_t albedoWordOffset = 2U + heightfieldPaddedElevationWords + heightfieldVertexAttributeWords;
    sourceHeightfield[albedoWordOffset] = glm::vec4{dryPacked, dryPacked, dryPacked, dryPacked};
    targetHeightfield[albedoWordOffset] = glm::vec4{openWaterPacked, openWaterPacked, openWaterPacked, openWaterPacked};
    std::vector<glm::vec4> blendedHeightfield;
    blendHeightfieldRoofWords(sourceHeightfield, targetHeightfield, 0.34f, blendedHeightfield);
    const float blendedWaterAtOneThird =
        unpackSurfaceLiquidWaterFractionFromSafeFloat(blendedHeightfield[albedoWordOffset].x);
    blendHeightfieldRoofWords(sourceHeightfield, targetHeightfield, 0.67f, blendedHeightfield);
    const float blendedWaterAtTwoThirds =
        unpackSurfaceLiquidWaterFractionFromSafeFloat(blendedHeightfield[albedoWordOffset].x);
    const bool transitionBlendValid = std::abs(blendedWaterAtOneThird - (1.0f / 3.0f)) < 1.0e-5f &&
                                      std::abs(blendedWaterAtTwoThirds - (2.0f / 3.0f)) < 1.0e-5f;

    std::printf("[surface-lighting] water-pack-walls safeFloat=%d transitionBlend=%d waterWalls=%zu rockWalls=%zu "
                "shoreWalls=%zu shoreBottom=%.2f\n",
                safeFloatValid ? 1 : 0, transitionBlendValid ? 1 : 0,
                waterBaked.wallWords.size() / surfaceWallDrawWords, rockBaked.wallWords.size() / surfaceWallDrawWords,
                shoreBaked.wallWords.size() / surfaceWallDrawWords,
                shoreBaked.wallWords.empty() ? 0.0f : shoreBaked.wallWords[1U].x);
    return safeFloatValid && wallsContractValid && transitionBlendValid;
}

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

    const auto buildDeepOceanOrRockRelief = [&](bool asLiquidWater, std::uint64_t revision) {
        const auto grid =
            derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, planetRadiusMeters);
        const std::size_t cellCount = grid->totalCellCount;
        auto planetary = std::make_shared<PlanetarySurfaceRelief>();
        planetary->grid = grid;
        planetary->referenceRadiusMeters = planetRadiusMeters;
        planetary->cellElevationsMeters.assign(cellCount, asLiquidWater ? -2000.0 : 0.0);
        planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(asLiquidWater ? -2000.0 : 0.0));
        planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 300.0f);
        planetary->cellMatteAlbedoRgb.assign(cellCount, {0.015f, 0.054f, 0.145f});
        if (asLiquidWater) {
            planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 2000.0f);
            planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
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
            const render::world::AtmosphericOpticalUniforms& optics, float& exposureScaleOut) {
            constexpr std::uint32_t widthPixels = 320U;
            constexpr std::uint32_t heightPixels = 200U;
            SurfaceChunkStream stream{};
            updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);
            render::world::PlanetSurfaceDrawOptions options{};
            options.daylightEnabled = true;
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
                                 return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer, stream,
                                                      planetRadiusMeters, aspectRatio, skyLayout, &relief, options);
                             });
            renderer.finishSubmission(static_cast<bool>(image));
            return image;
        };

    const auto daySun42Sky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.74, 0.67, 0.0}));
    const auto lowEastSun20Sky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.94, 0.34, 0.0}));
    const auto deepNightSky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.0, -0.80, 0.60}));

    // Looking East (+X) across water toward horizon (Alt 2.0 m, pitch -0.06 rad places horizon ~row 91, water
    // 105..195).
    const auto grazingEastExplorer = makeTestSurfaceExplorer(true, 2.0, 0.5 * std::numbers::pi, -0.06);
    const auto grazingNorthExplorer = makeTestSurfaceExplorer(true, 2.0, 0.0, -0.06);
    const auto steepNadirExplorer = makeTestSurfaceExplorer(true, 10.0, 0.0, -1.25);

    float exposureVenus92Ocean = 0.0f, exposureVenus92Rock = 0.0f, exposureVenus92Night = 0.0f;
    float exposureEarthAway = 0.0f, exposureEarthGlint = 0.0f, exposureEarthNadir = 0.0f, exposureVacuumRock = 0.0f;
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
    if (!venus92OceanFrame || !venus92MatteControlFrame || !venus92NightFrame || !earth1BarMatteControlFrame ||
        !earth1BarAwayFrame || !earth1BarGlintFrame || !earth1BarNadirFrame || !vacuumRockAwayFrame ||
        !vacuumRockSunwardFrame) {
        return false;
    }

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

    const bool venus92WarmAndVisible =
        exposureVenus92Ocean > 1.75f &&
        exposureVenus92Ocean <= render::world::maximumOvercastDaylightCameraExposureScale + 1.0e-4f &&
        venus92HorizonWater.meanLuminance > 38.0 && venus92ForegroundWater.meanLuminance > 15.0 &&
        venus92HorizonWater.meanLuminance > venus92ForegroundWater.meanLuminance + 8.0 &&
        venus92HorizonWater.meanRed > venus92HorizonWater.meanGreen &&
        venus92HorizonWater.meanGreen > venus92HorizonWater.meanBlue &&
        venus92ForegroundWater.meanLuminance > venus92MatteRock.meanLuminance + 6.0;
    const bool earth1BarBlueAndGlint =
        std::abs(exposureEarthAway - render::world::nominalCameraExposureScale) < 1.0e-4f &&
        std::abs(exposureEarthGlint - render::world::nominalCameraExposureScale) < 1.0e-4f &&
        earth1BarGrazingWater.meanLuminance > 25.0 &&
        earth1BarGrazingWater.meanBlue > earth1BarGrazingWater.meanRed * 1.15 &&
        earth1BarGrazingWater.meanLuminance > earth1BarNadirWater.meanLuminance + 10.0 &&
        earth1BarGlintWater.meanLuminance > earth1BarGrazingWater.meanLuminance + 25.0;
    const bool nightStaysDark = std::abs(exposureVenus92Night - render::world::nominalCameraExposureScale) < 1.0e-4f &&
                                venus92NightWater.meanLuminance < 8.0;
    const bool vacuumDryRockMatte =
        std::abs(exposureVacuumRock - render::world::nominalCameraExposureScale) < 1.0e-4f &&
        std::abs(vacuumRockSunward.meanLuminance - vacuumRockAway.meanLuminance) < 2.0;

    std::printf("[surface-lighting] ocean-fresnel-exposure venus92Exp=%.3f venus92Hor=(%.1f,%.1f,%.1f L=%.1f) "
                "venus92Fg=(%.1f,%.1f,%.1f L=%.1f) matteRockFgL=%.1f | earth1BarExp=%.3f "
                "matteGrazingL=%.1f grazing=(%.1f,%.1f,%.1f L=%.1f) nadirL=%.1f glint=(%.1f,%.1f,%.1f L=%.1f) | "
                "nightExp=%.3f nightL=%.2f | vacRockAwayL=%.1f vacRockSunL=%.1f\n",
                exposureVenus92Ocean, venus92HorizonWater.meanRed, venus92HorizonWater.meanGreen,
                venus92HorizonWater.meanBlue, venus92HorizonWater.meanLuminance, venus92ForegroundWater.meanRed,
                venus92ForegroundWater.meanGreen, venus92ForegroundWater.meanBlue, venus92ForegroundWater.meanLuminance,
                venus92MatteRock.meanLuminance, exposureEarthAway, earth1BarMatteGrazing.meanLuminance,
                earth1BarGrazingWater.meanRed, earth1BarGrazingWater.meanGreen, earth1BarGrazingWater.meanBlue,
                earth1BarGrazingWater.meanLuminance, earth1BarNadirWater.meanLuminance, earth1BarGlintWater.meanRed,
                earth1BarGlintWater.meanGreen, earth1BarGlintWater.meanBlue, earth1BarGlintWater.meanLuminance,
                exposureVenus92Night, venus92NightWater.meanLuminance, vacuumRockAway.meanLuminance,
                vacuumRockSunward.meanLuminance);
    return verifyWaterPackingAndWallSuppressionUnitChecks() && venus92WarmAndVisible && earth1BarBlueAndGlint &&
           nightStaysDark && vacuumDryRockMatte;
}

} // namespace derivean::application::test
