// Cohesive headless GPU solar-eclipse phenomena probe suite (279 lines): verifies 2nd-contact Diamond Ring & Baily's
// Beads, concentric annular symmetry, unavailable-corona NaN safety, 360-degree horizon ring, stars, and auto-exposure.
#pragma once

#include "BloodMoonGpuProbes.hpp"
#include "SurfaceLightingFixtures.hpp"

#include "planet-surface/fn/EvaluatePlanetSurfaceExposure.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "runner/fn/ReadGpuImage.hpp"

#include <SDL3/SDL.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::application::test {

// Verifies 2nd-contact Baily's Beads + Diamond Ring starburst + H-alpha chromosphere and ground-level midday total
// solar eclipse 360-degree orange horizon ring, twilight indigo zenith, star reveal, and auto-exposure coupling.
inline bool verifySolarEclipsePhenomenaGpuProbes(render::device::GraphicsDevice& headless,
                                                 SDL_GPUGraphicsPipeline* orbitalPipeline,
                                                 const render::world::SpaceSkyTextures& skyTextures,
                                                 render::world::ThermalGlobeStorageBuffers& storageBuffers,
                                                 const simulation::astronomy::PlanetSkyAstronomyState& modernSky,
                                                 const char* captureDirectory) {
    using namespace simulation::astronomy;
    using namespace simulation::math;
    using namespace render::world;
    constexpr double planetRadiusMeters = 6'371'000.0;
    constexpr double meanLunarDistanceMeters = 384'400'000.0;
    constexpr double perigeeLunarDistanceMeters = 362'000'000.0;
    constexpr std::uint32_t probeWidthPixels = 480U;
    constexpr std::uint32_t probeHeightPixels = 270U;
    const int centerColumn = static_cast<int>(probeWidthPixels / 2U);
    const int centerRow = static_cast<int>(probeHeightPixels / 2U);

    const Vector3Double sunUnit = normalizeVector(modernSky.earthCenteredSunPositionMeters);
    const glm::dvec3 sunDirection{sunUnit.coordinateX, sunUnit.coordinateY, sunUnit.coordinateZ};
    const auto diamondCamera = makeSpaceCameraLookingAt(sunDirection, 8.0f * std::numbers::pi_v<float> / 180.0f);
    const SpaceCameraBasis diamondBasis = extractSpaceCameraBasis(diamondCamera);
    const auto diamondRingLayout = buildModernPartialEclipseLayout(modernSky, -diamondBasis.rightDirection, 0.048,
                                                                   perigeeLunarDistanceMeters, planetRadiusMeters);
    const auto diamondRingImage =
        renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers, diamondCamera, diamondRingLayout,
                            probeWidthPixels, probeHeightPixels);
    bool diamondRingPassed = false;
    if (diamondRingImage) {
        const double displaySolarRadiusRadians =
            std::asin(std::clamp(static_cast<double>(diamondRingLayout.solarDiscAndEclipseModes.x), 0.0, 1.0));
        const int diamondRimColumn =
            projectHorizontalOffsetToColumn(1.06 * displaySolarRadiusRadians, diamondCamera.verticalFieldOfViewRadians,
                                            probeWidthPixels, probeHeightPixels);
        const int oppositeCoronaColumn =
            projectHorizontalOffsetToColumn(-1.45 * displaySolarRadiusRadians, diamondCamera.verticalFieldOfViewRadians,
                                            probeWidthPixels, probeHeightPixels);
        const PixelRgbSample diamondJewel = sampleBoxRgb(*diamondRingImage, diamondRimColumn, centerRow, 2);
        const PixelRgbSample darkMoonCenter = sampleBoxRgb(*diamondRingImage, centerColumn, centerRow, 6);
        const PixelRgbSample oppositeCoronaRim = sampleBoxRgb(*diamondRingImage, oppositeCoronaColumn, centerRow, 3);
        diamondRingPassed = (diamondJewel.luminance > 235.0) && (darkMoonCenter.luminance < 18.0) &&
                            (oppositeCoronaRim.luminance > 25.0) &&
                            (diamondJewel.luminance > oppositeCoronaRim.luminance + 80.0);
        std::printf("[eclipse-probe] diamond-ring jewelL=%.1f moonCenterL=%.1f oppositeCoronaRingL=%.1f pass=%d\n",
                    diamondJewel.luminance, darkMoonCenter.luminance, oppositeCoronaRim.luminance,
                    diamondRingPassed ? 1 : 0);
        if (captureDirectory && *captureDirectory != '\0') {
            std::filesystem::create_directories(captureDirectory);
            if (const auto proofDiamond = renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers,
                                                              diamondCamera, diamondRingLayout, 1280U, 720U)) {
                SDL_SavePNG(proofDiamond.get(),
                            (std::filesystem::path(captureDirectory) / "08_solar_eclipse_baily_beads_diamond_ring.png")
                                .string()
                                .c_str());
            }
        }
    }

    // Concentric annular "Ring of Fire" symmetry (no single-point Diamond Ring spike or 180-deg flip) + unavailable
    // corona basis NaN-safety control.
    bool annularAndUnavailableCoronaPassed = false;
    {
        auto annularSky = modernSky;
        const Vector3Double tinyOffset = scaleVector(
            Vector3Double{diamondBasis.rightDirection.x, diamondBasis.rightDirection.y, diamondBasis.rightDirection.z},
            -1.0e-4);
        const Vector3Double annularMoonUnit = normalizeVector(addVectors(sunUnit, tinyOffset));
        annularSky.moon.earthCenteredPositionMeters = scaleVector(annularMoonUnit, meanLunarDistanceMeters);
        const auto annularLayout = buildPlanetSpaceSkyLayout(
            annularSky, observeMoon(annularSky, {}), observeSolarEclipse(annularSky, {}, planetRadiusMeters),
            evaluateLunarEclipse(annularSky, planetRadiusMeters), planetRadiusMeters);
        const auto annularImage =
            renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers, diamondCamera, annularLayout,
                                probeWidthPixels, probeHeightPixels);

        auto unavailableCoronaLayout = diamondRingLayout;
        unavailableCoronaLayout.solarOptics.coronaNorthAndMinimumRadius = {0.0f, 0.0f, 0.0f, 0.0f};
        unavailableCoronaLayout.solarOptics.coronaPrimeMeridianAndMaximumRadius = {0.0f, 0.0f, 0.0f, 0.0f};
        unavailableCoronaLayout.solarOptics.coronaPositiveLongitudeAndSolarRadiusMeters = {0.0f, 0.0f, 0.0f, 0.0f};
        const auto unavailableCoronaImage =
            renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers, diamondCamera,
                                unavailableCoronaLayout, probeWidthPixels, probeHeightPixels);
        if (annularImage && unavailableCoronaImage) {
            const double displaySolarRadiusRadians =
                std::asin(std::clamp(static_cast<double>(annularLayout.solarDiscAndEclipseModes.x), 0.0, 1.0));
            const int leftOuterColumn = projectHorizontalOffsetToColumn(-1.35 * displaySolarRadiusRadians,
                                                                        diamondCamera.verticalFieldOfViewRadians,
                                                                        probeWidthPixels, probeHeightPixels);
            const int rightOuterColumn = projectHorizontalOffsetToColumn(+1.35 * displaySolarRadiusRadians,
                                                                         diamondCamera.verticalFieldOfViewRadians,
                                                                         probeWidthPixels, probeHeightPixels);
            const PixelRgbSample leftOuterRing = sampleBoxRgb(*annularImage, leftOuterColumn, centerRow, 3);
            const PixelRgbSample rightOuterRing = sampleBoxRgb(*annularImage, rightOuterColumn, centerRow, 3);
            const PixelRgbSample unavailableCenter = sampleBoxRgb(*unavailableCoronaImage, centerColumn, centerRow, 6);
            annularAndUnavailableCoronaPassed = (std::abs(leftOuterRing.luminance - rightOuterRing.luminance) < 8.0) &&
                                                (unavailableCenter.luminance < 15.0);
            std::printf("[eclipse-probe] annular-symmetry leftL=%.1f rightL=%.1f unavailableCoronaCenterL=%.1f "
                        "pass=%d\n",
                        leftOuterRing.luminance, rightOuterRing.luminance, unavailableCenter.luminance,
                        annularAndUnavailableCoronaPassed ? 1 : 0);
        }
    }

    bool totalSolarSkyPassed = false;
    PlanetSurfaceRenderer surfaceRenderer;
    if (surfaceRenderer.initialize(headless)) {
        auto clearEarthAtmosphere = buildTestEclipseAtmosphereState(0.79, 0.21, 0.0004, 0.012, 288.0, 1.0);
        clearEarthAtmosphere.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.0f;
        clearEarthAtmosphere.atmosphericOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 0.0f;
        const auto denseHadeanAtmosphere = buildTestEclipseAtmosphereState(0.90, 0.0, 60.0, 4.10, 453.0, 1.03);

        // Sun at +42 deg elevation in East (+X, +Y); perigee Moon aligned straight along observer-to-Sun ray from
        // observer standing at (0, planetRadiusMeters + 20, 0).
        const glm::dvec3 middaySunDirection = glm::normalize(glm::dvec3{0.743145, 0.669131, 0.0});
        auto middayEclipseSky = modernSky;
        const double sunDistanceMeters = computeVectorLength(middayEclipseSky.earthCenteredSunPositionMeters);
        middayEclipseSky.earthCenteredSunPositionMeters = {middaySunDirection.x * sunDistanceMeters,
                                                           middaySunDirection.y * sunDistanceMeters, 0.0};
        middayEclipseSky.moon.earthCenteredPositionMeters = {
            middaySunDirection.x * perigeeLunarDistanceMeters,
            planetRadiusMeters + middaySunDirection.y * perigeeLunarDistanceMeters,
            0.0,
        };
        const Vector3Double groundObserver{0.0, planetRadiusMeters + 20.0, 0.0};
        const auto middayEclipseLayout = buildPlanetSpaceSkyLayout(
            middayEclipseSky, observeMoon(middayEclipseSky, groundObserver),
            observeSolarEclipse(middayEclipseSky, groundObserver, planetRadiusMeters),
            evaluateLunarEclipse(middayEclipseSky, planetRadiusMeters), planetRadiusMeters, {}, clearEarthAtmosphere);

        auto middayFullSunSky = middayEclipseSky;
        middayFullSunSky.moon.earthCenteredPositionMeters = {-middaySunDirection.x * meanLunarDistanceMeters,
                                                             -middaySunDirection.y * meanLunarDistanceMeters, 0.0};
        const auto middayFullSunLayout = buildPlanetSpaceSkyLayout(
            middayFullSunSky, observeMoon(middayFullSunSky, groundObserver),
            observeSolarEclipse(middayFullSunSky, groundObserver, planetRadiusMeters),
            evaluateLunarEclipse(middayFullSunSky, planetRadiusMeters), planetRadiusMeters, {}, clearEarthAtmosphere);

        const auto renderGroundView = [&](double yawRadians, double pitchRadians, std::uint32_t widthPixels,
                                          std::uint32_t heightPixels, const SpaceSkyLayout& layout) {
            const auto explorer = makeTestSurfaceExplorer(true, 20.0, yawRadians, pitchRadians);
            PlanetSurfaceDrawOptions options{};
            options.exposureAdaptationDeltaSeconds = 0.0f;
            options.surfaceAtmosphericPressureScale =
                static_cast<float>(clearEarthAtmosphere.surfaceAtmosphericPressureScale);
            options.atmosphericScaleHeightMeters =
                static_cast<float>(clearEarthAtmosphere.atmosphericScaleHeightMeters);
            options.atmosphericOptics = clearEarthAtmosphere.atmosphericOptics;
            SDL_GPUTexture* depthTarget = headless.prepareDepthTarget(widthPixels, heightPixels);
            auto image = depthTarget != nullptr
                             ? readGpuImage(headless, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                                            [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                                return surfaceRenderer.draw(commands, colorTarget, depthTarget,
                                                                            skyTextures, explorer, planetRadiusMeters,
                                                                            static_cast<float>(widthPixels) /
                                                                                static_cast<float>(heightPixels),
                                                                            layout, nullptr, options);
                                            })
                             : PresentedFrame::Surface{nullptr, SDL_DestroySurface};
            surfaceRenderer.finishSubmission(static_cast<bool>(image));
            return image;
        };

        const auto eastHorizonFrame = renderGroundView(0.5 * std::numbers::pi, 0.08, 320U, 200U, middayEclipseLayout);
        const auto northHorizonFrame = renderGroundView(0.0, 0.08, 320U, 200U, middayEclipseLayout);
        const auto westHorizonFrame = renderGroundView(-0.5 * std::numbers::pi, 0.08, 320U, 200U, middayEclipseLayout);
        const auto zenithTwilightFrame = renderGroundView(0.0, 0.85, 320U, 200U, middayEclipseLayout);
        const auto middayControlFrame = renderGroundView(0.0, 0.85, 320U, 200U, middayFullSunLayout);

        // Overcast auto-exposure coupling check: eclipsed dense overcast stays at nominal exposure (0.94) rather than
        // falsely applying the sunlit overcast daylight boost (~2.85).
        const auto exposureExplorer = makeTestSurfaceExplorer(true, 20.0, 0.0, 0.25);
        const auto exposureRelief =
            buildSyntheticSurfaceRelief(exposureExplorer, planetRadiusMeters, 2.0, 32U, 1U,
                                        [](double, double, double& elevation, float& temperature, glm::vec3& albedo) {
                                            elevation = 0.0;
                                            temperature = 288.0f;
                                            albedo = {0.14f, 0.14f, 0.14f};
                                        });
        PlanetSurfaceDrawOptions overcastOptions{};
        overcastOptions.surfaceAtmosphericPressureScale =
            static_cast<float>(denseHadeanAtmosphere.surfaceAtmosphericPressureScale);
        overcastOptions.atmosphericScaleHeightMeters =
            static_cast<float>(denseHadeanAtmosphere.atmosphericScaleHeightMeters);
        overcastOptions.atmosphericOptics = denseHadeanAtmosphere.atmosphericOptics;
        const auto explorerView =
            engine::surfaceExplorer::readSurfaceExplorerView(exposureExplorer, planetRadiusMeters, &exposureRelief);
        const glm::dvec3 viewUp = glm::normalize(glm::cross(explorerView.right, explorerView.look));
        const float sunlitOvercastExposure = evaluatePlanetSurfaceCameraExposure(
            exposureExplorer, explorerView, viewUp, planetRadiusMeters, std::tan(0.5f * 1.0f), 1.6f,
            middayFullSunLayout, &exposureRelief, overcastOptions);
        const float eclipsedOvercastExposure = evaluatePlanetSurfaceCameraExposure(
            exposureExplorer, explorerView, viewUp, planetRadiusMeters, std::tan(0.5f * 1.0f), 1.6f,
            middayEclipseLayout, &exposureRelief, overcastOptions);

        if (eastHorizonFrame && northHorizonFrame && westHorizonFrame && zenithTwilightFrame && middayControlFrame) {
            const auto eastHorizon = measureSurfacePatchColor(*eastHorizonFrame, 80, 88, 160, 14);
            const auto northHorizon = measureSurfacePatchColor(*northHorizonFrame, 80, 88, 160, 14);
            const auto westHorizon = measureSurfacePatchColor(*westHorizonFrame, 80, 88, 160, 14);
            const auto zenithTwilight = measureSurfacePatchColor(*zenithTwilightFrame, 80, 50, 160, 80);
            const auto middayZenith = measureSurfacePatchColor(*middayControlFrame, 80, 50, 160, 80);

            int zenithStarSpikes = 0;
            for (int pixelRow = 12; pixelRow < 180; ++pixelRow) {
                for (int pixelColumn = 12; pixelColumn < 308; ++pixelColumn) {
                    const double centerLuminance =
                        measureSurfacePatchColor(*zenithTwilightFrame, pixelColumn, pixelRow, 1, 1).meanLuminance;
                    const double neighborLuminance =
                        0.25 *
                        (measureSurfacePatchColor(*zenithTwilightFrame, pixelColumn - 1, pixelRow, 1, 1).meanLuminance +
                         measureSurfacePatchColor(*zenithTwilightFrame, pixelColumn + 1, pixelRow, 1, 1).meanLuminance +
                         measureSurfacePatchColor(*zenithTwilightFrame, pixelColumn, pixelRow - 1, 1, 1).meanLuminance +
                         measureSurfacePatchColor(*zenithTwilightFrame, pixelColumn, pixelRow + 1, 1, 1).meanLuminance);
                    if (centerLuminance - neighborLuminance > 5.0) {
                        ++zenithStarSpikes;
                    }
                }
            }

            const bool eastWarm = eastHorizon.meanRed > 20.0 && eastHorizon.meanRed > eastHorizon.meanBlue * 1.40;
            const bool northWarm = northHorizon.meanRed > 18.0 && northHorizon.meanRed > northHorizon.meanBlue * 1.40;
            const bool westWarm = westHorizon.meanRed > 18.0 && westHorizon.meanRed > westHorizon.meanBlue * 1.40;
            const bool zenithIndigoDarkened = zenithTwilight.meanBlue > zenithTwilight.meanRed * 1.35 &&
                                              zenithTwilight.meanLuminance > 1.8 &&
                                              zenithTwilight.meanLuminance < middayZenith.meanLuminance * 0.25;
            const bool exposureCoupled = sunlitOvercastExposure > eclipsedOvercastExposure + 0.25f &&
                                         std::abs(eclipsedOvercastExposure - nominalCameraExposureScale) < 0.05f;
            totalSolarSkyPassed =
                eastWarm && northWarm && westWarm && zenithIndigoDarkened && (zenithStarSpikes >= 5) && exposureCoupled;
            std::printf("[eclipse-probe] solar-360-sky eastHor=(R=%.1f,G=%.1f,B=%.1f) "
                        "northHor=(R=%.1f,G=%.1f,B=%.1f) westHor=(R=%.1f,G=%.1f,B=%.1f) "
                        "zenith=(R=%.1f,G=%.1f,B=%.1f L=%.1f vs dayL=%.1f) stars=%d "
                        "overcastExp=(sun=%.2f ecl=%.2f) pass=%d\n",
                        eastHorizon.meanRed, eastHorizon.meanGreen, eastHorizon.meanBlue, northHorizon.meanRed,
                        northHorizon.meanGreen, northHorizon.meanBlue, westHorizon.meanRed, westHorizon.meanGreen,
                        westHorizon.meanBlue, zenithTwilight.meanRed, zenithTwilight.meanGreen, zenithTwilight.meanBlue,
                        zenithTwilight.meanLuminance, middayZenith.meanLuminance, zenithStarSpikes,
                        static_cast<double>(sunlitOvercastExposure), static_cast<double>(eclipsedOvercastExposure),
                        totalSolarSkyPassed ? 1 : 0);

            if (captureDirectory && *captureDirectory != '\0') {
                std::filesystem::create_directories(captureDirectory);
                if (const auto proofSky =
                        renderGroundView(0.5 * std::numbers::pi, 0.42, 1280U, 720U, middayEclipseLayout)) {
                    SDL_SavePNG(proofSky.get(), (std::filesystem::path(captureDirectory) /
                                                 "09_solar_eclipse_360_horizon_ring_and_corona.png")
                                                    .string()
                                                    .c_str());
                }
            }
        }
        surfaceRenderer.release();
    }

    return diamondRingPassed && annularAndUnavailableCoronaPassed && totalSolarSkyPassed;
}

} // namespace derivean::application::test
