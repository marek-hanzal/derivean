#pragma once

#include "SolarOpticsCapture.hpp"
#include "SolarOpticsSampling.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"
#include "lunar-eclipse/fn/EvaluateLunarEclipse.hpp"
#include "lunar-observation/fn/ObserveMoon.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "solar-eclipse/fn/ObserveSolarEclipse.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"
#include "world/schema/PlanetAtmosphericRenderingState.hpp"

#include <SDL3/SDL.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <numbers>

namespace derivean::application::test {

// Constructs an exact-SI-bar test atmosphere (1 bar = 100,000 Pa) so fixture pressures match stated bar targets.
[[nodiscard]] inline render::world::PlanetAtmosphericRenderingState buildTestEclipseAtmosphereState(
    double nitrogenBars, double oxygenBars, double carbonDioxideBars, double waterVaporBars,
    double surfaceTemperatureKelvin, double oceanMasses) noexcept {
    using namespace simulation::columnAtmosphere;
    constexpr double pascalsPerBar = 100'000.0;
    const double surfaceArea = earthReferenceSurfaceAreaSquareMeters;
    const double surfaceGravity = earthReferenceSurfaceGravityMetersPerSecondSquared;
    const double massPerBar = pascalsPerBar * (surfaceArea / surfaceGravity);
    PlanetAtmosphereState state{};
    state.atmosphericNitrogenMassKilograms = nitrogenBars * massPerBar;
    state.atmosphericOxygenMassKilograms = oxygenBars * massPerBar;
    state.atmosphericCarbonDioxideMassKilograms = carbonDioxideBars * massPerBar;
    state.atmosphericWaterVaporMassKilograms = waterVaporBars * massPerBar;
    state.condensedSurfaceWaterMassKilograms = oceanMasses * earthReferenceOceanMassKilograms;
    refreshDerivedAtmosphereState(state, surfaceGravity, surfaceArea, surfaceTemperatureKelvin, 0.10);
    return render::world::PlanetAtmosphericRenderingState{
        .surfaceAtmosphericPressureScale = state.surfacePressurePascals / standardAtmospherePascals,
        .atmosphericScaleHeightMeters = state.scaleHeightMeters,
        .atmosphericOptics =
            render::world::computeAtmosphericOpticalUniformsFromPlanet(state, surfaceGravity, surfaceTemperatureKelvin),
    };
}

// Verifies Blood Moon atmospheric umbral refraction: copper-red total eclipse with core-to-outer radial gradient and
// stratospheric Chappuis ozone fringe on 1-bar oxygenated Earth, zero ozone fringe on anoxic Earth, Danjon L0 darkening
// under a verified 65-bar atmosphere, physical bending-angle cutoff at 0.45 bar and close Hadean orbit (4 R_earth),
// NaN-free tenuous 3e-5 bar dead-center control, and strict darkness in vacuum.
inline bool verifyBloodMoonGpuProbes(render::device::GraphicsDevice& headless, SDL_GPUGraphicsPipeline* orbitalPipeline,
                                     const render::world::SpaceSkyTextures& skyTextures,
                                     render::world::ThermalGlobeStorageBuffers& storageBuffers,
                                     const simulation::astronomy::PlanetSkyAstronomyState& modernSky,
                                     const char* captureDirectory) {
    using namespace simulation::astronomy;
    using namespace simulation::math;
    using namespace render::world;
    constexpr double planetRadiusMeters = 6'371'000.0;
    constexpr double meanLunarDistanceMeters = 384'400'000.0;
    constexpr std::uint32_t probeWidthPixels = 480U;
    constexpr std::uint32_t probeHeightPixels = 270U;
    const int centerColumn = static_cast<int>(probeWidthPixels / 2U);
    const int centerRow = static_cast<int>(probeHeightPixels / 2U);

    const Vector3Double sunUnit = normalizeVector(modernSky.earthCenteredSunPositionMeters);
    const Vector3Double antiSolarUnit = scaleVector(sunUnit, -1.0);
    const glm::dvec3 antiSolarWorld{antiSolarUnit.coordinateX, antiSolarUnit.coordinateY, antiSolarUnit.coordinateZ};
    const auto shadowReferenceCamera =
        makeSpaceCameraLookingAt(antiSolarWorld, 4.2f * std::numbers::pi_v<float> / 180.0f);
    const SpaceCameraBasis shadowBasis = extractSpaceCameraBasis(shadowReferenceCamera);
    const Vector3Double orthogonalAxis{shadowBasis.rightDirection.x, shadowBasis.rightDirection.y,
                                       shadowBasis.rightDirection.z};

    const auto oxygenatedEarthAtmosphere = buildTestEclipseAtmosphereState(0.79, 0.21, 0.0004, 0.012, 288.0, 1.0);
    const auto anoxicEarthAtmosphere = buildTestEclipseAtmosphereState(1.00, 0.0, 0.0004, 0.012, 288.0, 1.0);
    const auto thinHalfBarAtmosphere = buildTestEclipseAtmosphereState(0.45, 0.0, 0.0002, 0.002, 270.0, 0.0);
    const auto tenuousAtmosphere = buildTestEclipseAtmosphereState(3.0e-5, 0.0, 0.0, 0.0, 270.0, 0.0);
    const auto denseHadeanAtmosphere = buildTestEclipseAtmosphereState(0.90, 0.0, 60.0, 4.10, 453.0, 1.03);
    const PlanetAtmosphericRenderingState vacuumAtmosphere{};
    const double denseHadeanPressureBars = denseHadeanAtmosphere.surfaceAtmosphericPressureScale *
                                           (simulation::columnAtmosphere::standardAtmospherePascals / 100'000.0);
    if (std::abs(denseHadeanPressureBars - 65.0) > 0.25) {
        std::fprintf(stderr, "[eclipse-probe] denseHadeanPressureBars=%.2f expected 65.00 bar\n",
                     denseHadeanPressureBars);
        return false;
    }

    auto totalBloodMoonSky = modernSky;
    const Vector3Double offCenterTotalDirection = normalizeVector(
        addVectors(scaleVector(antiSolarUnit, std::cos(0.0056)), scaleVector(orthogonalAxis, std::sin(0.0056))));
    totalBloodMoonSky.moon.earthCenteredPositionMeters = scaleVector(offCenterTotalDirection, meanLunarDistanceMeters);
    const auto totalBloodMoonObservation = observeMoon(totalBloodMoonSky, {});
    const auto totalBloodMoonSolar = observeSolarEclipse(totalBloodMoonSky, {}, planetRadiusMeters);
    const auto totalBloodMoonKind = evaluateLunarEclipse(totalBloodMoonSky, planetRadiusMeters);

    const auto makeLayout = [&](const PlanetSkyAstronomyState& sky, const PlanetAtmosphericRenderingState& atmosphere) {
        return buildPlanetSpaceSkyLayout(sky, observeMoon(sky, {}), observeSolarEclipse(sky, {}, planetRadiusMeters),
                                         evaluateLunarEclipse(sky, planetRadiusMeters), planetRadiusMeters, {},
                                         atmosphere);
    };
    const auto earthBloodMoonLayout =
        buildPlanetSpaceSkyLayout(totalBloodMoonSky, totalBloodMoonObservation, totalBloodMoonSolar, totalBloodMoonKind,
                                  planetRadiusMeters, {}, oxygenatedEarthAtmosphere);
    const auto anoxicBloodMoonLayout =
        buildPlanetSpaceSkyLayout(totalBloodMoonSky, totalBloodMoonObservation, totalBloodMoonSolar, totalBloodMoonKind,
                                  planetRadiusMeters, {}, anoxicEarthAtmosphere);
    const auto vacuumBloodMoonLayout =
        buildPlanetSpaceSkyLayout(totalBloodMoonSky, totalBloodMoonObservation, totalBloodMoonSolar, totalBloodMoonKind,
                                  planetRadiusMeters, {}, vacuumAtmosphere);
    const auto denseHadeanBloodMoonLayout =
        buildPlanetSpaceSkyLayout(totalBloodMoonSky, totalBloodMoonObservation, totalBloodMoonSolar, totalBloodMoonKind,
                                  planetRadiusMeters, {}, denseHadeanAtmosphere);

    // Dead-center total eclipse probes: 0.45 bar core cutoff (maxDeflection ~30.6' < 41.0' umbra), tenuous 3e-5 bar
    // NaN safety, and close Hadean Moon (4 R_earth: 853' umbra >> 68' deflection -> dark core).
    auto centeredBloodMoonSky = modernSky;
    centeredBloodMoonSky.moon.earthCenteredPositionMeters = scaleVector(antiSolarUnit, meanLunarDistanceMeters);
    const auto thinCenteredLayout = makeLayout(centeredBloodMoonSky, thinHalfBarAtmosphere);
    const auto tenuousCenteredLayout = makeLayout(centeredBloodMoonSky, tenuousAtmosphere);
    auto thinOuterSky = modernSky;
    const Vector3Double outerAnnulusDirection = normalizeVector(
        addVectors(scaleVector(antiSolarUnit, std::cos(0.0098)), scaleVector(orthogonalAxis, std::sin(0.0098))));
    thinOuterSky.moon.earthCenteredPositionMeters = scaleVector(outerAnnulusDirection, meanLunarDistanceMeters);
    const auto thinOuterLayout = makeLayout(thinOuterSky, thinHalfBarAtmosphere);
    auto closeHadeanMoonSky = modernSky;
    closeHadeanMoonSky.moon.earthCenteredPositionMeters = scaleVector(antiSolarUnit, 4.0 * planetRadiusMeters);
    const auto closeHadeanCenteredLayout = makeLayout(closeHadeanMoonSky, oxygenatedEarthAtmosphere);

    auto partialBloodMoonSky = modernSky;
    const Vector3Double partialLunarDirection = normalizeVector(
        addVectors(scaleVector(antiSolarUnit, std::cos(0.0115)), scaleVector(orthogonalAxis, std::sin(0.0115))));
    partialBloodMoonSky.moon.earthCenteredPositionMeters = scaleVector(partialLunarDirection, meanLunarDistanceMeters);
    const auto partialLunarKind = evaluateLunarEclipse(partialBloodMoonSky, planetRadiusMeters);
    const auto partialEarthBloodMoonLayout = makeLayout(partialBloodMoonSky, oxygenatedEarthAtmosphere);

    const glm::dvec3 totalMoonDirection{offCenterTotalDirection.coordinateX, offCenterTotalDirection.coordinateY,
                                        offCenterTotalDirection.coordinateZ};
    const auto moonCamera = makeSpaceCameraLookingAt(totalMoonDirection, 4.2f * std::numbers::pi_v<float> / 180.0f);
    const auto earthBloodMoonImage =
        renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers, moonCamera, earthBloodMoonLayout,
                            probeWidthPixels, probeHeightPixels);
    const auto anoxicBloodMoonImage =
        renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers, moonCamera, anoxicBloodMoonLayout,
                            probeWidthPixels, probeHeightPixels);
    const auto vacuumBloodMoonImage =
        renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers, moonCamera, vacuumBloodMoonLayout,
                            probeWidthPixels, probeHeightPixels);
    const auto denseHadeanBloodMoonImage =
        renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers, moonCamera,
                            denseHadeanBloodMoonLayout, probeWidthPixels, probeHeightPixels);
    const auto thinCenteredImage =
        renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers, shadowReferenceCamera,
                            thinCenteredLayout, probeWidthPixels, probeHeightPixels);
    const auto tenuousCenteredImage =
        renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers, shadowReferenceCamera,
                            tenuousCenteredLayout, probeWidthPixels, probeHeightPixels);
    const auto thinOuterCamera = makeSpaceCameraLookingAt(
        {outerAnnulusDirection.coordinateX, outerAnnulusDirection.coordinateY, outerAnnulusDirection.coordinateZ},
        4.2f * std::numbers::pi_v<float> / 180.0f);
    const auto thinOuterImage =
        renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers, thinOuterCamera, thinOuterLayout,
                            probeWidthPixels, probeHeightPixels);
    const auto closeHadeanCamera = makeSpaceCameraLookingAt(antiSolarWorld, 35.0f * std::numbers::pi_v<float> / 180.0f);
    const auto closeHadeanImage =
        renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers, closeHadeanCamera,
                            closeHadeanCenteredLayout, probeWidthPixels, probeHeightPixels);
    const auto partialMoonCamera = makeSpaceCameraLookingAt(
        {partialLunarDirection.coordinateX, partialLunarDirection.coordinateY, partialLunarDirection.coordinateZ},
        4.2f * std::numbers::pi_v<float> / 180.0f);
    const auto partialBloodMoonImage =
        renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers, partialMoonCamera,
                            partialEarthBloodMoonLayout, probeWidthPixels, probeHeightPixels);

    if (!earthBloodMoonImage || !anoxicBloodMoonImage || !vacuumBloodMoonImage || !denseHadeanBloodMoonImage ||
        !thinCenteredImage || !tenuousCenteredImage || !thinOuterImage || !closeHadeanImage || !partialBloodMoonImage) {
        return false;
    }

    const PixelRgbSample earthCoreDisc = sampleBoxRgb(*earthBloodMoonImage, centerColumn, centerRow, 16);
    const PixelRgbSample anoxicCoreDisc = sampleBoxRgb(*anoxicBloodMoonImage, centerColumn, centerRow, 16);
    const PixelRgbSample vacuumCoreDisc = sampleBoxRgb(*vacuumBloodMoonImage, centerColumn, centerRow, 16);
    const PixelRgbSample denseCoreDisc = sampleBoxRgb(*denseHadeanBloodMoonImage, centerColumn, centerRow, 16);
    const PixelRgbSample thinCenterDisc = sampleBoxRgb(*thinCenteredImage, centerColumn, centerRow, 10);
    const PixelRgbSample tenuousCenterDisc = sampleBoxRgb(*tenuousCenteredImage, centerColumn, centerRow, 10);
    const PixelRgbSample thinOuterDisc = sampleBoxRgb(*thinOuterImage, centerColumn, centerRow, 10);
    const PixelRgbSample closeHadeanDisc = sampleBoxRgb(*closeHadeanImage, centerColumn, centerRow, 10);
    const PixelRgbSample innerCoreLimb = sampleBoxRgb(*earthBloodMoonImage, centerColumn - 36, centerRow, 10);
    const PixelRgbSample outerRimLimb = sampleBoxRgb(*earthBloodMoonImage, centerColumn + 36, centerRow, 10);
    const double radialBrightnessContrast =
        std::max(innerCoreLimb.red, outerRimLimb.red) - std::min(innerCoreLimb.red, outerRimLimb.red);

    const bool ozoneConfigured =
        earthBloodMoonLayout.planetaryUmbralRefraction.coreIrradianceAndOzoneFringe.w > 0.50f &&
        anoxicBloodMoonLayout.planetaryUmbralRefraction.coreIrradianceAndOzoneFringe.w == 0.0f &&
        vacuumBloodMoonLayout.planetaryUmbralRefraction.outerIrradianceAndMaximumDeflectionRadians.w == 0.0f;
    const bool deflectionPhysicsValid = (thinCenterDisc.luminance < 4.0) && (thinOuterDisc.red > 25.0) &&
                                        (tenuousCenterDisc.luminance < 2.0) && (closeHadeanDisc.luminance < 2.0);
    const bool bloodMoonPassed =
        (totalBloodMoonKind == LunarEclipseKind::Total) && (partialLunarKind == LunarEclipseKind::Partial) &&
        ozoneConfigured && deflectionPhysicsValid && (earthCoreDisc.red > 40.0) &&
        (earthCoreDisc.red > earthCoreDisc.green * 1.8) && (earthCoreDisc.red > earthCoreDisc.blue * 4.0) &&
        (anoxicCoreDisc.red > 40.0) && (vacuumCoreDisc.luminance < 2.0) &&
        (denseCoreDisc.red < earthCoreDisc.red * 0.25) && (radialBrightnessContrast > 8.0);
    std::printf("[eclipse-probe] blood-moon earth=(R=%.1f,G=%.1f,B=%.1f) radialDelta=%.1f anoxicR=%.1f "
                "vacuumL=%.2f dense65BarR=%.1f thin0.45(coreL=%.1f,outerR=%.1f) tenuousL=%.2f close4ReL=%.2f "
                "ozoneW=%.2f/%.2f pass=%d\n",
                earthCoreDisc.red, earthCoreDisc.green, earthCoreDisc.blue, radialBrightnessContrast,
                anoxicCoreDisc.red, vacuumCoreDisc.luminance, denseCoreDisc.red, thinCenterDisc.luminance,
                thinOuterDisc.red, tenuousCenterDisc.luminance, closeHadeanDisc.luminance,
                static_cast<double>(earthBloodMoonLayout.planetaryUmbralRefraction.coreIrradianceAndOzoneFringe.w),
                static_cast<double>(anoxicBloodMoonLayout.planetaryUmbralRefraction.coreIrradianceAndOzoneFringe.w),
                bloodMoonPassed ? 1 : 0);

    if (captureDirectory && *captureDirectory != '\0') {
        std::filesystem::create_directories(captureDirectory);
        if (const auto proofTotal = renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers,
                                                        moonCamera, earthBloodMoonLayout, 960U, 540U)) {
            SDL_SavePNG(
                proofTotal.get(),
                (std::filesystem::path(captureDirectory) / "05_blood_moon_total_earth_1bar.png").string().c_str());
        }
        if (const auto proofPartial = renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers,
                                                          partialMoonCamera, partialEarthBloodMoonLayout, 960U, 540U)) {
            SDL_SavePNG(
                proofPartial.get(),
                (std::filesystem::path(captureDirectory) / "06_blood_moon_partial_ozone_fringe.png").string().c_str());
        }
        if (const auto proofVacuum = renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers,
                                                         moonCamera, vacuumBloodMoonLayout, 960U, 540U)) {
            SDL_SavePNG(
                proofVacuum.get(),
                (std::filesystem::path(captureDirectory) / "07_blood_moon_vacuum_control.png").string().c_str());
        }
    }
    return bloodMoonPassed;
}

} // namespace derivean::application::test
