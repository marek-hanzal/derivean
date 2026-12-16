#pragma once

#include "DeluxeAstronomyFrameBudgetProbe.hpp"
#include "SolarOpticsCapture.hpp"
#include "SolarOpticsSampling.hpp"

#include "astronomy/fn/GalacticSupernovaEphemeris.hpp"
#include "astronomy/schema/PlanetEarthshineState.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "lunar-eclipse/fn/EvaluateLunarEclipse.hpp"
#include "lunar-observation/fn/ObserveMoon.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "solar-eclipse/fn/ObserveSolarEclipse.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"

#include <SDL3/SDL.h>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <glm/geometric.hpp>
#include <numbers>
#include <string>

namespace derivean::application::test {

inline bool verifyDeluxeAstronomySkyAndFrameBudget(render::device::GraphicsDevice& headless,
                                                   SDL_GPUGraphicsPipeline* orbitalPipeline,
                                                   const render::world::SpaceSkyTextures& skyTextures,
                                                   render::world::ThermalGlobeStorageBuffers& storageBuffers,
                                                   const render::world::SpaceSkyLayout& modernLayout,
                                                   const simulation::astronomy::PlanetSkyAstronomyState& modernSky,
                                                   const char* captureDirectory) {
    using namespace simulation::astronomy;
    using namespace simulation::math;
    constexpr std::uint32_t probeWidthPixels = 480U;
    constexpr std::uint32_t probeHeightPixels = 270U;
    const int centerColumn = static_cast<int>(probeWidthPixels / 2U);
    const int centerRow = static_cast<int>(probeHeightPixels / 2U);

    const glm::dvec3 galacticCenter{modernLayout.galacticAxisCenter.x, modernLayout.galacticAxisCenter.y,
                                    modernLayout.galacticAxisCenter.z};
    const glm::dvec3 galacticEast{modernLayout.galacticAxisEast.x, modernLayout.galacticAxisEast.y,
                                  modernLayout.galacticAxisEast.z};
    const glm::dvec3 galacticNorth{modernLayout.galacticAxisNorth.x, modernLayout.galacticAxisNorth.y,
                                   modernLayout.galacticAxisNorth.z};
    const auto galacticToWorld = [&](double coordinateX, double coordinateY, double coordinateZ) {
        return glm::normalize(galacticCenter * coordinateX + galacticEast * coordinateY + galacticNorth * coordinateZ);
    };

    auto nightLayout = modernLayout;
    nightLayout.sunDirectionAndIrradianceScale.w = 0.0f;

    const auto probeGalacticBeacon = [&](const glm::dvec3& galacticUnit, const char* label,
                                         float verticalFieldOfViewDegrees, double minimumCoreLuminance,
                                         double minimumContrastLift, int colorMode,
                                         const render::world::SpaceSkyLayout& layout) {
        const glm::dvec3 worldDirection = galacticToWorld(galacticUnit.x, galacticUnit.y, galacticUnit.z);
        const auto camera =
            makeSpaceCameraLookingAt(worldDirection, verticalFieldOfViewDegrees * std::numbers::pi_v<float> / 180.0f);
        const auto surface = renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers, camera, layout,
                                                 probeWidthPixels, probeHeightPixels);
        if (!surface) {
            return false;
        }
        const PixelRgbSample core = sampleBoxRgb(*surface, centerColumn, centerRow, 1);
        const double surroundingRing = sampleAnnulusMeanLuminance(*surface, centerColumn, centerRow, 16.0, 28.0);
        const double contrastLift = core.luminance - surroundingRing;
        bool colorPassed = true;
        if (colorMode > 0) {
            colorPassed = core.red > core.blue + 15.0;
        } else if (colorMode < 0) {
            colorPassed = core.blue >= core.red - 2.0;
        }
        const bool passed =
            (core.luminance >= minimumCoreLuminance) && (contrastLift >= minimumContrastLift) && colorPassed;
        std::printf("[deluxe-sky-probe] %-16s core=(R=%.1f,G=%.1f,B=%.1f,L=%.1f) ring=%.1f lift=+%.1f pass=%d\n", label,
                    core.red, core.green, core.blue, core.luminance, surroundingRing, contrastLift, passed ? 1 : 0);
        if (captureDirectory && *captureDirectory != '\0') {
            std::filesystem::create_directories(captureDirectory);
            SDL_SavePNG(surface.get(),
                        (std::filesystem::path(captureDirectory) / (std::string("probe_deluxe_") + label + ".png"))
                            .string()
                            .c_str());
        }
        return passed;
    };

    // 1. Real J2000 Constellation Bright Stars: Orion's Belt (Alnilam) + Betelgeuse + Polaris + Dubhe + Acrux + Gacrux.
    bool constellationsPassed = true;
    constellationsPassed &=
        probeGalacticBeacon({-0.864081, -0.406828, -0.296405}, "alnilam", 18.0f, 110.0, 50.0, -1, nightLayout);
    constellationsPassed &=
        probeGalacticBeacon({-0.929477, -0.334400, -0.155722}, "betelgeuse", 18.0f, 130.0, 60.0, +1, nightLayout);
    constellationsPassed &=
        probeGalacticBeacon({-0.491250, +0.748411, +0.445596}, "polaris", 18.0f, 95.0, 45.0, 0, nightLayout);
    constellationsPassed &=
        probeGalacticBeacon({-0.501502, +0.379987, +0.777242}, "dubhe", 18.0f, 100.0, 45.0, 0, nightLayout);
    constellationsPassed &=
        probeGalacticBeacon({+0.501902, -0.864901, -0.006332}, "acrux", 18.0f, 120.0, 50.0, -1, nightLayout);
    constellationsPassed &=
        probeGalacticBeacon({+0.500112, -0.860347, +0.098445}, "gacrux", 18.0f, 105.0, 45.0, +1, nightLayout);

    // 2. Extra J2000 Deep-Sky Treasures: M33, Omega Centauri, 47 Tucanae, Double Cluster, Carina, Lagoon.
    bool deepSkyPassed = true;
    deepSkyPassed &= probeGalacticBeacon({-0.589172, 0.618475, -0.519966}, "m33", 10.0f, 14.0, 6.0, 0, nightLayout);
    deepSkyPassed &=
        probeGalacticBeacon({0.609271, -0.749708, 0.258313}, "omega_centauri", 8.0f, 40.0, 20.0, 0, nightLayout);
    deepSkyPassed &=
        probeGalacticBeacon({0.415323, -0.573957, -0.705748}, "47_tucanae", 8.0f, 38.0, 20.0, 0, nightLayout);
    deepSkyPassed &=
        probeGalacticBeacon({-0.701030, 0.710143, -0.065229}, "double_cluster", 8.0f, 45.0, 18.0, 0, nightLayout);
    deepSkyPassed &=
        probeGalacticBeacon({0.302352, -0.953133, -0.010995}, "carina_nebula", 10.0f, 40.0, 12.0, 0, nightLayout);
    deepSkyPassed &=
        probeGalacticBeacon({0.994296, 0.104680, -0.020419}, "lagoon_nebula", 10.0f, 42.0, 10.0, 0, nightLayout);

    // 3. Rare Galactic Supernova Outburst + Expanding Supernova Remnant Ring probes.
    bool supernovaPassed = false;
    {
        const Vector3Double supernovaGalactic{0.766044, 0.642788, 0.0};
        auto outburstSky = modernSky;
        outburstSky.solarSystem.galacticSupernova = evaluateGalacticSupernovaPhase(
            supernovaGalactic, 0.0, 1.1, 10.0 * simulation::chronology::secondsPerJulianDay);
        auto outburstLayout = render::world::buildPlanetSpaceSkyLayout(
            outburstSky, observeMoon(outburstSky, {}), observeSolarEclipse(outburstSky, {}, 6'371'000.0),
            evaluateLunarEclipse(outburstSky, 6'371'000.0), 6'371'000.0);
        outburstLayout.sunDirectionAndIrradianceScale.w = 0.0f;
        const bool outburstPassed = probeGalacticBeacon(
            {supernovaGalactic.coordinateX, supernovaGalactic.coordinateY, supernovaGalactic.coordinateZ},
            "supernova_peak", 14.0f, 175.0, 100.0, 0, outburstLayout);

        auto remnantSky = modernSky;
        remnantSky.solarSystem.galacticSupernova = evaluateGalacticSupernovaPhase(
            supernovaGalactic, 0.0, 1.1, 2'000.0 * simulation::chronology::secondsPerJulianYear);
        auto remnantLayout = render::world::buildPlanetSpaceSkyLayout(
            remnantSky, observeMoon(remnantSky, {}), observeSolarEclipse(remnantSky, {}, 6'371'000.0),
            evaluateLunarEclipse(remnantSky, 6'371'000.0), 6'371'000.0);
        remnantLayout.sunDirectionAndIrradianceScale.w = 0.0f;
        const glm::dvec3 supernovaWorld = galacticToWorld(supernovaGalactic.coordinateX, supernovaGalactic.coordinateY,
                                                          supernovaGalactic.coordinateZ);
        const auto remnantCamera = makeSpaceCameraLookingAt(supernovaWorld, 8.0f * std::numbers::pi_v<float> / 180.0f);
        const auto remnantSurface =
            renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers, remnantCamera, remnantLayout,
                                probeWidthPixels, probeHeightPixels);
        bool remnantPassed = false;
        if (remnantSurface) {
            const double ringRadiusPixels = (remnantSky.solarSystem.galacticSupernova.remnantAngularRadiusRadians /
                                             (8.0 * std::numbers::pi / 180.0)) *
                                            static_cast<double>(probeHeightPixels);
            const double ringLuminance = sampleAnnulusMeanLuminance(*remnantSurface, centerColumn, centerRow,
                                                                    ringRadiusPixels * 0.80, ringRadiusPixels * 1.18);
            const double outerLuminance = sampleAnnulusMeanLuminance(*remnantSurface, centerColumn, centerRow,
                                                                     ringRadiusPixels * 1.55, ringRadiusPixels * 1.95);
            remnantPassed = (ringLuminance > outerLuminance + 14.0);
            std::printf("[deluxe-sky-probe] supernova_snr    ringR=%.1fpx ringL=%.1f outerL=%.1f lift=+%.1f pass=%d\n",
                        ringRadiusPixels, ringLuminance, outerLuminance, ringLuminance - outerLuminance,
                        remnantPassed ? 1 : 0);
            if (captureDirectory && *captureDirectory != '\0') {
                std::filesystem::create_directories(captureDirectory);
                SDL_SavePNG(
                    remnantSurface.get(),
                    (std::filesystem::path(captureDirectory) / "probe_deluxe_supernova_snr.png").string().c_str());
            }
        }
        supernovaPassed = outburstPassed && remnantPassed;
    }

    // 4. Physical Lunar Earthshine GPU probe: Hadean 1,600 K warm coppery-orange dark-hemisphere glow.
    bool earthshinePassed = false;
    {
        constexpr double earthRadiusMeters = 6'371'000.0;
        const Vector3Double sunUnit = normalizeVector(modernSky.earthCenteredSunPositionMeters);
        const Vector3Double tangentAxis = normalizeVector(
            computeCrossProduct(sunUnit, std::abs(sunUnit.coordinateY) < 0.9 ? Vector3Double{0.0, 1.0, 0.0}
                                                                             : Vector3Double{1.0, 0.0, 0.0}));
        const Vector3Double crescentMoonDirection =
            normalizeVector(addVectors(scaleVector(sunUnit, std::cos(0.52)), scaleVector(tangentAxis, std::sin(0.52))));

        auto hadeanMoonSky = modernSky;
        hadeanMoonSky.moon.earthCenteredPositionMeters = scaleVector(crescentMoonDirection, 4.0 * earthRadiusMeters);
        PlanetEarthshineState hadeanPlanet{};
        hadeanPlanet.globalMeanSurfaceTemperatureKelvin = 1600.0;
        hadeanPlanet.meanSurfaceBondAlbedo = 0.12;
        auto hadeanLayout = render::world::buildPlanetSpaceSkyLayout(
            hadeanMoonSky, observeMoon(hadeanMoonSky, {}), observeSolarEclipse(hadeanMoonSky, {}, earthRadiusMeters),
            evaluateLunarEclipse(hadeanMoonSky, earthRadiusMeters), earthRadiusMeters, hadeanPlanet);
        hadeanLayout.sunDirectionAndIrradianceScale.w = 0.0f;
        hadeanLayout.moonSunwardDirectionAndIrradianceScale.w = 0.0f;

        const glm::dvec3 moonWorld{crescentMoonDirection.coordinateX, crescentMoonDirection.coordinateY,
                                   crescentMoonDirection.coordinateZ};
        const auto moonCamera = makeSpaceCameraLookingAt(moonWorld, 18.0f * std::numbers::pi_v<float> / 180.0f);
        const auto hadeanMoonImage = renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers,
                                                         moonCamera, hadeanLayout, probeWidthPixels, probeHeightPixels);
        bool nearSidePassed = false;
        if (hadeanMoonImage) {
            const PixelRgbSample hadeanDisc = sampleBoxRgb(*hadeanMoonImage, centerColumn, centerRow, 8);
            nearSidePassed =
                (hadeanDisc.red > 8.0) && (hadeanDisc.red < 95.0) && (hadeanDisc.red > hadeanDisc.blue * 2.5);
            std::printf("[deluxe-sky-probe] hadean_earthshine disc=(R=%.1f,G=%.1f,B=%.1f,L=%.1f) pass=%d\n",
                        hadeanDisc.red, hadeanDisc.green, hadeanDisc.blue, hadeanDisc.luminance,
                        nearSidePassed ? 1 : 0);
            if (captureDirectory && *captureDirectory != '\0') {
                std::filesystem::create_directories(captureDirectory);
                SDL_SavePNG(
                    hadeanMoonImage.get(),
                    (std::filesystem::path(captureDirectory) / "probe_deluxe_hadean_earthshine.png").string().c_str());
            }
        }
        auto farSideLayout = hadeanLayout;
        farSideLayout.moonDirectionAndAngularRadius = {
            -hadeanLayout.moonDirectionAndAngularRadius.x, -hadeanLayout.moonDirectionAndAngularRadius.y,
            -hadeanLayout.moonDirectionAndAngularRadius.z, hadeanLayout.moonDirectionAndAngularRadius.w};
        const auto farSideCamera = makeSpaceCameraLookingAt(-moonWorld, 18.0f * std::numbers::pi_v<float> / 180.0f);
        const auto farSideMoonImage =
            renderSpaceSkyImage(headless, orbitalPipeline, skyTextures, storageBuffers, farSideCamera, farSideLayout,
                                probeWidthPixels, probeHeightPixels);
        bool farSidePassed = false;
        if (farSideMoonImage) {
            const PixelRgbSample farSideCenter = sampleBoxRgb(*farSideMoonImage, centerColumn, centerRow, 8);
            farSidePassed = (farSideCenter.luminance < 1.5);
            std::printf("[deluxe-sky-probe] moon_far_side     disc=(R=%.1f,G=%.1f,B=%.1f,L=%.1f) pass=%d\n",
                        farSideCenter.red, farSideCenter.green, farSideCenter.blue, farSideCenter.luminance,
                        farSidePassed ? 1 : 0);
            if (captureDirectory && *captureDirectory != '\0') {
                std::filesystem::create_directories(captureDirectory);
                SDL_SavePNG(
                    farSideMoonImage.get(),
                    (std::filesystem::path(captureDirectory) / "probe_deluxe_moon_far_side.png").string().c_str());
            }
        }
        earthshinePassed = nearSidePassed && farSidePassed;
    }

    const glm::dvec3 alnilamWorld = galacticToWorld(-0.864081, -0.406828, -0.296405);
    const bool performancePassed = verifyDeluxeSkyFrameBudgetAndSurfaceStar(
        headless, orbitalPipeline, skyTextures, storageBuffers, modernLayout, nightLayout, alnilamWorld);

    return constellationsPassed && deepSkyPassed && supernovaPassed && earthshinePassed && performancePassed;
}

} // namespace derivean::application::test
