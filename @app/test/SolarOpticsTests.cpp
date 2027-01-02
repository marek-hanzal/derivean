// Cohesive headless GPU solar-optics and eclipse verification entry point (255 lines): exercises display-scale
// geometry, photosphere/glare/corona continuity, computed/deluxe sky probes, Blood Moon umbra, and solar eclipses.
#include "BloodMoonGpuProbes.hpp"
#include "ComputedAstronomySkyProbes.hpp"
#include "DeluxeAstronomySkyProbes.hpp"
#include "GpuContractTests.hpp"
#include "SolarEclipsePhenomenaGpuProbes.hpp"
#include "SolarOpticsCapture.hpp"
#include "SolarOpticsSampling.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "astronomy/solar/constant/NominalSolarRadius.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "lunar-eclipse/fn/EvaluateLunarEclipse.hpp"
#include "lunar-observation/fn/ObserveMoon.hpp"
#include "lunar-orbit/constant/LunarOrbitReference.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "solar-eclipse/fn/ObserveSolarEclipse.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"
#include "space-sky/fn/ComputeSolarLunarDisplayScale.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"
#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <numbers>

namespace derivean::application::test {
namespace {

bool verifyDisplayScaleMath() {
    using namespace simulation::astronomy;
    using namespace simulation::math;
    using namespace render::world;
    constexpr double planetRadiusMeters = 6'371'000.0;
    const auto configuration = makeInitialOrbitConfiguration();

    // 1. Modern 4.568 Gyr epoch: moonDisplayScale == sunDisplayScale == 2.8 EXACTLY, ratio preserved!
    const double modernSeconds = 4.568e9 * simulation::chronology::secondsPerJulianYear;
    const auto modernSky = evaluatePlanetSkyAstronomy(configuration, {modernSeconds, 0.0});
    const auto modernMoon = observeMoon(modernSky, {});
    const auto modernSolar = observeSolarEclipse(modernSky, {}, planetRadiusMeters);
    const auto modernRadii =
        computeSolarLunarDisplayRadii(modernSolar.solarAngularRadiusRadians, modernMoon.angularRadiusRadians);
    const double trueModernRatio = modernMoon.angularRadiusRadians / modernSolar.solarAngularRadiusRadians;
    const double displayModernRatio =
        modernRadii.displayLunarAngularRadiusRadians / modernRadii.displaySolarAngularRadiusRadians;
    if (std::abs(modernRadii.solarDisplayScale - 2.8) > 1.0e-12 ||
        std::abs(modernRadii.lunarDisplayScale - 2.8) > 1.0e-12 ||
        std::abs(displayModernRatio - trueModernRatio) > 1.0e-12) {
        std::fprintf(stderr, "[solar-optics-test] Modern 4.568 Gyr display ratio diverged: true=%.9f display=%.9f\n",
                     trueModernRatio, displayModernRatio);
        return false;
    }

    // Check both modern total (perigee) and annular (apogee) eclipses preserve exact ratio & totality flag!
    const auto buildConcentricLayout = [&](double lunarDistanceMeters) {
        auto eclipseSky = modernSky;
        const Vector3Double sunUnit = normalizeVector(eclipseSky.earthCenteredSunPositionMeters);
        eclipseSky.moon.earthCenteredPositionMeters = scaleVector(sunUnit, lunarDistanceMeters);
        const auto moonObservation = observeMoon(eclipseSky, {});
        const auto solarObservation = observeSolarEclipse(eclipseSky, {}, planetRadiusMeters);
        const auto lunarObservation = evaluateLunarEclipse(eclipseSky, planetRadiusMeters);
        return buildPlanetSpaceSkyLayout(eclipseSky, moonObservation, solarObservation, lunarObservation,
                                         planetRadiusMeters);
    };
    const auto totalLayout = buildConcentricLayout(365'000'000.0);
    const auto annularLayout = buildConcentricLayout(405'000'000.0);
    const double expectedSunRadiusInPlanetRadii = nominalSolarRadiusMeters / planetRadiusMeters;
    const double expectedMoonRadiusInPlanetRadii = lunarMeanRadiusMeters / planetRadiusMeters;
    const bool eclipseGeometryExact =
        std::abs(totalLayout.eclipseGeometry.sunCenterAndRadius.w - expectedSunRadiusInPlanetRadii) < 1.0e-3 &&
        std::abs(totalLayout.eclipseGeometry.moonCenterAndRadius.w - expectedMoonRadiusInPlanetRadii) < 1.0e-5;
    if (!(totalLayout.solarDiscAndEclipseModes.y > 0.5f && annularLayout.solarDiscAndEclipseModes.y < 0.5f &&
          eclipseGeometryExact)) {
        std::fprintf(stderr, "[solar-optics-test] Total/annular eclipse preservation or 3D eclipseGeometry failed.\n");
        return false;
    }

    // 2. Hadean Year 0: huge Moon tapers cleanly to 1.0x while remaining strictly larger than displayed Sun.
    const auto hadeanSky = evaluatePlanetSkyAstronomy(configuration, {0.0, 0.0});
    const auto hadeanMoon = observeMoon(hadeanSky, {planetRadiusMeters, 0.0, 0.0});
    const auto hadeanSolar = observeSolarEclipse(hadeanSky, {planetRadiusMeters, 0.0, 0.0}, planetRadiusMeters);
    const auto hadeanRadii =
        computeSolarLunarDisplayRadii(hadeanSolar.solarAngularRadiusRadians, hadeanMoon.angularRadiusRadians);
    if (std::abs(hadeanRadii.lunarDisplayScale - 1.0) > 1.0e-12 ||
        !(hadeanRadii.displayLunarAngularRadiusRadians > hadeanRadii.displaySolarAngularRadiusRadians)) {
        std::fprintf(stderr, "[solar-optics-test] Hadean Moon taper failed: scale=%.4f moon=%.5f sun=%.5f\n",
                     hadeanRadii.lunarDisplayScale, hadeanRadii.displayLunarAngularRadiusRadians,
                     hadeanRadii.displaySolarAngularRadiusRadians);
        return false;
    }

    // 3. Monotonic smooth taper across ratio in [1.5, 5.0] always keeping displayMoon > displaySun for ratio > 1.0.
    double previousScale = 2.8;
    for (int step = 0; step <= 100; ++step) {
        const double ratio = 1.5 + (3.5 * static_cast<double>(step)) / 100.0;
        const auto radii = computeSolarLunarDisplayRadii(0.00465047, 0.00465047 * ratio);
        if (radii.lunarDisplayScale > previousScale + 1.0e-12 ||
            !(radii.displayLunarAngularRadiusRadians > radii.displaySolarAngularRadiusRadians)) {
            std::fprintf(stderr, "[solar-optics-test] Taper monotonicity/ordering failed at ratio=%.3f\n", ratio);
            return false;
        }
        previousScale = radii.lunarDisplayScale;
    }
    return true;
}

} // namespace

bool verifySolarOptics(render::device::GraphicsDevice&) {
    if (!verifyDisplayScaleMath()) {
        return false;
    }

    render::device::GraphicsDevice headless;
    if (!headless.initialize(nullptr)) {
        std::fprintf(stderr, "[solar-optics-test] Headless GPU init failed.\n");
        return false;
    }

    bool passed = false;
    {
        render::world::SpaceSkyTextures skyTextures;
        render::world::ThermalGlobeStorageBuffers storageBuffers;
        auto* pipeline = render::world::acquireThermalGlobePipeline(headless, headless.swapchainFormat());
        const auto startupBakeBegin = std::chrono::steady_clock::now();
        const bool skyTexturesReady = pipeline != nullptr && skyTextures.initialize(headless);
        if (skyTexturesReady) {
            SDL_WaitForGPUIdle(headless.deviceHandle());
            const double startupBakeMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startupBakeBegin).count();
            std::printf("[solar-optics-test] sky_textures_startup_bake=%.2f ms (64-step 2048x1024 Milky Way)\n",
                        startupBakeMilliseconds);
        }
        if (skyTexturesReady && storageBuffers.initialize(headless)) {
            using namespace simulation::astronomy;
            using namespace simulation::math;
            constexpr double planetRadiusMeters = 6'371'000.0;
            constexpr double perigeeLunarDistanceMeters = 362'000'000.0;
            auto configuration = makeInitialOrbitConfiguration();
            // Seed 2 produces a deterministic active Great Comet at 4.568 Gyr for the comet sky probe.
            configuration.astronomySeed = 2U;
            const double modernSeconds = 4.568e9 * simulation::chronology::secondsPerJulianYear;
            auto fullSunSky = evaluatePlanetSkyAstronomy(configuration, {modernSeconds, 0.0});
            const Vector3Double sunUnit = normalizeVector(fullSunSky.earthCenteredSunPositionMeters);
            const glm::dvec3 sunDirection{sunUnit.coordinateX, sunUnit.coordinateY, sunUnit.coordinateZ};
            // Move Moon well behind observer for clean unoccluded blazing Sun measurement.
            fullSunSky.moon.earthCenteredPositionMeters = scaleVector(sunUnit, -384'400'000.0);
            const auto fullSunLayout = render::world::buildPlanetSpaceSkyLayout(
                fullSunSky, observeMoon(fullSunSky, {}), observeSolarEclipse(fullSunSky, {}, planetRadiusMeters),
                evaluateLunarEclipse(fullSunSky, planetRadiusMeters), planetRadiusMeters);

            // Place Moon dead-center at perigee (362,000 km) for clean total solar eclipse + analytical K-corona.
            auto totalitySky = fullSunSky;
            totalitySky.moon.earthCenteredPositionMeters = scaleVector(sunUnit, perigeeLunarDistanceMeters);
            const auto totalityLayout = render::world::buildPlanetSpaceSkyLayout(
                totalitySky, observeMoon(totalitySky, {}), observeSolarEclipse(totalitySky, {}, planetRadiusMeters),
                evaluateLunarEclipse(totalitySky, planetRadiusMeters), planetRadiusMeters);

            auto darkSkyLayout = fullSunLayout;
            darkSkyLayout.sunDirectionAndIrradianceScale.w = 0.0f;

            constexpr std::uint32_t width = 640U;
            constexpr std::uint32_t height = 360U;
            const auto camera = makeSpaceCameraLookingAt(sunDirection, 32.0f * std::numbers::pi_v<float> / 180.0f);
            const auto partialCamera =
                makeSpaceCameraLookingAt(sunDirection, 8.0f * std::numbers::pi_v<float> / 180.0f);
            const SpaceCameraBasis partialBasis = extractSpaceCameraBasis(partialCamera);
            const double displaySolarRadiusRadians =
                std::asin(std::clamp(static_cast<double>(fullSunLayout.solarDiscAndEclipseModes.x), 0.0, 1.0));
            const auto partialFiftyLayout = buildModernPartialEclipseLayout(
                fullSunSky, -partialBasis.rightDirection, 0.85, perigeeLunarDistanceMeters, planetRadiusMeters);
            const auto partialNinetyLayout = buildModernPartialEclipseLayout(
                fullSunSky, -partialBasis.rightDirection, 0.22, perigeeLunarDistanceMeters, planetRadiusMeters);

            const auto fullSunSurface = renderSpaceSkyImage(headless, pipeline, skyTextures, storageBuffers, camera,
                                                            fullSunLayout, width, height);
            const auto totalitySurface = renderSpaceSkyImage(headless, pipeline, skyTextures, storageBuffers, camera,
                                                             totalityLayout, width, height);
            const auto darkSkySurface = renderSpaceSkyImage(headless, pipeline, skyTextures, storageBuffers, camera,
                                                            darkSkyLayout, width, height);
            if (fullSunSurface && totalitySurface && darkSkySurface) {
                const PixelRgbSample fullCore = sampleBoxRgb(*fullSunSurface, 320, 180, 2);
                const PixelRgbSample fullInnerAureole = sampleBoxRgb(*fullSunSurface, 344, 180, 2); // ~2.1 deg
                const int wideHaloColumn = projectHorizontalOffsetToColumn(
                    5.5 * std::numbers::pi / 180.0, camera.verticalFieldOfViewRadians, width, height);
                const PixelRgbSample fullWideHalo = sampleBoxRgb(*fullSunSurface, wideHaloColumn, 180, 4);
                const int farOuterColumn = projectHorizontalOffsetToColumn(
                    12.5 * std::numbers::pi / 180.0, camera.verticalFieldOfViewRadians, width, height);
                const PixelRgbSample fullFarOuter = sampleBoxRgb(*fullSunSurface, farOuterColumn, 180, 4);
                const PixelRgbSample darkSkyFarOuter = sampleBoxRgb(*darkSkySurface, farOuterColumn, 180, 4);
                const PixelRgbSample totalityCore = sampleBoxRgb(*totalitySurface, 320, 180, 2);
                const PixelRgbSample totalityWideHalo = sampleBoxRgb(*totalitySurface, wideHaloColumn, 180, 4);
                const PixelRgbSample darkSkyWide = sampleBoxRgb(*darkSkySurface, wideHaloColumn, 180, 4);
                const double totalityCoronaMean = sampleAnnulusMeanLuminance(*totalitySurface, 320, 180, 9.8, 16.0);
                const double darkSkyCoronaMean = sampleAnnulusMeanLuminance(*darkSkySurface, 320, 180, 9.8, 16.0);
                const double fullWideGlare = fullWideHalo.luminance - darkSkyWide.luminance;
                const double fullFarOuterGlare = fullFarOuter.luminance - darkSkyFarOuter.luminance;
                const double totalityWideGlare = totalityWideHalo.luminance - darkSkyWide.luminance;
                const double coronaLift = totalityCoronaMean - darkSkyCoronaMean;

                std::printf("[solar-optics-test] fullCore=%.1f inner=%.1f(R=%.1f,B=%.1f) wideGlare=+%.1f "
                            "far12.5deg=+%.2f | totalityCore=%.1f totalityWideGlare=+%.2f "
                            "coronaMean=%.1f(bg=%.1f,lift=+%.1f)\n",
                            fullCore.luminance, fullInnerAureole.luminance, fullInnerAureole.red, fullInnerAureole.blue,
                            fullWideGlare, fullFarOuterGlare, totalityCore.luminance, totalityWideGlare,
                            totalityCoronaMean, darkSkyCoronaMean, coronaLift);

                const bool partialFiftyPassed = verifyPartialEclipseContinuity(
                    headless, pipeline, skyTextures, storageBuffers, partialCamera, partialFiftyLayout,
                    displaySolarRadiusRadians, -1.20, -0.82, -0.35, 0.55, "partial50%");
                const bool partialNinetyPassed = verifyPartialEclipseContinuity(
                    headless, pipeline, skyTextures, storageBuffers, partialCamera, partialNinetyLayout,
                    displaySolarRadiusRadians, -1.12, -0.78, 0.45, 0.91, "partial90%");

                const char* captureDirectory = std::getenv("DERIVEAN_CAPTURE_OPTICS_DIR");
                const bool computedAstronomyPassed = verifyComputedMilkyWayAndSolarSystemSky(
                    headless, pipeline, skyTextures, storageBuffers, fullSunLayout, captureDirectory);
                const bool deluxeAstronomyPassed = verifyDeluxeAstronomySkyAndFrameBudget(
                    headless, pipeline, skyTextures, storageBuffers, fullSunLayout, fullSunSky, captureDirectory);
                const bool bloodMoonPassed = verifyBloodMoonGpuProbes(headless, pipeline, skyTextures, storageBuffers,
                                                                      fullSunSky, captureDirectory);
                const bool solarEclipsePhenomenaPassed = verifySolarEclipsePhenomenaGpuProbes(
                    headless, pipeline, skyTextures, storageBuffers, fullSunSky, captureDirectory);

                passed = (fullCore.luminance > 235.0) && (fullInnerAureole.luminance > 75.0) &&
                         (fullInnerAureole.red > fullInnerAureole.blue + 15.0) && (fullWideGlare > 15.0) &&
                         (std::abs(fullFarOuterGlare) < 1.0) && (totalityCore.luminance < 15.0) &&
                         (std::abs(totalityWideGlare) < 1.0) && (coronaLift > 25.0) && partialFiftyPassed &&
                         partialNinetyPassed && computedAstronomyPassed && deluxeAstronomyPassed && bloodMoonPassed &&
                         solarEclipsePhenomenaPassed;

                if (passed && captureDirectory && *captureDirectory != '\0') {
                    captureSolarOpticsProofImages(headless, pipeline, skyTextures, storageBuffers, fullSunLayout,
                                                  partialFiftyLayout, partialNinetyLayout, totalityLayout,
                                                  captureDirectory);
                }
            }
        }
        storageBuffers.release();
        skyTextures.release();
    }
    headless.shutdown();
    return passed;
}

} // namespace derivean::application::test
