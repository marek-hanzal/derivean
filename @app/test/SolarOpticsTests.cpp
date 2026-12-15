#include "GpuContractTests.hpp"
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
        if (pipeline && skyTextures.initialize(headless) && storageBuffers.initialize(headless)) {
            using namespace simulation::astronomy;
            using namespace simulation::math;
            constexpr double planetRadiusMeters = 6'371'000.0;
            const auto configuration = makeInitialOrbitConfiguration();
            const double modernSeconds = 4.568e9 * simulation::chronology::secondsPerJulianYear;
            auto fullSunSky = evaluatePlanetSkyAstronomy(configuration, {modernSeconds, 0.0});
            const Vector3Double sunUnit = normalizeVector(fullSunSky.earthCenteredSunPositionMeters);
            // Move Moon well behind observer for clean unoccluded blazing Sun measurement.
            fullSunSky.moon.earthCenteredPositionMeters = scaleVector(sunUnit, -384'400'000.0);
            const auto fullSunLayout = render::world::buildPlanetSpaceSkyLayout(
                fullSunSky, observeMoon(fullSunSky, {}), observeSolarEclipse(fullSunSky, {}, planetRadiusMeters),
                evaluateLunarEclipse(fullSunSky, planetRadiusMeters), planetRadiusMeters);

            // Place Moon dead-center at perigee (362,000 km) for clean total solar eclipse + PSI 2020 corona.
            auto totalitySky = fullSunSky;
            totalitySky.moon.earthCenteredPositionMeters = scaleVector(sunUnit, 362'000'000.0);
            const auto totalityLayout = render::world::buildPlanetSpaceSkyLayout(
                totalitySky, observeMoon(totalitySky, {}), observeSolarEclipse(totalitySky, {}, planetRadiusMeters),
                evaluateLunarEclipse(totalitySky, planetRadiusMeters), planetRadiusMeters);

            auto darkSkyLayout = fullSunLayout;
            darkSkyLayout.sunDirectionAndIrradianceScale.w = 0.0f;

            constexpr std::uint32_t width = 640U;
            constexpr std::uint32_t height = 360U;
            const auto camera =
                makeSpaceCameraLookingAt(glm::dvec3{sunUnit.coordinateX, sunUnit.coordinateY, sunUnit.coordinateZ},
                                         32.0f * std::numbers::pi_v<float> / 180.0f);

            const auto fullSunSurface = renderSpaceSkyImage(headless, pipeline, skyTextures, storageBuffers, camera,
                                                            fullSunLayout, width, height);
            const auto totalitySurface = renderSpaceSkyImage(headless, pipeline, skyTextures, storageBuffers, camera,
                                                             totalityLayout, width, height);
            const auto darkSkySurface = renderSpaceSkyImage(headless, pipeline, skyTextures, storageBuffers, camera,
                                                            darkSkyLayout, width, height);
            if (fullSunSurface && totalitySurface && darkSkySurface) {
                const PixelRgbSample fullCore = sampleBoxRgb(*fullSunSurface, 320, 180, 2);
                const PixelRgbSample fullInnerAureole = sampleBoxRgb(*fullSunSurface, 344, 180, 2); // ~2.1 deg
                const PixelRgbSample fullWideHalo = sampleBoxRgb(*fullSunSurface, 405, 180, 4);     // ~7.5 deg
                const PixelRgbSample totalityCore = sampleBoxRgb(*totalitySurface, 320, 180, 2);
                const PixelRgbSample totalityWideHalo = sampleBoxRgb(*totalitySurface, 405, 180, 4);
                const PixelRgbSample darkSkyWide = sampleBoxRgb(*darkSkySurface, 405, 180, 4);
                const double totalityCoronaMean = sampleAnnulusMeanLuminance(*totalitySurface, 320, 180, 9.8, 16.0);
                const double darkSkyCoronaMean = sampleAnnulusMeanLuminance(*darkSkySurface, 320, 180, 9.8, 16.0);
                const double fullWideGlare = fullWideHalo.luminance - darkSkyWide.luminance;
                const double totalityWideGlare = totalityWideHalo.luminance - darkSkyWide.luminance;
                const double coronaLift = totalityCoronaMean - darkSkyCoronaMean;

                std::printf("[solar-optics-test] fullCore=%.1f inner=%.1f(R=%.1f,B=%.1f) wideGlare=+%.1f | "
                            "totalityCore=%.1f totalityWideGlare=+%.2f coronaMean=%.1f(bg=%.1f,lift=+%.1f)\n",
                            fullCore.luminance, fullInnerAureole.luminance, fullInnerAureole.red, fullInnerAureole.blue,
                            fullWideGlare, totalityCore.luminance, totalityWideGlare, totalityCoronaMean,
                            darkSkyCoronaMean, coronaLift);

                passed = (fullCore.luminance > 235.0) && (fullInnerAureole.luminance > 75.0) &&
                         (fullInnerAureole.red > fullInnerAureole.blue + 15.0) && (fullWideGlare > 15.0) &&
                         (totalityCore.luminance < 15.0) && (std::abs(totalityWideGlare) < 1.0) && (coronaLift > 25.0);

                if (const char* captureDirectory = std::getenv("DERIVEAN_CAPTURE_OPTICS_DIR");
                    passed && captureDirectory && *captureDirectory != '\0') {
                    captureSolarOpticsProofImages(headless, pipeline, skyTextures, storageBuffers, totalityLayout,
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
