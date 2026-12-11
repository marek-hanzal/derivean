// 295 lines. One eclipse fixture shares a GPU capture and sky geometry across all optical comparisons.
#include "EclipseScenes.hpp"
#include "EclipseSkyCapture.hpp"
#include "GpuContractTests.hpp"
#include "VerifyCoronalDensityTextureUpload.hpp"

#include "astronomy/solar/constant/NominalSolarRadius.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-eclipse-look/fn/LookTowardEclipse.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numbers>

namespace derivean::application::test {
namespace {

constexpr float gameFieldOfView = 62.0f * std::numbers::pi_v<float> / 180.0f;
constexpr float closeupFieldOfView = 2.0f * std::numbers::pi_v<float> / 180.0f;
constexpr float solarFilteredExposure = 0.94f / 65536.0f;

bool saveCapture(EclipseSkyCapture& capture, const char* name) {
    const char* path = std::getenv("DERIVEAN_ECLIPSE_CAPTURE_DIRECTORY");
    return path == nullptr || capture.save(std::filesystem::path(path) / name);
}

double discBrightness(const EclipseSkyCapture& capture, float angularRadius) {
    const double projectedRadius =
        std::tan(angularRadius) / std::tan(0.5 * closeupFieldOfView) * (capture.height / 2.0);
    const int extent = static_cast<int>(std::ceil(projectedRadius));
    double sum = 0.0;
    for (int row = -extent; row <= extent; ++row) {
        for (int column = -extent; column <= extent; ++column) {
            if (row * row + column * column <= projectedRadius * projectedRadius) {
                sum += capture.brightness(capture.width / 2 + column, capture.height / 2 + row);
            }
        }
    }
    return sum;
}

bool verifySolarPhotosphere(EclipseSkyCapture& capture, const render::world::SpaceSkyLayout& eclipsed) {
    using namespace simulation::astronomy;
    auto clear = eclipsed;
    clear.moonDirectionAndAngularRadius.w = 0.0f;
    clear.solarDiscAndEclipseModes.y = 0.0f;
    const glm::vec3 direction(clear.sunDirectionAndIrradianceScale);
    if (!capture.capture(clear, direction, gameFieldOfView) || !saveCapture(capture, "sun-normal-field-of-view.bmp")) {
        return false;
    }
    const auto centreRow = capture.height / 2;
    int brighterThanHalf = 0;
    for (int column = capture.width / 2 - 20; column <= capture.width / 2 + 20; ++column) {
        brighterThanHalf += capture.brightness(column, centreRow) > 125U;
    }
    const auto sunCenter = glm::dvec3(clear.eclipseGeometry.sunCenterAndRadius);
    const double distanceMeters = glm::length(sunCenter) * simulation::planet::planetReferenceRadiusMeters;
    const double nominalAngularRadius = std::asin(nominalSolarRadiusMeters / distanceMeters);
    const double expectedPixels = capture.height * std::tan(nominalAngularRadius) / std::tan(gameFieldOfView / 2.0);
    const auto measuredAngularRadius = std::asin(clear.solarDiscAndEclipseModes.x);
    if (!capture.capture(clear, direction, closeupFieldOfView, solarFilteredExposure) ||
        !saveCapture(capture, "sun-filtered.bmp")) {
        return false;
    }
    const double closeupRadiusPixels =
        0.5 * capture.height * std::tan(nominalAngularRadius) / std::tan(closeupFieldOfView / 2.0f);
    const unsigned center = capture.brightness(capture.width / 2, centreRow);
    const unsigned nearLimb =
        capture.brightness(capture.width / 2 + static_cast<int>(0.95 * closeupRadiusPixels), centreRow);
    const bool passed = std::abs(nominalAngularRadius - measuredAngularRadius) < 3.0e-7 &&
                        std::abs(brighterThanHalf - expectedPixels) <= 1.1 && center > nearLimb + 10U;
    std::printf(
        "[solar-photosphere] diameter %.5f degrees, at 62 degree vertical field %d pixels vs %.2f expected (%s)\n",
        measuredAngularRadius * 360.0 / std::numbers::pi, brighterThanHalf, expectedPixels, passed ? "PASS" : "FAIL");
    return passed;
}

bool verifySolarImages(EclipseSkyCapture& capture, const std::array<EclipseSkyScene, 3>& scenes) {
    constexpr std::array names{"solar-partial.bmp", "solar-annular.bmp", "solar-total.bmp"};
    for (std::size_t sample = 0; sample < scenes.size(); ++sample) {
        const auto& layout = scenes[sample].layout;
        const glm::vec3 direction(layout.sunDirectionAndIrradianceScale);
        const float angularRadius = std::asin(layout.solarDiscAndEclipseModes.x);
        if (!capture.capture(layout, direction, closeupFieldOfView) || !saveCapture(capture, names[sample])) {
            return false;
        }
        const auto center = capture.brightness(capture.width / 2, capture.height / 2);
        const double eclipseBrightness = discBrightness(capture, angularRadius);
        auto clear = layout;
        clear.moonDirectionAndAngularRadius.w = 0.0f;
        clear.solarDiscAndEclipseModes.y = 0.0f;
        if (!capture.capture(clear, direction, closeupFieldOfView)) {
            return false;
        }
        const double ratio = eclipseBrightness / discBrightness(capture, angularRadius);
        const double visible = 1.0 - scenes[sample].observation.solarEclipse.obscuredSolarDiscFraction;
        const bool passed = std::abs(visible - ratio) < 0.06 && (sample == 0U || center < 8U);
        std::printf("[solar-eclipse] %s geometric %.3f, image %.3f, center %u (%s)\n", names[sample], visible, ratio,
                    center, passed ? "PASS" : "FAIL");
        if (!passed) {
            return false;
        }
        if (sample == 0U && (!capture.capture(layout, direction, closeupFieldOfView, solarFilteredExposure) ||
                             !saveCapture(capture, "solar-partial-filtered.bmp"))) {
            return false;
        }
    }
    return true;
}

bool verifySolarCorona(EclipseSkyCapture& capture, const render::world::SpaceSkyLayout& total) {
    const glm::vec3 direction(total.sunDirectionAndIrradianceScale);
    const glm::vec3 solarNorth(total.solarOptics.coronaNorthAndMinimumRadius);
    const auto skyNorth = glm::normalize(solarNorth - glm::dot(solarNorth, direction) * direction);
    const auto skyEquator = glm::cross(direction, skyNorth);
    const glm::vec3 vertical = std::abs(direction.y) > 0.9f ? glm::vec3{1.0f, 0.0f, 0.0f} : glm::vec3{0.0f, 1.0f, 0.0f};
    const auto right = glm::normalize(glm::cross(direction, vertical));
    const auto up = glm::cross(right, direction);
    const float sineSolarRadius = total.solarDiscAndEclipseModes.x;
    const float tangentSolarRadius = sineSolarRadius / std::sqrt(1.0f - sineSolarRadius * sineSolarRadius);
    const float pixelsPerSolarRadius = 0.5f * capture.height * tangentSolarRadius / std::tan(0.5f * closeupFieldOfView);
    const auto readOppositeSectors = [&](glm::vec3 axis, float radiusInSolarRadii) {
        const float distancePixels = radiusInSolarRadii * pixelsPerSolarRadius;
        const int horizontalOffset = static_cast<int>(std::lround(distancePixels * glm::dot(axis, right)));
        const int verticalOffset = static_cast<int>(std::lround(-distancePixels * glm::dot(axis, up)));
        return 0.5 * (capture.brightness(capture.width / 2 + horizontalOffset, capture.height / 2 + verticalOffset) +
                      capture.brightness(capture.width / 2 - horizontalOffset, capture.height / 2 - verticalOffset));
    };
    if (!capture.capture(total, direction, gameFieldOfView) || !saveCapture(capture, "solar-total-game-fov.bmp")) {
        return false;
    }
    constexpr float eclipsePhotographicExposure = 0.94f * 4.0f; // Two extra exposure stops for the closeup.
    if (!capture.capture(total, direction, closeupFieldOfView, eclipsePhotographicExposure) ||
        !saveCapture(capture, "solar-total-long-exposure.bmp")) {
        return false;
    }
    const auto equator = readOppositeSectors(skyEquator, 1.18f);
    const auto pole = readOppositeSectors(skyNorth, 1.18f);
    const auto outer = readOppositeSectors(skyEquator, 1.75f);
    const auto outside = readOppositeSectors(skyEquator, 3.2f);
    const auto center = capture.brightness(capture.width / 2, capture.height / 2);
    auto unavailable = total;
    unavailable.solarOptics.maximumCoronaRadiusAndSolarRadiusMeters.x = 0.0f;
    if (!capture.capture(unavailable, direction, closeupFieldOfView, eclipsePhotographicExposure)) {
        return false;
    }
    const auto control = readOppositeSectors(skyEquator, 1.18f);
    const auto outsideControl = readOppositeSectors(skyEquator, 3.2f);
    const bool passed = equator > control + 15.0 && equator > pole + 8.0 && equator > outer + 8.0 && outer > control &&
                        outside == outsideControl && center < 8U;
    std::printf("[solar-corona] Equator %.1f, pole %.1f, farther out %.1f, control %.1f, outside %.1f/%.1f, Moon "
                "center %u (%s)\n",
                equator, pole, outer, control, outside, outsideControl, center, passed ? "PASS" : "FAIL");
    return passed;
}

bool verifyPredictiveScienceCorona(EclipseSkyCapture& capture, const render::world::SpaceSkyLayout& volume,
                                   const render::world::SpaceSkyLayout& quietSun) {
    constexpr float eclipseExposure = 0.94f * 4.0f;
    const glm::vec3 direction(volume.sunDirectionAndIrradianceScale);
    if (!capture.capture(volume, direction, gameFieldOfView) || !saveCapture(capture, "solar-total-psi-game-fov.bmp") ||
        !capture.capture(volume, direction, closeupFieldOfView, eclipseExposure) ||
        !saveCapture(capture, "solar-total-psi-long-exposure.bmp")) {
        return false;
    }

    const auto sampleRing = [&] {
        std::array<unsigned, 32> sectors{};
        const float angularRadius = std::asin(volume.solarDiscAndEclipseModes.x);
        const float radiusPixels =
            1.25f * 0.5f * capture.height * std::tan(angularRadius) / std::tan(0.5f * closeupFieldOfView);
        for (std::size_t sector = 0; sector < sectors.size(); ++sector) {
            const float angle =
                2.0f * std::numbers::pi_v<float> * static_cast<float>(sector) / static_cast<float>(sectors.size());
            sectors[sector] =
                capture.brightness(capture.width / 2 + static_cast<int>(std::lround(radiusPixels * std::cos(angle))),
                                   capture.height / 2 + static_cast<int>(std::lround(radiusPixels * std::sin(angle))));
        }
        return sectors;
    };
    auto commonShell = volume;
    commonShell.solarOptics.maximumCoronaRadiusAndSolarRadiusMeters.x =
        quietSun.solarOptics.maximumCoronaRadiusAndSolarRadiusMeters.x;
    if (!capture.capture(commonShell, direction, closeupFieldOfView, eclipseExposure) ||
        !saveCapture(capture, "solar-total-psi-common-shell.bmp")) {
        return false;
    }
    const auto detailed = sampleRing();
    const auto moonCenter = capture.brightness(capture.width / 2, capture.height / 2);
    if (!capture.capture(quietSun, direction, closeupFieldOfView, eclipseExposure) ||
        !saveCapture(capture, "solar-total-saito-common-shell.bmp")) {
        return false;
    }
    const auto quiet = sampleRing();

    const glm::vec3 prime(commonShell.solarOptics.coronaPrimeAndVolumeEnabled);
    const glm::vec3 positiveLongitude(commonShell.solarOptics.coronaPositiveLongitudeAndDensityScale);
    commonShell.solarOptics.coronaPrimeAndVolumeEnabled = {positiveLongitude, 1.0f};
    commonShell.solarOptics.coronaPositiveLongitudeAndDensityScale = {
        -prime, commonShell.solarOptics.coronaPositiveLongitudeAndDensityScale.w};
    if (!capture.capture(commonShell, direction, closeupFieldOfView, eclipseExposure)) {
        return false;
    }
    const auto rotated = sampleRing();
    const auto meanDifference = [](const auto& reference, const auto& comparison) {
        double difference = 0.0;
        for (std::size_t sector = 0; sector < reference.size(); ++sector) {
            difference += std::abs(static_cast<double>(reference[sector]) - comparison[sector]);
        }
        return difference / reference.size();
    };
    const double modelDifference = meanDifference(detailed, quiet);
    const double rotationDifference = meanDifference(detailed, rotated);
    const bool passed = modelDifference > 3.0 && rotationDifference > 3.0 && moonCenter < 8U;
    std::printf("[solar-corona-psi] Ring delta %.1f from Saito, %.1f after rotation, Moon center %u (%s)\n",
                modelDifference, rotationDifference, moonCenter, passed ? "PASS" : "FAIL");
    return passed;
}

bool verifyLunarImages(EclipseSkyCapture& capture, const std::array<EclipseSkyScene, 3>& scenes) {
    constexpr std::array names{"lunar-penumbral.bmp", "lunar-partial.bmp", "lunar-total.bmp"};
    for (std::size_t sample = 0; sample < scenes.size(); ++sample) {
        const auto& layout = scenes[sample].layout;
        const glm::vec3 direction(layout.moonDirectionAndAngularRadius);
        const float angularRadius = layout.moonDirectionAndAngularRadius.w;
        if (!capture.capture(layout, direction, closeupFieldOfView) || !saveCapture(capture, names[sample])) {
            return false;
        }
        const double eclipseBrightness = discBrightness(capture, angularRadius);
        auto clear = layout;
        clear.solarDiscAndEclipseModes.z = 0.0f;
        if (!capture.capture(clear, direction, closeupFieldOfView)) {
            return false;
        }
        if (sample == 2U && !saveCapture(capture, "moon-unshadowed-control.bmp")) {
            return false;
        }
        const double ratio = eclipseBrightness / discBrightness(capture, angularRadius);
        const bool passed = sample == 0U   ? ratio > 0.60 && ratio < 0.997
                            : sample == 1U ? ratio > 0.10 && ratio < 0.95
                                           : ratio < 0.025;
        std::printf("[lunar-eclipse] %s image illumination relative to control %.3f (%s)\n", names[sample], ratio,
                    passed ? "PASS" : "FAIL");
        if (!passed) {
            return false;
        }
    }
    return true;
}

bool verifyEclipseLook(const EclipseSkyScene& scene, bool solar) {
    using namespace engine::surfaceExplorer;
    const auto& observer = scene.observer;
    auto explorer = placeSurfaceExplorer(glm::dvec3{observer.coordinateX, observer.coordinateY, observer.coordinateZ});
    constexpr double radius = simulation::planet::planetReferenceRadiusMeters;
    const auto previousChart = explorer.chartMeters;
    if (!lookTowardEclipse(explorer, scene.observation, radius) || explorer.chartMeters != previousChart) {
        return false;
    }
    const auto& expected =
        solar ? scene.observation.solarEclipse.sunDirectionUnit : scene.observation.moon.directionUnit;
    const auto look = surfaceDirectionToWorld(explorer, readSurfaceExplorerView(explorer, radius).look);
    return glm::dot(look, glm::dvec3{expected.coordinateX, expected.coordinateY, expected.coordinateZ}) > 0.9997;
}

} // namespace

bool verifyEclipseOptics(const render::device::GraphicsDevice& graphicsDevice) {
    const auto solar =
        findSolarEclipseScenes(simulation::astronomy::SolarCoronaDensityModel::PredictiveScienceEclipse2020);
    const auto quietSun = findSolarEclipseScenes();
    const auto lunar = findLunarEclipseScenes();
    EclipseSkyCapture capture(graphicsDevice);
    if (!solar || !quietSun || !lunar || !capture.initialize()) {
        std::fprintf(stderr, "[eclipse-optics] Failed to locate eclipse scenes or initialize the sky pipeline.\n");
        return false;
    }
    if (std::getenv("DERIVEAN_ECLIPSE_CAPTURE_DIRECTORY")) {
        const auto visible = findVisibleLunarEclipseFromSpawn();
        if (visible) {
            std::printf("[eclipse-optics] Lunar eclipse from spawn %.0f seconds after generation.\n", *visible);
        }
    }
    return verifyCoronalDensityTextureUpload(graphicsDevice) && verifySolarPhotosphere(capture, solar->back().layout) &&
           verifySolarImages(capture, *solar) && verifySolarCorona(capture, quietSun->back().layout) &&
           verifyPredictiveScienceCorona(capture, solar->back().layout, quietSun->back().layout) &&
           verifyLunarImages(capture, *lunar) && verifyEclipseLook(solar->back(), true) &&
           verifyEclipseLook(lunar->back(), false);
}

} // namespace derivean::application::test
