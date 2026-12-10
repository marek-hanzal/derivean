#include "GpuContractTests.hpp"
#include "EclipseScenes.hpp"
#include "EclipseSkyCapture.hpp"

#include "astronomy/constant/AstronomicalUnit.hpp"
#include "astronomy/solar/constant/NominalSolarRadius.hpp"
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

bool saveCapture(EclipseSkyCapture& capture, const char* name) {
    const char* path = std::getenv("DERIVEAN_ECLIPSE_CAPTURE_DIRECTORY");
    return path == nullptr || capture.save(std::filesystem::path(path) / name);
}

double discBrightness(const EclipseSkyCapture& capture, float angularRadius) {
    const double projectedRadius = std::tan(angularRadius) / std::tan(0.5 * closeupFieldOfView) * (capture.height / 2.0);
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
    if (!capture.capture(clear, direction, gameFieldOfView) || !saveCapture(capture, "sun-normal-field-of-view.bmp")) return false;
    const auto centreRow = capture.height / 2;
    int brighterThanHalf = 0;
    for (int column = capture.width / 2 - 20; column <= capture.width / 2 + 20; ++column) {
        brighterThanHalf += capture.brightness(column, centreRow) > 125U;
    }
    const double nominalAngularRadius = std::asin(nominalSolarRadiusMeters / astronomicalUnitMeters);
    const double expectedPixels = capture.height * std::tan(nominalAngularRadius) / std::tan(gameFieldOfView / 2.0);
    const auto measuredAngularRadius = std::asin(clear.solarDiscAndEclipseModes.x);
    const bool passed = std::abs(nominalAngularRadius - measuredAngularRadius) < 3.0e-7 &&
        std::abs(brighterThanHalf - expectedPixels) <= 1.1;
    std::printf("[solar-photosphere] diameter %.5f degrees, at 62 degree vertical field %d pixels vs %.2f expected (%s)\n",
        measuredAngularRadius * 360.0 / std::numbers::pi, brighterThanHalf, expectedPixels, passed ? "PASS" : "FAIL");
    return passed;
}

bool verifySolarImages(EclipseSkyCapture& capture, const std::array<EclipseSkyScene, 3>& scenes) {
    constexpr std::array names{"solar-partial.bmp", "solar-annular.bmp", "solar-total.bmp"};
    for (std::size_t sample = 0; sample < scenes.size(); ++sample) {
        const auto& layout = scenes[sample].layout;
        const glm::vec3 direction(layout.sunDirectionAndIrradianceScale);
        const float angularRadius = std::asin(layout.solarDiscAndEclipseModes.x);
        if (!capture.capture(layout, direction, closeupFieldOfView) || !saveCapture(capture, names[sample])) return false;
        const auto center = capture.brightness(capture.width / 2, capture.height / 2);
        const double eclipseBrightness = discBrightness(capture, angularRadius);
        auto clear = layout;
        clear.moonDirectionAndAngularRadius.w = 0.0f;
        clear.solarDiscAndEclipseModes.y = 0.0f;
        if (!capture.capture(clear, direction, closeupFieldOfView)) return false;
        const double ratio = eclipseBrightness / discBrightness(capture, angularRadius);
        const double visible = 1.0 - scenes[sample].observation.solarEclipse.obscuredSolarDiscFraction;
        const bool passed = std::abs(visible - ratio) < 0.06 && (sample == 0U || center < 8U);
        std::printf("[solar-eclipse] %s geometric %.3f, image %.3f, center %u (%s)\n",
            names[sample], visible, ratio, center, passed ? "PASS" : "FAIL");
        if (!passed) return false;
    }
    return true;
}

bool verifyLunarImages(EclipseSkyCapture& capture, const std::array<EclipseSkyScene, 3>& scenes) {
    constexpr std::array names{"lunar-penumbral.bmp", "lunar-partial.bmp", "lunar-total.bmp"};
    for (std::size_t sample = 0; sample < scenes.size(); ++sample) {
        const auto& layout = scenes[sample].layout;
        const glm::vec3 direction(layout.moonDirectionAndAngularRadius);
        const float angularRadius = layout.moonDirectionAndAngularRadius.w;
        if (!capture.capture(layout, direction, closeupFieldOfView) || !saveCapture(capture, names[sample])) return false;
        const double eclipseBrightness = discBrightness(capture, angularRadius);
        auto clear = layout;
        clear.solarDiscAndEclipseModes.z = 0.0f;
        if (!capture.capture(clear, direction, closeupFieldOfView)) return false;
        if (sample == 2U && !saveCapture(capture, "moon-unshadowed-control.bmp")) return false;
        const double ratio = eclipseBrightness / discBrightness(capture, angularRadius);
        const bool passed = sample == 0U ? ratio > 0.60 && ratio < 0.997 :
            sample == 1U ? ratio > 0.10 && ratio < 0.95 : ratio < 0.025;
        std::printf("[lunar-eclipse] %s image illumination relative to control %.3f (%s)\n",
            names[sample], ratio, passed ? "PASS" : "FAIL");
        if (!passed) return false;
    }
    return true;
}

bool verifyEclipseLook(const EclipseSkyScene& scene, bool solar) {
    using namespace engine::surfaceExplorer;
    const auto& observer = scene.observer;
    auto explorer = placeSurfaceExplorer(glm::dvec3{observer.coordinateX, observer.coordinateY, observer.coordinateZ});
    constexpr double radius = simulation::postImpact::surfaceRadiusMeters;
    const auto previousChart = explorer.chartMeters;
    if (!lookTowardEclipse(explorer, scene.observation, radius) || explorer.chartMeters != previousChart) return false;
    const auto& expected = solar ? scene.observation.solarEclipse.sunDirectionUnit : scene.observation.moon.directionUnit;
    const auto look = surfaceDirectionToWorld(explorer, readSurfaceExplorerView(explorer, radius).look);
    return glm::dot(look, glm::dvec3{expected.coordinateX, expected.coordinateY, expected.coordinateZ}) > 0.9997;
}

} // namespace

bool verifyEclipseOptics(const render::device::GraphicsDevice& graphicsDevice) {
    const auto solar = findSolarEclipseScenes();
    const auto lunar = findLunarEclipseScenes();
    EclipseSkyCapture capture(graphicsDevice);
    if (!solar || !lunar || !capture.initialize()) {
        std::fprintf(stderr, "[eclipse-optics] Failed to locate eclipse scenes or initialize the sky pipeline.\n");
        return false;
    }
    if (std::getenv("DERIVEAN_ECLIPSE_CAPTURE_DIRECTORY")) {
        const auto visible = findVisibleLunarEclipseFromSpawn();
        if (visible) std::printf("[eclipse-optics] Lunar eclipse from spawn %.0f seconds after generation.\n", *visible);
    }
    return verifySolarPhotosphere(capture, solar->back().layout) && verifySolarImages(capture, *solar) &&
        verifyLunarImages(capture, *lunar) && verifyEclipseLook(solar->back(), true) && verifyEclipseLook(lunar->back(), false);
}

} // namespace derivean::application::test
