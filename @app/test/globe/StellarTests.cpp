#include "globe/StellarTests.hpp"
#include "planetary-light/fn/Evaluate.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "sky/fn/ProjectStar.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cmath>

namespace derivean::application::test::globe {
namespace {
using engine::planetaryLight::PlanetaryLight;
using world::Vector3Double;
constexpr SDL_Rect viewport{11, 13, 801, 601};
constexpr int centerColumn = viewport.x + viewport.w / 2;
constexpr int centerRow = viewport.y + viewport.h / 2;
constexpr Color white{255, 255, 255};

void checkHorizon(Graphics& graphics, const world::MatterView& matter) {
    // At y = -6 m, the two real slabs are beyond the end of the four metre voxel pass.
    // The top edge z = 1 m must bisect the disc. A ray through the open gap sees the whole disc.
    engine::voxelView::Projection camera{{}, {0.5, -4, 1}, {0, -1, 0}, {1, 0, 0}, {0, 0, 1}, 2.0025, 1.5025,
                                         4,  0.0025,       801,        601};
    render::ThermalBoundary boundary;
    const PlanetaryLight light{{0, 1, 0}, 149'597'870'700., 1361};
    for (double height : {0.98, 1., 1.02, 0.5}) {
        camera.centerRelativeMeters.coordinateZ = height;
        const auto surface = checked(render::projectLocalSky(viewport, camera, light, matter->fields, boundary));
        const auto image = draw(graphics, surface);
        for (int offset : {-2, 2}) {
            const Vector3Double direction{0, 1, -offset * camera.metersPerPixel / 2};
            const auto ray = checked(world::readSurfaceRay(matter, {0.5, -6, height}, direction));
            comparePixel(image, centerColumn, centerRow + offset, ray.crossings.empty() ? white : Color{});
        }
        // Focal length 800 pixels, angular radius asin(695700000 / 149597870700), projected radius 3.72 pixels.
        comparePixel(image, centerColumn + 5, centerRow, {});
    }
    const PlanetaryLight behind{{0, -1, 0}, light.distanceMeters, light.irradianceWattsPerSquareMeter};
    require(checked(render::projectLocalSky(viewport, camera, behind, matter->fields, boundary)).triangles.empty(),
            "a disc behind the observer leaked through the eye plane");
}

void checkGlobe(Graphics& graphics, const engine::planetView::Source& source) {
    render::GlobeCache cache;
    engine::planetView::Projection projection{};
    projection.fields = source.matter->fields;
    projection.camera = {{0.5, 0.5, 0.5}, {0, -1, 0}, {1, 0, 0}, {0, 0, 1}, 2.0025, 1.5025, 4};
    const auto observe = [&](const PlanetaryLight& light) {
        return draw(graphics, checked(render::prepareGlobe(source, projection, viewport, &light, 1, cache)));
    };
    constexpr double normalFlux = 1015.0211987620887;
    // At normal incidence the two 3206.33 K slabs retain their emission. A source
    // on the other side is visible only in the open gap, independent of the height datum.
    const PlanetaryLight forward{{0, 1, 0}, 153'412'881'058.4659, normalFlux};
    const auto throughGap = observe(forward);
    comparePixel(throughGap, centerColumn, centerRow, white);
    comparePixel(throughGap, centerColumn, centerRow - 150, {168, 124, 78});
    const auto day = observe({{0, -1, 0}, forward.distanceMeters, normalFlux});
    comparePixel(day, centerColumn, centerRow, {});
    comparePixel(day, centerColumn, centerRow - 150, {190, 162, 140});
    const auto occulted = observe({world::normalizeVector({0, 1, 0.1875}), forward.distanceMeters, normalFlux});
    comparePixel(occulted, centerColumn, centerRow - 150, {168, 124, 78});

    // Known S03 instant, independent Cartesian reference in @engine/test/planetary-light.
    const auto sample =
        checked(engine::planetaryLight::evaluate({1, 6, simulation::time::deepTimeBoundary(5, 16).value()}));
    projection.camera.towardCamera = {0, 1, 0};
    projection.camera.right = {-1, 0, 0};
    projection.camera.depthMeters = 3;
    const auto image = observe(sample.light);
    constexpr double depth = 0.9312261432627316;
    const int column = centerColumn - static_cast<int>(std::lround(600 * 0.03790083149418011 / depth));
    const int row = centerRow - static_cast<int>(std::lround(600 * 0.36246571848392556 / depth));
    comparePixel(image, column, row, white);
    comparePixel(image, column - 6, row, {});
    comparePixel(image, column + 6, row, {});
    compareImages(image, observe(sample.light));
}
} // namespace

void checkStellarSky(Graphics& graphics, const engine::planetView::Source& source) {
    checkLightRoute();
    checkHorizon(graphics, source.matter);
    checkGlobe(graphics, source);
}
} // namespace derivean::application::test::globe
