#include "map/MarkerChecks.hpp"
#include "gravity/fn/Gravity.hpp"
#include "matter/ControlVolumes.hpp"
#include "planet-view/fn/Camera.hpp"
#include "planet/map/fn/MapMarker.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "ui/Player.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <numbers>

namespace derivean::application::test {
namespace {
namespace view = engine::planetView;

void checkSeparatedLayers() {
    const auto layers = simulation::test::separatedLayers();
    const auto matter = world::makeMatterView(layers, 1, simulation::test::controlLayout).value();
    const auto reference = world::measureSurfaceReference(matter).value();
    const auto mechanics = simulation::gravity::assembleGravityField(matter->fields)
                               .and_then(simulation::gravity::gravityMechanics)
                               .value();
    const view::Source source{matter, {}, mechanics, reference};
    // This geometry fixture has no thermal measurements. Only the camera and matter are needed for visibility.
    view::Projection top{};
    top.fields = matter->fields;
    top.camera = view::makeCamera(source, {.latitudeRadians = std::numbers::pi / 2}, 1.6).value();
    const auto buried = projectMapObserver(source, top, {{0.5, 0.5, 0.875}, {0, 1, 0}});
    require(buried.visibility == MapVisibility::visible && buried.insideMatter &&
                buried.surfaceMeters == world::Vector3Double{0.5, 0.5, 1},
            "an eye inside the upper layer lost its occupied status or surface");
    // Both layers stop before the equatorial plane. There is no radial footprint in this gap.
    const auto gap = projectMapObserver(source, top, {{0.75, 0.5, 0.5}, {0, 1, 0}});
    require(gap.visibility == MapVisibility::noSurface && !gap.insideMatter && !gap.surfaceMeters &&
                !gap.headingRadians,
            "the gap between two layers acquired a marker");
}

void checkEquator(const view::Source& source, double sign) {
    const view::View globe{.longitudeRadians = sign > 0 ? 0.0 : std::numbers::pi, .latitudeRadians = 0};
    const auto front = view::project(source, globe, 1.6).value();
    const auto site = view::pick(source, globe, 1.6, 0.5, 0.5).value();
    const auto eye = world::addVectors(source.reference.centerOfMassMeters, {sign * 1e8, 0, 0});
    for (const double vertical : {-1., 1.}) {
        const auto marker = projectMapObserver(source, front, {eye, {0, 0, vertical}});
        require(marker.visibility == MapVisibility::visible && marker.surfaceMeters == site.positionMeters &&
                    marker.headingRadians && std::abs(*marker.headingRadians) == (vertical > 0 ? 0 : std::numbers::pi),
                std::format("equator {}: wrong central crossing or heading for vertical {}", sign, vertical));
    }
}
} // namespace

void verifyObserverProjection(const engine::planetView::Source& source) {
    checkSeparatedLayers();
    const auto center = source.reference.centerOfMassMeters;
    for (const double sign : {-1., 1.}) {
        checkEquator(source, sign);
        view::View globe{.longitudeRadians = 0, .latitudeRadians = sign * std::numbers::pi / 2};
        const auto front = view::project(source, globe, 1.6).value();
        const auto site = view::pick(source, globe, 1.6, 0.5, 0.5).value();
        const view::Ray observer{world::addVectors(center, {0, 0, sign * 1e12}), {0, 1, 0}};
        const auto marker = projectMapObserver(source, front, observer);
        constexpr double tolerance = 128 * std::numeric_limits<double>::epsilon();
        require(marker.visibility == MapVisibility::visible && !marker.insideMatter &&
                    marker.surfaceMeters == site.positionMeters &&
                    std::hypot(marker.location.horizontal - 0.5, marker.location.vertical - 0.5) <= tolerance &&
                    marker.headingRadians && std::abs(*marker.headingRadians - std::numbers::pi / 2) <= tolerance,
                std::format("pole {}: distant observer disagrees with central surface pick or east heading", sign));
        const auto vertical = projectMapObserver(source, front, {observer.originMeters, {0, 0, -sign}});
        require(vertical.visibility == MapVisibility::visible && !vertical.headingRadians,
                "a vertical look produced an arbitrary heading");
        globe.latitudeRadians *= -1;
        const auto opposite = view::project(source, globe, 1.6).value();
        require(projectMapObserver(source, opposite, observer).visibility == MapVisibility::occluded,
                "observer on the far side is visible through occupied matter");
        require(projectMapObserver(source, front, {center, {0, 1, 0}}).visibility == MapVisibility::unavailable,
                "the mass center acquired a radial direction");
        globe.latitudeRadians = 0;
        globe.zoom = view::maximumZoom;
        const auto enlarged = view::project(source, globe, 1.6).value();
        require(projectMapObserver(source, enlarged, observer).visibility == MapVisibility::outside,
                "a zoomed-out-of-frame observer was pinned to the edge");
    }
}
} // namespace derivean::application::test
