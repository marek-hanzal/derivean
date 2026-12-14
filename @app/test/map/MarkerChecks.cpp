#include "map/MarkerChecks.hpp"
#include "planet/map/fn/MapMarker.hpp"
#include "ui/Player.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <numbers>

namespace derivean::application::test {
void verifyObserverProjection(const engine::planetView::Source& source) {
    namespace view = engine::planetView;
    const auto center = source.reference.centerOfMassMeters;
    for (const double sign : {-1., 1.}) {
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
