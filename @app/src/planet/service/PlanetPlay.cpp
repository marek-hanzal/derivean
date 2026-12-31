#include "planet/service/PlanetControl.hpp"

namespace derivean::application {

PlanetControl::Result PlanetControl::play() {
    engine::planetRun::Configuration defaults{};
    auto started = start(defaults);
    if (started) {
        // Opening orbital viewpoint frames the sunlit hemisphere with natural surface and contours active by default.
        viewport_.view = engine::planetView::setViewSphericalAngles(viewport_.view, 0.55, 0.28);
        viewport_.view.zoom = 1.0;
        viewport_.view.layer = engine::planetView::Layer::natural;
        viewport_.view.showContours = true;
        viewport_.view.daylight = true;
    }
    return started;
}

} // namespace derivean::application
