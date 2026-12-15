#include "planet/service/PlanetControl.hpp"

namespace derivean::application {

PlanetControl::Result PlanetControl::play() {
    engine::planetRun::Configuration defaults{};
    auto started = start(defaults);
    if (started) {
        // Opening orbital viewpoint frames the sunlit hemisphere and hot-vs-cooler thermal contrast cleanly.
        view_ = engine::planetView::setViewSphericalAngles(view_, 0.55, 0.28);
        view_.zoom = 1.0;
        view_.layer = engine::planetView::Layer::natural;
        view_.daylight = true;
    }
    return started;
}

} // namespace derivean::application
