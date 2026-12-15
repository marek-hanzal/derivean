#include "planet/service/PlanetControl.hpp"
#include <cmath>

namespace derivean::application {
PlanetControl::Result PlanetControl::play() {
    auto started = start({});
    if (started) {
        // The opening shot looks across the lit surface from the globe center in direction (1, 2, -4).
        view_.longitudeRadians = std::atan2(2.0, 1.0);
        view_.latitudeRadians = std::atan2(-4.0, std::sqrt(5.0));
        playPending_ = true;
    }
    return started;
}

PlanetControl::Result PlanetControl::enterPlayerFlight() {
    if (mapActive() || localTerrainActive()) {
        return std::unexpected("Return to the globe to start a flight.");
    }
    if (!playPending_ && (!presented() || !matchesLayout(*presented()))) {
        return std::unexpected("Wait for the globe to appear.");
    }
    if (!view_.selection) {
        // Play has no submitted globe. Fly on an existing globe must sample the image the player saw.
        if (playPending_) {
            const auto snapshot = read().snapshot;
            if (!snapshot) {
                return std::unexpected("Wait for the planet to appear.");
            }
            auto selection = engine::planetView::pick(planetSource(*snapshot), view_, aspectRatio(), 0.5, 0.5);
            if (!selection) {
                return std::unexpected(selection.error());
            }
            auto view = view_;
            view.selection = *selection;
            if (auto selected = setView(std::move(view), snapshot); !selected) {
                return selected;
            }
        } else if (auto selected = pick(0.5, 0.5); !selected) {
            return selected;
        }
    }
    return enterFlight(FlightAim::horizon);
}
} // namespace derivean::application
