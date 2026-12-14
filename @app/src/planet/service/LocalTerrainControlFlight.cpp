#include "camera/fn/FlightProjection.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/service/LocalTerrainControl.hpp"
#include <algorithm>

namespace derivean::application {
LocalTerrainControl::Result LocalTerrainControl::changeFlight(const Snapshot& snapshot, SDL_Rect viewport,
                                                              const engine::camera::FlightState& flight) {
    if (viewport.x < 0 || viewport.y < 0 || viewport.w <= 0 || viewport.h <= 0) {
        return std::unexpected("Flight needs a valid drawable viewport.");
    }
    const auto view =
        engine::camera::projectFlight(flight, engine::planetRun::describeRevision(*snapshot),
                                      {static_cast<std::uint32_t>(viewport.x), static_cast<std::uint32_t>(viewport.y),
                                       static_cast<std::uint32_t>(viewport.w), static_cast<std::uint32_t>(viewport.h)});
    if (!view) {
        return std::unexpected(view.error());
    }
    if (!flightStream_) {
        try {
            flightStream_.emplace();
        } catch (const std::exception& failure) {
            return std::unexpected(failure.what());
        }
    }
    if (auto result = flightStream_->request(snapshot, *view); !result) {
        return result;
    }
    flight_ = *view;
    requestedSnapshot_ = snapshot;
    const auto status = flightStream_->read();
    prepareFlightAppearance(status.frame);
    flightPending_ = status.pending || completeFlightSource_ != status.frame;
    if (!status.error.empty()) {
        return std::unexpected(status.error);
    }
    return {};
}

engine::camera::FlightView LocalTerrainControl::presentedFlight() const {
    auto view = completeFlightSource_->view;
    if (view.viewport != flight_->viewport) {
        // Until the wider frustum has been selected, show only rays inside the retained coverage.
        const auto aspect = [](engine::camera::FlightViewport viewport) {
            return static_cast<double>(viewport.widthPixels) / viewport.heightPixels;
        };
        view.tangentHalfVertical *= std::min(1.0, aspect(view.viewport) / aspect(flight_->viewport));
        view.viewport = flight_->viewport;
    }
    return view;
}
} // namespace derivean::application
