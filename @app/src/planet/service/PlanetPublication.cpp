#include "planet/service/PlanetControl.hpp"

namespace derivean::application {
bool PlanetControl::authorizePresentation(const Frame& frame, bool visible) {
    if (!frame || frame != prepared_) {
        return false;
    }
    if (surfaceFlight_ && surfaceFlight_->arrival) {
        if (!visible || frame->localTerrain != surfaceFlight_->arrival || frame->status.snapshot != read().snapshot) {
            rejectSurfaceFlight("The destination is hidden or the planet has changed.");
            return false;
        }
    }
    return true;
}

std::uint64_t PlanetControl::recordSubmission(Frame frame, bool visible) {
    // No desktop command can run during submission. A later physical commit belongs to the next frame.
    if (surfaceFlight_ && surfaceFlight_->arrival) {
        finishSurfaceFlight();
    }
    localTerrain_.discardFlightPick();
    map_.returningCamera.reset();
    submitted_ = std::move(frame);
    planetVisible_ = visible;
    return ++submittedFrameNumber_;
}

const PlanetFrame* PlanetControl::presented() const {
    return planetVisible_ ? submitted_.get() : nullptr;
}

std::optional<std::uint64_t> PlanetControl::presentedFrameNumber() const {
    return presented() ? std::optional{submittedFrameNumber_} : std::nullopt;
}
} // namespace derivean::application
