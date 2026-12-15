#include "planet/service/PlanetControl.hpp"

namespace derivean::application {
bool PlanetControl::canPresent(const Frame& frame) const {
    if (!frame || frame != prepared_) {
        return false;
    }
    return !surfaceFlight_ || !surfaceFlight_->arrival ||
           (frame->localTerrain == surfaceFlight_->arrival && frame->status.snapshot == read().snapshot);
}

std::optional<std::uint64_t> PlanetControl::publish(Frame frame, bool visible) {
    if (!canPresent(frame)) {
        if (frame && frame == prepared_) {
            rejectSurfaceFlight("The planet changed before the destination could be shown.");
        }
        return std::nullopt;
    }
    if (surfaceFlight_ && surfaceFlight_->arrival) {
        if (!visible) {
            rejectSurfaceFlight("The destination was hidden.");
            return std::nullopt;
        }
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
