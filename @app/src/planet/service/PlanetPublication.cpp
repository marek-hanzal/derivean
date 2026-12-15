#include "planet/service/PlanetControl.hpp"

#include <utility>

namespace derivean::application {

bool PlanetControl::authorizePresentation(const Frame& frame, bool) {
    return frame && frame == prepared_;
}

std::uint64_t PlanetControl::recordSubmission(Frame frame, bool visible) {
    submitted_ = std::move(frame);
    planetVisible_ = visible;
    return ++submittedFrameNumber_;
}

const PlanetFrame* PlanetControl::presented() const {
    return (planetVisible_ && submitted_ && submitted_->surfaceMap != nullptr) ? submitted_.get() : nullptr;
}

std::optional<std::uint64_t> PlanetControl::presentedFrameNumber() const {
    return presented() ? std::optional{submittedFrameNumber_} : std::nullopt;
}

void PlanetControl::invalidatePresentation() noexcept {
    planetVisible_ = false;
    submitted_.reset();
}

} // namespace derivean::application
