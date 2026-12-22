#include "planet/service/PlanetControl.hpp"

#include <utility>

namespace derivean::application {

bool PlanetControl::authorizePresentation(const Frame& frame, bool) {
    return frame && frame == presentation_.prepared;
}

std::uint64_t PlanetControl::recordSubmission(Frame frame, bool visible) {
    presentation_.submitted = std::move(frame);
    presentation_.planetVisible = visible;
    return ++presentation_.submittedFrameNumber;
}

const PlanetFrame* PlanetControl::presented() const {
    return (presentation_.planetVisible && presentation_.submitted && presentation_.submitted->surfaceMap != nullptr)
               ? presentation_.submitted.get()
               : nullptr;
}

std::optional<std::uint64_t> PlanetControl::presentedFrameNumber() const {
    return presented() ? std::optional{presentation_.submittedFrameNumber} : std::nullopt;
}

void PlanetControl::invalidatePresentation() noexcept {
    presentation_.planetVisible = false;
    presentation_.submitted.reset();
}

} // namespace derivean::application
