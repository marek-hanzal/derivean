#pragma once

#include "planet/schema/PlanetFrame.hpp"

#include <cstdint>
#include <memory>
#include <optional>

namespace derivean::application {

struct PlanetPresentationState {
    std::shared_ptr<const PlanetFrame> prepared;
    std::shared_ptr<const PlanetFrame> submitted;
    std::shared_ptr<const engine::planetRun::Snapshot> cachedSelectionSnapshot;
    std::optional<engine::planetView::Selection> cachedSelection;
    std::optional<engine::planetView::Reading> cachedSelectionReading;
    bool cachedSelectionUsedFullRelief = false;
    bool cachedSelectionHadLiveFlow = false;
    std::uint64_t cachedSelectionLiveReliefRevision = 0U;
    bool planetVisible = false;
    std::uint64_t submittedFrameNumber = 0U;
};

} // namespace derivean::application
