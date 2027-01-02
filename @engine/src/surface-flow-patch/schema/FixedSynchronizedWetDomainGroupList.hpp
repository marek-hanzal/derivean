#pragma once

#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"

#include <array>
#include <cstddef>
#include <span>

namespace derivean::engine::surfaceFlowPatch {

// Stack-allocated synchronized wet tile group for one canonical domain (at most 9 tiles) with zero heap allocations.
struct FixedSynchronizedWetDomainGroup {
    static constexpr std::size_t maximumTilesPerDomain = 9U;

    std::array<LocalSurfaceFlowPatch*, maximumTilesPerDomain> tiles{};
    std::size_t count = 0U;

    [[nodiscard]] bool empty() const noexcept {
        return count == 0U;
    }

    [[nodiscard]] std::span<LocalSurfaceFlowPatch* const> span() const noexcept {
        return std::span<LocalSurfaceFlowPatch* const>(tiles.data(), count);
    }
};

// Stack-allocated list of synchronized canonical wet domains overlapping a 3 x 3 Moore neighborhood.
struct FixedSynchronizedWetDomainGroupList {
    static constexpr std::size_t maximumDomainGroups = 9U;

    std::array<FixedSynchronizedWetDomainGroup, maximumDomainGroups> groups{};
    std::size_t groupCount = 0U;

    [[nodiscard]] bool empty() const noexcept {
        return groupCount == 0U;
    }

    [[nodiscard]] std::span<const FixedSynchronizedWetDomainGroup> span() const noexcept {
        return std::span<const FixedSynchronizedWetDomainGroup>(groups.data(), groupCount);
    }
};

} // namespace derivean::engine::surfaceFlowPatch
