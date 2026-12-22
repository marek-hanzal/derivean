#pragma once

#include "surface-flow-patch/schema/PreparedSurfaceFlowDomain.hpp"

namespace derivean::engine::surfaceFlowPatch {

[[nodiscard]] inline bool preparedDomainHasActiveMobileTile(const PreparedSurfaceFlowDomain& domain) noexcept {
    for (const auto& tile : domain.tiles) {
        if (tile.hasActiveMobileFlow) {
            return true;
        }
    }
    return false;
}

[[nodiscard]] inline double readPreparedDomainElapsedSeconds(const PreparedSurfaceFlowDomain& domain) noexcept {
    for (const auto& tile : domain.tiles) {
        if (tile.hasActiveMobileFlow) {
            return tile.localElapsedSeconds;
        }
    }
    return domain.tiles.empty() ? 0.0 : domain.tiles.front().localElapsedSeconds;
}

} // namespace derivean::engine::surfaceFlowPatch
