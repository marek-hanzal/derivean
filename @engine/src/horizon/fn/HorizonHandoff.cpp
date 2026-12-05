#include "horizon/fn/HorizonHandoff.hpp"

#include <algorithm>

namespace derivean {

HorizonInnerClipBox computeHorizonInnerClipBox(const Frame& frame) noexcept {
    struct Box2 {
        double minX{1e9}, maxX{-1e9}, minZ{1e9}, maxZ{-1e9};
        [[nodiscard]] bool valid() const noexcept { return minX < maxX && minZ < maxZ; }
    };
    const auto holds = [](const Box2& outer, const Box2& inner) noexcept {
        return outer.minX <= inner.minX && outer.minZ <= inner.minZ &&
               outer.maxX >= inner.maxX && outer.maxZ >= inner.maxZ;
    };

    const double maxMinX = frame.eye[0] - HorizonHandoffHalfExtentM;
    const double maxMaxX = frame.eye[0] + HorizonHandoffHalfExtentM;
    const double maxMinZ = frame.eye[2] - HorizonHandoffHalfExtentM;
    const double maxMaxZ = frame.eye[2] + HorizonHandoffHalfExtentM;
    const auto clampToHandoff = [&](Box2 b) noexcept {
        b.minX = std::max(b.minX, maxMinX);
        b.maxX = std::min(b.maxX, maxMaxX);
        b.minZ = std::max(b.minZ, maxMinZ);
        b.maxZ = std::min(b.maxZ, maxMaxZ);
        return b;
    };

    Box2 settled{};
    if (frame.voxelBox) {
        Box2 b{frame.voxelBox->min[0], frame.voxelBox->max[0], frame.voxelBox->min[2], frame.voxelBox->max[2]};
        b = clampToHandoff(b);
        if (b.valid()) settled = b;
    }
    for (const auto& lv : frame.cubeLevels) {
        if (lv.level < FinestCubes || lv.level > CoarsestCubes || !lv.box) continue;
        Box2 b{lv.box->min[0], lv.box->max[0], lv.box->min[2], lv.box->max[2]};
        b = clampToHandoff(b);
        if (!b.valid()) continue;
        if (!settled.valid() || holds(b, settled)) {
            settled = b;
        }
    }
    if (!settled.valid()) {
        return {};
    }
    // Inset slightly so a narrow overlap band seals any seam while reversed-Z depth bias lets settled cubes win.
    const double span = std::min(settled.maxX - settled.minX, settled.maxZ - settled.minZ);
    const double inset = std::min(2.0, span * 0.05);
    return {
        settled.minX + inset,
        settled.minZ + inset,
        settled.maxX - inset,
        settled.maxZ - inset,
    };
}

} // namespace derivean
