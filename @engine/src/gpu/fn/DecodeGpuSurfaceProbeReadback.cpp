#include "gpu/fn/DecodeGpuSurfaceProbeReadback.hpp"

#include <cstring>
#include <new>
#include <utility>

namespace derivean::engine::gpu {

bool decodeGpuSurfaceProbeReadback(const void* mappedReadback, GpuSurfaceProbeResult& probe) noexcept {
    try {
        auto liquidPatch = std::make_shared_for_overwrite<GpuSurfaceProbeLiquidPatch>();
        const auto* readbackBytes = static_cast<const std::byte*>(mappedReadback);
        std::memcpy(liquidPatch.get(), readbackBytes + sizeof(GpuSurfaceProbeCollisionPayload), sizeof(*liquidPatch));
        auto& payload = static_cast<GpuSurfaceProbeCollisionPayload&>(probe);
        std::memcpy(&payload, mappedReadback, sizeof(payload));
        probe.liquidContactPatch = std::move(liquidPatch);
        return true;
    } catch (const std::bad_alloc&) {
        return false;
    }
}

} // namespace derivean::engine::gpu
