#include "terrain-stream/fn/SurfaceReuse.hpp"
#include "terrain-stream/service/TerrainStreamState.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include <chrono>
#include <stdexcept>

namespace derivean::engine::terrainStream {

void TerrainStream::State::refine(const terrainDetail::Coverage& coverage, SurfaceSet surface,
                                  std::span<const MissingTile> missing, std::stop_token stop) {
    using Clock = std::chrono::steady_clock;
    // At most one surface tile is under construction. Publish batches, not one full upload per cell.
    auto nextPublication = Clock::now() + std::chrono::milliseconds(16);
    for (const auto& request : missing) {
        if (stop.stop_requested()) {
            return;
        }
        auto built = terrainDetail::buildSurfaceTile(coverage, request.lower, stop);
        if (!built) {
            throw std::runtime_error(built.error());
        }
        const bool admitted = addSurface(surface, std::make_shared<const terrainDetail::SurfaceTile>(std::move(*built)),
                                         request.preferredHits);
        const auto now = Clock::now();
        std::unique_lock lock(mutex);
        if (stop.stop_requested()) {
            return;
        }
        if (!admitted || queued || &request == &missing.back() || now >= nextPublication) {
            lock.unlock();
            auto published = sortedSurface(surface);
            lock.lock();
            if (stop.stop_requested()) {
                return;
            }
            // read() can attach collision while the tile set is being sorted.
            auto next = std::make_shared<TerrainFrame>(*frame);
            next->surface = std::move(published);
            frame = std::move(next);
            nextPublication = now + std::chrono::milliseconds(16);
        }
        if (!admitted || queued) {
            return;
        }
    }
}
} // namespace derivean::engine::terrainStream
