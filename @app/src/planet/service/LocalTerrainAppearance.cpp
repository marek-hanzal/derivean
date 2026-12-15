#include "planet/service/LocalTerrainControl.hpp"

#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-render/fn/PrepareVoxelTerrain.hpp"
#include <algorithm>
#include <chrono>

namespace derivean::application {
namespace {
bool containsFace(const engine::voxelStream::Frame& frame, const engine::voxelCollision::CollisionContact& selection) {
    return std::ranges::any_of(frame.regions, [&](const auto& region) {
        const auto& geometry = *region.product->geometry;
        if (!engine::voxelGrid::containsVoxel(geometry.box, selection.voxel)) {
            return false;
        }
        const auto* voxel = engine::voxelGrid::findVoxel(geometry, selection.voxel);
        return voxel && engine::voxelGrid::hasFace(*voxel, selection.face);
    });
}

std::expected<LocalTerrainAppearance, std::string> prepareAppearance(const engine::voxelStream::Frame& frame) {
    using namespace std::chrono;
    engine::threading::applyCurrentThreadQualityOfService(engine::threading::ThreadQualityOfService::EfficiencyCore);
    const auto started = steady_clock::now();
    if (!frame.source.material) {
        return std::unexpected("Local terrain has no committed material column.");
    }
    std::vector<engine::voxelGrid::GeometryView> regions;
    regions.reserve(frame.regions.size());
    for (const auto& region : frame.regions) {
        if (!region.product || !region.product->geometry) {
            return std::unexpected("Local terrain appearance requires every region.");
        }
        regions.push_back(region.product->geometry);
    }
    auto terrain = render::prepareVoxelTerrain(regions, *frame.source.material);
    if (!terrain) {
        return std::unexpected(terrain.error());
    }
    return LocalTerrainAppearance{std::move(*terrain),
                                  duration<double, std::milli>(steady_clock::now() - started).count()};
}
} // namespace

void LocalTerrainControl::startAppearance() {
    if (!observed_ || !observed_->collision || observed_ == complete_ || preparingAppearance_.valid() ||
        !requestError_.empty()) {
        return;
    }
    appearanceSource_ = observed_;
    try {
        preparingAppearance_ = std::async(std::launch::async, [source = appearanceSource_] {
            return prepareAppearance(*source);
        });
    } catch (const std::exception& failure) {
        appearanceSource_.reset();
        requestError_ = failure.what();
    }
}

void LocalTerrainControl::finishAppearance() {
    finishFlightAppearance();
    if (!preparingAppearance_.valid() ||
        preparingAppearance_.wait_for(std::chrono::seconds(0)) != std::future_status::ready) {
        return;
    }
    const auto source = std::exchange(appearanceSource_, {});
    try {
        auto prepared = preparingAppearance_.get();
        if (source != observed_) {
            return;
        }
        if (!prepared) {
            requestError_ = std::move(prepared.error());
            return;
        }
        // Resizing the inspector can replace the region window while the picked face stays in it.
        // Snapshot identity binds the run, revision and the full physical reading at that original hit.
        if (completeSnapshot_ != requestedSnapshot_ || (selection_ && !containsFace(*source, *selection_))) {
            clearSelection();
        }
        complete_ = source;
        completeSnapshot_ = requestedSnapshot_;
        completeRegions_ = requestedRegions_;
        completeAppearance_ = std::move(*prepared);
    } catch (const std::exception& failure) {
        if (source == observed_) {
            requestError_ = failure.what();
        }
    }
}

} // namespace derivean::application
