#include "planet/service/LocalTerrainControl.hpp"

#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "voxel-render/fn/PrepareVoxelTerrain.hpp"
#include <chrono>

namespace derivean::application {
namespace {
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
        complete_ = source;
        completeSnapshot_ = requestedSnapshot_;
        completeFlight_ = requestedFlight_;
        completeRegions_ = requestedRegions_;
        completeAppearance_ = std::move(*prepared);
        clearSelection();
    } catch (const std::exception& failure) {
        if (source == observed_) {
            requestError_ = failure.what();
        }
    }
}

} // namespace derivean::application
