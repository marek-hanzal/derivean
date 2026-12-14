#include "planet/service/LocalTerrainControl.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "voxel-render/fn/PrepareFlightTerrain.hpp"
#include <chrono>

namespace derivean::application {
namespace {
using FlightFrame = engine::terrainStream::TerrainFrame;
using Terrain = std::shared_ptr<const render::FlightTerrain>;

std::expected<Terrain, std::string> prepareTerrain(const FlightFrame& frame, const Terrain& previous, bool sameNative) {
    engine::threading::applyCurrentThreadQualityOfService(engine::threading::ThreadQualityOfService::EfficiencyCore);
    auto prepared = render::prepareFlightTerrain(*frame.coverage, frame.visibleRegions,
                                                 sameNative ? nullptr : frame.nativeFrame.get(), previous.get());
    if (!prepared || !sameNative) {
        return prepared;
    }
    // A changed frustum can select other distant regions while retaining the exact same native mesh and atlas.
    auto joined = std::make_shared<render::FlightTerrain>(**prepared);
    joined->native = previous->native;
    return joined;
}
} // namespace

void LocalTerrainControl::prepareFlightAppearance(const FlightFrame& frame) {
    if (!frame || frame == completeFlightSource_ || preparingFlight_.valid() || frame == preparingFlightSource_) {
        return;
    }
    const bool sameWindow = completeFlightSource_ && completeFlightSource_->coverage == frame->coverage &&
                            completeFlightSource_->nativeFrame == frame->nativeFrame;
    if (sameWindow && completeFlightSource_->visibleRegions == frame->visibleRegions) {
        completeFlightSource_ = frame;
        requestError_.clear();
        return;
    }
    preparingFlightSource_ = frame;
    flightStarted_ = std::chrono::steady_clock::now();
    try {
        preparingFlight_ = std::async(std::launch::async, [frame, previous = completeFlightTerrain_, sameWindow] {
            return prepareTerrain(*frame, previous, sameWindow && frame->nativeFrame);
        });
    } catch (const std::exception& failure) {
        requestError_ = failure.what();
    }
}

void LocalTerrainControl::finishFlightAppearance() {
    using namespace std::chrono;
    if (!preparingFlight_.valid() || preparingFlight_.wait_for(seconds(0)) != std::future_status::ready) {
        return;
    }
    try {
        auto prepared = preparingFlight_.get();
        // Reset and run replacement revoke the admitted appearance even if its computation did finish.
        if (!preparingFlightSource_) {
            return;
        }
        if (!prepared) {
            requestError_ = std::move(prepared.error());
            return;
        }
        completeFlightSource_ = std::move(preparingFlightSource_);
        completeFlightTerrain_ = std::move(*prepared);
        complete_ = completeFlightSource_->nativeFrame;
        completeSnapshot_ = completeFlightSource_->snapshot;
        completeAppearance_ = {completeFlightTerrain_->native,
                               duration<double, std::milli>(steady_clock::now() - flightStarted_).count()};
        requestError_.clear();
        clearSelection();
    } catch (const std::exception& failure) {
        if (preparingFlightSource_) {
            requestError_ = failure.what();
        }
    }
}
} // namespace derivean::application
