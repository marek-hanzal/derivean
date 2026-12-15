#include "planet/service/LocalTerrainControl.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "voxel-render/fn/PrepareFlightTerrain.hpp"
#include <algorithm>
#include <chrono>
#include <stdexcept>

namespace derivean::application {
LocalTerrainControl::LocalTerrainControl(FlightBuilder build, CoverageBuilder coverage)
    : buildFlight_(std::move(build)) {
    if (!buildFlight_) {
        throw std::invalid_argument("Flight terrain requires an appearance builder.");
    }
    if (coverage) {
        flightStream_.emplace(std::move(coverage));
    }
}

void LocalTerrainControl::prepareFlightAppearance(const FlightFrame& frame) {
    if (!frame || frame == completeFlightSource_ || preparingFlight_.valid() || retainFlightOver(frame)) {
        return;
    }
    // A consumed future leaves its input here only after failure. Retry once without requiring
    // motion or a new clock tick. Persistent errors remain observable without a busy rebuild loop.
    const bool retry = frame == preparingFlightSource_;
    if (retry && retryingFlight_) {
        return;
    }
    const bool sameWindow = completeFlightSource_ && completeFlightSource_->coverage == frame->coverage &&
                            completeFlightSource_->nativeFrame == frame->nativeFrame;
    if (sameWindow && completeFlightSource_->visibleRegions == frame->visibleRegions &&
        completeFlightSource_->surface->tiles == frame->surface->tiles) {
        completeFlightSource_ = frame;
        preparingFlightSource_.reset();
        requestError_.clear();
        return;
    }
    retryingFlight_ = retry;
    if (!retry) {
        requestError_.clear();
    }
    preparingFlightSource_ = frame;
    flightStarted_ = std::chrono::steady_clock::now();
    try {
        preparingFlight_ = std::async(std::launch::async, [frame, previous = completeFlightTerrain_,
                                                           build = buildFlight_] {
            engine::threading::applyCurrentThreadQualityOfService(engine::threading::ThreadQualityOfService::Utility);
            // Page exclusions and native walls must come from the same complete window, including on a cache hit.
            return build(*frame->coverage, frame->visibleRegions, frame->nativeFrame.get(), previous.get(),
                         frame->surface->tiles);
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
        if (retainFlightOver(preparingFlightSource_)) {
            preparingFlightSource_.reset();
            return;
        }
        if (!prepared || !*prepared) {
            requestError_ = !prepared && !prepared.error().empty()
                                ? std::move(prepared.error())
                                : "Flight appearance preparation returned no terrain.";
            return;
        }
        const bool sameSelectionWindow =
            completeFlightSource_ && completeSnapshot_ == preparingFlightSource_->snapshot && complete_ &&
            preparingFlightSource_->nativeFrame &&
            std::ranges::is_permutation(completeFlightSource_->nativeRegions, preparingFlightSource_->nativeRegions);
        completeFlightSource_ = std::move(preparingFlightSource_);
        completeFlightTerrain_ = std::move(*prepared);
        complete_ = completeFlightSource_->nativeFrame;
        completeSnapshot_ = completeFlightSource_->snapshot;
        completeAppearance_ = {completeFlightTerrain_->native,
                               duration<double, std::milli>(steady_clock::now() - flightStarted_).count()};
        requestError_.clear();
        if (!sameSelectionWindow) {
            clearSelection();
        }
    } catch (const std::exception& failure) {
        if (preparingFlightSource_ && !retainFlightOver(preparingFlightSource_)) {
            requestError_ = failure.what();
        } else {
            preparingFlightSource_.reset();
        }
    }
}
} // namespace derivean::application
