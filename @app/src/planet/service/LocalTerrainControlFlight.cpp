#include "camera/fn/FlightProjection.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/service/LocalTerrainControl.hpp"
#include "terrain-selection/fn/Visibility.hpp"
#include "voxel-stream/fn/RegionCoordinates.hpp"
#include <algorithm>

namespace derivean::application {
namespace {
bool samePose(const engine::camera::FlightView& first, const engine::camera::FlightView& second) {
    return first.eyeMeters == second.eyeMeters && first.forward == second.forward && first.right == second.right;
}

bool advancesSameView(const LocalTerrainFrame& current, const engine::camera::FlightView& submitted) {
    if (!current.flight || !current.flightTerrain || !current.flightSource ||
        current.flight->revision.runIdentity != submitted.revision.runIdentity ||
        current.flight->revision.revision <= submitted.revision.revision) {
        return false;
    }
    // A newer physical image is usable only with the exact submitted projection. Speed is a control.
    auto view = *current.flight;
    view.revision = submitted.revision;
    view.speedMetersPerSecond = submitted.speedMetersPerSecond;
    return view == submitted;
}

double coveredTangent(const engine::camera::FlightView& view, engine::camera::FlightViewport destination) {
    const auto aspect = [](engine::camera::FlightViewport area) {
        return static_cast<double>(area.widthPixels) / area.heightPixels;
    };
    return view.tangentHalfVertical * std::min(1.0, aspect(view.viewport) / aspect(destination));
}

bool coversMotion(const engine::terrainStream::TerrainFrame& frame, const engine::camera::FlightView& requested) {
    if (frame.view == requested) {
        return true;
    }
    if (frame.view.viewport != requested.viewport || frame.view.revision != requested.revision ||
        engine::voxelStream::regionContaining(frame.view.eyeMeters) !=
            engine::voxelStream::regionContaining(requested.eyeMeters)) {
        return false;
    }
    const auto frustum = engine::terrainDetail::visibility(requested);
    if (!frustum) {
        return false;
    }
    // A small camera move can immediately use the current exterior only if no omitted patch enters view.
    const auto& regions = frame.coverage->regions;
    auto selected = frame.visibleRegions.begin();
    for (std::size_t index = 0; index < regions.size(); ++index) {
        if (selected != frame.visibleRegions.end() && *selected == index) {
            ++selected;
        } else if (engine::terrainDetail::visible(*frustum, regions[index]->bounds)) {
            return false;
        }
    }
    return true;
}
} // namespace

LocalTerrainControl::Result LocalTerrainControl::restoreFlight(const Frame& image) {
    const auto& submitted = image && image->fullFlight ? image->fullFlight : image;
    if (!submitted || !submitted->flight || !submitted->flightTerrain || !submitted->flightSource || !flight_ ||
        submitted->selectionIdentity != selectionIdentity_ ||
        submitted->flight->revision.runIdentity != flight_->revision.runIdentity) {
        return std::unexpected("Wait for a complete flight image from this visit.");
    }
    // A move after returning can make a previously rejected pose eligible again.
    // Revoke both the abandoned build and its stream input, leaving the submitted image intact.
    const bool abandoned = preparingFlightSource_ && !samePose(preparingFlightSource_->view, *submitted->flight);
    if (abandoned) {
        preparingFlightSource_.reset();
        requestError_.clear();
    }
    // A newer physical revision admitted at this camera must survive repeated trips to the map.
    if (flightStream_ && (abandoned || !samePose(*flight_, *submitted->flight))) {
        flightStream_->reset();
    }
    // Keep an already finished step at this camera, or restore the submitted image as a unit.
    const auto& retained = frame_ && advancesSameView(*frame_, *submitted->flight) ? frame_ : submitted;
    flight_ = submitted->flight;
    completeFlightSource_ = retained->flightSource;
    completeFlightTerrain_ = retained->flightTerrain;
    completeSnapshot_ = retained->snapshot;
    complete_ = retained->terrain;
    completeAppearance_ = {retained->appearance, retained->appearanceMilliseconds};
    coveredFlight_ = retained->flight;
    selection_ = retained->selection;
    reading_ = retained->reading;
    selectionChanged_ = false;
    frame_ = retained;
    return {};
}

LocalTerrainControl::Result LocalTerrainControl::changeFlight(const Snapshot& snapshot, SDL_Rect viewport,
                                                              const engine::camera::FlightState& flight) {
    if (viewport.x < 0 || viewport.y < 0 || viewport.w <= 0 || viewport.h <= 0) {
        return std::unexpected("Flight needs a valid drawable viewport.");
    }
    const auto view =
        engine::camera::projectFlight(flight, engine::planetRun::describeRevision(*snapshot),
                                      {static_cast<std::uint32_t>(viewport.x), static_cast<std::uint32_t>(viewport.y),
                                       static_cast<std::uint32_t>(viewport.w), static_cast<std::uint32_t>(viewport.h)});
    if (!view) {
        return std::unexpected(view.error());
    }
    if (!flightStream_) {
        try {
            flightStream_.emplace();
        } catch (const std::exception& failure) {
            return std::unexpected(failure.what());
        }
    }
    if (auto result = flightStream_->request(snapshot, *view); !result) {
        return result;
    }
    flight_ = *view;
    requestedSnapshot_ = snapshot;
    // Resolve a completed job against this input, including a return to the still-covered eye.
    finishAppearance();
    const auto status = flightStream_->read();
    prepareFlightAppearance(status.frame);
    flightPending_ = status.pending || completeFlightSource_ != status.frame;
    if (!status.error.empty()) {
        return std::unexpected(status.error);
    }
    return {};
}

bool LocalTerrainControl::retainFlightOver(const FlightFrame& candidate) const {
    if (!completeFlightSource_ || !flight_) {
        return false;
    }
    // A physical commit cannot make an abandoned camera current again. Hold the entire previous
    // image on return, but allow a completed step at that pose even if a newer step is pending.
    const bool returned = coveredFlight_ && samePose(*coveredFlight_, *flight_);
    if (returned) {
        // Even a newer step can carry an abandoned resize. Its crop must cover every retained ray.
        if (!samePose(candidate->view, *flight_) ||
            coveredTangent(candidate->view, flight_->viewport) < coveredTangent(*coveredFlight_, flight_->viewport)) {
            return true;
        }
    }
    if (candidate->snapshot != completeSnapshot_) {
        return false;
    }
    const auto& current = *completeFlightSource_;
    if (completeSnapshot_ != requestedSnapshot_) {
        // A later physical commit does not validate an unsubmitted resize of the same older image.
        const bool keepNative =
            current.nativeFrame && (!candidate->nativeFrame || current.view.viewport == flight_->viewport);
        return returned && (candidate->view.viewport != flight_->viewport || keepNative);
    }
    // presentedFlight crops the retained frustum across a resize before exposing any new rays.
    if (candidate->view != *flight_ && (returned || coversMotion(current, *flight_))) {
        return true;
    }
    // Never trade matching collision and walls for an intermediate coarse copy of the same view.
    return current.nativeFrame && !candidate->nativeFrame && !candidate->nativeRegions.empty() &&
           current.visibleRegions == candidate->visibleRegions &&
           std::ranges::is_permutation(current.nativeRegions, candidate->nativeRegions) &&
           current.view.eyeMeters == candidate->view.eyeMeters && current.view.forward == candidate->view.forward;
}

engine::camera::FlightView LocalTerrainControl::presentedFlight() {
    if (coversMotion(*completeFlightSource_, *flight_)) {
        coveredFlight_ = *flight_;
    } else if (!coveredFlight_ || !frame_ || frame_->flightTerrain != completeFlightTerrain_) {
        coveredFlight_ = completeFlightSource_->view;
    }
    // Always crop from the last covered projection so consecutive resizes do not accumulate a narrower view.
    auto view = *coveredFlight_;
    // Speed belongs to the controls even while motion retains an earlier image.
    // Taking it from the coverage job could restore a discarded wheel event on the next Tab.
    view.speedMetersPerSecond = flight_->speedMetersPerSecond;
    if (view.viewport != flight_->viewport) {
        // Until the wider frustum has been selected, show only rays inside the retained coverage.
        view.tangentHalfVertical = coveredTangent(view, flight_->viewport);
        view.viewport = flight_->viewport;
    }
    return view;
}
} // namespace derivean::application
