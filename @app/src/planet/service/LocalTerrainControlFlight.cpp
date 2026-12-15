#include "camera/fn/FlightProjection.hpp"
#include "camera/fn/SameFlightPose.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/service/LocalTerrainControl.hpp"
#include "terrain-selection/fn/Visibility.hpp"
#include "voxel-stream/fn/RegionCoordinates.hpp"
#include <algorithm>

namespace derivean::application {
namespace {
using engine::camera::FlightView;

// Geometry depends on the run, physical snapshot and viewing frustum. Speed belongs to the controls.
bool sameCamera(const FlightView& first, const FlightView& second) {
    return first.viewport == second.viewport && engine::camera::sameFlightPose(first, second);
}

// The source certifies the retained pose before any number of drawable crops.
FlightView coveredView(const LocalTerrainFrame& image) {
    auto view = *image.flight;
    view.viewport = image.flightSource->view.viewport;
    view.tangentHalfVertical = image.flightSource->view.tangentHalfVertical;
    return view;
}

bool advances(const FlightView& candidate, const LocalTerrainFrame& image) {
    return sameCamera(candidate, coveredView(image)) && candidate.revision.revision > image.flight->revision.revision;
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

void LocalTerrainControl::keepSubmitted(const Frame& submitted) {
    // Preserve completed physical progress at the displayed camera, even during another commit.
    if (!frame_ || !frame_->flightSource || !advances(coveredView(*frame_), *submitted)) {
        const auto& picked = pendingFlightPick_;
        frame_ = picked && picked->flight == submitted->flight && picked->terrain == submitted->terrain &&
                         picked->snapshot == submitted->snapshot && picked->selectionIdentity == selectionIdentity_
                     ? picked
                     : submitted;
    }
    completeFlightSource_ = frame_->flightSource;
    completeFlightTerrain_ = frame_->flightTerrain;
    completeSnapshot_ = frame_->snapshot;
    complete_ = frame_->terrain;
    completeAppearance_ = {frame_->appearance, frame_->appearanceMilliseconds};
    selection_ = frame_->selection;
    reading_ = frame_->reading;
    selectionChanged_ = false;
}

LocalTerrainControl::Result LocalTerrainControl::restoreFlight(const Frame& image) {
    const auto& submitted = image && image->fullFlight ? image->fullFlight : image;
    if (!submitted || !submitted->flightSource || !flight_ || submitted->selectionIdentity != selectionIdentity_ ||
        submitted->snapshot->runIdentity != flight_->revision.runIdentity) {
        return std::unexpected("Wait for a complete flight image from this visit.");
    }
    flightStream_->retainPose(*submitted->flight);
    flight_ = submitted->flight;
    keepSubmitted(submitted);
    return {};
}

LocalTerrainControl::Result LocalTerrainControl::changeFlight(const Snapshot& snapshot, SDL_Rect viewport,
                                                              const engine::camera::FlightState& flight,
                                                              const Frame& submitted) {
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
    // A changed target supersedes an unsubmitted move. Use the actual image as the fallback
    // without inferring a reversal from floating point eye coordinates.
    const auto& image = submitted && submitted->fullFlight ? submitted->fullFlight : submitted;
    if (image && image->flightSource && image->selectionIdentity == selectionIdentity_ &&
        image->snapshot->runIdentity == snapshot->runIdentity && flight_ &&
        !engine::camera::sameFlightPose(*flight_, *view)) {
        keepSubmitted(image);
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

bool LocalTerrainControl::acceptFlight(const FlightFrame& candidate) const {
    if (!candidate || !flight_) {
        return false;
    }
    // A worker can finish after movement, a resize, Tab or a physics step. Only the requested
    // camera and a newer physical sample at the retained camera are useful.
    if (!sameCamera(candidate->view, *flight_) &&
        !(frame_ && frame_->flightSource && advances(candidate->view, *frame_))) {
        return false;
    }
    // Keep an existing native window at the same location until its replacement has collision.
    return !complete_ || candidate->snapshot != completeSnapshot_ || candidate->nativeFrame ||
           candidate->nativeRegions.empty() ||
           (!engine::camera::sameFlightPose(*frame_->flight, candidate->view) &&
            !coversMotion(*completeFlightSource_, candidate->view));
}

FlightView LocalTerrainControl::presentedFlight() const {
    const auto& source = *completeFlightSource_;
    auto view = source.view;
    if (coversMotion(source, *flight_)) {
        view = *flight_;
    } else if (frame_ && frame_->flightSource == completeFlightSource_) {
        view = coveredView(*frame_);
    }
    view.speedMetersPerSecond = flight_->speedMetersPerSecond;
    view.tangentHalfVertical = coveredTangent(view, flight_->viewport);
    view.viewport = flight_->viewport;
    return view;
}
} // namespace derivean::application
