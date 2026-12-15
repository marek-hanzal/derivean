#include "camera/fn/FlightProjection.hpp"
#include "camera/fn/SameFlightPose.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/service/LocalTerrainControl.hpp"
#include "terrain-selection/fn/Visibility.hpp"
#include "voxel-stream/fn/RegionCoordinates.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <limits>

namespace derivean::application {
namespace {
bool advancesSameView(const LocalTerrainFrame& current, const engine::camera::FlightView& submitted) {
    if (!current.flight || !current.flightTerrain || !current.flightSource ||
        current.flightSource->view.viewport != submitted.viewport ||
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

// A radial round trip recomputes the radius even when the outward vector stays fixed.
// Budget one subtraction, five dot operations, sqrt, reciprocal, normalization, rise,
// scale and translation per component per step. See docs/voxel-view.md.
bool returnsToPose(const engine::camera::FlightView& submitted, const engine::camera::FlightView& previous,
                   const engine::camera::FlightView& requested) {
    if (submitted.revision.runIdentity != requested.revision.runIdentity || submitted.forward != requested.forward ||
        submitted.right != requested.right) {
        return false;
    }
    constexpr double unitRoundoff = std::numeric_limits<double>::epsilon() / 2;
    constexpr double accumulated = 2 * 12 * unitRoundoff;
    constexpr double relativeError = accumulated / (1 - accumulated);
    const auto scaleSquared = std::max({world::computeVectorLengthSquared(submitted.eyeMeters),
                                        world::computeVectorLengthSquared(previous.eyeMeters),
                                        world::computeVectorLengthSquared(requested.eyeMeters)});
    const auto difference = world::subtractVectors(submitted.eyeMeters, requested.eyeMeters);
    return world::computeVectorLengthSquared(difference) <= relativeError * relativeError * scaleSquared;
}

// A draw can be skipped after preparing a distant move. When reversing it, the submitted
// window still owns the original terrain and pick. A round trip off axis may round the
// eye differently, so also recognize a return from outside to proven coverage.
bool returnsToImage(const LocalTerrainFrame& image, const engine::camera::FlightView& previous,
                    const engine::camera::FlightView& next) {
    if (!image.flight || !image.flightSource || engine::camera::sameFlightPose(previous, next) ||
        engine::camera::sameFlightPose(previous, *image.flight)) {
        return false;
    }
    return returnsToPose(*image.flight, previous, next) ||
           (coversMotion(*image.flightSource, next) && !coversMotion(*image.flightSource, previous));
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
    if (preparingFlightSource_ && !engine::camera::sameFlightPose(preparingFlightSource_->view, *submitted->flight)) {
        preparingFlightSource_.reset();
        requestError_.clear();
    }
    if (flightStream_) {
        flightStream_->retainPose(*submitted->flight);
    }
    // A later click or miss on this exact image is the authoritative inspector state.
    // Reuse the immutable response only while restoring its own snapshot and drawn window.
    const auto& picked = pendingFlightPick_;
    const bool sameImage = picked && picked->selectionIdentity == submitted->selectionIdentity &&
                           picked->snapshot == submitted->snapshot && picked->flight == submitted->flight &&
                           picked->terrain == submitted->terrain && picked->flightTerrain == submitted->flightTerrain;
    const auto& restored = sameImage ? picked : submitted;
    // The submitted pose may have moved inside coverage. Only the displayed viewport
    // and tangent can have been cropped. Compare newer work against the full request.
    flight_ = submitted->flight;
    flight_->tangentHalfVertical = submitted->flightSource->view.tangentHalfVertical;
    const auto& retained = frame_ && advancesSameView(*frame_, *flight_) ? frame_ : restored;
    completeFlightSource_ = retained->flightSource;
    completeFlightTerrain_ = retained->flightTerrain;
    completeSnapshot_ = retained->snapshot;
    complete_ = retained->terrain;
    completeAppearance_ = {retained->appearance, retained->appearanceMilliseconds};
    // Identical terrain can be reused by a narrower, turned view. Its submitted rays are
    // covered, but widening at that heading can reveal regions the source never selected.
    auto uncropped = *retained->flight;
    uncropped.viewport = completeFlightSource_->view.viewport;
    uncropped.tangentHalfVertical = completeFlightSource_->view.tangentHalfVertical;
    coveredFlight_ = coversMotion(*completeFlightSource_, uncropped) ? uncropped : *retained->flight;
    selection_ = retained->selection;
    reading_ = retained->reading;
    selectionChanged_ = false;
    frame_ = retained;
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
    if (submitted && flight_ && returnsToImage(*submitted, *flight_, *view)) {
        if (auto restored = restoreFlight(submitted); !restored) {
            return restored;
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
    const bool returned = coveredFlight_ && engine::camera::sameFlightPose(*coveredFlight_, *flight_);
    if (returned && !engine::camera::sameFlightPose(candidate->view, *flight_)) {
        return true;
    }
    // The projected detail budget uses pixels, so even a resize with the same aspect can
    // lose native coverage. Preserve a matching window through later movement and commits.
    // If neither fits yet, keep the wider safe crop until the requested viewport arrives.
    if (coveredFlight_ && candidate->view.viewport != flight_->viewport &&
        (coveredFlight_->viewport == flight_->viewport ||
         coveredTangent(candidate->view, flight_->viewport) < coveredTangent(*coveredFlight_, flight_->viewport))) {
        return true;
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
    if (candidate->view != *flight_) {
        return returned || coversMotion(current, *flight_);
    }
    // A resize can keep the covered crop at the same eye even when it cannot reproject a move.
    // Wait for the requested native window before replacing that image with its new pixel budget.
    return current.nativeFrame && !candidate->nativeFrame && !candidate->nativeRegions.empty() &&
           (returned || coversMotion(current, *flight_));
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
