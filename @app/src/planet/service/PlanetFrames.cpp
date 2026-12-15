#include "planet-view/fn/Neighborhoods.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/PlanetViewport.hpp"
#include "voxel-render/fn/FitFlightTerrain.hpp"
#include <array>
#include <utility>

namespace derivean::application {
namespace {

bool sameStatus(const engine::planetRun::Status& previous, const engine::planetRun::Status& current) {
    return previous.runIdentity == current.runIdentity && previous.snapshot == current.snapshot &&
           previous.phase == current.phase && previous.targetStep == current.targetStep &&
           previous.error == current.error;
}

bool sameOperation(const std::optional<engine::planetStorage::Operation>& previous,
                   const std::optional<engine::planetStorage::Operation>& current) {
    return previous && current ? previous->number == current->number && previous->phase == current->phase
                               : !previous && !current;
}

bool hasOrigin(const engine::planetView::Selection& selection) {
    return (selection.materialOrigin && selection.materialOrigin->siteMeters == selection.positionMeters) ||
           (selection.vacantOrigin && selection.vacantOrigin->siteMeters == selection.positionMeters);
}

void rememberSelection(engine::planetView::Selection& selection, const engine::planetView::Reading& reading,
                       std::uint64_t runIdentity) {
    selection.materialOrigin = reading.trackedMaterial;
    selection.vacantOrigin = reading.material
                                 ? std::nullopt
                                 : std::optional{engine::planetView::VacantOrigin{runIdentity, reading.positionMeters}};
}

void readInspectorNeighborhoods(PlanetFrame& frame, const PlanetFrame* previous) {
    if (!frame.inspectorVisible || !frame.status.snapshot || !frame.selection) {
        return;
    }
    auto& selection = *frame.selection;
    // Rotating the view or changing its layer preserves the sampled cube around a fixed position.
    if (previous && previous->status.snapshot == frame.status.snapshot && previous->selection &&
        previous->selection->positionMeters == selection.positionMeters &&
        (!previous->selection->neighborhoods.empty() || previous->neighborhoodError)) {
        selection.neighborhoods = previous->selection->neighborhoods;
        frame.neighborhoodError = previous->neighborhoodError;
        return;
    }
    constexpr std::array halfWidthsMeters{100'000.0, 500'000.0};
    const auto source = planetSource(*frame.status.snapshot);
    auto neighborhoods = engine::planetView::readNeighborhoods(source, selection.positionMeters, halfWidthsMeters);
    if (neighborhoods) {
        selection.neighborhoods = std::move(*neighborhoods);
    } else {
        frame.neighborhoodError = std::move(neighborhoods.error());
    }
}

LocalTerrainControl::Frame fitDrawable(const LocalTerrainControl::Frame& local, unsigned width, unsigned height) {
    if (!local || !local->flight || !local->flightTerrain || local->fullFlight) {
        return local;
    }
    const auto fitted = render::fitFlightTerrain(local->flightTerrain, *local->flight, width, height);
    if (fitted == local->flightTerrain) {
        return local;
    }
    // Preserve the complete streaming product, but publish only what the renderer can actually draw.
    auto exterior = std::make_shared<LocalTerrainFrame>(*local);
    exterior->fullFlight = local;
    exterior->flightTerrain = fitted;
    exterior->appearance.reset();
    exterior->terrain.reset();
    exterior->selection.reset();
    exterior->reading.reset();
    return exterior;
}

std::expected<std::shared_ptr<PlanetFrame>, std::string> buildFrame(
    PlanetControl::StorageStatus status, const engine::planetView::View& view, SDL_Rect viewport, float pixelDensity,
    bool inspectorVisible, const PlanetFrame* previous, const std::optional<engine::planetView::Ray>& observer,
    const LocalTerrainControl::Frame& localTerrain = {}, const std::optional<engine::voxelView::View>& camera = {}) {
    if (viewport.w <= 0 || viewport.h <= 0) {
        return std::unexpected("The planet viewport must have a positive finite aspect ratio.");
    }
    auto frame = std::make_shared<PlanetFrame>();
    frame->status = std::move(status.run);
    frame->storageOperation = std::move(status.operation);
    frame->view = view;
    frame->mapObserver = observer;
    frame->viewport = viewport;
    frame->pixelDensity = pixelDensity;
    frame->aspectRatio = static_cast<double>(viewport.w) / viewport.h;
    frame->inspectorVisible = inspectorVisible;
    if (localTerrain) {
        frame->localTerrain = localTerrain;
        frame->localCamera = camera;
        frame->selection = frame->localTerrain->reading;
    } else if (frame->status.snapshot) {
        const auto source = planetSource(*frame->status.snapshot);
        auto projection = engine::planetView::project(source, view, frame->aspectRatio);
        if (!projection) {
            return std::unexpected(projection.error());
        }
        frame->projection = std::move(*projection);
        if (view.selection) {
            auto reading = engine::planetView::inspect(source, *view.selection);
            if (!reading) {
                return std::unexpected(reading.error());
            }
            frame->selection = std::move(*reading);
        }
    }
    readInspectorNeighborhoods(*frame, previous);
    return frame;
}
} // namespace

void PlanetControl::resizeViewport(std::uint32_t widthPixels, std::uint32_t heightPixels, float pixelDensity,
                                   bool helpVisible) {
    if (widthPixels_ != widthPixels || heightPixels_ != heightPixels || pixelDensity_ != pixelDensity ||
        helpVisible_ != helpVisible) {
        widthPixels_ = widthPixels;
        heightPixels_ = heightPixels;
        pixelDensity_ = pixelDensity;
        helpVisible_ = helpVisible;
        prepared_.reset();
    }
}

SDL_Rect PlanetControl::viewport() const {
    return ui::planetViewport(widthPixels_, heightPixels_, pixelDensity_, inspectorVisible_ || helpVisible_);
}

double PlanetControl::aspectRatio() const {
    const auto area = viewport();
    return static_cast<double>(area.w) / area.h;
}

PlanetControl::Result PlanetControl::setView(engine::planetView::View view,
                                             const std::shared_ptr<const engine::planetRun::Snapshot>& selectedFrom) {
    if (localTerrainActive()) {
        return std::unexpected("Return to the globe or cut to edit that view.");
    }
    auto status = readWithStorage();
    if (!status.run.snapshot) {
        return std::unexpected("No planet available.");
    }
    const auto runIdentity = status.run.snapshot->runIdentity;
    const auto& site = view.selection;
    if ((selectedFrom && selectedFrom->runIdentity != runIdentity) ||
        (site && site->materialOrigin && site->materialOrigin->runIdentity != runIdentity) ||
        (site && site->vacantOrigin && site->vacantOrigin->runIdentity != runIdentity)) {
        return std::unexpected("The selected planet run has changed.");
    }
    // A worker can commit between a pick and its application. Camera edits keep the original observation.
    if (selectedFrom && selectedFrom != status.run.snapshot && site && !hasOrigin(*site)) {
        auto displayed = engine::planetView::inspect(planetSource(*selectedFrom), *view.selection);
        if (!displayed) {
            return std::unexpected(displayed.error());
        }
        rememberSelection(*view.selection, *displayed, runIdentity);
    }
    const auto source = planetSource(*status.run.snapshot);
    // A queued cut or turn may already differ from the image used for a click.
    if (view.section && view.selection &&
        (!view_.selection || view.selection->positionMeters != view_.selection->positionMeters)) {
        auto section = engine::planetView::makeSection(source, view, view.section->angleRadians);
        if (!section) {
            return std::unexpected(section.error());
        }
        view.section = *section;
    }
    engine::planetView::adjustSectionZoom(source, view_, view);
    const auto* previous = prepared_ ? prepared_.get() : submitted_.get();
    auto frame = buildFrame(std::move(status), view, viewport(), pixelDensity_, inspectorVisible_ && !helpVisible_,
                            previous, map_.observer);
    if (!frame) {
        return std::unexpected(frame.error());
    }
    // Only an accepted edit can start following a volume. Passive frames retain the original bookmark.
    auto& selection = (*frame)->view.selection;
    if (selection && (*frame)->selection && !hasOrigin(*selection)) {
        rememberSelection(*selection, *(*frame)->selection, runIdentity);
    }
    view_ = (*frame)->view;
    prepared_ = std::move(*frame);
    return {};
}

bool PlanetControl::needsRedraw() const {
    if (!submitted_ || prepared_ != submitted_) {
        return true;
    }
    auto status = readWithStorage();
    const auto local = localTerrain();
    if (local) {
        status.run.snapshot = local->snapshot;
    }
    // The setup form hides the planet but reports storage progress and errors.
    return !sameOperation(submitted_->storageOperation, status.operation) ||
           (planetVisible_ && (submitted_->localTerrain != local || !sameStatus(submitted_->status, status.run)));
}

std::expected<PlanetControl::Frame, std::string> PlanetControl::prepare() {
    auto status = readWithStorage();
    updateLocalTerrain(status.run.snapshot);
    if (!presented()) {
        localTerrain_.discardFlightPick();
    }
    auto local = localTerrain();
    if (local && local == localTerrain_.pendingFlightPick()) {
        // A click can be inspected on its original projection. Never stretch it over the new drawable.
        const auto area = viewport();
        const auto& original = local->flight->viewport;
        if (!std::cmp_equal(area.x, original.leftPixels) || !std::cmp_equal(area.y, original.topPixels) ||
            !std::cmp_equal(area.w, original.widthPixels) || !std::cmp_equal(area.h, original.heightPixels)) {
            local = localTerrain_.frame();
        }
    }
    if (local) {
        status.run.snapshot = local->snapshot;
    }
    if (prepared_ && prepared_->localTerrain == local && sameStatus(prepared_->status, status.run) &&
        sameOperation(prepared_->storageOperation, status.operation)) {
        return prepared_;
    }
    const auto* previous = prepared_ ? prepared_.get() : submitted_.get();
    auto frame =
        buildFrame(std::move(status), view_, viewport(), pixelDensity_, inspectorVisible_ && !helpVisible_, previous,
                   map_.observer, fitDrawable(local, widthPixels_, heightPixels_), localTerrain_.camera());
    if (frame) {
        prepared_ = *frame;
    }
    return frame;
}

std::optional<std::uint64_t> PlanetControl::publish(Frame frame, bool visible) {
    if (!frame || frame != prepared_ ||
        (frame->localTerrain && frame->localTerrain == localTerrain_.pendingFlightPick() && !presented())) {
        return std::nullopt;
    }
    localTerrain_.discardFlightPick();
    map_.returningCamera.reset();
    submitted_ = std::move(frame);
    planetVisible_ = visible;
    return ++submittedFrameNumber_;
}

const PlanetFrame* PlanetControl::presented() const {
    return planetVisible_ ? submitted_.get() : nullptr;
}

std::optional<std::uint64_t> PlanetControl::presentedFrameNumber() const {
    return presented() ? std::optional{submittedFrameNumber_} : std::nullopt;
}
} // namespace derivean::application
