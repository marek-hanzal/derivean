#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/PlanetViewport.hpp"

namespace derivean::application {
namespace {

bool sameStatus(const engine::planetRun::Status& previous, const engine::planetRun::Status& current) {
    return previous.runIdentity == current.runIdentity && previous.snapshot == current.snapshot &&
           previous.phase == current.phase && previous.targetStep == current.targetStep &&
           previous.error == current.error;
}

std::expected<PlanetControl::Frame, std::string> buildFrame(engine::planetRun::Status status,
                                                            const engine::planetView::View& view, SDL_Rect viewport,
                                                            bool inspectorVisible) {
    if (viewport.w <= 0 || viewport.h <= 0) {
        return std::unexpected("The planet viewport must have a positive finite aspect ratio.");
    }
    auto frame = std::make_shared<PlanetFrame>();
    frame->status = std::move(status);
    frame->view = view;
    frame->viewport = viewport;
    frame->aspectRatio = static_cast<double>(viewport.w) / viewport.h;
    frame->inspectorVisible = inspectorVisible;
    if (frame->status.snapshot) {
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

PlanetControl::Result PlanetControl::setView(engine::planetView::View view) {
    auto status = read();
    if (!status.snapshot) {
        return std::unexpected("No planet available.");
    }
    const auto source = planetSource(*status.snapshot);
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
    auto frame = buildFrame(std::move(status), view, viewport(), inspectorVisible_ && !helpVisible_);
    if (!frame) {
        return std::unexpected(frame.error());
    }
    view_ = view;
    prepared_ = std::move(*frame);
    return {};
}

bool PlanetControl::needsRedraw() const {
    // The setup form hides the timeline and the entire globe. Closing it is a redraw event.
    return !submitted_ || prepared_ != submitted_ || (planetVisible_ && !sameStatus(submitted_->status, read()));
}

std::expected<PlanetControl::Frame, std::string> PlanetControl::prepare() {
    auto status = read();
    if (prepared_ && sameStatus(prepared_->status, status)) {
        return prepared_;
    }
    auto frame = buildFrame(std::move(status), view_, viewport(), inspectorVisible_ && !helpVisible_);
    if (frame) {
        prepared_ = *frame;
    }
    return frame;
}

void PlanetControl::publish(Frame frame, bool visible) {
    if (frame && frame == prepared_) {
        submitted_ = std::move(frame);
        planetVisible_ = visible;
    }
}

const PlanetFrame* PlanetControl::presented() const {
    return planetVisible_ ? submitted_.get() : nullptr;
}
} // namespace derivean::application
