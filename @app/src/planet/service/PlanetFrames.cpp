#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/PlanetViewport.hpp"

#include <cmath>

namespace derivean::application {
namespace {

bool sameStatus(const engine::planetRun::Status& previous, const engine::planetRun::Status& current) {
    return previous.runIdentity == current.runIdentity && previous.snapshot == current.snapshot &&
           previous.phase == current.phase && previous.targetStep == current.targetStep &&
           previous.error == current.error;
}

std::expected<PlanetControl::Frame, std::string> buildFrame(engine::planetRun::Status status,
                                                            const engine::planetView::View& view, double aspectRatio,
                                                            bool inspectorVisible) {
    if (!std::isfinite(aspectRatio) || aspectRatio <= 0) {
        return std::unexpected("The planet viewport must have a positive finite aspect ratio.");
    }
    auto frame = std::make_shared<PlanetFrame>();
    frame->status = std::move(status);
    frame->view = view;
    frame->aspectRatio = aspectRatio;
    frame->inspectorVisible = inspectorVisible;
    if (frame->status.snapshot) {
        const auto source = planetSource(*frame->status.snapshot);
        auto projection = engine::planetView::project(source, view, aspectRatio);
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

void PlanetControl::resizeViewport(std::uint32_t widthPixels, std::uint32_t heightPixels, float pixelDensity) {
    if (widthPixels_ != widthPixels || heightPixels_ != heightPixels || pixelDensity_ != pixelDensity) {
        widthPixels_ = widthPixels;
        heightPixels_ = heightPixels;
        pixelDensity_ = pixelDensity;
        prepared_.reset();
    }
}

double PlanetControl::aspectRatio() const {
    const auto viewport = ui::planetViewport(widthPixels_, heightPixels_, pixelDensity_, inspectorVisible_);
    return static_cast<double>(viewport.w) / viewport.h;
}

PlanetControl::Result PlanetControl::setView(engine::planetView::View view) {
    auto status = read();
    if (!status.snapshot) {
        return std::unexpected("No planet available.");
    }
    auto frame = buildFrame(std::move(status), view, aspectRatio(), inspectorVisible_);
    if (!frame) {
        return std::unexpected(frame.error());
    }
    view_ = view;
    prepared_ = std::move(*frame);
    return {};
}

bool PlanetControl::needsRedraw() const {
    return !presented_ || prepared_ != presented_ || !sameStatus(presented_->status, read());
}

std::expected<PlanetControl::Frame, std::string> PlanetControl::prepare() {
    return prepare(aspectRatio());
}

std::expected<PlanetControl::Frame, std::string> PlanetControl::prepare(double aspectRatio) {
    auto status = read();
    if (prepared_ && sameStatus(prepared_->status, status) && prepared_->aspectRatio == aspectRatio) {
        return prepared_;
    }
    auto frame = buildFrame(std::move(status), view_, aspectRatio, inspectorVisible_);
    if (frame) {
        prepared_ = *frame;
    }
    return frame;
}

void PlanetControl::publish(Frame frame) {
    if (frame && frame == prepared_) {
        presented_ = std::move(frame);
    }
}

const PlanetFrame* PlanetControl::presented() const {
    return presented_.get();
}
} // namespace derivean::application
