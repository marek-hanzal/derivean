#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "voxel-view/schema/Projection.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::application::ui {
void DiagnosticHud::zoom(double factor) {
    if (!planet_ || !globeAvailable_) {
        return;
    }
    const auto result = [&] {
        if (planet_->localTerrainActive()) {
            return planet_->zoomLocalTerrain(factor);
        }
        auto view = planet_->view();
        auto& magnification = view.section ? view.section->zoom : view.zoom;
        magnification =
            std::clamp(magnification * factor, engine::planetView::minimumZoom, engine::planetView::maximumZoom);
        return planet_->setView(view);
    }();
    feedback_ = result ? "" : result.error();
    updateFeedback();
}

void DiagnosticHud::rotate(double horizontalRadians, double verticalRadians) {
    if (!planet_ || !globeAvailable_) {
        return;
    }
    const auto result = [&] {
        if (planet_->localTerrainActive()) {
            return planet_->orbitLocalTerrain(horizontalRadians, verticalRadians);
        }
        auto view = planet_->view();
        constexpr double halfTurn = std::numbers::pi;
        view.longitudeRadians = std::remainder(view.longitudeRadians + horizontalRadians, 2 * halfTurn);
        view.latitudeRadians = std::clamp(view.latitudeRadians + verticalRadians, -halfTurn / 2, halfTurn / 2);
        return view.section
                   ? planet_->setSection(std::remainder(view.section->angleRadians + horizontalRadians, 2 * halfTurn))
                   : planet_->setView(view);
    }();
    feedback_ = result ? "" : result.error();
    updateFeedback();
}

void DiagnosticHud::panLocalTerrain(double horizontalPixels, double verticalPixels) {
    const auto localTerrain = planet_ ? planet_->localTerrain() : nullptr;
    if (!localTerrain || !localTerrain->projection) {
        return;
    }
    const double metersPerPixel = localTerrain->projection->metersPerPixel;
    const auto result = planet_->panLocalTerrain(horizontalPixels * metersPerPixel, verticalPixels * metersPerPixel);
    feedback_ = result ? "" : result.error();
    updateFeedback();
}

void DiagnosticHud::selectPlace(float horizontal, float vertical) {
    const auto* frame = planet_ ? planet_->presented() : nullptr;
    if (!frame || !globeAvailable_) {
        return;
    }
    // A resize can change the pending layout before its image reaches the screen.
    const double density = frame->pixelDensity;
    const auto result = planet_->pickPixel(horizontal * density, vertical * density);
    feedback_ = result ? "" : result.error();
    updateFeedback();
    if (result && !planet_->localTerrainActive()) {
        field(*document_, "depth").SetValue("");
        showInspector(true);
    }
}
} // namespace derivean::application::ui
