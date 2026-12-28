#include "planet/constant/PlanetLayers.hpp"
#include "planet/fn/PlanetMapCacheOperations.hpp"
#include "planet/service/PlanetControl.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::application {
namespace {

[[nodiscard]] PlanetControl::Result commitSelectionResult(
    PlanetViewportState& viewport, PlanetMapCacheState& mapCache, PlanetPresentationState& presentation,
    std::expected<engine::planetView::Selection, std::string> selected) {
    if (!selected) {
        return std::unexpected(std::move(selected.error()));
    }
    viewport.view.selection = *selected;
    retirePlanetMapCacheObject(mapCache, std::move(presentation.prepared));
    return {};
}

[[nodiscard]] bool resolveSelectionProcessReliefFlag(PlanetMapCacheState& mapCache,
                                                     const engine::planetRun::Status& status) {
    const bool includeFullProcessRelief = !engine::planetRun::isActivePlanetRunPhase(status.phase);
    if (includeFullProcessRelief) {
        ensureActiveSelectionRelief(mapCache, *status.snapshot);
    }
    return includeFullProcessRelief;
}

} // namespace

PlanetControl::Result PlanetControl::rotate(double deltaHorizontalRadians, double deltaVerticalRadians) {
    const bool savedOrbitalFlatMap = viewport_.view.flatMap;
    auto effectiveView = viewport_.view;
    effectiveView.flatMap = isFlatMapActive();
    effectiveView = engine::planetView::rotateView(effectiveView, deltaHorizontalRadians, deltaVerticalRadians,
                                                   currentViewportAspectRatio());
    effectiveView.flatMap = savedOrbitalFlatMap;
    viewport_.view = effectiveView;
    invalidatePreparedFrame();
    return {};
}

PlanetControl::Result PlanetControl::panFlatMapPixels(double deltaHorizontalPixels, double deltaVerticalPixels) {
    if (!std::isfinite(deltaHorizontalPixels) || !std::isfinite(deltaVerticalPixels)) {
        return std::unexpected("Map pan delta must be finite.");
    }
    const SDL_Rect viewport = currentPlanetViewport();
    const double viewportWidth = static_cast<double>(std::max(1, viewport.w));
    const double viewportHeight = static_cast<double>(std::max(1, viewport.h));
    const double aspectRatio = viewportWidth / viewportHeight;
    const double horizontalClipDelta = 2.0 * deltaHorizontalPixels / viewportWidth;
    const double verticalClipDelta = -2.0 * deltaVerticalPixels / viewportHeight;
    viewport_.view =
        engine::planetView::panFlatMapView(viewport_.view, aspectRatio, horizontalClipDelta, verticalClipDelta);
    invalidatePreparedFrame();
    return {};
}

PlanetControl::Result PlanetControl::zoom(double factor) {
    const bool savedOrbitalFlatMap = viewport_.view.flatMap;
    auto effectiveView = viewport_.view;
    effectiveView.flatMap = isFlatMapActive();
    effectiveView = engine::planetView::zoomView(effectiveView, factor, currentViewportAspectRatio());
    effectiveView.flatMap = savedOrbitalFlatMap;
    viewport_.view = effectiveView;
    invalidatePreparedFrame();
    return {};
}

PlanetControl::Result PlanetControl::resetCamera() {
    viewport_.view = engine::planetView::resetViewCamera(viewport_.view);
    invalidatePreparedFrame();
    return {};
}

PlanetControl::Result PlanetControl::setDaylight(bool daylight) {
    viewport_.view.daylight = daylight;
    invalidatePreparedFrame();
    return {};
}

PlanetControl::Result PlanetControl::setFlatMap(bool enabled) {
    const bool wasFlatMap = viewport_.view.flatMap;
    viewport_.view.flatMap = enabled;
    if (enabled) {
        viewport_.view = engine::planetView::clampFlatMapView(viewport_.view, currentViewportAspectRatio());
    } else if (wasFlatMap) {
        viewport_.view = engine::planetView::setViewSphericalAngles(
            viewport_.view, -viewport_.view.flatCenterLongitudeRadians, viewport_.view.flatCenterLatitudeRadians);
    }
    if (surfaceSession_.surface.active && surfaceSession_.surface.mapOverlayOpen) {
        surfaceSession_.surface.flatMap = enabled;
        ++surfaceSession_.surfaceRevision;
    }
    invalidatePreparedFrame();
    return {};
}

PlanetControl::Result PlanetControl::toggleFlatMap() {
    return setFlatMap(!viewport_.view.flatMap);
}

PlanetControl::Result PlanetControl::setShowGrid(bool showGrid) {
    viewport_.view.showGrid = showGrid;
    invalidatePreparedFrame();
    return {};
}

PlanetControl::Result PlanetControl::toggleShowGrid() {
    return setShowGrid(!viewport_.view.showGrid);
}

PlanetControl::Result PlanetControl::setShowContours(bool showContours) {
    viewport_.view.showContours = showContours;
    invalidatePreparedFrame();
    return {};
}

PlanetControl::Result PlanetControl::toggleShowContours() {
    return setShowContours(!viewport_.view.showContours);
}

PlanetControl::Result PlanetControl::setLayer(engine::planetView::Layer layer) {
    viewport_.view.layer = layer;
    invalidatePreparedFrame();
    return {};
}

PlanetControl::Result PlanetControl::cycleLayer() {
    for (std::size_t index = 0U; index < planetLayers.size(); ++index) {
        if (planetLayers[index].first == viewport_.view.layer) {
            return setLayer(planetLayers[(index + 1U) % planetLayers.size()].first);
        }
    }
    return setLayer(engine::planetView::Layer::natural);
}

PlanetControl::Result PlanetControl::setVectorOverlay(engine::planetView::VectorOverlayMode vectorOverlay) {
    viewport_.view.vectorOverlay = vectorOverlay;
    invalidatePreparedFrame();
    return {};
}

PlanetControl::Result PlanetControl::cycleVectorOverlay() {
    for (std::size_t index = 0U; index < planetVectorOverlays.size(); ++index) {
        if (planetVectorOverlays[index].first == viewport_.view.vectorOverlay) {
            return setVectorOverlay(planetVectorOverlays[(index + 1U) % planetVectorOverlays.size()].first);
        }
    }
    return setVectorOverlay(engine::planetView::VectorOverlayMode::None);
}

PlanetControl::Result PlanetControl::setDepth(double depthMeters) {
    const auto status = read();
    if (!status.snapshot || !viewport_.view.selection) {
        return std::unexpected("Select a location on the planet first.");
    }
    const bool includeFullProcessRelief = resolveSelectionProcessReliefFlag(mapCache_, status);
    const engine::surfaceExplorer::SurfaceRelief* const liveSurfaceRelief =
        surfaceSession_.surface.active ? surfaceSession_.surface.relief.get() : nullptr;
    return commitSelectionResult(viewport_, mapCache_, presentation_,
                                 engine::planetView::selectAtDepth(*status.snapshot, *viewport_.view.selection,
                                                                   depthMeters, includeFullProcessRelief,
                                                                   liveSurfaceRelief));
}

PlanetControl::Result PlanetControl::selectCenter() {
    const auto status = read();
    if (!status.snapshot || !viewport_.view.selection) {
        return std::unexpected("Select a site on the planet first.");
    }
    const bool includeFullProcessRelief = resolveSelectionProcessReliefFlag(mapCache_, status);
    return commitSelectionResult(
        viewport_, mapCache_, presentation_,
        engine::planetView::selectAtCenter(*status.snapshot, *viewport_.view.selection, includeFullProcessRelief));
}

PlanetControl::Result PlanetControl::selectPosition(core::Vector3Double positionMeters) {
    const auto status = read();
    if (!status.snapshot) {
        return std::unexpected("No planet available.");
    }
    const bool includeFullProcessRelief = resolveSelectionProcessReliefFlag(mapCache_, status);
    const engine::surfaceExplorer::SurfaceRelief* const liveSurfaceRelief =
        surfaceSession_.surface.active ? surfaceSession_.surface.relief.get() : nullptr;
    return commitSelectionResult(viewport_, mapCache_, presentation_,
                                 engine::planetView::selectAtPosition(*status.snapshot, positionMeters,
                                                                      includeFullProcessRelief, liveSurfaceRelief));
}

PlanetControl::Result PlanetControl::pick(double normalizedHorizontal, double normalizedVertical) {
    const auto status = read();
    if (!status.snapshot) {
        return std::unexpected("No planet on screen.");
    }
    const bool includeFullProcessRelief = resolveSelectionProcessReliefFlag(mapCache_, status);
    const double aspect = presentation_.prepared ? presentation_.prepared->aspectRatio : currentViewportAspectRatio();
    auto effectiveView = viewport_.view;
    effectiveView.flatMap = isFlatMapActive();
    return commitSelectionResult(viewport_, mapCache_, presentation_,
                                 engine::planetView::pickScreen(*status.snapshot, effectiveView, aspect,
                                                                normalizedHorizontal, normalizedVertical,
                                                                includeFullProcessRelief));
}

PlanetControl::Result PlanetControl::pickPixel(double horizontal, double vertical) {
    const auto* frame = presented();
    if (!frame) {
        frame = presentation_.prepared.get();
    }
    if (!frame || frame->viewport.w <= 0 || frame->viewport.h <= 0) {
        return std::unexpected("No planet on screen.");
    }
    const double normalizedHorizontal = (horizontal - static_cast<double>(frame->viewport.x)) / frame->viewport.w;
    const double normalizedVertical = (vertical - static_cast<double>(frame->viewport.y)) / frame->viewport.h;
    if (!(normalizedHorizontal >= 0.0 && normalizedHorizontal <= 1.0 && normalizedVertical >= 0.0 &&
          normalizedVertical <= 1.0)) {
        return std::unexpected("The pixel is outside the planet viewport.");
    }
    return pick(normalizedHorizontal, normalizedVertical);
}

PlanetControl::Result PlanetControl::landAtPixel(double horizontal, double vertical) {
    if (auto picked = pickPixel(horizontal, vertical); !picked) {
        return picked;
    }
    if (!viewport_.view.selection) {
        return std::unexpected("No planet surface under the selected screen coordinate");
    }
    return enterLocalSurface(viewport_.view.selection->surfaceDirectionUnit);
}

PlanetControl::Result PlanetControl::applyView(engine::planetView::View nextView) {
    viewport_.view = engine::planetView::clampFlatMapView(nextView, currentViewportAspectRatio());
    if (surfaceSession_.surface.active && surfaceSession_.surface.mapOverlayOpen) {
        surfaceSession_.surface.flatMap = viewport_.view.flatMap;
        ++surfaceSession_.surfaceRevision;
    }
    invalidatePreparedFrame();
    return {};
}

} // namespace derivean::application
