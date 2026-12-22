#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <utility>

namespace derivean::application::ui {

void DiagnosticHud::handlePointer(const SDL_Event& event) {
    if (!panelVisibility_.interactive || !context_ || !document_) {
        return;
    }
    if (panelVisibility_.surfaceModeActive && !panelVisibility_.surfaceMapOverlayOpen &&
        !panelVisibility_.setupVisible && !panelVisibility_.helpVisible && !panelVisibility_.homeMenuVisible) {
        handleSurfacePointer(event);
        return;
    }

    auto& pointer = pointerInput_;
    if (event.type == SDL_EVENT_MOUSE_WHEEL) {
        movePointer(event.wheel.mouse_x, event.wheel.mouse_y);
        const float amount = event.wheel.direction == SDL_MOUSEWHEEL_FLIPPED ? -event.wheel.y : event.wheel.y;
        if (isPointerOverPlanetCanvas(event.wheel.mouse_x, event.wheel.mouse_y)) {
            const double zoomBase = (planet_ && planet_->isFlatMapActive()) ? 1.12 : 1.16;
            zoom(std::pow(zoomBase, static_cast<double>(amount)));
        } else {
            context_->ProcessMouseWheel(-amount, 0);
        }
    } else if (event.type == SDL_EVENT_MOUSE_MOTION) {
        const SDL_FPoint point{event.motion.x, event.motion.y};
        if (pointer.dragOrigin) {
            if (!pointer.dragging &&
                std::hypot(point.x - pointer.dragOrigin->x, point.y - pointer.dragOrigin->y) > 3.0f) {
                pointer.dragging = true;
                pointer.lastCanvasClickNanoseconds = 0U;
            }
            if (pointer.dragging) {
                const double deltaHorizontalPixels =
                    static_cast<double>(point.x - pointer.lastPosition.x) * static_cast<double>(displayDensityScale_);
                const double deltaVerticalPixels =
                    static_cast<double>(point.y - pointer.lastPosition.y) * static_cast<double>(displayDensityScale_);
                if (planet_ && planet_->isFlatMapActive()) {
                    if (auto outcome = planet_->panFlatMapPixels(deltaHorizontalPixels, deltaVerticalPixels);
                        !outcome) {
                        setFeedback(outcome.error());
                    }
                } else {
                    const auto viewport = planetViewport();
                    double radiansPerPixel =
                        std::numbers::pi / static_cast<double>(std::max(1, std::min(viewport.w, viewport.h)));
                    if (planet_) {
                        const auto cameraState = engine::planetView::toCameraState(planet_->view());
                        radiansPerPixel = engine::camera::computeOrbitalGlobeDragRadiansPerPixel(
                            cameraState.orbitalDistanceUnits, cameraState.verticalFieldOfViewRadians, viewport.w,
                            viewport.h);
                    }
                    rotate(deltaHorizontalPixels * radiansPerPixel, deltaVerticalPixels * radiansPerPixel);
                }
                pointer.lastPosition = point;
            }
            return;
        }
        movePointer(point.x, point.y);
    } else if (event.button.button == SDL_BUTTON_RIGHT) {
        const SDL_FPoint point{event.button.x, event.button.y};
        if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN && !pointer.dragOrigin) {
            movePointer(point.x, point.y);
            if (isPointerOverPlanetCanvas(point.x, point.y)) {
                document_->Focus();
                pointer.dragOrigin = pointer.lastPosition = point;
                pointer.dragButton = SDL_BUTTON_RIGHT;
                pointer.dragging = true;
                pointer.lastCanvasClickNanoseconds = 0U;
            }
        } else if (event.type == SDL_EVENT_MOUSE_BUTTON_UP && pointer.dragOrigin &&
                   pointer.dragButton == SDL_BUTTON_RIGHT) {
            pointer.dragOrigin.reset();
            pointer.dragButton.reset();
            pointer.dragging = false;
            movePointer(point.x, point.y);
        }
    } else if (event.button.button == SDL_BUTTON_LEFT) {
        const SDL_FPoint point{event.button.x, event.button.y};
        if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN) {
            movePointer(point.x, point.y);
            if (!pointer.dragOrigin && isPointerOverPlanetCanvas(point.x, point.y)) {
                document_->Focus();
                pointer.dragOrigin = pointer.lastPosition = point;
                pointer.dragButton = SDL_BUTTON_LEFT;
                pointer.dragClickCount = event.button.clicks;
                pointer.dragging = false;
            } else if (!pointer.dragOrigin) {
                pointer.lastCanvasClickNanoseconds = 0U;
                handleInterfaceLeftButtonDown(event.button);
            }
        } else if (pointer.dragOrigin && pointer.dragButton == SDL_BUTTON_LEFT) {
            const bool wasDragging = pointer.dragging;
            const std::uint8_t recordedClicks = std::exchange(pointer.dragClickCount, 0U);
            pointer.dragOrigin.reset();
            pointer.dragButton.reset();
            pointer.dragging = false;
            movePointer(point.x, point.y);
            if (!wasDragging && isPointerOverPlanetCanvas(point.x, point.y)) {
                constexpr std::uint64_t doubleClickWindowNanoseconds = 350'000'000U;
                const std::uint64_t now = event.button.timestamp == 0U ? SDL_GetTicksNS() : event.button.timestamp;
                const bool quickSecondClick =
                    pointer.lastCanvasClickNanoseconds > 0U && now >= pointer.lastCanvasClickNanoseconds &&
                    (now - pointer.lastCanvasClickNanoseconds) <= doubleClickWindowNanoseconds &&
                    std::hypot(point.x - pointer.lastCanvasClickPosition.x,
                               point.y - pointer.lastCanvasClickPosition.y) <= 8.0f;
                const bool isDoubleClick = (event.button.clicks >= 2U) || (recordedClicks >= 2U) || quickSecondClick;
                if (isDoubleClick) {
                    pointer.lastCanvasClickNanoseconds = 0U;
                    landOrTeleportAtPlace(point.x, point.y);
                } else {
                    pointer.lastCanvasClickNanoseconds = now;
                    pointer.lastCanvasClickPosition = point;
                    selectPlace(point.x, point.y);
                }
            }
        } else if (!pointer.dragOrigin) {
            movePointer(point.x, point.y);
            handleInterfaceLeftButtonUp(event.button);
        }
    }
}

} // namespace derivean::application::ui
