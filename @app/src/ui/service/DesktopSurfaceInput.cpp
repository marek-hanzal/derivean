// Cohesive 3D surface input router (334 lines): owns pointer lock, mouse look, wheel cruise speed, aim-teleport,
// Surface Inspector click-to-pick and clipboard actions, and surface keyboard movement and time-scale controls.
#include "input/keyboard/fn/DesktopKeys.hpp"
#include "interface-backend/fn/SurfaceInspectorOverlayUi.hpp"
#include "live-surface-time/schema/DayNightTimeScalePreset.hpp"
#include "planet/service/PlanetControl.hpp"
#include "surface-inspection/constant/SurfaceInspectionConstants.hpp"
#include "surface-inspection/fn/FormatSurfacePointInspectionReport.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/ElementDocument.h>
#include <SDL3/SDL_clipboard.h>
#include <algorithm>
#include <utility>

namespace derivean::application::ui {

void DiagnosticHud::acquireSurfacePointerLock(bool allowWithInspector) noexcept {
    if (!panelVisibility_.interactive || !panelVisibility_.surfaceModeActive ||
        panelVisibility_.surfaceMapOverlayOpen || hasBlockingModalOpen() || panelVisibility_.surfaceInspectorVisible ||
        (!allowWithInspector && inspectorVisible()) || pointerInput_.surfaceLookCaptured || window_ == nullptr) {
        return;
    }
    const bool hiddenWindow = (SDL_GetWindowFlags(window_) & SDL_WINDOW_HIDDEN) != 0U;
    if (!hiddenWindow && !SDL_SetWindowRelativeMouseMode(window_, true)) {
        return;
    }
    cancelPointerInteractions(true);
    pointerInput_.surfaceLookCaptured = true;
}

void DiagnosticHud::releaseSurfacePointerLock() noexcept {
    if (pointerInput_.surfaceLookCaptured && window_ != nullptr) {
        const bool hiddenWindow = (SDL_GetWindowFlags(window_) & SDL_WINDOW_HIDDEN) != 0U;
        if (!hiddenWindow) {
            SDL_SetWindowRelativeMouseMode(window_, false);
        }
    }
    pointerInput_.surfaceLookCaptured = false;
}

engine::surfaceExplorer::SurfaceMotion DiagnosticHud::consumeSurfaceMotion() noexcept {
    const bool jump = std::exchange(pointerInput_.pendingSurfaceJump, false);
    if (!panelVisibility_.interactive || !context_ || !panelVisibility_.surfaceModeActive ||
        panelVisibility_.surfaceMapOverlayOpen || hasBlockingModalOpen() || input::editing(*context_)) {
        return {};
    }
    const auto held = [&](SDL_Scancode code) noexcept {
        const auto index = static_cast<std::size_t>(code);
        return index < pointerInput_.heldKeys.size() && pointerInput_.heldKeys[index];
    };
    const double ascend = held(SDL_SCANCODE_SPACE) ? 1.0 : 0.0;
    const double descend = (held(SDL_SCANCODE_LCTRL) || held(SDL_SCANCODE_RCTRL)) ? 1.0 : 0.0;
    return engine::surfaceExplorer::SurfaceMotion{
        .forward = (held(SDL_SCANCODE_W) ? 1.0 : 0.0) - (held(SDL_SCANCODE_S) ? 1.0 : 0.0),
        .lateral = (held(SDL_SCANCODE_D) ? 1.0 : 0.0) - (held(SDL_SCANCODE_A) ? 1.0 : 0.0),
        .accelerated = held(SDL_SCANCODE_LSHIFT) || held(SDL_SCANCODE_RSHIFT),
        .jump = jump,
        .vertical = ascend - descend,
        .cruiseMetersPerSecond =
            planet_ ? planet_->surfaceState().cruiseMetersPerSecond : engine::surfaceExplorer::flightMetersPerSecond,
    };
}

void DiagnosticHud::handleSurfacePointer(const SDL_Event& event) {
    constexpr double radiansPerMouseUnit = 0.0025;
    if (event.type == SDL_EVENT_MOUSE_WHEEL) {
        const float amount = event.wheel.direction == SDL_MOUSEWHEEL_FLIPPED ? -event.wheel.y : event.wheel.y;
        if (pointerInput_.surfaceLookCaptured) {
            if (planet_ != nullptr && amount != 0.0f) {
                if (const auto adjusted = planet_->adjustSurfaceCruiseSpeed(static_cast<double>(amount)); !adjusted) {
                    setFeedback(adjusted.error());
                }
            }
            return;
        }
        movePointer(event.wheel.mouse_x, event.wheel.mouse_y);
        if (isPointerOverPlanetCanvas(event.wheel.mouse_x, event.wheel.mouse_y)) {
            if (planet_ != nullptr && amount != 0.0f) {
                if (const auto adjusted = planet_->adjustSurfaceCruiseSpeed(static_cast<double>(amount)); !adjusted) {
                    setFeedback(adjusted.error());
                }
            }
        } else {
            context_->ProcessMouseWheel(-amount, 0);
        }
        return;
    }

    if (event.type == SDL_EVENT_MOUSE_MOTION) {
        if (pointerInput_.surfaceLookCaptured) {
            if (planet_) {
                if (const auto turned =
                        planet_->turnSurface(static_cast<double>(event.motion.xrel) * radiansPerMouseUnit,
                                             -static_cast<double>(event.motion.yrel) * radiansPerMouseUnit);
                    !turned) {
                    setFeedback(turned.error());
                }
            }
            return;
        }
        movePointer(event.motion.x, event.motion.y);
        return;
    }

    if (event.button.button == SDL_BUTTON_LEFT) {
        const bool shiftHeld = pointerInput_.heldKeys.test(static_cast<std::size_t>(SDL_SCANCODE_LSHIFT)) ||
                               pointerInput_.heldKeys.test(static_cast<std::size_t>(SDL_SCANCODE_RSHIFT)) ||
                               (SDL_GetModState() & SDL_KMOD_SHIFT) != 0U;
        if (pointerInput_.surfaceLookCaptured) {
            if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN && shiftHeld && planet_ != nullptr) {
                if (const auto outcome = planet_->teleportSurfaceAim(); !outcome) {
                    setFeedback(outcome.error());
                }
            }
            return;
        }
        const SDL_FPoint point{event.button.x, event.button.y};
        movePointer(point.x, point.y);
        if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN) {
            if (panelVisibility_.surfaceInspectorVisible) {
                if (shiftHeld && planet_ != nullptr && isPointerOverPlanetCanvas(point.x, point.y)) {
                    if (const auto outcome = planet_->teleportSurfaceAim(); !outcome) {
                        setFeedback(outcome.error());
                    }
                } else if (render::interfaceBackend::isPointInsideSurfaceInspectorOverlay(document_, point.x,
                                                                                          point.y)) {
                    handleInterfaceLeftButtonDown(event.button);
                } else if (isPointerOverPlanetCanvas(point.x, point.y)) {
                    document_->Focus();
                    inspectSurfaceAtLogicalPoint(point.x, point.y);
                } else {
                    handleInterfaceLeftButtonDown(event.button);
                }
            } else if (isPointerOverPlanetCanvas(point.x, point.y)) {
                document_->Focus();
                if (shiftHeld && planet_ != nullptr) {
                    if (const auto outcome = planet_->teleportSurfaceAim(); !outcome) {
                        setFeedback(outcome.error());
                    }
                } else {
                    acquireSurfacePointerLock(true);
                }
            } else {
                handleInterfaceLeftButtonDown(event.button);
            }
        } else {
            handleInterfaceLeftButtonUp(event.button);
        }
    }
}

void DiagnosticHud::handleSurfaceKeyboard(const SDL_KeyboardEvent& event) {
    if (!planet_) {
        return;
    }
    const auto reportIfFailed = [this](const PlanetControl::Result& result) {
        if (!result) {
            setFeedback(result.error());
        }
    };
    const SDL_Keycode key = event.key;
    constexpr double arrowTurnRadians = 0.08;
    if (key == SDLK_SPACE) {
        if (event.repeat) {
            return;
        }
        constexpr std::uint64_t doublePressWindowNanoseconds = 380'000'000U;
        const std::uint64_t now = event.timestamp == 0U ? SDL_GetTicksNS() : event.timestamp;
        if (pointerInput_.lastSurfaceSpaceNanoseconds > 0U && now >= pointerInput_.lastSurfaceSpaceNanoseconds &&
            now - pointerInput_.lastSurfaceSpaceNanoseconds <= doublePressWindowNanoseconds) {
            reportIfFailed(planet_->toggleSurfaceFlight());
            pointerInput_.lastSurfaceSpaceNanoseconds = 0U;
            pointerInput_.pendingSurfaceJump = false;
        } else {
            pointerInput_.lastSurfaceSpaceNanoseconds = now;
            if (!planet_->surfaceState().explorer.flying) {
                pointerInput_.pendingSurfaceJump = true;
            }
        }
        return;
    }
    const bool isFlightContinuousAdjustKey = key == SDLK_LEFT || key == SDLK_RIGHT || key == SDLK_UP ||
                                             key == SDLK_DOWN || key == SDLK_LEFTBRACKET || key == SDLK_RIGHTBRACKET;
    if (event.repeat && !isFlightContinuousAdjustKey) {
        return;
    }
    if ((event.mod & SDL_KMOD_CTRL) != 0U && !isFlightContinuousAdjustKey) {
        return;
    }
    const SDL_Keycode shortcut = event.scancode == SDL_SCANCODE_0        ? SDLK_0
                                 : event.scancode == SDL_SCANCODE_1      ? SDLK_1
                                 : event.scancode == SDL_SCANCODE_2      ? SDLK_2
                                 : event.scancode == SDL_SCANCODE_3      ? SDLK_3
                                 : event.scancode == SDL_SCANCODE_4      ? SDLK_4
                                 : event.scancode == SDL_SCANCODE_MINUS  ? SDLK_MINUS
                                 : event.scancode == SDL_SCANCODE_EQUALS ? SDLK_EQUALS
                                                                         : key;
    using engine::liveSurfaceTime::DayNightTimeScalePreset;
    switch (shortcut) {
    case SDLK_F:
        reportIfFailed(planet_->cycleSurfaceFlashlightMode());
        break;
    case SDLK_P:
        reportIfFailed(planet_->toggleSurfaceLiveTime());
        break;
    case SDLK_0:
    case SDLK_KP_0:
        reportIfFailed(planet_->setSurfaceDayNightTimeScalePreset(DayNightTimeScalePreset::Paused));
        break;
    case SDLK_1:
    case SDLK_KP_1:
        reportIfFailed(planet_->setSurfaceDayNightTimeScalePreset(DayNightTimeScalePreset::RealTime));
        break;
    case SDLK_2:
    case SDLK_KP_2:
        reportIfFailed(planet_->setSurfaceDayNightTimeScalePreset(DayNightTimeScalePreset::DefaultAccelerated));
        break;
    case SDLK_3:
    case SDLK_KP_3:
        reportIfFailed(planet_->setSurfaceDayNightTimeScalePreset(DayNightTimeScalePreset::Fast));
        break;
    case SDLK_4:
    case SDLK_KP_4:
        reportIfFailed(planet_->setSurfaceDayNightTimeScalePreset(DayNightTimeScalePreset::TimeLapse));
        break;
    case SDLK_MINUS:
    case SDLK_KP_MINUS:
        reportIfFailed(planet_->stepSurfaceDayNightTimeScalePreset(-1));
        break;
    case SDLK_EQUALS:
    case SDLK_PLUS:
    case SDLK_KP_PLUS:
        reportIfFailed(planet_->stepSurfaceDayNightTimeScalePreset(1));
        break;
    case SDLK_COMMA:
        reportIfFailed(planet_->stepSurfaceDayTimeJumpPreset(-1));
        break;
    case SDLK_PERIOD:
        reportIfFailed(planet_->stepSurfaceDayTimeJumpPreset(1));
        break;
    case SDLK_T:
        reportIfFailed(planet_->requestJumpSurfaceDayTime());
        break;
    case SDLK_LEFTBRACKET:
        reportIfFailed(planet_->adjustSurfaceCruiseSpeed(-1.0));
        break;
    case SDLK_RIGHTBRACKET:
        reportIfFailed(planet_->adjustSurfaceCruiseSpeed(1.0));
        break;
    case SDLK_LEFT:
        reportIfFailed(planet_->turnSurface(-arrowTurnRadians, 0.0));
        break;
    case SDLK_RIGHT:
        reportIfFailed(planet_->turnSurface(arrowTurnRadians, 0.0));
        break;
    case SDLK_UP:
        reportIfFailed(planet_->turnSurface(0.0, arrowTurnRadians));
        break;
    case SDLK_DOWN:
        reportIfFailed(planet_->turnSurface(0.0, -arrowTurnRadians));
        break;
    default:
        break;
    }
}

void DiagnosticHud::toggleSurfaceInspector() {
    if (!planet_ || !panelVisibility_.surfaceModeActive || panelVisibility_.surfaceMapOverlayOpen) {
        return;
    }
    if (panelVisibility_.surfaceInspectorVisible) {
        closeSurfaceInspector();
        return;
    }
    releaseSurfacePointerLock();
    const auto inspected = planet_->inspectSurfaceScreenPoint(
        0.5, 0.5, engine::surfaceInspection::defaultSurfaceInspectionMaximumDistanceMeters, true);
    if (!inspected) {
        setFeedback(inspected.error());
        return;
    }
    panelVisibility_.surfaceInspectorVisible = true;
    updateLayout();
}

void DiagnosticHud::closeSurfaceInspector() {
    if (!panelVisibility_.surfaceInspectorVisible && (!planet_ || !planet_->surfaceInspectorVisible())) {
        return;
    }
    panelVisibility_.surfaceInspectorVisible = false;
    if (planet_) {
        planet_->setSurfaceInspectorVisible(false);
    }
    updateLayout();
}

void DiagnosticHud::copySurfaceInspectionReport() {
    if (!planet_) {
        return;
    }
    const auto report = planet_->surfaceInspectionReport();
    if (!report) {
        return;
    }
    const std::string summary = engine::surfaceInspection::formatSurfacePointInspectionClipboardSummary(*report);
    if (SDL_SetClipboardText(summary.c_str())) {
        setFeedback("Copied surface inspection report to clipboard.");
    } else {
        setFeedback("Could not copy surface inspection report to clipboard.");
    }
}

void DiagnosticHud::inspectSurfaceAtLogicalPoint(float horizontalLogical, float verticalLogical) {
    if (!planet_) {
        return;
    }
    const SDL_Rect viewport = planetViewport();
    if (viewport.w <= 0 || viewport.h <= 0) {
        return;
    }
    const double pixelX = static_cast<double>(horizontalLogical) * static_cast<double>(displayDensityScale_);
    const double pixelY = static_cast<double>(verticalLogical) * static_cast<double>(displayDensityScale_);
    const double normalizedX =
        std::clamp((pixelX - static_cast<double>(viewport.x)) / static_cast<double>(viewport.w), 0.0, 1.0);
    const double normalizedY =
        std::clamp((pixelY - static_cast<double>(viewport.y)) / static_cast<double>(viewport.h), 0.0, 1.0);
    const auto inspected = planet_->inspectSurfaceScreenPoint(
        normalizedX, normalizedY, engine::surfaceInspection::defaultSurfaceInspectionMaximumDistanceMeters, true);
    if (!inspected) {
        setFeedback(inspected.error());
    }
}

} // namespace derivean::application::ui
