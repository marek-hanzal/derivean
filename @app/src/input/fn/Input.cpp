// World and globe input. Both share SDL pointer ownership and the same control state (359 lines).
#include "input/type/InputState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::app {
namespace {

constexpr float kMaxPitch = 1.54f;
constexpr float kMouseSensitivity = 0.0024f;
constexpr double kCutIntervalSec = 0.180;
constexpr double kDoubleSpaceWindowSec = 0.280;

double nowSec() {
    return double(SDL_GetTicksNS()) * 1e-9;
}

} // namespace

void handleInputEvent(InputState& in, const SDL_Event& ev, SDL_Window* window,
                      bool overUi, bool worldActive, bool canLandOnGlobe, bool canCloseMenu) {
    if (ev.type == SDL_EVENT_QUIT) {
        in.quitRequested = true;
        return;
    }

    if (ev.type == SDL_EVENT_KEY_DOWN && !ev.key.repeat) {
        const SDL_Keycode key = ev.key.key;
        const bool shift = (ev.key.mod & SDL_KMOD_SHIFT) != 0;
        if (key == SDLK_ESCAPE) {
            in.digHolding = false;
            in.lastSpaceDownSec = -1e9;
            if (worldActive && in.globeOpen) {
                in.globeOpen = false;
                SDL_SetWindowRelativeMouseMode(window, true);
            } else if (!in.menuOpen || canCloseMenu) {
                in.menuOpen = !in.menuOpen;
                SDL_SetWindowRelativeMouseMode(window, worldActive && !in.menuOpen && !in.globeOpen);
            }
            return;
        }
        if (key == SDLK_M && !in.menuOpen && worldActive) {
            in.digHolding = false;
            in.lastSpaceDownSec = -1e9;
            in.globeDragging = false;
            if (!in.globeOpen) {
                in.globeOpen = true;
                in.globeMode = GlobeMode::Player;
            } else if (in.globeMode != GlobeMode::Player) {
                in.globeMode = GlobeMode::Player;
            } else {
                in.globeOpen = false;
            }
            SDL_SetWindowRelativeMouseMode(window, !in.globeOpen);
            return;
        }
        if (key == SDLK_I && !in.menuOpen) {
            if (shift && worldActive && !in.globeOpen) {
                in.showInspect = !in.showInspect;
                return;
            }
            if (!shift && worldActive) {
                in.digHolding = false;
                in.lastSpaceDownSec = -1e9;
                in.globeDragging = false;
                if (!in.globeOpen) {
                    in.globeOpen = true;
                    in.globeMode = GlobeMode::Inspector;
                } else if (in.globeMode != GlobeMode::Inspector) {
                    in.globeMode = GlobeMode::Inspector;
                } else {
                    in.globeOpen = false;
                }
                SDL_SetWindowRelativeMouseMode(window, !in.globeOpen);
                return;
            }
            if (!shift && !worldActive && in.globeOpen) {
                in.globeMode = (in.globeMode == GlobeMode::Inspector) ? GlobeMode::Player : GlobeMode::Inspector;
                return;
            }
        }
        if (key == SDLK_F3) {
            in.showPerf = !in.showPerf;
            return;
        }
        if (in.menuOpen) return;
        if (key == SDLK_F8) {
            in.copyLocatorRequested = true;
            return;
        }
        if (in.globeOpen) {
            const bool inspector = (in.globeMode == GlobeMode::Inspector);
            switch (key) {
                case SDLK_P: in.globeView.flatMap = !in.globeView.flatMap; break;
                case SDLK_R: in.globeView.showScale = !in.globeView.showScale; break;
                case SDLK_G: in.globeView.showGrid = !in.globeView.showGrid; break;
                case SDLK_C: if (worldActive) in.globeCentreRequested = true; break;
                case SDLK_SPACE:
                    if (!worldActive) in.globeStopResumeRequested = true;
                    break;
                case SDLK_1: if (inspector) in.globeView.lens = 0; break;
                case SDLK_2: if (inspector) in.globeView.lens = 1; break;
                case SDLK_3: if (inspector) in.globeView.lens = 2; break;
                case SDLK_4: if (inspector) in.globeView.lens = 3; break;
                case SDLK_5: if (inspector) in.globeView.lens = 4; break;
                case SDLK_6: if (inspector) in.globeView.lens = 5; break;
                case SDLK_7: if (inspector) in.globeView.lens = 6; break;
                case SDLK_8: if (inspector) in.globeView.lens = 7; break;
                case SDLK_T: if (inspector) in.globeView.showPlates = !in.globeView.showPlates; break;
                case SDLK_W: if (inspector) in.globeView.showWeatherPins = !in.globeView.showWeatherPins; break;
                case SDLK_F: if (inspector) in.globeView.unlit = !in.globeView.unlit; break;
                case SDLK_V: if (inspector && worldActive) in.globeVolcanoes = !in.globeVolcanoes; break;
                default: break;
            }
            return;
        }
        if (!worldActive) return;

        switch (key) {
            case SDLK_SPACE: {
                const double t = ev.key.timestamp != 0 ? double(ev.key.timestamp) * 1e-9 : nowSec();
                if (t >= in.lastSpaceDownSec && (t - in.lastSpaceDownSec) <= kDoubleSpaceWindowSec) {
                    in.queuedFlyToggle = true;
                    in.lastSpaceDownSec = -1e9;
                } else {
                    in.lastSpaceDownSec = t;
                    in.queuedJump = true;
                }
                break;
            }
            case SDLK_1:
                in.brushShape = derivean::BrushShape::Sphere;
                break;
            case SDLK_2:
                in.brushShape = derivean::BrushShape::Cube;
                break;
            case SDLK_L: {
                const uint8_t next = (uint8_t(in.flashlight) + 1u) % 4u;
                in.flashlight = derivean::render::FlashlightMode(next);
                break;
            }
            case SDLK_Z:
                in.zoomHold = true;
                break;
            case SDLK_0:
                in.timeRate = (in.timeRate <= 0.001) ? 1.0 : 0.0;
                break;
            case SDLK_T:
                in.queuedTimeJump += shift ? 21600.0 : 3600.0;
                break;
            default:
                break;
        }
        return;
    }

    if (ev.type == SDL_EVENT_KEY_UP) {
        if (ev.key.key == SDLK_Z) in.zoomHold = false;
        return;
    }

    if (in.menuOpen) return;

    if (in.globeOpen) {
        int lw = 1440, lh = 900;
        SDL_GetWindowSize(window, &lw, &lh);
        if (ev.type == SDL_EVENT_MOUSE_MOTION) {
            if (overUi && !in.globeDragging) {
                in.globeMouseX = -1.0f;
                in.globeMouseY = -1.0f;
            } else {
                in.globeMouseX = ev.motion.x / float(std::max(lw, 1));
                in.globeMouseY = ev.motion.y / float(std::max(lh, 1));
            }
            if (in.globeDragging) {
                if (std::hypot(ev.motion.x - in.globeDragStartX, ev.motion.y - in.globeDragStartY) > 4.0f) {
                    in.globeDragged = true;
                }
                if (in.globeView.flatMap) {
                    constexpr float kPi = 3.14159265358979323846f;
                    const float aspect = float(std::max(lw, 1)) / float(std::max(lh, 1));
                    const glm::vec2 scale = derivean::render::GlobeRenderer::flatMapScale(aspect, in.globeView);
                    const float dLon = (ev.motion.xrel / float(std::max(lw, 1))) * (2.0f / std::max(scale.x, 1e-4f)) * kPi;
                    const float dLat = (ev.motion.yrel / float(std::max(lh, 1))) * (2.0f / std::max(scale.y, 1e-4f)) * (kPi * 0.5f);
                    in.globeView.flatCenterLon = std::remainder(in.globeView.flatCenterLon - dLon, 2.0f * kPi);
                    const float maxLat = std::max(0.0f, (kPi * 0.5f) * (1.0f - 1.0f / std::max(in.globeView.flatZoom, 1.0f)));
                    in.globeView.flatCenterLat = std::clamp(in.globeView.flatCenterLat + dLat, -maxLat, maxLat);
                } else {
                    // Geodesic surface-locked drag speed scaled by altitude above globe & viewport height (gentle & precise).
                    const float radPerPx = (2.0f * std::max(0.08f, in.globeView.distance - 0.92f)
                                            * derivean::render::GlobeRenderer::kTanHalfFov)
                                         / float(std::max(lh, 1));
                    const float dragScale = radPerPx * 0.72f;
                    in.globeView.yaw -= ev.motion.xrel * dragScale;
                    in.globeView.pitch = std::clamp(in.globeView.pitch + ev.motion.yrel * dragScale, -1.48f, 1.48f);
                }
            }
        } else if (ev.type == SDL_EVENT_MOUSE_BUTTON_DOWN && ev.button.button == SDL_BUTTON_LEFT && !overUi) {
            in.globeDragging = true;
            in.globeDragged = false;
            in.globeDragStartX = ev.button.x;
            in.globeDragStartY = ev.button.y;
        } else if (ev.type == SDL_EVENT_MOUSE_BUTTON_UP && ev.button.button == SDL_BUTTON_LEFT) {
            if (in.globeDragging && !in.globeDragged && !overUi) {
                const float nx = ev.button.x / float(std::max(lw, 1));
                const float ny = ev.button.y / float(std::max(lh, 1));
                const float aspect = float(std::max(lw, 1)) / float(std::max(lh, 1));
                if (auto hit = derivean::render::GlobeRenderer::raycast(nx, ny, aspect, in.globeView)) {
                    if (worldActive) {
                        in.queuedTeleportSphere = *hit;
                        in.globeOpen = false;
                        SDL_SetWindowRelativeMouseMode(window, true);
                    } else if (canLandOnGlobe) {
                        in.queuedLandingSphere = *hit;
                    }
                }
            }
            in.globeDragging = false;
        } else if (ev.type == SDL_EVENT_MOUSE_WHEEL && !overUi) {
            if (in.globeView.flatMap) {
                constexpr float kPi = 3.14159265358979323846f;
                in.globeView.flatZoom = std::clamp(in.globeView.flatZoom * std::pow(1.12f, ev.wheel.y), 1.0f, 8.0f);
                const float maxLat = std::max(0.0f, (kPi * 0.5f) * (1.0f - 1.0f / std::max(in.globeView.flatZoom, 1.0f)));
                in.globeView.flatCenterLat = std::clamp(in.globeView.flatCenterLat, -maxLat, maxLat);
            } else {
                in.globeView.distance = std::clamp(in.globeView.distance * std::pow(0.90f, ev.wheel.y), 1.18f, 5.2f);
            }
        }
        return;
    }

    if (!worldActive || overUi) return;

    if (ev.type == SDL_EVENT_MOUSE_MOTION) {
        if (SDL_GetWindowRelativeMouseMode(window)) {
            const float zoomScale = in.zoomHold ? 0.30f : 1.0f;
            in.yaw -= ev.motion.xrel * kMouseSensitivity * zoomScale;
            in.pitch = std::clamp(in.pitch - ev.motion.yrel * kMouseSensitivity * zoomScale, -kMaxPitch, kMaxPitch);
        }
    } else if (ev.type == SDL_EVENT_MOUSE_BUTTON_DOWN) {
        if (!SDL_GetWindowRelativeMouseMode(window)) {
            SDL_SetWindowRelativeMouseMode(window, true);
            return;
        }
        const bool shift = (SDL_GetModState() & SDL_KMOD_SHIFT) != 0;
        if (ev.button.button == SDL_BUTTON_LEFT) {
            if (shift) {
                in.queuedTeleportAim = true;
            } else {
                in.queuedDig = true;
                in.digHolding = true;
            }
        } else if (ev.button.button == SDL_BUTTON_RIGHT) {
            in.queuedPlace = true;
        }
    } else if (ev.type == SDL_EVENT_MOUSE_BUTTON_UP) {
        if (ev.button.button == SDL_BUTTON_LEFT) {
            in.digHolding = false;
        }
    } else if (ev.type == SDL_EVENT_MOUSE_WHEEL) {
        if (SDL_GetWindowRelativeMouseMode(window) && ev.wheel.y != 0.0f) {
            const int step = (ev.wheel.y > 0.0f) ? 1 : -1;
            in.brushRadius = std::clamp(in.brushRadius + step, 1, derivean::MaxBrushRadius);
        }
    }
}

derivean::Command buildEngineCommand(InputState& in, const FrameTimeSlice& slice, bool flying) {
    return buildEngineCommand(in, slice.physicsDt, flying, slice.calendarDt, slice.closingActive);
}

derivean::Command buildEngineCommand(InputState& in, double dt, bool flying,
                                     std::optional<double> calendarDt, bool closeActiveCalendar) {
    derivean::Command cmd{};
    cmd.elapsed = std::clamp(dt, 0.001, derivean::MaxPhysicsStepSeconds);
    if (calendarDt) {
        const double boundedCalendarDt = (std::isfinite(*calendarDt) && *calendarDt > 0.0)
            ? std::min(*calendarDt, derivean::MaxCalendarStepSeconds)
            : 0.0;
        if (closeActiveCalendar) {
            cmd.calendarCloseout = boundedCalendarDt;
            cmd.calendarElapsed = 0.0;
        } else {
            cmd.calendarElapsed = boundedCalendarDt;
        }
    }
    cmd.active = !in.menuOpen && !in.globeOpen;
    cmd.radius = in.brushRadius;
    cmd.shape = in.brushShape;
    cmd.timeRate = (in.timeRate <= 0.001) ? 0.0 : 1.0;
    cmd.timeJump = in.queuedTimeJump;
    in.queuedTimeJump = 0.0;
    cmd.calendarTarget = in.queuedCalendarTarget;
    in.queuedCalendarTarget.reset();
    if (in.queuedTeleportSphere) {
        cmd.teleportSphere = in.queuedTeleportSphere;
        in.queuedTeleportSphere.reset();
    }

    const float cp = std::cos(in.pitch);
    const float sp = std::sin(in.pitch);
    const float cy = std::cos(in.yaw);
    const float sy = std::sin(in.yaw);
    cmd.direction = {-double(sy * cp), double(sp), -double(cy * cp)};

    if (in.menuOpen || in.globeOpen) {
        in.queuedFlyToggle = false;
        in.queuedJump = false;
        in.queuedDig = false;
        in.queuedPlace = false;
        in.queuedTeleportAim = false;
        return cmd;
    }

    const bool* keys = SDL_GetKeyboardState(nullptr);
    const float sideways = (keys[SDL_SCANCODE_D] ? 1.0f : 0.0f) - (keys[SDL_SCANCODE_A] ? 1.0f : 0.0f);
    const float forward = (keys[SDL_SCANCODE_S] ? 1.0f : 0.0f) - (keys[SDL_SCANCODE_W] ? 1.0f : 0.0f);
    const float diag = std::max(1.0f, std::hypot(sideways, forward));
    cmd.x = std::clamp((sideways * cy + forward * sy) / diag, -1.0f, 1.0f);
    cmd.z = std::clamp((-sideways * sy + forward * cy) / diag, -1.0f, 1.0f);

    const bool shift = keys[SDL_SCANCODE_LSHIFT] || keys[SDL_SCANCODE_RSHIFT];
    const bool ctrl = keys[SDL_SCANCODE_LCTRL] || keys[SDL_SCANCODE_RCTRL];
    const bool space = keys[SDL_SCANCODE_SPACE];
    const bool keyC = keys[SDL_SCANCODE_C];

    // Exact WorldControls.ts parity: Ctrl = turbo boost, Shift = sprint on foot / descend in flight, Space = jump / ascend.
    cmd.fly = in.queuedFlyToggle;
    cmd.jump = in.queuedJump && !flying && !cmd.fly;
    cmd.sprint = shift && !flying;
    cmd.boost = ctrl;
    cmd.ascend = flying
        ? ((space ? 1.0f : 0.0f) - (shift ? 1.0f : 0.0f))
        : ((space ? 1.0f : 0.0f) - (keyC ? 1.0f : 0.0f));

    const double t = nowSec();
    if ((in.digHolding || in.queuedDig) && (t - in.lastCutTimeSec >= kCutIntervalSec)) {
        cmd.dig = true;
        in.queuedDig = false;
        in.lastCutTimeSec = t;
    }
    cmd.place = in.queuedPlace;
    cmd.teleportAim = in.queuedTeleportAim;

    in.queuedFlyToggle = false;
    in.queuedJump = false;
    in.queuedPlace = false;
    in.queuedTeleportAim = false;
    return cmd;
}

float reprojectYaw(float yaw, const derivean::Position& prevEast, const derivean::Position& prevSouth,
                   const derivean::Position& nextEast, const derivean::Position& nextSouth) {
    const double s = std::sin(double(yaw));
    const double c = std::cos(double(yaw));
    const double fx = -s * prevEast[0] - c * prevSouth[0];
    const double fy = -s * prevEast[1] - c * prevSouth[1];
    const double fz = -s * prevEast[2] - c * prevSouth[2];
    const double nextX = fx * nextEast[0] + fy * nextEast[1] + fz * nextEast[2];
    const double nextZ = fx * nextSouth[0] + fy * nextSouth[1] + fz * nextSouth[2];
    if (std::hypot(nextX, nextZ) < 1e-4) return yaw;
    return float(std::atan2(-nextX, -nextZ));
}

void syncInputBasis(InputState& in, const derivean::SphereFrame& sphere) {
    if (sphere.recentered && in.hasBasis) {
        in.yaw = reprojectYaw(in.yaw, in.lastEast, in.lastSouth, sphere.east, sphere.south);
    }
    in.lastEast = sphere.east;
    in.lastSouth = sphere.south;
    in.hasBasis = true;
}

float targetFovDeg(const InputState& in) {
    return in.zoomHold ? 16.0f : 62.0f;
}

} // namespace derivean::app
