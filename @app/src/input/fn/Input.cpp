#include "input/type/InputState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::app {
namespace {

constexpr float kMaxPitch = 1.55f; // ~88.8°
constexpr float kMouseSensitivity = 0.0022f;

void stepTimeRate(double& rate, bool faster) {
    static constexpr double kRates[] = {0.0, 1.0, 10.0, 60.0, 600.0, 3600.0, 21600.0, 86400.0, 604800.0};
    constexpr int n = int(sizeof(kRates) / sizeof(kRates[0]));
    int best = 1;
    double bestDiff = 1e30;
    for (int i = 0; i < n; ++i) {
        const double d = std::abs(rate - kRates[i]);
        if (d < bestDiff) { bestDiff = d; best = i; }
    }
    best = std::clamp(best + (faster ? 1 : -1), 0, n - 1);
    rate = kRates[best];
}

} // namespace

void handleInputEvent(InputState& in, const SDL_Event& ev, SDL_Window* window) {
    if (ev.type == SDL_EVENT_QUIT) {
        in.quitRequested = true;
        return;
    }

    if (ev.type == SDL_EVENT_KEY_DOWN && !ev.key.repeat) {
        const SDL_Keycode key = ev.key.key;
        const bool shift = (ev.key.mod & SDL_KMOD_SHIFT) != 0;
        if (key == SDLK_ESCAPE) {
            if (in.globeOpen) {
                in.globeOpen = false;
                SDL_SetWindowRelativeMouseMode(window, true);
            } else {
                in.menuOpen = !in.menuOpen;
                SDL_SetWindowRelativeMouseMode(window, !in.menuOpen);
            }
            return;
        }
        if (key == SDLK_M && !in.menuOpen) {
            in.globeOpen = !in.globeOpen;
            in.globeDragging = false;
            SDL_SetWindowRelativeMouseMode(window, !in.globeOpen);
            return;
        }
        if (key == SDLK_F3) {
            in.showPerf = !in.showPerf;
            return;
        }
        if (in.menuOpen || in.globeOpen) return;

        switch (key) {
            case SDLK_F:
                in.queuedFlyToggle = true;
                break;
            case SDLK_L: {
                const uint8_t next = (uint8_t(in.flashlight) + 1u) % 4u;
                in.flashlight = derivean::render::FlashlightMode(next);
                break;
            }
            case SDLK_P:
                in.plainShading = !in.plainShading;
                break;
            case SDLK_V:
                in.zoomToggle = !in.zoomToggle;
                break;
            case SDLK_C:
                in.zoomHold = true;
                break;
            case SDLK_0:
                in.timeRate = (in.timeRate <= 0.001) ? 1.0 : 0.0;
                break;
            case SDLK_1:
                in.timeRate = 1.0;
                break;
            case SDLK_LEFTBRACKET:
                stepTimeRate(in.timeRate, false);
                break;
            case SDLK_RIGHTBRACKET:
                stepTimeRate(in.timeRate, true);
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
        if (ev.key.key == SDLK_C) in.zoomHold = false;
        return;
    }

    if (in.menuOpen) return;

    if (in.globeOpen) {
        if (ev.type == SDL_EVENT_MOUSE_BUTTON_DOWN && ev.button.button == SDL_BUTTON_LEFT) {
            in.globeDragging = true;
            in.globeDragged = false;
            in.globeDragStartX = ev.button.x;
            in.globeDragStartY = ev.button.y;
        } else if (ev.type == SDL_EVENT_MOUSE_MOTION && in.globeDragging) {
            if (std::hypot(ev.motion.x - in.globeDragStartX, ev.motion.y - in.globeDragStartY) > 4.0f) {
                in.globeDragged = true;
            }
            in.globeView.yaw -= ev.motion.xrel * 0.0055f;
            in.globeView.pitch = std::clamp(in.globeView.pitch + ev.motion.yrel * 0.0055f, -1.48f, 1.48f);
        } else if (ev.type == SDL_EVENT_MOUSE_BUTTON_UP && ev.button.button == SDL_BUTTON_LEFT) {
            if (in.globeDragging && !in.globeDragged) {
                int lw = 1440, lh = 900;
                SDL_GetWindowSize(window, &lw, &lh);
                const float nx = ev.button.x / float(std::max(lw, 1));
                const float ny = ev.button.y / float(std::max(lh, 1));
                const float aspect = float(std::max(lw, 1)) / float(std::max(lh, 1));
                if (auto hit = derivean::render::GlobeRenderer::raycast(nx, ny, aspect, in.globeView)) {
                    in.queuedTeleportSphere = *hit;
                    in.globeOpen = false;
                    SDL_SetWindowRelativeMouseMode(window, true);
                }
            }
            in.globeDragging = false;
        } else if (ev.type == SDL_EVENT_MOUSE_WHEEL) {
            in.globeView.distance = std::clamp(in.globeView.distance * std::pow(0.90f, ev.wheel.y), 1.35f, 5.2f);
        }
        return;
    }

    if (ev.type == SDL_EVENT_MOUSE_MOTION) {
        if (SDL_GetWindowRelativeMouseMode(window)) {
            const float zoomScale = (in.zoomHold || in.zoomToggle) ? 0.30f : 1.0f;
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
            if (shift) in.queuedTeleportAim = true;
            else in.queuedDig = true;
        } else if (ev.button.button == SDL_BUTTON_RIGHT) {
            in.queuedPlace = true;
        }
    }
}

derivean::Command buildEngineCommand(InputState& in, double dt) {
    derivean::Command cmd{};
    cmd.elapsed = std::clamp(dt, 0.001, 0.05);
    cmd.active = !in.menuOpen && !in.globeOpen;
    cmd.timeRate = in.timeRate;
    cmd.timeJump = in.queuedTimeJump;
    in.queuedTimeJump = 0.0;
    if (in.queuedTeleportSphere) {
        cmd.teleportSphere = in.queuedTeleportSphere;
        in.queuedTeleportSphere.reset();
    }

    const float cp = std::cos(in.pitch);
    const float sp = std::sin(in.pitch);
    const float cy = std::cos(in.yaw);
    const float sy = std::sin(in.yaw);
    cmd.direction = {-double(sy * cp), double(sp), -double(cy * cp)};

    if (in.menuOpen || in.globeOpen) return cmd;

    const bool* keys = SDL_GetKeyboardState(nullptr);
    float rightInput = 0.0f;
    float fwdInput = 0.0f;
    if (keys[SDL_SCANCODE_D]) rightInput += 1.0f;
    if (keys[SDL_SCANCODE_A]) rightInput -= 1.0f;
    if (keys[SDL_SCANCODE_W]) fwdInput += 1.0f;
    if (keys[SDL_SCANCODE_S]) fwdInput -= 1.0f;

    // Project horizontal WASD onto world XZ aligned with camera yaw.
    const float fx = -sy, fz = -cy;
    const float rx = cy, rz = -sy;
    float mx = fx * fwdInput + rx * rightInput;
    float mz = fz * fwdInput + rz * rightInput;
    const float len = std::hypot(mx, mz);
    if (len > 1e-4f) {
        mx /= len;
        mz /= len;
    }
    cmd.x = mx;
    cmd.z = mz;

    cmd.jump = keys[SDL_SCANCODE_SPACE];
    cmd.sprint = keys[SDL_SCANCODE_LSHIFT] || keys[SDL_SCANCODE_RSHIFT];
    cmd.boost = cmd.sprint;
    cmd.ascend = (keys[SDL_SCANCODE_SPACE] ? 1.0f : 0.0f)
               - ((keys[SDL_SCANCODE_LCTRL] || keys[SDL_SCANCODE_RCTRL]) ? 1.0f : 0.0f);

    cmd.fly = in.queuedFlyToggle;
    cmd.dig = in.queuedDig;
    cmd.place = in.queuedPlace;
    cmd.teleportAim = in.queuedTeleportAim;

    in.queuedFlyToggle = false;
    in.queuedDig = false;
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
    return (in.zoomHold || in.zoomToggle) ? 16.0f : 62.0f;
}

} // namespace derivean::app
