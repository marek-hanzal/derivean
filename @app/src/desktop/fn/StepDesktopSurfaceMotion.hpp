#pragma once

#include "desktop/schema/DesktopScene.hpp"
#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"
#include "ui/service/DiagnosticHud.hpp"

namespace derivean::application {

// Advances 3D surface camera movement and live local time when the player is actively exploring on the ground.
[[nodiscard]] inline bool stepDesktopSurfaceMotion(DesktopScene& scene, ui::DiagnosticHud& desktop,
                                                   double elapsedSeconds) {
    if (!scene.planet.surfaceActive() || scene.planet.surfaceMapOverlayOpen() || desktop.setupVisible() ||
        desktop.helpVisible() || desktop.homeMenuVisible() || elapsedSeconds <= 0.0) {
        return false;
    }
    bool activeMotion = false;
    const auto motion = desktop.consumeSurfaceMotion();
    const auto& explorer = scene.planet.surfaceState().explorer;
    const bool driving =
        motion.forward != 0.0 || motion.lateral != 0.0 || (explorer.flying && motion.vertical != 0.0) || motion.jump;
    const bool airborne =
        !explorer.flying && (explorer.altitudeMeters > 0.0 || explorer.radialVelocityMetersPerSecond != 0.0);
    const bool transitioning = engine::surfaceExplorer::hasActiveSurfaceExplorerTransition(explorer);
    if ((driving || airborne || transitioning) && scene.planet.stepSurfaceMotion(motion, elapsedSeconds)) {
        activeMotion = true;
    }
    if (scene.planet.surfaceState().liveTimePlaying && !scene.planet.hasPendingSurfaceTimeTransition() &&
        scene.planet.stepSurfaceLiveTime(elapsedSeconds)) {
        activeMotion = true;
    }
    return activeMotion;
}

} // namespace derivean::application
