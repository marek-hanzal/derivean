#pragma once

#include "scene/schema/SandboxWeatherPreset.hpp"
#include "world/schema/PlanetAtmosphericRenderingState.hpp"

#include <algorithm>
#include <cmath>
#include <glm/vec3.hpp>

namespace derivean::sandbox {

// Derives a deterministic cloud/weather atmospheric optical configuration from the sandbox planet's base atmosphere
// and local scene elevation so Cumulus High clears alpine peaks, Alpine Low wraps terrain features for 3D fly-through,
// Clear removes low clouds cleanly, and D6 Overcast drives deep turbulent multi-layer overcast attenuation.
[[nodiscard]] inline render::world::PlanetAtmosphericRenderingState applySandboxWeatherPreset(
    const render::world::PlanetAtmosphericRenderingState& baseAtmosphere, SandboxWeatherPreset preset,
    double anchorGroundElevationMeters) noexcept {
    render::world::PlanetAtmosphericRenderingState state = baseAtmosphere;
    if (!(state.surfaceAtmosphericPressureScale > 0.0)) {
        return state;
    }

    const double safeGroundElevationMeters =
        std::isfinite(anchorGroundElevationMeters) ? std::max(anchorGroundElevationMeters, 0.0) : 0.0;
    auto& optics = state.atmosphericOptics;

    switch (preset) {
    case SandboxWeatherPreset::Clear: {
        optics.cloudDeckAltitudeCoverageAndExtinction = {0.0f, 0.0f, 0.0f, 0.0f};
        optics.cloudAlbedoAndPhaseAsymmetry = {0.96f, 0.98f, 1.00f, 0.82f};
        optics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry = {
            static_cast<float>(std::max(9500.0, safeGroundElevationMeters + 5800.0)),
            0.14f,
            0.16f,
            0.78f,
        };
        optics.mieOpticalDepthAndMultiScatterWeight.x *= 0.40f;
        optics.mieOpticalDepthAndMultiScatterWeight.y *= 0.40f;
        optics.mieOpticalDepthAndMultiScatterWeight.z *= 0.40f;
        optics.mieOpticalDepthAndMultiScatterWeight.w = std::min(optics.mieOpticalDepthAndMultiScatterWeight.w, 0.16f);
        optics.lowerBoundaryThermalRadianceAndFogExtinction.w *= 0.35f;
        return state;
    }
    case SandboxWeatherPreset::CumulusHigh: {
        const float cloudBaseMeters = static_cast<float>(std::max(1450.0, safeGroundElevationMeters + 950.0));
        constexpr float cloudThicknessMeters = 2200.0f;
        optics.cloudDeckAltitudeCoverageAndExtinction = {cloudBaseMeters, cloudThicknessMeters, 0.45f, 0.0155f};
        optics.cloudAlbedoAndPhaseAsymmetry = {0.97f, 0.985f, 1.00f, 0.85f};
        optics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry = {
            std::max(9800.0f, cloudBaseMeters + cloudThicknessMeters + 4400.0f),
            0.34f,
            0.42f,
            0.80f,
        };
        return state;
    }
    case SandboxWeatherPreset::AlpineLow: {
        const float cloudBaseMeters = static_cast<float>(std::max(140.0, safeGroundElevationMeters + 95.0));
        constexpr float cloudThicknessMeters = 1250.0f;
        optics.cloudDeckAltitudeCoverageAndExtinction = {cloudBaseMeters, cloudThicknessMeters, 0.45f, 0.0125f};
        optics.cloudAlbedoAndPhaseAsymmetry = {0.96f, 0.98f, 1.00f, 0.84f};
        optics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry = {
            std::max(9200.0f, cloudBaseMeters + cloudThicknessMeters + 4600.0f),
            0.30f,
            0.38f,
            0.80f,
        };
        return state;
    }
    case SandboxWeatherPreset::OvercastD6: {
        const float cloudBaseMeters = static_cast<float>(std::max(1250.0, safeGroundElevationMeters + 780.0));
        constexpr float cloudThicknessMeters = 2900.0f;
        optics.cloudDeckAltitudeCoverageAndExtinction = {cloudBaseMeters, cloudThicknessMeters, 0.85f, 0.0175f};
        optics.cloudAlbedoAndPhaseAsymmetry = {0.94f, 0.96f, 0.995f, 0.83f};
        optics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry = {
            std::max(10200.0f, cloudBaseMeters + cloudThicknessMeters + 4200.0f),
            0.22f,
            0.22f,
            0.78f,
        };
        // Keep 1-bar Rayleigh multi-scattering (do NOT inflate to dense >2 bar steam) so the thick 3D stratocumulus
        // rolls cast authentic dramatic dark-slate storm bellies and silver-grey breaks while strongly attenuating sun.
        optics.mieOpticalDepthAndMultiScatterWeight.x = std::max(optics.mieOpticalDepthAndMultiScatterWeight.x, 0.085f);
        optics.mieOpticalDepthAndMultiScatterWeight.y = std::max(optics.mieOpticalDepthAndMultiScatterWeight.y, 0.090f);
        optics.mieOpticalDepthAndMultiScatterWeight.z = std::max(optics.mieOpticalDepthAndMultiScatterWeight.z, 0.095f);
        optics.mieOpticalDepthAndMultiScatterWeight.w = std::min(optics.mieOpticalDepthAndMultiScatterWeight.w, 0.14f);
        return state;
    }
    case SandboxWeatherPreset::Cirrus: {
        // Isolate freezing-tropopause wispy ice-crystal cirrus sheets with zero lower cumulus deck.
        optics.cloudDeckAltitudeCoverageAndExtinction = {0.0f, 0.0f, 0.0f, 0.0f};
        optics.cloudAlbedoAndPhaseAsymmetry = {0.96f, 0.98f, 1.00f, 0.82f};
        optics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry = {
            static_cast<float>(std::max(9200.0, safeGroundElevationMeters + 5600.0)),
            0.52f,
            0.66f,
            0.78f,
        };
        optics.mieOpticalDepthAndMultiScatterWeight.x *= 0.65f;
        optics.mieOpticalDepthAndMultiScatterWeight.y *= 0.65f;
        optics.mieOpticalDepthAndMultiScatterWeight.z *= 0.65f;
        return state;
    }
    case SandboxWeatherPreset::MultiLayerCombo: {
        // Layer 0 low cumulus + automatic Layer 1 mid altocumulus/altostratus + Layer 2 high ice cirrus.
        const float cloudBaseMeters = static_cast<float>(std::max(1450.0, safeGroundElevationMeters + 900.0));
        constexpr float cloudThicknessMeters = 2000.0f;
        optics.cloudDeckAltitudeCoverageAndExtinction = {cloudBaseMeters, cloudThicknessMeters, 0.56f, 0.0145f};
        optics.cloudAlbedoAndPhaseAsymmetry = {0.97f, 0.985f, 1.00f, 0.84f};
        optics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry = {
            std::max(9800.0f, cloudBaseMeters + cloudThicknessMeters + 4200.0f),
            0.42f,
            0.54f,
            0.78f,
        };
        return state;
    }
    case SandboxWeatherPreset::TerrainBounce: {
        // Broad low broken deck over high-albedo snowpack vs dark ocean to showcase #807 Ice Blink / Water Sky.
        const float cloudBaseMeters = static_cast<float>(std::max(950.0, safeGroundElevationMeters + 650.0));
        constexpr float cloudThicknessMeters = 1650.0f;
        optics.cloudDeckAltitudeCoverageAndExtinction = {cloudBaseMeters, cloudThicknessMeters, 0.74f, 0.0155f};
        optics.cloudAlbedoAndPhaseAsymmetry = {0.96f, 0.98f, 1.00f, 0.80f};
        optics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry = {
            std::max(9800.0f, cloudBaseMeters + cloudThicknessMeters + 4400.0f),
            0.16f,
            0.18f,
            0.78f,
        };
        return state;
    }
    }
    return state;
}

} // namespace derivean::sandbox
