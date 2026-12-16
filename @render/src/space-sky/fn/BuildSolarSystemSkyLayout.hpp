#pragma once

#include "astronomy/constant/SolarSystemOrbitalElements.hpp"
#include "astronomy/schema/SolarSystemEphemerisState.hpp"
#include "space-sky/schema/SolarSystemSkyLayout.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::render::world {

// Packs authoritative Keplerian Solar System planets, ecliptic pole (Zodiacal Light), and periodic
// Great Comet into GPU uniform layout. Applies smooth monotonic display-prominence scaling (in the
// spirit of ComputeSolarLunarDisplayScale) so bright planets read as unmistakable colored beacons
// in both 3D surface night skies and orbital globe views while strictly preserving Mallama & Hilton
// (2018) brightness ordering (Venus > Jupiter > Mars/Saturn > Mercury > Uranus > Neptune).
[[nodiscard]] inline SolarSystemSkyLayout buildSolarSystemSkyLayout(
    const ::derivean::simulation::astronomy::SolarSystemEphemerisState& solarSystem,
    float solarIrradianceScale) noexcept {
    SolarSystemSkyLayout layout{};
    const auto packVectorAndScalar = [](const ::derivean::simulation::math::Vector3Double& vector, double scalar) {
        return glm::vec4{static_cast<float>(vector.coordinateX), static_cast<float>(vector.coordinateY),
                         static_cast<float>(vector.coordinateZ), static_cast<float>(scalar)};
    };

    const double clampedSolarScale = std::clamp(static_cast<double>(solarIrradianceScale), 0.0, 1.5);
    layout.eclipticNorthAndZodiacalScale =
        packVectorAndScalar(solarSystem.eclipticNorthDirectionUnit, clampedSolarScale);
    if (!(clampedSolarScale > 0.0)) {
        return layout;
    }

    static_assert(spaceSkyPlanetCount == ::derivean::simulation::astronomy::solarSystemVisiblePlanetCount);
    for (std::size_t planetIndex = 0U; planetIndex < spaceSkyPlanetCount; ++planetIndex) {
        const auto& planet = solarSystem.planets[planetIndex];
        // Smooth monotonic compression of the 10^5 flux span between Venus (V=-4.5) and Neptune (V=+7.8):
        const double perceptualWeight =
            std::clamp(std::pow(10.0, -0.092 * (planet.apparentVisualMagnitude + 4.4)), 0.055, 1.25);

        // Astronomical yet unmistakable optical core radius [rad] (~0.9..2.1 px at 1080p 62 deg FOV),
        // gently reflecting physical apparent size and brightness without cartoonish oversized discs.
        const double displayCoreAngularRadiusRadians =
            std::max(planet.apparentAngularRadiusRadians, 0.00088 + 0.00118 * std::pow(perceptualWeight, 0.85));

        // Linear peak beacon radiance calibrated for AgX Punchy display transform:
        // Venus ~9.5, Jupiter ~6.0, Mars opposition ~5.2 / mid ~2.8, Saturn ~3.5, Uranus ~0.95, Neptune ~0.62.
        const double peakRadianceScale = clampedSolarScale * (0.35 + 8.6 * std::pow(perceptualWeight, 1.32));
        const double glintScale = clampedSolarScale * std::pow(perceptualWeight, 1.15);

        layout.planetDirectionAndAngularRadius[planetIndex] =
            packVectorAndScalar(planet.geocentricDirectionUnit, displayCoreAngularRadiusRadians);
        layout.planetColorAndGlintScale[planetIndex] = {
            static_cast<float>(planet.chromaticityLinearRgb.coordinateX * peakRadianceScale),
            static_cast<float>(planet.chromaticityLinearRgb.coordinateY * peakRadianceScale),
            static_cast<float>(planet.chromaticityLinearRgb.coordinateZ * peakRadianceScale),
            static_cast<float>(glintScale),
        };
    }

    const auto& saturn = solarSystem.planets[::derivean::simulation::astronomy::saturnPlanetIndex];
    layout.saturnRingNorthAndOpeningSine =
        packVectorAndScalar(saturn.ringPlaneNorthDirectionUnit, saturn.ringOpeningSine);

    const auto& comet = solarSystem.periodicComet;
    if (comet.activityIntensity > 0.0 && comet.apparentComaRadiusRadians > 0.0) {
        layout.cometDirectionAndComaRadius =
            packVectorAndScalar(comet.geocentricDirectionUnit, comet.apparentComaRadiusRadians);
        layout.cometIonTailAxisAndLength =
            packVectorAndScalar(comet.antiSunwardTailAxisUnit, comet.apparentTailLengthRadians);
        layout.cometDustTailAxisAndIntensity =
            packVectorAndScalar(comet.dustTailAxisUnit, comet.activityIntensity * clampedSolarScale);
    }

    return layout;
}

} // namespace derivean::render::world
