#pragma once

#include "astronomy/schema/PlanetEarthshineState.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::astronomy {

// Evaluates physical Lunar Earthshine illuminating the shadowed hemisphere of the Moon:
//   1. Reflected Solar Earthshine (Goode et al. 2001; Russell 1916 Lambertian sphere phase integral):
//      strongest at thin crescent Moon (Full Earth in lunar sky), zero at Full Moon (New Earth),
//      scaled by planet Bond albedo, solar irradiance, and planet solid angle from the Moon.
//   2. Hadean Magma-Ocean Thermal Earthshine:
//      incandescent planet thermal blackbody radiation (globalMeanSurfaceTemperatureKelvin > 750 K or
//      explicit meanThermalEmissionLinearRgb) bathing the dark lunar hemisphere in warm coppery-orange
//      glow even during lunar night.
[[nodiscard]] inline LunarEarthshineState evaluateLunarEarthshine(const math::Vector3Double& earthToMoonDirectionUnit,
                                                                  const math::Vector3Double& earthToSunDirectionUnit,
                                                                  double planetRadiusMeters,
                                                                  double earthMoonDistanceMeters,
                                                                  double solarIrradianceScale,
                                                                  const PlanetEarthshineState& planetState) noexcept {
    using namespace math;
    constexpr double referencePlanetRadiusMeters = 6'371'000.0;
    constexpr double referenceLunarDistanceMeters = 384'400'000.0;
    constexpr double referenceSolidAngleRatio = (referencePlanetRadiusMeters / referenceLunarDistanceMeters) *
                                                (referencePlanetRadiusMeters / referenceLunarDistanceMeters);

    const double safePlanetRadius = std::max(planetRadiusMeters, 1.0);
    const double safeLunarDistance = std::max(earthMoonDistanceMeters, safePlanetRadius * 1.2);
    const double solidAngleRatio =
        ((safePlanetRadius / safeLunarDistance) * (safePlanetRadius / safeLunarDistance)) / referenceSolidAngleRatio;
    // Compress close Hadean solid-angle enhancement gently for HDR/AgX headroom while preserving physical monotonicity.
    const double geometricSolidAngleScale = std::clamp(std::pow(std::max(solidAngleRatio, 1.0e-6), 0.34), 0.25, 6.5);

    // 1. Reflected Solar Earthshine:
    // At New/crescent Moon, earthToMoon and earthToSun align (dot -> +1, Earth phase angle -> 0, Full Earth).
    // At Full Moon, earthToMoon and earthToSun oppose (dot -> -1, Earth phase angle -> pi, New Earth -> 0).
    const double cosineEarthPhase = std::clamp(
        computeDotProduct(normalizeVector(earthToMoonDirectionUnit), normalizeVector(earthToSunDirectionUnit)), -1.0,
        1.0);
    const double earthPhaseAngleRadians = std::acos(cosineEarthPhase);
    const double lambertEarthPhaseIntegral =
        std::clamp((std::sin(earthPhaseAngleRadians) + (std::numbers::pi - earthPhaseAngleRadians) * cosineEarthPhase) /
                       std::numbers::pi,
                   0.0, 1.0);

    const double clampedSolarScale = std::clamp(solarIrradianceScale, 0.0, 2.0);
    const double clampedBondAlbedo = std::clamp(planetState.meanSurfaceBondAlbedo, 0.0, 1.0);
    const double reflectedStrength =
        0.068 * clampedBondAlbedo * clampedSolarScale * lambertEarthPhaseIntegral * geometricSolidAngleScale;

    // Silvery-cool reflectance blended with the planet's live linear surface albedo chromaticity
    // (automatically shifts brighter & bluer when oceans/clouds raise Bond albedo in Phase 5).
    const double reflectanceLuminance = 0.2126 * std::max(planetState.meanSurfaceReflectanceRgb.coordinateX, 0.0) +
                                        0.7152 * std::max(planetState.meanSurfaceReflectanceRgb.coordinateY, 0.0) +
                                        0.0722 * std::max(planetState.meanSurfaceReflectanceRgb.coordinateZ, 0.0);
    const Vector3Double normalizedSurfaceTint =
        reflectanceLuminance > 1.0e-5 ? scaleVector({std::max(planetState.meanSurfaceReflectanceRgb.coordinateX, 0.0),
                                                     std::max(planetState.meanSurfaceReflectanceRgb.coordinateY, 0.0),
                                                     std::max(planetState.meanSurfaceReflectanceRgb.coordinateZ, 0.0)},
                                                    1.0 / reflectanceLuminance)
                                      : Vector3Double{0.94, 0.99, 1.08};
    const Vector3Double reflectedTint{
        0.48 * 0.86 + 0.52 * normalizedSurfaceTint.coordinateX,
        0.48 * 0.96 + 0.52 * normalizedSurfaceTint.coordinateY,
        0.48 * 1.12 + 0.52 * normalizedSurfaceTint.coordinateZ,
    };

    // 2. Hadean Magma-Ocean Thermal Earthshine (isotropic planetary incandescence, visible even on lunar night).
    Vector3Double thermalRgb{0.0, 0.0, 0.0};
    const double explicitEmissionLuminance =
        0.2126 * std::max(planetState.meanThermalEmissionLinearRgb.coordinateX, 0.0) +
        0.7152 * std::max(planetState.meanThermalEmissionLinearRgb.coordinateY, 0.0) +
        0.0722 * std::max(planetState.meanThermalEmissionLinearRgb.coordinateZ, 0.0);
    if (explicitEmissionLuminance > 1.0e-5) {
        const double thermalActivity = std::clamp(std::pow(explicitEmissionLuminance / 0.85, 0.65), 0.0, 1.6);
        const double thermalStrength = 0.026 * thermalActivity * geometricSolidAngleScale;
        const Vector3Double normalizedEmission{
            std::max(planetState.meanThermalEmissionLinearRgb.coordinateX, 0.0) / explicitEmissionLuminance,
            std::max(planetState.meanThermalEmissionLinearRgb.coordinateY, 0.0) / explicitEmissionLuminance,
            std::max(planetState.meanThermalEmissionLinearRgb.coordinateZ, 0.0) / explicitEmissionLuminance,
        };
        thermalRgb = scaleVector(normalizedEmission, thermalStrength);
    } else if (planetState.globalMeanSurfaceTemperatureKelvin > 750.0) {
        const auto blackbody = material::computeBlackbodyLinearRgb(planetState.globalMeanSurfaceTemperatureKelvin);
        const double blackbodyLuminance =
            0.2126 * blackbody.redChannel + 0.7152 * blackbody.greenChannel + 0.0722 * blackbody.blueChannel;
        if (blackbodyLuminance > 0.0) {
            const double temperatureProgress =
                std::clamp((planetState.globalMeanSurfaceTemperatureKelvin - 750.0) / 850.0, 0.0, 1.5);
            const double thermalStrength = 0.024 * std::pow(temperatureProgress, 2.1) * geometricSolidAngleScale;
            thermalRgb = {
                (blackbody.redChannel / blackbodyLuminance) * thermalStrength,
                (blackbody.greenChannel / blackbodyLuminance) * thermalStrength,
                (blackbody.blueChannel / blackbodyLuminance) * thermalStrength,
            };
        }
    }

    const Vector3Double totalRgb = addVectors(scaleVector(reflectedTint, reflectedStrength), thermalRgb);
    const double totalStrength = std::max({totalRgb.coordinateX, totalRgb.coordinateY, totalRgb.coordinateZ, 0.0});
    if (!(totalStrength > 1.0e-7)) {
        return {};
    }
    return {
        .colorLinearRgb = scaleVector(totalRgb, 1.0 / totalStrength),
        .strength = std::min(totalStrength, 0.35),
    };
}

} // namespace derivean::simulation::astronomy
