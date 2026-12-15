#pragma once

#include "tectonic-relief/constant/TectonicReliefConstants.hpp"
#include "tectonic-relief/fn/SphericalNoiseField.hpp"
#include "tectonic-relief/schema/TectonicColumnDescriptor.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::tectonicRelief {

struct VolcanicEvaluation {
    double elevationOffsetMeters = 0.0;
    float minimumCalderaTemperatureKelvin = 0.0f;
    float scoriaDarkeningWeight = 0.0f;
};

// Evaluates compactly supported zero-mean volcanic shield/stratovolcano with depressed summit caldera & flexural moat.
[[nodiscard]] inline VolcanicEvaluation evaluateVolcanicEdifice(const TectonicColumnDescriptor& descriptor,
                                                                const glm::dvec3& surfaceDirection,
                                                                const glm::dvec3& worldPositionMeters,
                                                                double planetRadiusMeters,
                                                                std::uint32_t baseSeedSalt) noexcept {
    VolcanicEvaluation result{};
    if (!(descriptor.volcanicEdificeHeightMeters > 1.0) || !(descriptor.volcanicConeRadiusMeters > 100.0)) {
        return result;
    }

    const double cosineAngle = std::clamp(glm::dot(surfaceDirection, descriptor.volcanicVentDirectionUnit), -1.0, 1.0);
    const double radialDistanceMeters = planetRadiusMeters * std::sqrt(std::max(0.0, 2.0 * (1.0 - cosineAngle)));
    const double outerMoatRadius = descriptor.volcanicConeRadiusMeters * volcanicMoatOuterRatio;
    if (radialDistanceMeters >= outerMoatRadius) {
        return result;
    }

    const double normalizedRadius = radialDistanceMeters / descriptor.volcanicConeRadiusMeters;
    double profile = 0.0;
    double flankButtress = 0.0;
    if (normalizedRadius < 1.0) {
        const double oneMinusSquared = 1.0 - normalizedRadius * normalizedRadius;
        profile = oneMinusSquared * oneMinusSquared;

        // Organic radial lava buttresses and flank ribs vanishing cleanly at summit center and outer toe.
        const double buttressEnvelope = normalizedRadius * (1.0 - normalizedRadius);
        const double ribNoise = evaluateGradientNoise3D(
            worldPositionMeters, 1.0 / (0.22 * descriptor.volcanicConeRadiusMeters), baseSeedSalt ^ 0x62A7U);
        flankButtress = 0.24 * descriptor.volcanicEdificeHeightMeters * buttressEnvelope * ribNoise;

        if (normalizedRadius < volcanicCalderaToConeRadiusRatio) {
            const double calderaFraction = normalizedRadius / volcanicCalderaToConeRadiusRatio;
            const double calderaShell = 1.0 - calderaFraction * calderaFraction;
            profile -= volcanicCalderaDepthFactor * calderaShell * calderaShell;
        }
        result.scoriaDarkeningWeight = static_cast<float>(oneMinusSquared);
    }

    const double moatOffset = (normalizedRadius - volcanicMoatCenterRatio) / volcanicMoatHalfWidthRatio;
    if (std::abs(moatOffset) < 1.0) {
        const double moatShell = 1.0 - moatOffset * moatOffset;
        profile -= volcanicMoatCompensationRatio * moatShell * moatShell;
    }

    result.elevationOffsetMeters = descriptor.volcanicEdificeHeightMeters * profile + flankButtress;

    // Localized incandescent summit caldera lava lake & active vent fissures ONLY on actively erupting vents.
    if (descriptor.volcanicEruptionIntensity > 0.0 && normalizedRadius < volcanicCalderaToConeRadiusRatio * 1.60) {
        const double calderaPitMask =
            1.0 - evaluateSmoothstepUnit((normalizedRadius - 0.145) / (volcanicCalderaToConeRadiusRatio - 0.135));
        const double crustPattern = evaluateGradientNoise3D(worldPositionMeters, 1.0 / 260.0, baseSeedSalt ^ 0x91D3U);
        const double magmaCrackFactor = evaluateSmoothstepUnit(0.62 - 1.25 * std::abs(crustPattern));
        const double fissureMask = (1.0 - evaluateSmoothstepUnit((normalizedRadius - 0.21) / 0.14)) *
                                   evaluateSmoothstepUnit((crustPattern - 0.18) / 0.26);
        const double thermalWeight = std::clamp(calderaPitMask + 0.65 * fissureMask, 0.0, 1.0);
        if (thermalWeight > 0.02) {
            const double peakLavaTemperature =
                1'380.0 + 280.0 * descriptor.volcanicEruptionIntensity * (0.40 + 0.60 * magmaCrackFactor);
            result.minimumCalderaTemperatureKelvin = static_cast<float>(peakLavaTemperature * thermalWeight);
        }
    }
    return result;
}

} // namespace derivean::engine::tectonicRelief
