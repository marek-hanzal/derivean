#pragma once

#include "tectonic-relief/constant/TectonicReliefConstants.hpp"
#include "tectonic-relief/fn/SmoothInterpolation.hpp"
#include "tectonic-relief/schema/TectonicColumnDescriptor.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::tectonicRelief {

struct VolcanicEvaluation {
    double elevationOffsetMeters = 0.0;
    float volcanicVentTemperatureKelvin = 0.0f;
    float scoriaDarkeningWeight = 0.0f;
};

// Evaluates compactly supported, volume-conserving, zero-mean volcanic shield/stratovolcano with depressed summit
// caldera and flexural moat. Extinct volcanoes remain permanently standing with dark cooled basalt calderas;
// active vents emit strictly at their authoritative PlanetaryMorphologyMemory::volcanicVentTemperatureKelvin.
[[nodiscard]] inline VolcanicEvaluation evaluateVolcanicEdifice(const TectonicColumnDescriptor& descriptor,
                                                                const glm::dvec3& surfaceDirection,
                                                                double planetRadiusMeters) noexcept {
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
    if (normalizedRadius < 1.0) {
        const double oneMinusSquared = 1.0 - normalizedRadius * normalizedRadius;
        profile = oneMinusSquared * oneMinusSquared;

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

    result.elevationOffsetMeters = descriptor.volcanicEdificeHeightMeters * profile;

    if (descriptor.volcanicVentTemperatureKelvin > minimumVolcanicVentIncandescenceKelvin &&
        normalizedRadius < volcanicCalderaToConeRadiusRatio) {
        const double calderaPitMask =
            1.0 - evaluateSmoothstepUnit((normalizedRadius - 0.12) / (volcanicCalderaToConeRadiusRatio - 0.12));
        if (calderaPitMask > 0.02) {
            result.volcanicVentTemperatureKelvin =
                static_cast<float>(descriptor.volcanicVentTemperatureKelvin * calderaPitMask);
        }
    }
    return result;
}

} // namespace derivean::engine::tectonicRelief
