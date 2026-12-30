#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

struct SmoothLatticeNoiseGradientSample {
    double value = 0.0;
    core::Vector3Double gradientPerMeter{};
};

[[nodiscard]] inline double evaluateHermiteSmoothStepDerivative(double edgeStart, double edgeEnd,
                                                                double value) noexcept {
    const double span = edgeEnd - edgeStart;
    if (!std::isfinite(value) || !(span > 0.0) || value <= edgeStart || value >= edgeEnd) {
        return 0.0;
    }
    const double normalized = (value - edgeStart) / span;
    return (6.0 * normalized * (1.0 - normalized)) / span;
}

// Single-pass 3D trilinear smoothstep value noise and exact analytical spatial gradient (8 corner hashes total).
[[nodiscard]] inline SmoothLatticeNoiseGradientSample evaluateSmoothLatticeNoiseSignedWithGradient(
    const core::Vector3Double& positionMeters, double cellScaleMeters, std::uint64_t planetSeed) noexcept {
    if (!(cellScaleMeters > 0.0) || !std::isfinite(positionMeters.coordinateX) ||
        !std::isfinite(positionMeters.coordinateY) || !std::isfinite(positionMeters.coordinateZ)) {
        return {};
    }
    const double inverseScale = 1.0 / cellScaleMeters;
    const double scaledX = positionMeters.coordinateX * inverseScale;
    const double scaledY = positionMeters.coordinateY * inverseScale;
    const double scaledZ = positionMeters.coordinateZ * inverseScale;
    const double floorX = std::floor(scaledX);
    const double floorY = std::floor(scaledY);
    const double floorZ = std::floor(scaledZ);
    const std::int64_t baseX = static_cast<std::int64_t>(floorX);
    const std::int64_t baseY = static_cast<std::int64_t>(floorY);
    const std::int64_t baseZ = static_cast<std::int64_t>(floorZ);
    const double localX = std::clamp(scaledX - floorX, 0.0, 1.0);
    const double localY = std::clamp(scaledY - floorY, 0.0, 1.0);
    const double localZ = std::clamp(scaledZ - floorZ, 0.0, 1.0);
    const double smoothX = localX * localX * (3.0 - 2.0 * localX);
    const double smoothY = localY * localY * (3.0 - 2.0 * localY);
    const double smoothZ = localZ * localZ * (3.0 - 2.0 * localZ);
    const double derivativeX = 6.0 * localX * (1.0 - localX) * inverseScale;
    const double derivativeY = 6.0 * localY * (1.0 - localY) * inverseScale;
    const double derivativeZ = 6.0 * localZ * (1.0 - localZ) * inverseScale;

    const auto cornerValue = [&](std::int64_t offsetX, std::int64_t offsetY, std::int64_t offsetZ) noexcept -> double {
        const std::uint64_t cornerHash =
            hashLatticeCoordinates(baseX + offsetX, baseY + offsetY, baseZ + offsetZ, planetSeed);
        return 2.0 * convertBitsToUnitDouble(cornerHash) - 1.0;
    };

    const double value000 = cornerValue(0, 0, 0);
    const double value100 = cornerValue(1, 0, 0);
    const double value010 = cornerValue(0, 1, 0);
    const double value110 = cornerValue(1, 1, 0);
    const double value001 = cornerValue(0, 0, 1);
    const double value101 = cornerValue(1, 0, 1);
    const double value011 = cornerValue(0, 1, 1);
    const double value111 = cornerValue(1, 1, 1);

    const double blendX00 = std::lerp(value000, value100, smoothX);
    const double blendX10 = std::lerp(value010, value110, smoothX);
    const double blendX01 = std::lerp(value001, value101, smoothX);
    const double blendX11 = std::lerp(value011, value111, smoothX);
    const double blendY0 = std::lerp(blendX00, blendX10, smoothY);
    const double blendY1 = std::lerp(blendX01, blendX11, smoothY);

    const double slopeX00 = value100 - value000;
    const double slopeX10 = value110 - value010;
    const double slopeX01 = value101 - value001;
    const double slopeX11 = value111 - value011;
    const double partialX =
        std::lerp(std::lerp(slopeX00, slopeX10, smoothY), std::lerp(slopeX01, slopeX11, smoothY), smoothZ) *
        derivativeX;
    const double partialY = std::lerp(blendX10 - blendX00, blendX11 - blendX01, smoothZ) * derivativeY;
    const double partialZ = (blendY1 - blendY0) * derivativeZ;

    return SmoothLatticeNoiseGradientSample{
        .value = std::lerp(blendY0, blendY1, smoothZ),
        .gradientPerMeter = {partialX, partialY, partialZ},
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
