#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/schema/ArchetypeThreeDimensionalColumnCache.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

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

// Fast cached scalar evaluation of OrogenicFoldBelt 3D signed-distance delta (zero basis rebuilds, zero gate repeat).
[[nodiscard]] inline double evaluateOrogenicThreeDimensionalDeltaCached(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, const ArchetypeThreeDimensionalColumnCache& columnCache) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double surfaceWindow =
        1.0 - evaluateHermiteSmoothStep(1.5, 6.0, std::abs(queryElevationMeters - macroSurfaceElevationMeters));
    if (!(surfaceWindow > 1.0e-4)) {
        return 0.0;
    }
    const auto& rotationBasis = buildGlobalSeededRotationBasis(columnCache.planetSeed);
    const double coordinateAlongX = core::computeDotProduct(queryWorldPositionMeters, rotationBasis[0U]);
    const double coordinateAlongY = core::computeDotProduct(queryWorldPositionMeters, rotationBasis[1U]);
    const double coordinateAlongZ = core::computeDotProduct(queryWorldPositionMeters, rotationBasis[2U]);
    const double warpOffset = 7.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 26.0,
                                                                     columnCache.planetSeed ^ 0x4C45444731ULL);
    const double dippingLedgeCoordinate =
        queryElevationMeters + 0.34 * coordinateAlongX - 0.16 * coordinateAlongZ + warpOffset;
    const double primaryLedgePhase = twoPi * (dippingLedgeCoordinate / 24.0);
    const double ledgeStep = std::sin(primaryLedgePhase) + 0.30 * std::sin(2.0 * primaryLedgePhase + 0.5);
    const double cragCoarse =
        evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 14.0, columnCache.planetSeed ^ 0x4352414731ULL);
    const double cragFine =
        evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 4.8, columnCache.planetSeed ^ 0x4352414732ULL);
    const double buttressMask =
        0.55 + 0.45 * evaluateSmoothLatticeNoiseSigned(
                          core::Vector3Double{coordinateAlongZ, coordinateAlongY * 0.25, coordinateAlongX}, 26.0,
                          columnCache.planetSeed ^ 0x5249425331ULL);
    const double rawDeltaMeters = (0.52 * ledgeStep + 1.55 * cragCoarse + 0.65 * cragFine) * buttressMask;
    return columnCache.primaryWeight * std::clamp(rawDeltaMeters, -3.6, 3.6) * columnCache.primaryNyquistWeight *
           surfaceWindow * columnCache.gateOne;
}

// One-pass analytical chart-space gradient (east, elevation, south) of OrogenicFoldBelt total signed distance.
[[nodiscard]] inline core::Vector3Double evaluateOrogenicTotalChartGradientAnalytical(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, double macroGradientEast, double macroGradientSouth, double cosineSlope,
    const core::Vector3Double& chartEastUnit, const core::Vector3Double& surfaceDirectionUnit,
    const core::Vector3Double& chartSouthUnit, const ArchetypeThreeDimensionalColumnCache& columnCache) noexcept {
    const double baseGradientEast = -macroGradientEast * cosineSlope;
    const double baseGradientElevation = cosineSlope;
    const double baseGradientSouth = -macroGradientSouth * cosineSlope;
    if (!columnCache.hasActiveThreeDimensionalDetail) {
        return {baseGradientEast, baseGradientElevation, baseGradientSouth};
    }

    const double elevationOffset = queryElevationMeters - macroSurfaceElevationMeters;
    const double absoluteOffset = std::abs(elevationOffset);
    const double surfaceWindow = 1.0 - evaluateHermiteSmoothStep(1.5, 6.0, absoluteOffset);
    if (!(surfaceWindow > 1.0e-4)) {
        return {baseGradientEast, baseGradientElevation, baseGradientSouth};
    }
    const double cliffElevationGate = evaluateHermiteSmoothStep(
        columnCache.baseElevationMeters - 40.0, columnCache.baseElevationMeters + 220.0, macroSurfaceElevationMeters);
    if (!(cliffElevationGate > 1.0e-4)) {
        return {baseGradientEast, baseGradientElevation, baseGradientSouth};
    }

    const double cliffGateDerivativeBed = evaluateHermiteSmoothStepDerivative(
        columnCache.baseElevationMeters - 40.0, columnCache.baseElevationMeters + 220.0, macroSurfaceElevationMeters);
    const double windowDerivativeOffset =
        absoluteOffset > 1.0e-9
            ? (-evaluateHermiteSmoothStepDerivative(1.5, 6.0, absoluteOffset) * (elevationOffset >= 0.0 ? 1.0 : -1.0))
            : 0.0;

    const auto& rotationBasis = buildGlobalSeededRotationBasis(columnCache.planetSeed);
    const double coordinateAlongX = core::computeDotProduct(queryWorldPositionMeters, rotationBasis[0U]);
    const double coordinateAlongY = core::computeDotProduct(queryWorldPositionMeters, rotationBasis[1U]);
    const double coordinateAlongZ = core::computeDotProduct(queryWorldPositionMeters, rotationBasis[2U]);

    const SmoothLatticeNoiseGradientSample warpSample = evaluateSmoothLatticeNoiseSignedWithGradient(
        queryWorldPositionMeters, 26.0, columnCache.planetSeed ^ 0x4C45444731ULL);
    const double dippingLedgeCoordinate =
        queryElevationMeters + 0.34 * coordinateAlongX - 0.16 * coordinateAlongZ + 7.5 * warpSample.value;
    constexpr double twoPiOverTwentyFour = (2.0 * std::numbers::pi) / 24.0;
    const double primaryLedgePhase = twoPiOverTwentyFour * dippingLedgeCoordinate;
    const double ledgeStep = std::sin(primaryLedgePhase) + 0.30 * std::sin(2.0 * primaryLedgePhase + 0.5);
    const double ledgeDerivativeCoordinate =
        twoPiOverTwentyFour * (std::cos(primaryLedgePhase) + 0.60 * std::cos(2.0 * primaryLedgePhase + 0.5));

    const SmoothLatticeNoiseGradientSample cragCoarseSample = evaluateSmoothLatticeNoiseSignedWithGradient(
        queryWorldPositionMeters, 14.0, columnCache.planetSeed ^ 0x4352414731ULL);
    const SmoothLatticeNoiseGradientSample cragFineSample = evaluateSmoothLatticeNoiseSignedWithGradient(
        queryWorldPositionMeters, 4.8, columnCache.planetSeed ^ 0x4352414732ULL);
    const SmoothLatticeNoiseGradientSample buttressSample = evaluateSmoothLatticeNoiseSignedWithGradient(
        core::Vector3Double{coordinateAlongZ, coordinateAlongY * 0.25, coordinateAlongX}, 26.0,
        columnCache.planetSeed ^ 0x5249425331ULL);
    const double buttressMask = 0.55 + 0.45 * buttressSample.value;

    const double baseReliefTerm = 0.52 * ledgeStep + 1.55 * cragCoarseSample.value + 0.65 * cragFineSample.value;
    const double rawDeltaMeters = baseReliefTerm * buttressMask;
    const double clampedDeltaMeters = std::clamp(rawDeltaMeters, -3.6, 3.6);
    const bool insideClamp = rawDeltaMeters > -3.6 && rawDeltaMeters < 3.6;

    core::Vector3Double rawDeltaWorldGradient{};
    double rawDeltaDirectElevationDerivative = 0.0;
    if (insideClamp) {
        const core::Vector3Double dippingWorldGradient =
            core::addVectors(core::subtractVectors(core::scaleVector(rotationBasis[0U], 0.34),
                                                   core::scaleVector(rotationBasis[2U], 0.16)),
                             core::scaleVector(warpSample.gradientPerMeter, 7.5));
        const core::Vector3Double baseReliefWorldGradient =
            core::addVectors(core::addVectors(core::scaleVector(dippingWorldGradient, 0.52 * ledgeDerivativeCoordinate),
                                              core::scaleVector(cragCoarseSample.gradientPerMeter, 1.55)),
                             core::scaleVector(cragFineSample.gradientPerMeter, 0.65));
        const core::Vector3Double buttressWorldGradient = core::scaleVector(
            core::addVectors(
                core::addVectors(
                    core::scaleVector(rotationBasis[2U], buttressSample.gradientPerMeter.coordinateX),
                    core::scaleVector(rotationBasis[1U], 0.25 * buttressSample.gradientPerMeter.coordinateY)),
                core::scaleVector(rotationBasis[0U], buttressSample.gradientPerMeter.coordinateZ)),
            0.45);
        rawDeltaWorldGradient = core::addVectors(core::scaleVector(baseReliefWorldGradient, buttressMask),
                                                 core::scaleVector(buttressWorldGradient, baseReliefTerm));
        rawDeltaDirectElevationDerivative = 0.52 * ledgeDerivativeCoordinate * buttressMask;
    }

    const double envelopeScale = columnCache.primaryWeight * columnCache.primaryNyquistWeight;
    const double commonFactor = envelopeScale * surfaceWindow * cliffElevationGate;
    const double deltaDerivativeEast = commonFactor * core::computeDotProduct(rawDeltaWorldGradient, chartEastUnit) +
                                       envelopeScale * clampedDeltaMeters *
                                           (-windowDerivativeOffset * macroGradientEast * cliffElevationGate +
                                            surfaceWindow * cliffGateDerivativeBed * macroGradientEast);
    const double deltaDerivativeElevation =
        commonFactor *
            (core::computeDotProduct(rawDeltaWorldGradient, surfaceDirectionUnit) + rawDeltaDirectElevationDerivative) +
        envelopeScale * clampedDeltaMeters * windowDerivativeOffset * cliffElevationGate;
    const double deltaDerivativeSouth = commonFactor * core::computeDotProduct(rawDeltaWorldGradient, chartSouthUnit) +
                                        envelopeScale * clampedDeltaMeters *
                                            (-windowDerivativeOffset * macroGradientSouth * cliffElevationGate +
                                             surfaceWindow * cliffGateDerivativeBed * macroGradientSouth);

    return {
        baseGradientEast + deltaDerivativeEast,
        baseGradientElevation + deltaDerivativeElevation,
        baseGradientSouth + deltaDerivativeSouth,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
