#pragma once

#include "surface-relief/fn/EvaluateCoastalAndAeolianRelief.hpp"

namespace derivean::engine::surfaceExplorer::detail::coastalAeolian {

struct WindTangentBasis {
    glm::dvec3 directionUnit{1.0, 0.0, 0.0}, derivativeEast{0.0, 0.0, 0.0}, derivativeNorth{0.0, 0.0, 0.0};
    glm::dvec2 tangentUnit{1.0, 0.0};
};

// Variance-preserving 3D local-tangent phasor dune band with asymmetric windward-stoss / leeward-slip profile.
[[nodiscard]] inline TangentJet evaluateDunePhasorBand(const glm::dvec3& worldMeters,
                                                       const SphericalTangentFrame& frame, const WindTangentBasis& wind,
                                                       double wavelengthMeters, const AeolianDuneScaleParameters& band,
                                                       TangentJet sinuousWarp, std::uint64_t seed) noexcept {
    const auto cell = buildQuinticLatticeCell(worldMeters, band.latticeCellMeters);
    const auto hashes = hashLatticeCubeCorners(cell, seed ^ band.phasorSeedSalt);
    const double wavenumber = (2.0 * std::numbers::pi) / wavelengthMeters,
                 cellWave = wavenumber * band.latticeCellMeters;
    const glm::dvec3 baseOffset = worldMeters - cell.baseOriginMeters, axisAngle = -cellWave * wind.directionUnit;
    const glm::dvec3 axisEast = -cellWave * wind.derivativeEast, axisNorth = -cellWave * wind.derivativeNorth;
    const glm::dvec2 baseGradient =
        wavenumber * (wind.tangentUnit + dotAxisPair(baseOffset, wind.derivativeEast, wind.derivativeNorth));
    const glm::dvec2 unit{1.0, 0.0}, stepX = fastUnitPhasor(axisAngle.x), stepY = fastUnitPhasor(axisAngle.y),
                                     stepZ = fastUnitPhasor(axisAngle.z), stepXY = multiplyPhasors(stepX, stepY),
                                     stepXZ = multiplyPhasors(stepX, stepZ), stepYZ = multiplyPhasors(stepY, stepZ),
                                     stepXYZ = multiplyPhasors(stepXY, stepZ);
    const std::array<glm::dvec2, 8U> cellSteps{unit, stepX, stepY, stepXY, stepZ, stepXZ, stepYZ, stepXYZ};
    std::array<double, 8U> cosineCorners{}, sineCorners{};
    for (std::size_t index = 0U; index < 8U; ++index) {
        const auto& randomUnit = duneCornerUnitPhasors[hashes[index] & 15U];
        const glm::dvec2 phasor = multiplyPhasors(cellSteps[index], {randomUnit[0U], randomUnit[1U]});
        cosineCorners[index] = phasor.x;
        sineCorners[index] = phasor.y;
    }
    const auto cosineBlend = blendTrilinearScalar(cosineCorners, cell),
               sineBlend = blendTrilinearScalar(sineCorners, cell);
    const TangentJet rawCosine{cosineBlend.value, dotAxisPair(cosineBlend.gradient, frame.eastUnit, frame.northUnit) -
                                                      dotAxisPair(sineBlend.upperFaceSums, axisEast, axisNorth)};
    const TangentJet rawSine{sineBlend.value, dotAxisPair(sineBlend.gradient, frame.eastUnit, frame.northUnit) +
                                                  dotAxisPair(cosineBlend.upperFaceSums, axisEast, axisNorth)};
    const glm::dvec3 axisSquared = glm::dvec3{1.0} - 2.0 * cell.fade * (glm::dvec3{1.0} - cell.fade),
                     axisSlope = (4.0 * cell.fade - 2.0) * cell.fadeSlope;
    const TangentJet squaredWeight{
        axisSquared.x * axisSquared.y * axisSquared.z,
        dotAxisPair({axisSlope.x * axisSquared.y * axisSquared.z, axisSquared.x * axisSlope.y * axisSquared.z,
                     axisSquared.x * axisSquared.y * axisSlope.z},
                    frame.eastUnit, frame.northUnit)};
    const auto radiusSquared = rawCosine * rawCosine + rawSine * rawSine;
    const auto denominator = radiusSquared + squaredWeight * dunePhasorRegularizationSquared,
               envelope = radiusSquared / denominator;
    const double phaseAngle = wavenumber * glm::dot(baseOffset, wind.directionUnit) + sinuousWarp.value,
                 inverseRadius = 1.0 / std::sqrt(radiusSquared.value + 1.0e-30);
    const glm::dvec2 phaseUnit =
        multiplyPhasors({rawCosine.value * inverseRadius, rawSine.value * inverseRadius}, fastUnitPhasor(phaseAngle));
    const glm::dvec2 warpedUnit = multiplyPhasors(phaseUnit, smallAngleUnitPhasor(-band.skewness * phaseUnit.x));
    const glm::dvec2 gradient =
        (rawCosine.value * rawSine.gradient - rawSine.value * rawCosine.gradient) * (1.0 / denominator.value) +
        envelope.value * (baseGradient + sinuousWarp.gradient);
    return envelope * warpedUnit.x + TangentJet{0.0, gradient} * (-warpedUnit.y * (1.0 + band.skewness * phaseUnit.y));
}

// Wind-aligned 14 km erg patch envelope separating discrete dune ergs from flat gravel reg, smoothly saturating to a
// continuous sand sea as sand accumulation potential approaches full supply (Bagnold 1941; docs/credits.md).
[[nodiscard]] inline TangentJet evaluateAeolianErgPatchEnvelope(const glm::dvec3& worldMeters,
                                                                const SphericalTangentFrame& frame,
                                                                const WindTangentBasis& wind, double sandPotential,
                                                                std::uint64_t seed) noexcept {
    const double sandSeaSaturation = quinticStep(aeolianSandSeaSaturationRamp, sandPotential);
    if (sandSeaSaturation >= 1.0) {
        return {1.0, {0.0, 0.0}};
    }
    const double offset = aeolianErgAlongWindOffsetMeters;
    const TangentJet positive =
        sampleProjectedNoise(worldMeters + offset * wind.directionUnit, aeolianErgEnvelopeWavelengthMeters,
                             seed ^ aeolianErgEnvelopeSeedSalt, frame.eastUnit + offset * wind.derivativeEast,
                             frame.northUnit + offset * wind.derivativeNorth);
    const TangentJet negative =
        sampleProjectedNoise(worldMeters - offset * wind.directionUnit, aeolianErgEnvelopeWavelengthMeters,
                             seed ^ aeolianErgEnvelopeSeedSalt, frame.eastUnit - offset * wind.derivativeEast,
                             frame.northUnit - offset * wind.derivativeNorth);
    const TangentJet patch = quinticRamp(aeolianErgPatchNoiseRamp, (positive + negative) * 0.7071067811865475);
    return TangentJet{sandSeaSaturation, {0.0, 0.0}} + patch * (1.0 - sandSeaSaturation);
}

} // namespace derivean::engine::surfaceExplorer::detail::coastalAeolian
