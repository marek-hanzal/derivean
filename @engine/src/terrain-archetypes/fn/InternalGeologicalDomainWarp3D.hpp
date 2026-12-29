#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

// Output of 3-octave nested anisotropic 3D domain warping (Quilez 2020; Perlin 2002; docs/credits.md).
struct GeologicalDomainWarpSample {
    core::Vector3Double worldDisplacementMeters{0.0, 0.0, 0.0};
    double strikeOffsetMeters = 0.0;
    double verticalOffsetMeters = 0.0;
    double dipOffsetMeters = 0.0;
};

// Single-pass 3-channel C2 quintic trilinear lattice noise returning three decorrelated signed [-1, 1] offsets.
[[nodiscard]] inline core::Vector3Double evaluateSmoothLatticeVectorNoise3D(const core::Vector3Double& positionMeters,
                                                                            double cellScaleMeters,
                                                                            std::uint64_t seedState) noexcept {
    if (!(cellScaleMeters > 1.0e-6) || !core::finitePosition(positionMeters)) {
        return core::Vector3Double{0.0, 0.0, 0.0};
    }

    struct LatticeAxisDecomposition {
        std::int64_t cellOrigin = 0;
        double quinticWeight = 0.0;
    };

    const auto decomposeAxis = [inverseScale = 1.0 / cellScaleMeters](double coordinateMeters) noexcept {
        const double scaledCoordinate = coordinateMeters * inverseScale;
        const double flooredCell = std::floor(scaledCoordinate);
        const double fractional = std::clamp(scaledCoordinate - flooredCell, 0.0, 1.0);
        const double quintic = fractional * fractional * fractional * (fractional * (fractional * 6.0 - 15.0) + 10.0);
        return LatticeAxisDecomposition{static_cast<std::int64_t>(flooredCell), quintic};
    };
    const LatticeAxisDecomposition axisX = decomposeAxis(positionMeters.coordinateX);
    const LatticeAxisDecomposition axisY = decomposeAxis(positionMeters.coordinateY);
    const LatticeAxisDecomposition axisZ = decomposeAxis(positionMeters.coordinateZ);

    const std::uint64_t mixedX0 = static_cast<std::uint64_t>(axisX.cellOrigin) * 0x9E3779B97F4A7C15ULL;
    const std::uint64_t mixedX1 = static_cast<std::uint64_t>(axisX.cellOrigin + 1) * 0x9E3779B97F4A7C15ULL;
    const std::uint64_t mixedY0 = (static_cast<std::uint64_t>(axisY.cellOrigin) * 0xBF58476D1CE4E5B9ULL) << 1U;
    const std::uint64_t mixedY1 = (static_cast<std::uint64_t>(axisY.cellOrigin + 1) * 0xBF58476D1CE4E5B9ULL) << 1U;
    const std::uint64_t mixedZ0 = (static_cast<std::uint64_t>(axisZ.cellOrigin) * 0x94D049BB133111EBULL) << 2U;
    const std::uint64_t mixedZ1 = (static_cast<std::uint64_t>(axisZ.cellOrigin + 1) * 0x94D049BB133111EBULL) << 2U;

    const auto cornerVector = [&](std::uint64_t keyX, std::uint64_t keyY,
                                  std::uint64_t keyZ) noexcept -> core::Vector3Double {
        constexpr double inverseTwentyOneBitSignedScale = 2.0 / 2'097'151.0;
        const std::uint64_t cornerHash = mixSplitMix64Bits(seedState ^ keyX ^ keyY ^ keyZ);
        return core::Vector3Double{
            static_cast<double>(cornerHash & 0x1FFFFFULL) * inverseTwentyOneBitSignedScale - 1.0,
            static_cast<double>((cornerHash >> 21U) & 0x1FFFFFULL) * inverseTwentyOneBitSignedScale - 1.0,
            static_cast<double>((cornerHash >> 42U) & 0x1FFFFFULL) * inverseTwentyOneBitSignedScale - 1.0,
        };
    };

    const auto mixVector = [](const core::Vector3Double& first, const core::Vector3Double& second,
                              double weight) noexcept -> core::Vector3Double {
        return core::Vector3Double{
            first.coordinateX + weight * (second.coordinateX - first.coordinateX),
            first.coordinateY + weight * (second.coordinateY - first.coordinateY),
            first.coordinateZ + weight * (second.coordinateZ - first.coordinateZ),
        };
    };

    const core::Vector3Double blendX00 = mixVector(cornerVector(mixedX0, mixedY0, mixedZ0),
                                                   cornerVector(mixedX1, mixedY0, mixedZ0), axisX.quinticWeight);
    const core::Vector3Double blendX10 = mixVector(cornerVector(mixedX0, mixedY1, mixedZ0),
                                                   cornerVector(mixedX1, mixedY1, mixedZ0), axisX.quinticWeight);
    const core::Vector3Double blendX01 = mixVector(cornerVector(mixedX0, mixedY0, mixedZ1),
                                                   cornerVector(mixedX1, mixedY0, mixedZ1), axisX.quinticWeight);
    const core::Vector3Double blendX11 = mixVector(cornerVector(mixedX0, mixedY1, mixedZ1),
                                                   cornerVector(mixedX1, mixedY1, mixedZ1), axisX.quinticWeight);
    const core::Vector3Double blendY0 = mixVector(blendX00, blendX10, axisY.quinticWeight);
    const core::Vector3Double blendY1 = mixVector(blendX01, blendX11, axisY.quinticWeight);
    return mixVector(blendY0, blendY1, axisZ.quinticWeight);
}

// Applies fabric-anisotropic coordinate stretching along the column's hoisted tectonic fabric axis so domain-warped
// geological structures elongate naturally along lithosphereFabric strike instead of isotropic blobs.
[[nodiscard]] inline core::Vector3Double applyColumnFabricAnisotropyStretch(
    const core::Vector3Double& worldPositionMeters, const PreparedGeologicalColumnStack& preparedColumn,
    double effectiveFabricAnisotropy) noexcept {
    if (!(effectiveFabricAnisotropy > 1.0e-5)) {
        return worldPositionMeters;
    }
    const double alongFabricMeters =
        core::computeDotProduct(worldPositionMeters, preparedColumn.fabricAnisotropyAxisUnit);
    const double acrossFabricMeters = core::computeDotProduct(worldPositionMeters, preparedColumn.fabricCrossAxisUnit);
    const double alongCompression = 1.0 / (1.0 + 0.85 * effectiveFabricAnisotropy);
    const double acrossExpansion = 1.0 + 0.30 * effectiveFabricAnisotropy;
    const core::Vector3Double alongDelta =
        core::scaleVector(preparedColumn.fabricAnisotropyAxisUnit, alongFabricMeters * (alongCompression - 1.0));
    const core::Vector3Double acrossDelta =
        core::scaleVector(preparedColumn.fabricCrossAxisUnit, acrossFabricMeters * (acrossExpansion - 1.0));
    return core::addVectors(worldPositionMeters, core::addVectors(alongDelta, acrossDelta));
}

// Multi-scale 3-octave nested 3D domain warping (macro -> meso -> micro), strictly Nyquist-gated by
// lodContext.horizontalFilterWidthMeters so coarse Band B tiles never alias sub-grid warp octaves while fine Band A
// voxels receive rich, non-periodic organic coordinate bending before horizon and fracture evaluation.
[[nodiscard]] inline GeologicalDomainWarpSample evaluateGeologicalDomainWarp3D(
    const core::Vector3Double& worldPositionMeters, const PreparedGeologicalColumnStack& preparedColumn,
    const GeologicalStackRecipe& recipe, const ArchetypeLodContext& lodContext) noexcept {
    const double macroAmplitude = sanitizeNonNegativeDouble(recipe.domainWarpMacroAmplitudeMeters);
    const double mesoAmplitude = sanitizeNonNegativeDouble(recipe.domainWarpMesoAmplitudeMeters);
    const double microAmplitude = sanitizeNonNegativeDouble(recipe.domainWarpMicroAmplitudeMeters);
    if (!(macroAmplitude > 1.0e-6) && !(mesoAmplitude > 1.0e-6) && !(microAmplitude > 1.0e-6)) {
        return GeologicalDomainWarpSample{};
    }

    const double filterWidthMeters = sanitizeNonNegativeDouble(lodContext.horizontalFilterWidthMeters);
    const double macroWavelength = std::max(sanitizeNonNegativeDouble(recipe.domainWarpMacroWavelengthMeters), 1.0);
    const double mesoWavelength = std::max(sanitizeNonNegativeDouble(recipe.domainWarpMesoWavelengthMeters), 1.0);
    const double microWavelength = std::max(sanitizeNonNegativeDouble(recipe.domainWarpMicroWavelengthMeters), 0.5);

    const double effectiveMacroAmplitude =
        macroAmplitude * evaluateWavelengthNyquistWeight(macroWavelength, filterWidthMeters);
    const double effectiveMesoAmplitude =
        mesoAmplitude * evaluateWavelengthNyquistWeight(mesoWavelength, filterWidthMeters);
    const double effectiveMicroAmplitude =
        microAmplitude * evaluateWavelengthNyquistWeight(microWavelength, filterWidthMeters);
    if (!(effectiveMacroAmplitude > 1.0e-6) && !(effectiveMesoAmplitude > 1.0e-6) &&
        !(effectiveMicroAmplitude > 1.0e-6)) {
        return GeologicalDomainWarpSample{};
    }

    const double effectiveFabricAnisotropy =
        std::clamp(sanitizeClampedUnitDouble(preparedColumn.fabricAnisotropyStrength) *
                       std::clamp(sanitizeNonNegativeDouble(recipe.fabricAnisotropyStrengthScale), 0.0, 2.0),
                   0.0, 1.5);
    const core::Vector3Double anisotropicPosition =
        applyColumnFabricAnisotropyStretch(worldPositionMeters, preparedColumn, effectiveFabricAnisotropy);

    core::Vector3Double totalOffsetInColumnBasis{0.0, 0.0, 0.0};
    core::Vector3Double nestedWorldPosition = anisotropicPosition;

    const auto accumulateOctave = [&](double amplitudeMeters, double wavelengthMeters,
                                      std::uint64_t seedSalt) noexcept {
        if (!(amplitudeMeters > 1.0e-6)) {
            return;
        }
        const core::Vector3Double rawBasisNoise = evaluateSmoothLatticeVectorNoise3D(
            nestedWorldPosition, wavelengthMeters, preparedColumn.planetSeed ^ seedSalt);
        const core::Vector3Double scaledBasisOffset = core::scaleVector(rawBasisNoise, amplitudeMeters);
        totalOffsetInColumnBasis = core::addVectors(totalOffsetInColumnBasis, scaledBasisOffset);
        const core::Vector3Double worldStep = core::addVectors(
            core::addVectors(core::scaleVector(preparedColumn.strikeAxisUnit, scaledBasisOffset.coordinateX),
                             core::scaleVector(preparedColumn.radialUpUnit, scaledBasisOffset.coordinateY)),
            core::scaleVector(preparedColumn.dipAxisUnit, scaledBasisOffset.coordinateZ));
        nestedWorldPosition = core::addVectors(nestedWorldPosition, core::scaleVector(worldStep, 0.85));
    };

    accumulateOctave(effectiveMacroAmplitude, macroWavelength, 0x57415250314D4143ULL);
    accumulateOctave(effectiveMesoAmplitude, mesoWavelength, 0x57415250324D4553ULL);
    accumulateOctave(effectiveMicroAmplitude, microWavelength, 0x57415250334D4943ULL);

    const double verticalCoupling = std::clamp(sanitizeFiniteDouble(recipe.domainWarpVerticalCoupling, 0.35), 0.0, 1.0);
    const double strikeOffsetMeters = totalOffsetInColumnBasis.coordinateX;
    const double verticalOffsetMeters = totalOffsetInColumnBasis.coordinateY * verticalCoupling;
    const double dipOffsetMeters = totalOffsetInColumnBasis.coordinateZ;

    const core::Vector3Double worldDisplacementMeters =
        core::addVectors(core::addVectors(core::scaleVector(preparedColumn.strikeAxisUnit, strikeOffsetMeters),
                                          core::scaleVector(preparedColumn.radialUpUnit, verticalOffsetMeters)),
                         core::scaleVector(preparedColumn.dipAxisUnit, dipOffsetMeters));

    return GeologicalDomainWarpSample{
        .worldDisplacementMeters = worldDisplacementMeters,
        .strikeOffsetMeters = strikeOffsetMeters,
        .verticalOffsetMeters = verticalOffsetMeters,
        .dipOffsetMeters = dipOffsetMeters,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
