#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnInvariants.hpp"
#include "terrain-archetypes/fn/InternalGeologicalLatticeNoise3D.hpp"
#include "terrain-archetypes/fn/InternalGeologicalRecipeConstants.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

// Output of 3-octave nested anisotropic 3D domain warping (Quilez 2020; Perlin 2002; docs/credits.md).
struct GeologicalDomainWarpSample {
    core::Vector3Double worldDisplacementMeters{0.0, 0.0, 0.0};
    double strikeOffsetMeters = 0.0;
    double verticalOffsetMeters = 0.0;
    double dipOffsetMeters = 0.0;
};

[[nodiscard]] inline core::Vector3Double applyColumnFabricAnisotropyStretch(
    const core::Vector3Double& worldPositionMeters, const PreparedGeologicalColumnStack& preparedColumn,
    double effectiveFabricAnisotropy) noexcept {
    if (!(effectiveFabricAnisotropy > 1.0e-5)) {
        return worldPositionMeters;
    }
    const double alongFabricMeters = core::computeDotProduct(worldPositionMeters, preparedColumn.strikeAxisUnit);
    const double acrossFabricMeters = core::computeDotProduct(worldPositionMeters, preparedColumn.dipAxisUnit);
    const double alongCompression = 1.0 / (1.0 + 0.85 * effectiveFabricAnisotropy);
    const double acrossExpansion = 1.0 + 0.30 * effectiveFabricAnisotropy;
    return core::addVectors(
        worldPositionMeters,
        core::addVectors(core::scaleVector(preparedColumn.strikeAxisUnit, alongFabricMeters * (alongCompression - 1.0)),
                         core::scaleVector(preparedColumn.dipAxisUnit, acrossFabricMeters * (acrossExpansion - 1.0))));
}

// Fast prepared-constants 3-octave nested 3D domain warp supporting brick-wide lattice cell caching.
[[nodiscard]] inline GeologicalDomainWarpSample evaluateGeologicalDomainWarp3DPrepared(
    const core::Vector3Double& worldPositionMeters, const PreparedGeologicalColumnStack& preparedColumn,
    const PreparedGeologicalRecipeConstants& constants, GeologicalDomainWarpLatticeCache* latticeCache = nullptr,
    const PreparedColumnVolumeStackInvariants* columnInvariants = nullptr) noexcept {
    if (!constants.hasAnyDomainWarp) {
        return GeologicalDomainWarpSample{};
    }
    core::Vector3Double nestedWorldPosition = worldPositionMeters;
    if (columnInvariants != nullptr) {
        if (columnInvariants->effectiveFabricAnisotropy > 1.0e-5) {
            const double alongFabricMeters =
                core::computeDotProduct(worldPositionMeters, preparedColumn.strikeAxisUnit);
            const double acrossFabricMeters = core::computeDotProduct(worldPositionMeters, preparedColumn.dipAxisUnit);
            nestedWorldPosition = core::addVectors(
                worldPositionMeters,
                core::addVectors(core::scaleVector(preparedColumn.strikeAxisUnit,
                                                   alongFabricMeters * columnInvariants->fabricAlongDeltaScale),
                                 core::scaleVector(preparedColumn.dipAxisUnit,
                                                   acrossFabricMeters * columnInvariants->fabricAcrossDeltaScale)));
        }
    } else {
        const double effectiveFabricAnisotropy =
            std::clamp(sanitizeClampedUnitDouble(static_cast<double>(preparedColumn.fabricAnisotropyStrength)) *
                           constants.fabricAnisotropyStrengthScale,
                       0.0, 1.5);
        nestedWorldPosition =
            applyColumnFabricAnisotropyStretch(worldPositionMeters, preparedColumn, effectiveFabricAnisotropy);
    }
    core::Vector3Double totalOffsetInColumnBasis{0.0, 0.0, 0.0};

    const auto accumulateOctave = [&](std::size_t octaveIndex, double amplitudeMeters, double wavelengthMeters,
                                      std::uint64_t seedSalt) noexcept {
        if (!(amplitudeMeters > 1.0e-6)) {
            return;
        }
        GeologicalDomainWarpOctaveCellCache* octaveCache =
            latticeCache != nullptr ? &latticeCache->octaves[octaveIndex] : nullptr;
        const core::Vector3Double rawBasisNoise = evaluateSmoothLatticeVectorNoise3D(
            nestedWorldPosition, wavelengthMeters, preparedColumn.planetSeed ^ seedSalt, octaveCache);
        const core::Vector3Double scaledBasisOffset = core::scaleVector(rawBasisNoise, amplitudeMeters);
        totalOffsetInColumnBasis = core::addVectors(totalOffsetInColumnBasis, scaledBasisOffset);
        const core::Vector3Double worldStep = core::addVectors(
            core::addVectors(core::scaleVector(preparedColumn.strikeAxisUnit, scaledBasisOffset.coordinateX),
                             core::scaleVector(preparedColumn.radialUpUnit, scaledBasisOffset.coordinateY)),
            core::scaleVector(preparedColumn.dipAxisUnit, scaledBasisOffset.coordinateZ));
        nestedWorldPosition = core::addVectors(nestedWorldPosition, core::scaleVector(worldStep, 0.85));
    };

    accumulateOctave(0U, constants.effectiveMacroWarpAmplitude, constants.domainWarpMacroWavelength,
                     0x57415250314D4143ULL);
    accumulateOctave(1U, constants.effectiveMesoWarpAmplitude, constants.domainWarpMesoWavelength,
                     0x57415250324D4553ULL);
    accumulateOctave(2U, constants.effectiveMicroWarpAmplitude, constants.domainWarpMicroWavelength,
                     0x57415250334D4943ULL);

    const double strikeOffsetMeters = totalOffsetInColumnBasis.coordinateX;
    const double verticalOffsetMeters = totalOffsetInColumnBasis.coordinateY * constants.domainWarpVerticalCoupling;
    const double dipOffsetMeters = totalOffsetInColumnBasis.coordinateZ;
    return GeologicalDomainWarpSample{
        .worldDisplacementMeters =
            core::addVectors(core::addVectors(core::scaleVector(preparedColumn.strikeAxisUnit, strikeOffsetMeters),
                                              core::scaleVector(preparedColumn.radialUpUnit, verticalOffsetMeters)),
                             core::scaleVector(preparedColumn.dipAxisUnit, dipOffsetMeters)),
        .strikeOffsetMeters = strikeOffsetMeters,
        .verticalOffsetMeters = verticalOffsetMeters,
        .dipOffsetMeters = dipOffsetMeters,
    };
}

[[nodiscard]] inline GeologicalDomainWarpSample evaluateGeologicalDomainWarp3D(
    const core::Vector3Double& worldPositionMeters, const PreparedGeologicalColumnStack& preparedColumn,
    const GeologicalStackRecipe& recipe, const ArchetypeLodContext& lodContext,
    GeologicalDomainWarpLatticeCache* latticeCache = nullptr) noexcept {
    const PreparedGeologicalRecipeConstants constants = prepareGeologicalRecipeConstants(recipe, lodContext);
    return evaluateGeologicalDomainWarp3DPrepared(worldPositionMeters, preparedColumn, constants, latticeCache);
}

} // namespace derivean::engine::terrainArchetypes::detail
