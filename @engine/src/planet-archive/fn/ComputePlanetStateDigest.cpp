#include "planet-archive/fn/ComputePlanetStateDigest.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstring>

namespace derivean::engine::planetArchive {
namespace {

constexpr std::array<std::byte, 16U> planetStateDigestDomainTag{
    std::byte{'D'}, std::byte{'R'}, std::byte{'V'}, std::byte{'P'}, std::byte{'L'}, std::byte{'A'},
    std::byte{'N'}, std::byte{'E'}, std::byte{'T'}, std::byte{'S'}, std::byte{'T'}, std::byte{'A'},
    std::byte{'T'}, std::byte{'E'}, std::byte{'0'}, std::byte{'1'},
};

void updateSha256ComponentEntries(Sha256HashState& hashState,
                                  std::span<const world::ComponentMass> components) noexcept {
    if constexpr (std::endian::native == std::endian::little) {
        constexpr std::size_t packedEntryBytes = sizeof(std::uint32_t) + sizeof(double);
        constexpr std::size_t batchEntryCapacity = 256U;
        std::array<std::byte, batchEntryCapacity * packedEntryBytes> batchBuffer{};
        std::size_t index = 0U;
        while (index < components.size()) {
            const std::size_t batchCount = std::min(batchEntryCapacity, components.size() - index);
            std::byte* cursor = batchBuffer.data();
            for (std::size_t offset = 0U; offset < batchCount; ++offset) {
                const auto& entry = components[index + offset];
                std::memcpy(cursor, &entry.component, sizeof(std::uint32_t));
                std::memcpy(cursor + sizeof(std::uint32_t), &entry.kilograms, sizeof(double));
                cursor += packedEntryBytes;
            }
            updateSha256Hash(hashState, std::span<const std::byte>{batchBuffer.data(), batchCount * packedEntryBytes});
            index += batchCount;
        }
    } else {
        for (const auto& componentEntry : components) {
            updateSha256Unsigned32(hashState, componentEntry.component);
            updateSha256Double(hashState, componentEntry.kilograms);
        }
    }
}

} // namespace

Sha256Digest computePlanetStateDigest(const planetRun::Snapshot& planetSnapshot) noexcept {
    Sha256HashState hashState{};
    updateSha256Hash(hashState, planetStateDigestDomainTag);
    updateSha256Unsigned64(hashState, planetSnapshot.planetSeed);
    updateSha256Unsigned32(hashState, planetSnapshot.version);

    if (!planetSnapshot.sample || !planetSnapshot.sample->matter || !planetSnapshot.sample->matter->fields ||
        !planetSnapshot.sample->matter->fields->grid) {
        updateSha256Unsigned32(hashState, 0U);
        return finalizeSha256Hash(hashState);
    }

    const auto& fields = *planetSnapshot.sample->matter->fields;
    const auto& clock = planetSnapshot.sample->time;
    updateSha256Unsigned32(hashState, 1U);
    updateSha256Unsigned64(hashState, fields.revision);
    updateSha256Unsigned32(hashState, fields.grid->subdivisionLevel);
    updateSha256Unsigned32(hashState, fields.radialLayerCount);
    updateSha256Unsigned32(hashState, fields.grid->totalCellCount);
    updateSha256Double(hashState, fields.grid->planetRadiusMeters);
    updateSha256Double(hashState, fields.coreInnerRadiusMeters);

    updateSha256Unsigned32(hashState, static_cast<std::uint32_t>(clock.mode));
    updateSha256Unsigned64(hashState, clock.step);
    updateSha256Unsigned64(hashState, clock.stepCount);
    updateSha256Signed64(hashState, clock.elapsedSeconds.wholeSeconds);
    updateSha256Unsigned64(hashState, clock.elapsedSeconds.fractionalNumerator);
    updateSha256Unsigned64(hashState, clock.elapsedSeconds.fractionalDenominator);

    updateSha256Unsigned64(hashState, fields.surfaceRadiusMeters.size());
    updateSha256Doubles(hashState, fields.surfaceRadiusMeters);
    updateSha256Unsigned64(hashState, fields.internalEnergyJoules.size());
    updateSha256Doubles(hashState, fields.internalEnergyJoules);
    updateSha256Unsigned64(hashState, fields.components.size());
    updateSha256ComponentEntries(hashState, fields.components);

    const auto& crustalSurface = planetSnapshot.crustalSurface ? planetSnapshot.crustalSurface
                                                               : planetSnapshot.sample->continuation.crustalSurface;
    if (crustalSurface) {
        updateSha256Unsigned32(hashState, 1U);
        updateSha256Unsigned64(hashState, crustalSurface->revision);
        updateSha256Unsigned32(hashState, crustalSurface->subdivisionLevel);
        updateSha256Unsigned64(hashState, crustalSurface->surfaceElevationMeters.size());
        updateSha256Floats(hashState, crustalSurface->surfaceElevationMeters);
        updateSha256Unsigned64(hashState, crustalSurface->surfaceSkinTemperatureKelvin.size());
        updateSha256Floats(hashState, crustalSurface->surfaceSkinTemperatureKelvin);
        updateSha256Unsigned64(hashState, crustalSurface->emplacedSurfaceFluidThicknessMeters.size());
        updateSha256Floats(hashState, crustalSurface->emplacedSurfaceFluidThicknessMeters);
        const auto& impacts = crustalSurface->impactCatalog;
        updateSha256Unsigned64(hashState, impacts.bombardmentSeed);
        updateSha256Double(hashState, impacts.elapsedBombardmentSeconds);
        updateSha256Unsigned64(hashState, impacts.completedStepCount);
        updateSha256Double(hashState, impacts.referenceGravityMetersPerSecondSquared);
        updateSha256Unsigned64(hashState, impacts.cumulativeBolideCount);
        updateSha256Double(hashState, impacts.cumulativeImpactorAccretedMassKilograms);
        updateSha256Double(hashState, impacts.cumulativeImpactorDeliveredKineticEnergyJoules);
        updateSha256Double(hashState, impacts.cumulativeImpactMeltVolumeCubicMeters);
        updateSha256Unsigned64(hashState, impacts.macroCraters.size());
        for (const auto& crater : impacts.macroCraters) {
            updateSha256Float(hashState, crater.centerDirectionX);
            updateSha256Float(hashState, crater.centerDirectionY);
            updateSha256Float(hashState, crater.centerDirectionZ);
            updateSha256Float(hashState, crater.rimRadiusMeters);
            updateSha256Float(hashState, crater.burialFillMeters);
            updateSha256Float(hashState, crater.degradationFraction);
            updateSha256Float(hashState, crater.impactAngleRadians);
            updateSha256Float(hashState, crater.impactAzimuthRadians);
            updateSha256Unsigned32(hashState, crater.hostCellIndex);
        }
        updateSha256Unsigned64(hashState, impacts.cellImpactFluencePerSquareKilometer.size());
        updateSha256Floats(hashState, impacts.cellImpactFluencePerSquareKilometer);
        updateSha256Unsigned64(hashState, impacts.cellImpactBurialDepthMeters.size());
        updateSha256Floats(hashState, impacts.cellImpactBurialDepthMeters);
        updateSha256Unsigned64(hashState, impacts.cellImpactBurialFluenceFloor.size());
        updateSha256Floats(hashState, impacts.cellImpactBurialFluenceFloor);
        updateSha256Unsigned64(hashState, impacts.cellBakedImpactReliefMeters.size());
        updateSha256Floats(hashState, impacts.cellBakedImpactReliefMeters);
        updateSha256Unsigned64(hashState, impacts.cellSurfaceGenerationId.size());
        for (const std::uint32_t generation : impacts.cellSurfaceGenerationId) {
            updateSha256Unsigned32(hashState, generation);
        }
        updateSha256Unsigned64(hashState, impacts.cellMaterialOriginX.size());
        updateSha256Floats(hashState, impacts.cellMaterialOriginX);
        updateSha256Floats(hashState, impacts.cellMaterialOriginY);
        updateSha256Floats(hashState, impacts.cellMaterialOriginZ);
    } else {
        updateSha256Unsigned32(hashState, 0U);
    }
    return finalizeSha256Hash(hashState);
}

} // namespace derivean::engine::planetArchive
