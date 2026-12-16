#include "planet-archive/fn/ComputePlanetStateDigest.hpp"

#include <array>
#include <cstddef>

namespace derivean::engine::planetArchive {
namespace {

constexpr std::array<std::byte, 16U> planetStateDigestDomainTag{
    std::byte{'D'}, std::byte{'R'}, std::byte{'V'}, std::byte{'P'}, std::byte{'L'}, std::byte{'A'},
    std::byte{'N'}, std::byte{'E'}, std::byte{'T'}, std::byte{'S'}, std::byte{'T'}, std::byte{'A'},
    std::byte{'T'}, std::byte{'E'}, std::byte{'0'}, std::byte{'1'},
};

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
    for (const double surfaceRadius : fields.surfaceRadiusMeters) {
        updateSha256Double(hashState, surfaceRadius);
    }
    updateSha256Unsigned64(hashState, fields.internalEnergyJoules.size());
    for (const double energy : fields.internalEnergyJoules) {
        updateSha256Double(hashState, energy);
    }
    updateSha256Unsigned64(hashState, fields.components.size());
    for (const auto& componentEntry : fields.components) {
        updateSha256Unsigned32(hashState, componentEntry.component);
        updateSha256Double(hashState, componentEntry.kilograms);
    }

    const auto& crustalSurface = planetSnapshot.crustalSurface ? planetSnapshot.crustalSurface
                                                               : planetSnapshot.sample->continuation.crustalSurface;
    if (crustalSurface) {
        updateSha256Unsigned32(hashState, 1U);
        updateSha256Unsigned64(hashState, crustalSurface->revision);
        updateSha256Unsigned32(hashState, crustalSurface->subdivisionLevel);
        updateSha256Unsigned64(hashState, crustalSurface->surfaceElevationMeters.size());
        for (const float elevation : crustalSurface->surfaceElevationMeters) {
            updateSha256Float(hashState, elevation);
        }
        updateSha256Unsigned64(hashState, crustalSurface->surfaceSkinTemperatureKelvin.size());
        for (const float temperature : crustalSurface->surfaceSkinTemperatureKelvin) {
            updateSha256Float(hashState, temperature);
        }
        updateSha256Unsigned64(hashState, crustalSurface->emplacedSurfaceFluidThicknessMeters.size());
        for (const float thickness : crustalSurface->emplacedSurfaceFluidThicknessMeters) {
            updateSha256Float(hashState, thickness);
        }
        const auto& impacts = crustalSurface->impactCatalog;
        updateSha256Unsigned64(hashState, impacts.bombardmentSeed);
        updateSha256Double(hashState, impacts.elapsedBombardmentSeconds);
        updateSha256Unsigned64(hashState, impacts.completedStepCount);
        updateSha256Double(hashState, impacts.referenceGravityMetersPerSecondSquared);
        updateSha256Unsigned64(hashState, impacts.macroCraters.size());
        for (const auto& crater : impacts.macroCraters) {
            updateSha256Float(hashState, crater.centerDirectionX);
            updateSha256Float(hashState, crater.centerDirectionY);
            updateSha256Float(hashState, crater.centerDirectionZ);
            updateSha256Float(hashState, crater.rimRadiusMeters);
            updateSha256Float(hashState, crater.burialFillMeters);
            updateSha256Float(hashState, crater.degradationFraction);
            updateSha256Unsigned32(hashState, crater.hostCellIndex);
        }
        updateSha256Unsigned64(hashState, impacts.cellImpactFluencePerSquareKilometer.size());
        for (const float fluence : impacts.cellImpactFluencePerSquareKilometer) {
            updateSha256Float(hashState, fluence);
        }
        updateSha256Unsigned64(hashState, impacts.cellImpactBurialDepthMeters.size());
        for (const float burial : impacts.cellImpactBurialDepthMeters) {
            updateSha256Float(hashState, burial);
        }
    } else {
        updateSha256Unsigned32(hashState, 0U);
    }
    return finalizeSha256Hash(hashState);
}

} // namespace derivean::engine::planetArchive
