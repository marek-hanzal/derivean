#include "crustal-impacts/fn/EvolveCrustalImpacts.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::crustalImpacts {
namespace {

constexpr std::uint64_t fallbackNonZeroBombardmentSeed = 0x517CC1B727220A95ULL;

[[nodiscard]] std::uint64_t mixDoubleBits(std::uint64_t hash, double value) noexcept {
    const double normalized = value == 0.0 ? 0.0 : value;
    return advanceDeterministicImpactHash(hash ^ std::bit_cast<std::uint64_t>(normalized));
}

} // namespace

std::uint64_t deriveDeterministicBombardmentSeed(const world::MaterialFields& fields) noexcept {
    std::uint64_t hash = 0x243F6A8885A308D3ULL;
    hash = advanceDeterministicImpactHash(hash ^ static_cast<std::uint64_t>(fields.radialLayerCount));
    if (fields.grid) {
        hash = advanceDeterministicImpactHash(hash ^ static_cast<std::uint64_t>(fields.grid->totalCellCount));
        hash = mixDoubleBits(hash, fields.grid->planetRadiusMeters);
    }
    hash = mixDoubleBits(hash, fields.coreInnerRadiusMeters);

    const std::size_t radiusStride = std::max<std::size_t>(fields.surfaceRadiusMeters.size() / 64U, 1U);
    for (std::size_t index = 0U; index < fields.surfaceRadiusMeters.size(); index += radiusStride) {
        hash = mixDoubleBits(hash, fields.surfaceRadiusMeters[index]);
    }
    const std::size_t energyStride = std::max<std::size_t>(fields.internalEnergyJoules.size() / 64U, 1U);
    for (std::size_t index = 0U; index < fields.internalEnergyJoules.size(); index += energyStride) {
        hash = mixDoubleBits(hash, fields.internalEnergyJoules[index]);
    }
    const std::size_t componentStride = std::max<std::size_t>(fields.components.size() / 64U, 1U);
    for (std::size_t index = 0U; index < fields.components.size(); index += componentStride) {
        hash = advanceDeterministicImpactHash(hash ^ static_cast<std::uint64_t>(fields.components[index].component));
        hash = mixDoubleBits(hash, fields.components[index].kilograms);
    }
    return hash != 0U ? hash : fallbackNonZeroBombardmentSeed;
}

ImpactCraterCatalog initializeImpactCraterCatalog(const world::MaterialFields& fields,
                                                  const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid) {
    const std::uint32_t surfaceCellCount = surfaceGrid.totalCellCount;
    ImpactCraterCatalog catalog{};
    catalog.bombardmentSeed = deriveDeterministicBombardmentSeed(fields);
    catalog.elapsedBombardmentSeconds = 0.0;
    catalog.completedStepCount = 0U;
    catalog.referenceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared;
    catalog.cellImpactFluencePerSquareKilometer.assign(surfaceCellCount, 0.0F);
    catalog.cellImpactBurialDepthMeters.assign(surfaceCellCount, 0.0F);
    catalog.cellImpactBurialFluenceFloor.assign(surfaceCellCount, 0.0F);
    catalog.cellImpactBurialFluenceCeiling.assign(surfaceCellCount, 0.0F);
    catalog.cellImpactDegradation.assign(surfaceCellCount, 0.0F);
    catalog.cellImpactHistoryTracks.assign(surfaceCellCount, CellImpactHistoryTrack{});
    catalog.cellBakedImpactReliefMeters.assign(surfaceCellCount, 0.0F);
    catalog.cellSurfaceGenerationId.assign(surfaceCellCount, 0U);
    catalog.cellMaterialOriginX.resize(surfaceCellCount);
    catalog.cellMaterialOriginY.resize(surfaceCellCount);
    catalog.cellMaterialOriginZ.resize(surfaceCellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < surfaceCellCount; ++cellIndex) {
        const auto& direction = surfaceGrid.cellDirections[cellIndex];
        catalog.cellMaterialOriginX[cellIndex] = static_cast<float>(direction.coordinateX);
        catalog.cellMaterialOriginY[cellIndex] = static_cast<float>(direction.coordinateY);
        catalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(direction.coordinateZ);
    }
    return catalog;
}

} // namespace derivean::simulation::crustalImpacts
