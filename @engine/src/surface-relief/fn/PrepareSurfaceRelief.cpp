#include "surface-relief/fn/PrepareSurfaceRelief.hpp"

#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"
#include "tectonic-relief/fn/BuildTectonicReliefDescriptors.hpp"

#include <utility>
#include <vector>

namespace derivean::engine::surfaceExplorer {

std::shared_ptr<const SurfaceRelief> prepareSurfaceRelief(const planetRun::Snapshot& snapshot,
                                                          const std::shared_ptr<const SurfaceRelief>& previous) {
    if (!hasValidSurfaceSnapshot(snapshot)) {
        return nullptr;
    }
    const auto& matter = *snapshot.sample->matter;
    const auto& fields = *matter.fields;
    const std::uint32_t columnCount = matter.grid->totalCellCount;
    const std::uint64_t snapshotTectonicRevision = snapshot.tectonicSurface ? snapshot.tectonicSurface->revision : 0U;
    const auto* morphologyMemory = snapshot.sample->continuation.morphologyMemory.get();
    const std::uint64_t snapshotMorphologyRevision = morphologyMemory != nullptr ? morphologyMemory->revision : 0U;

    const bool tectonicDetailMatches =
        previous && previous->planetaryCells && previous->planetaryCells->tectonicDetail &&
        previous->planetaryCells->tectonicDetail->sourceTectonicRevision == snapshotTectonicRevision &&
        previous->planetaryCells->tectonicDetail->sourceMorphologyRevision == snapshotMorphologyRevision;
    if (previous && previous->sourceRunIdentity == snapshot.runIdentity &&
        previous->sourceMatterRevision == fields.revision && tectonicDetailMatches &&
        previous->planetaryCells->grid == matter.grid && hasValidPlanetarySurfaceRelief(*previous->planetaryCells)) {
        return previous;
    }

    std::vector<double> elevationsMeters(columnCount, 0.0);
    std::vector<double> temperaturesKelvin(columnCount, 0.0);
    std::vector<double> ironFractions(columnCount, 0.0);
    std::vector<double> liquidFractions(columnCount, 0.0);
    std::vector<glm::vec3> matteAlbedos(columnCount, defaultMatteSurfaceAlbedoRgb);

    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const auto properties = readSurfaceColumnProperties(snapshot, column);
        elevationsMeters[column] = properties.elevationMeters;
        temperaturesKelvin[column] = properties.temperatureKelvin;
        ironFractions[column] = properties.ironFraction;
        liquidFractions[column] = properties.liquidFraction;
        matteAlbedos[column] = properties.matteAlbedoRgb;
    }

    auto tectonicDetail = tectonicRelief::buildPlanetaryTectonicRelief(
        *matter.grid, matter.reference.meanSurfaceRadiusMeters, elevationsMeters, ironFractions, liquidFractions,
        morphologyMemory, snapshot.tectonicSurface.get());

    auto planetary = std::make_shared<const PlanetarySurfaceRelief>(
        buildPlanetarySurfaceRelief(matter.grid, matter.reference.meanSurfaceRadiusMeters, elevationsMeters,
                                    temperaturesKelvin, matteAlbedos, true, std::move(tectonicDetail)));
    const std::uint64_t nextBaseRevision = previous ? (previous->baseRevision + 1U) : 1U;
    return std::make_shared<const SurfaceRelief>(SurfaceRelief{
        .reference = {},
        .planetaryCells = std::move(planetary),
        .localFlow = nullptr,
        .sourceRunIdentity = snapshot.runIdentity,
        .sourceMatterRevision = fields.revision,
        .baseRevision = nextBaseRevision,
        .revision = previous ? (previous->revision + 1U) : 1U,
    });
}

std::shared_ptr<const SurfaceRelief> attachLocalSurfaceFlowSnapshot(
    const std::shared_ptr<const SurfaceRelief>& baseRelief, std::shared_ptr<const LocalSurfaceFlowSnapshot> localFlow) {
    if (!baseRelief) {
        return nullptr;
    }
    if (baseRelief->localFlow == localFlow) {
        return baseRelief;
    }
    return std::make_shared<const SurfaceRelief>(SurfaceRelief{
        .reference = baseRelief->reference,
        .planetaryCells = baseRelief->planetaryCells,
        .localFlow = std::move(localFlow),
        .sourceRunIdentity = baseRelief->sourceRunIdentity,
        .sourceMatterRevision = baseRelief->sourceMatterRevision,
        .baseRevision = baseRelief->baseRevision,
        .revision = baseRelief->revision + 1U,
    });
}

} // namespace derivean::engine::surfaceExplorer
