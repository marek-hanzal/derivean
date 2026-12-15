#include "surface-relief/fn/PrepareSurfaceRelief.hpp"

#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"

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

    if (previous && previous->sourceRunIdentity == snapshot.runIdentity &&
        previous->sourceMatterRevision == fields.revision && previous->planetaryCells &&
        previous->planetaryCells->grid == matter.grid && hasValidPlanetarySurfaceRelief(*previous->planetaryCells)) {
        return previous;
    }

    std::vector<double> elevationsMeters(columnCount, 0.0);
    std::vector<double> temperaturesKelvin(columnCount, 0.0);
    std::vector<glm::vec3> matteAlbedos(columnCount, defaultMatteSurfaceAlbedoRgb);

    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const auto properties = readSurfaceColumnProperties(snapshot, column);
        elevationsMeters[column] = properties.elevationMeters;
        temperaturesKelvin[column] = properties.temperatureKelvin;
        matteAlbedos[column] = properties.matteAlbedoRgb;
    }

    auto planetary = buildPlanetarySurfaceRelief(matter.grid, matter.reference.meanSurfaceRadiusMeters,
                                                 elevationsMeters, temperaturesKelvin, matteAlbedos, true);
    return std::make_shared<const SurfaceRelief>(SurfaceRelief{
        .reference = {},
        .planetaryCells = std::move(planetary),
        .sourceRunIdentity = snapshot.runIdentity,
        .sourceMatterRevision = fields.revision,
        .revision = previous ? (previous->revision + 1U) : 1U,
    });
}

} // namespace derivean::engine::surfaceExplorer
