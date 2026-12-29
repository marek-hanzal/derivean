#pragma once

#include "planet-poi/schema/PlanetPointOfInterestCatalog.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet/service/PlanetMapPreparationWorker.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "terrain-archetypes/schema/PlanetArchetypeCatalog.hpp"

#include <cstdint>
#include <memory>

namespace derivean::application {

struct PlanetMapCacheState {
    std::uint64_t mapRunIdentity = 0U;
    std::uint64_t mapRevision = 0U;
    std::uint64_t mapPublicationSerial = 0U;
    std::shared_ptr<const render::world::PlanetSurfaceMap> surfaceMap;
    std::uint64_t selectionReliefRunIdentity = 0U;
    std::uint64_t selectionReliefRevision = 0U;
    std::shared_ptr<const engine::surfaceExplorer::AuthoritativeCrustalReliefData> selectionRelief;
    std::uint64_t pointOfInterestRunIdentity = 0U;
    std::uint64_t pointOfInterestRevision = 0U;
    std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog> pointOfInterestCatalog;
    std::uint64_t archetypeCatalogRunIdentity = 0U;
    std::uint64_t archetypeCatalogRevision = 0U;
    std::shared_ptr<const engine::terrainArchetypes::PlanetArchetypeCatalog> archetypeCatalog;
    // Declared last so the background worker joins before cached map and catalog pointers are released.
    std::unique_ptr<PlanetMapPreparationWorker> mapPreparationWorker;
};

} // namespace derivean::application
