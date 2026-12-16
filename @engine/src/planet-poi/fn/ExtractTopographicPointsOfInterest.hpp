#pragma once

#include "planet-poi/fn/AssignLandmarkNames.hpp"
#include "planet-poi/fn/ColumnSurfaceSummary.hpp"
#include "planet-poi/schema/PlanetPointOfInterestCatalog.hpp"
#include "planet-run/schema/Snapshot.hpp"

#include <vector>

namespace derivean::engine::planetPointOfInterest {

// Extracts separated Peak & Basin points of interest directly from the authoritative L_surface crustal grid
// whenever CrustalSurfaceState is present, evaluating every landmark's displayed elevation with the exact same
// UnifiedAuthoritativeElevationSampler used by 3D terrain, Jolt collision, player landing, and local fluid beds.
// Emits zero Peak/Basin entries on flat or uniform spheres (relief <= 25 m).
void appendTopographicPointsOfInterest(const planetRun::Snapshot& snapshot, const ColumnSurfaceStatistics& statistics,
                                       double separationCosine, std::vector<PlanetPointOfInterest>& pointsOfInterestOut,
                                       std::vector<LandmarkNamingMetadata>& namingMetadataOut);

} // namespace derivean::engine::planetPointOfInterest
