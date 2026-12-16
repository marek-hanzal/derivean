#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalImpacts {

// Derived spatial acceleration index rebuilt deterministically from ImpactCraterCatalog and VoronoiSphereGrid.
// Not serialized in PlanetArchive; enables O(1) exact local crater lookup across macro and mesoscale bands.
struct ImpactCraterSpatialIndex {
    double planetRadiusMeters = 0.0;
    std::array<std::uint32_t, mesoscaleBandCount> mesoscaleBandGridResolutions{};
    std::vector<std::uint32_t> macroCellOffsets;
    std::vector<std::uint32_t> macroIndicesByCell;
    std::vector<float> cellMaximumOneRingFluence;
    bool hasAnyActiveCraters = false;
    bool hasAnyMaterialOriginDrift = false;
    bool hasAnyBakedImpactRelief = false;
};

} // namespace derivean::simulation::crustalImpacts
