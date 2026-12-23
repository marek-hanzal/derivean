#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/schema/PreparedObliqueCraterGeometry.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalImpacts {

// Derived spatial acceleration index rebuilt deterministically from ImpactCraterCatalog and VoronoiSphereGrid.
// Not serialized in PlanetArchive; enables O(1) exact local crater lookup across macro and mesoscale bands.
struct ImpactCraterSpatialIndex {
    double planetRadiusMeters = 0.0;
    std::array<std::uint32_t, mesoscaleBandCount> mesoscaleBandGridResolutions{};
    std::uint32_t broadRegolithGridResolution = 0U;
    std::uint32_t fineRegolithGridResolution = 0U;
    double broadRegolithCellWidthMeters = 0.0;
    double fineRegolithCellWidthMeters = 0.0;
    std::vector<std::uint32_t> macroCellOffsets;
    std::vector<std::uint32_t> macroIndicesByCell;
    std::vector<PreparedObliqueCraterGeometry> preparedMacroCraters;
    std::vector<double> macroMaximumChordSquared;
    std::vector<float> cellMaximumOneRingFluence;
    std::vector<std::array<float, mesoscaleBandCount>> cellMaximumOneRingBandFluence;
    std::vector<double> cellGardenedRegolithStrength;
    std::vector<core::Vector3Double> cellMaterialOriginUnitDirections;
    std::vector<double> cellMaterialRigidCoherence;
    bool hasAnyActiveCraters = false;
    bool hasAnyMaterialOriginDrift = false;
    bool hasAnyBakedImpactRelief = false;
};

} // namespace derivean::simulation::crustalImpacts
