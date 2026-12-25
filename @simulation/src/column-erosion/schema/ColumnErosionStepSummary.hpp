#pragma once

#include <cstdint>

namespace derivean::simulation::columnErosion {

// Step-level planetary fluvial, glacial, and coastal surface erosion diagnostics emitted by evolveColumnSurfaceErosion.
struct ColumnErosionStepSummary {
    double fluvialTransportedCrustMassKilograms = 0.0;
    double glacialTransportedCrustMassKilograms = 0.0;
    double coastalTransportedCrustMassKilograms = 0.0;
    double bioturbationTransportedSoilMassKilograms = 0.0;
    double transportedCrustMassKilograms = 0.0;
    double maximumFluvialIncisionDepthMeters = 0.0;
    double maximumGlacialOverdeepeningMeters = 0.0;
    double maximumCoastalRetreatMeters = 0.0;
    std::uint32_t activeFluvialColumnCount = 0U;
    std::uint32_t activeGlacialColumnCount = 0U;
    std::uint32_t activeCoastalEdgeCount = 0U;
    std::uint32_t activeBioturbationEdgeCount = 0U;
};

} // namespace derivean::simulation::columnErosion
