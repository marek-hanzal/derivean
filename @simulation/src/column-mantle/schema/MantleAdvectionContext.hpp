#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnMantle {

// Scalar parameters and precomputed advection schedule shared across mantle energy transport stages.
struct MantleAdvectionContext {
    double upperChannelEnergyFraction = 0.0;
    std::size_t cellChunkSize = 0U;
    std::size_t edgeChunkSize = 0U;
    std::size_t cellChunkCount = 0U;
    double totalMantleMassKilograms = 0.0;
    double meanSpecificEnthalpyJoulesPerKilogram = 0.0;
    double enthalpyMeanMantleTemperatureKelvin = 0.0;
    double meanMantleMassPerSquareMeter = 0.0;
    double effectiveConvectionExcessKelvin = 0.0;
    double upwellingReturnExcessKelvin = 0.0;
    double upwellingDeltaSpecificEnthalpyJoulesPerKilogram = 0.0;
    double downwellingTargetSpecificEnthalpyJoulesPerKilogram = 0.0;
    double downwellingSoftFloorSpecificEnthalpyJoulesPerKilogram = 0.0;
    double downwellingHardFloorSpecificEnthalpyJoulesPerKilogram = 0.0;
    double lateralDiffusivitySquareMetersPerSecond = 0.0;
    std::uint32_t substepCount = 1U;
    double substepDurationSeconds = 0.0;
    double coarseDurationSeconds = 0.0;
    bool hasHorizontalAdvection = false;
    bool useActiveSetLocalTimeStepping = false;
    std::size_t activeCellChunkSize = 0U;
    std::size_t activeEdgeChunkSize = 0U;
    std::size_t activeCellChunkCount = 0U;
    std::uint32_t activeAndHaloCellCount = 0U;
    std::uint32_t activeEdgeCount = 0U;
};

} // namespace derivean::simulation::columnMantle
