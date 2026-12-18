#pragma once

#include "mantle-convection/schema/ConvectionFace.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::mantleConvection {

struct ConvectionNetwork {
    std::size_t cellCount = 0U;
    std::uint32_t subdivisionLevel = 0U;
    std::uint32_t columnCount = 0U;
    std::uint32_t radialLayerCount = 0U;
    std::uint32_t mantleBaseLayerIndex = 0U;
    double coreMantleBoundaryRadiusMeters = 0.0;
    double silicateMantleThicknessMeters = 0.0;
    double mantleRayleighNumber = 0.0;
    double coreRayleighNumber = 0.0;
    double globalPermeabilityScaleSquareMeters = 0.0;
    double corePermeabilityScaleSquareMeters = 0.0;
    double characteristicLengthMeters = 0.0;
    std::vector<ConvectionFace> faces;

    // Canonical compressed sparse row adjacency (ascending neighbor index per row) for SPD pressure projection.
    std::vector<std::size_t> rowOffsets;
    std::vector<std::uint32_t> neighborCells;
    std::vector<double> neighborConductances;
    std::vector<double> diagonalEntries;
    std::vector<double> rightHandSideKilogramsPerSecond;

    std::vector<double> cellGravityMetersPerSecondSquared;
    std::vector<double> cellRadialBuoyancyNewtonsPerCubicMeter;
    std::vector<double> cellCreepingViscositiesPascalSeconds;
    std::vector<double> shellMeanDensitiesKilogramsPerCubicMeter;
    std::vector<double> shellMeanPressuresPascals;
    std::vector<double> shellMeanTemperaturesKelvin;
    std::uint64_t viscosityBelowFloorCellCount = 0U;
    std::uint64_t viscosityInteriorCellCount = 0U;
    std::uint64_t viscosityAboveCeilingCellCount = 0U;

    // O(1) lookup tables for upper-mantle (layer K-2) flow feeding basal lithospheric traction and dynamic topography.
    std::vector<std::uint32_t> upperMantleLateralFaceByVoronoiEdge;
    std::vector<std::uint32_t> upperMantleBottomRadialFaceByColumn;
    std::vector<double> upperMantleCellVolumesCubicMeters;
    std::vector<double> upperMantleDynamicPressurePascals;
    std::vector<double> cellInitialSpecificEnergyJoulesPerKilogram;
    std::vector<double> cellInitialTemperatureKelvin;
    std::vector<double> cellEffectiveSpecificHeatCapacityJoulesPerKilogramKelvin;
};

} // namespace derivean::simulation::mantleConvection
