#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <span>

namespace derivean::engine::terrainArchetypes::detail {

[[nodiscard]] inline double readColumnScalarOrDefault(std::span<const double> values, std::uint32_t columnIndex,
                                                      double fallbackValue) noexcept {
    if (columnIndex >= values.size()) {
        return fallbackValue;
    }
    return sanitizeFiniteDouble(values[columnIndex], fallbackValue);
}

struct ColumnLithologyProvenance {
    double basaltFraction = 0.0;
    double felsicFraction = 0.0;
    double carbonateFraction = 0.0;
    double biogenicCarbonateFraction = 0.0;
    double surfaceIronFraction = 0.0;
    double coarseSiliciclasticThicknessMeters = 0.0;
    double fineSiliciclasticThicknessMeters = 0.0;
    double carbonateThicknessMeters = 0.0;
    double evaporiteThicknessMeters = 0.0;
    double sedimentLithificationFraction = 0.0;
    double glacialErosionDepthMeters = 0.0;
    double vegetationCarbonKilogramsPerSquareMeter = 0.0;
    double extrusiveEdificeThicknessMeters = 0.0;
};

[[nodiscard]] inline ColumnLithologyProvenance readColumnLithologyProvenance(
    const simulation::planetColumns::PlanetColumns& columns, std::uint32_t columnIndex,
    double inverseCellArea) noexcept {
    ColumnLithologyProvenance provenance{};
    const double basaltMass =
        sanitizeNonNegativeDouble(readColumnScalarOrDefault(columns.basaltMassKilograms, columnIndex, 0.0));
    const double felsicMass =
        sanitizeNonNegativeDouble(readColumnScalarOrDefault(columns.felsicMassKilograms, columnIndex, 0.0));
    const double carbonateMass =
        simulation::planetColumns::computeStoichiometricCarbonateMassKilograms(sanitizeNonNegativeDouble(
            readColumnScalarOrDefault(columns.crustCarbonateCarbonDioxideMassKilograms, columnIndex, 0.0)));
    const double biogenicCarbonateMass =
        simulation::planetColumns::computeStoichiometricCarbonateMassKilograms(sanitizeNonNegativeDouble(
            readColumnScalarOrDefault(columns.biogenicCarbonateCarbonDioxideMassKilograms, columnIndex, 0.0)));
    const double biogenicShareOfCarbonate =
        carbonateMass > 1.0e-12 ? std::clamp(biogenicCarbonateMass / carbonateMass, 0.0, 1.0) : 0.0;

    const double surfaceIronMass =
        sanitizeNonNegativeDouble(readColumnScalarOrDefault(columns.surfaceIronMassKilograms, columnIndex, 0.0));
    const double totalSolidCrustMass = basaltMass + felsicMass + carbonateMass + surfaceIronMass;
    provenance.surfaceIronFraction =
        totalSolidCrustMass > 1.0e-12 ? std::clamp(surfaceIronMass / totalSolidCrustMass, 0.0, 1.0) : 0.0;
    const double coarseMass = sanitizeNonNegativeDouble(
        readColumnScalarOrDefault(columns.coarseSiliciclasticMassKilograms, columnIndex, 0.0));
    const double fineMass =
        sanitizeNonNegativeDouble(readColumnScalarOrDefault(columns.fineSiliciclasticMassKilograms, columnIndex, 0.0));
    provenance.coarseSiliciclasticThicknessMeters =
        (coarseMass * inverseCellArea) / simulation::planetColumns::coarseSiliciclasticDensityKilogramsPerCubicMeter;
    provenance.fineSiliciclasticThicknessMeters =
        (fineMass * inverseCellArea) / simulation::planetColumns::fineSiliciclasticDensityKilogramsPerCubicMeter;
    provenance.carbonateThicknessMeters =
        (carbonateMass * inverseCellArea) / simulation::planetColumns::carbonateRockDensityKilogramsPerCubicMeter;
    provenance.evaporiteThicknessMeters =
        sanitizeNonNegativeDouble(readColumnScalarOrDefault(columns.evaporiteThicknessMeters, columnIndex, 0.0));
    provenance.sedimentLithificationFraction =
        sanitizeClampedUnitDouble(readColumnScalarOrDefault(columns.sedimentLithificationFraction, columnIndex, 0.0));
    provenance.glacialErosionDepthMeters =
        sanitizeNonNegativeDouble(readColumnScalarOrDefault(columns.glacialErosionDepthMeters, columnIndex, 0.0));
    provenance.vegetationCarbonKilogramsPerSquareMeter =
        sanitizeNonNegativeDouble(readColumnScalarOrDefault(columns.vegetationCarbonMassKilograms, columnIndex, 0.0)) *
        inverseCellArea;
    provenance.extrusiveEdificeThicknessMeters =
        sanitizeNonNegativeDouble(
            readColumnScalarOrDefault(columns.maficVolcanicEdificeThicknessMeters, columnIndex, 0.0)) +
        sanitizeNonNegativeDouble(
            readColumnScalarOrDefault(columns.felsicVolcanicEdificeThicknessMeters, columnIndex, 0.0));

    const auto& exposedSurface = columns.stratigraphy.exposedSurface;
    if (columnIndex < exposedSurface.exposedCrystallineMaficFraction.size() &&
        columnIndex < exposedSurface.exposedCrystallineFelsicFraction.size() &&
        columnIndex < exposedSurface.exposedCarbonateFraction.size()) {
        const double exposedMafic =
            sanitizeClampedUnitDouble(static_cast<double>(exposedSurface.exposedCrystallineMaficFraction[columnIndex]));
        const double exposedFelsic = sanitizeClampedUnitDouble(
            static_cast<double>(exposedSurface.exposedCrystallineFelsicFraction[columnIndex]));
        const double exposedCarbonate =
            sanitizeClampedUnitDouble(static_cast<double>(exposedSurface.exposedCarbonateFraction[columnIndex]));
        const double exposedSum = exposedMafic + exposedFelsic + exposedCarbonate;
        if (exposedSum > 1.0e-6) {
            const double carbonateShare = exposedCarbonate / exposedSum;
            provenance.basaltFraction = exposedMafic / exposedSum;
            provenance.felsicFraction = exposedFelsic / exposedSum;
            provenance.carbonateFraction = carbonateShare;
            provenance.biogenicCarbonateFraction = carbonateShare * biogenicShareOfCarbonate;
            return provenance;
        }
    }

    const double silicateTotal = basaltMass + felsicMass;
    const double silicateBasaltShare = silicateTotal > 1.0e-12 ? std::clamp(basaltMass / silicateTotal, 0.0, 1.0) : 0.0;
    const double silicateFelsicShare = silicateTotal > 1.0e-12 ? std::clamp(felsicMass / silicateTotal, 0.0, 1.0) : 0.0;
    const double carbonateExposure = evaluateHermiteSmoothStep(
        0.0, exposedCarbonateDominanceThicknessMeters, sanitizeNonNegativeDouble(provenance.carbonateThicknessMeters));
    const double residualSilicateExposure = 1.0 - carbonateExposure;
    provenance.basaltFraction = silicateBasaltShare * residualSilicateExposure;
    provenance.felsicFraction = silicateFelsicShare * residualSilicateExposure;
    provenance.carbonateFraction = carbonateExposure;
    provenance.biogenicCarbonateFraction = carbonateExposure * biogenicShareOfCarbonate;
    return provenance;
}

[[nodiscard]] inline core::Vector3Double orthonormalizeTangentUnitVector(
    const core::Vector3Double& unitDirection, const core::Vector3Double& candidateTangent) noexcept {
    const core::Vector3Double safeNormal = sanitizeUnitDirectionVector(unitDirection);
    if (core::finitePosition(candidateTangent)) {
        const core::Vector3Double projected = core::subtractVectors(
            candidateTangent, core::scaleVector(safeNormal, core::computeDotProduct(candidateTangent, safeNormal)));
        const double length = core::computeVectorLength(projected);
        if (std::isfinite(length) && length > 1.0e-9) {
            return core::scaleVector(projected, 1.0 / length);
        }
    }
    core::Vector3Double eastUnit{};
    core::Vector3Double northUnit{};
    core::computeLocalEastNorthTangents(safeNormal, eastUnit, northUnit);
    return eastUnit;
}

[[nodiscard]] inline core::Vector3Double computeTangentWorldVectorFromEastNorth(
    const core::Vector3Double& unitDirection, double eastComponent, double northComponent) noexcept {
    const double safeEast = sanitizeFiniteDouble(eastComponent, 0.0);
    const double safeNorth = sanitizeFiniteDouble(northComponent, 0.0);
    if (!(std::hypot(safeEast, safeNorth) > 1.0e-9)) {
        return core::Vector3Double{0.0, 0.0, 0.0};
    }
    const core::Vector3Double safeNormal = sanitizeUnitDirectionVector(unitDirection);
    core::Vector3Double eastUnit{};
    core::Vector3Double northUnit{};
    core::computeLocalEastNorthTangents(safeNormal, eastUnit, northUnit);
    return core::addVectors(core::scaleVector(eastUnit, safeEast), core::scaleVector(northUnit, safeNorth));
}

[[nodiscard]] inline core::Vector3Double computeTectonicStrikeWorldUnitFromEastNorth(
    const core::Vector3Double& unitDirection, double strikeEast, double strikeNorth,
    const core::Vector3Double& fallbackStrikeUnit) noexcept {
    const double strikeLength = std::hypot(strikeEast, strikeNorth);
    if (!std::isfinite(strikeLength) || !(strikeLength > 1.0e-6)) {
        return orthonormalizeTangentUnitVector(unitDirection, fallbackStrikeUnit);
    }
    const core::Vector3Double safeNormal = sanitizeUnitDirectionVector(unitDirection);
    core::Vector3Double eastUnit{};
    core::Vector3Double northUnit{};
    core::computeLocalEastNorthTangents(safeNormal, eastUnit, northUnit);
    const core::Vector3Double worldStrike = core::addVectors(core::scaleVector(eastUnit, strikeEast / strikeLength),
                                                             core::scaleVector(northUnit, strikeNorth / strikeLength));
    return orthonormalizeTangentUnitVector(safeNormal, worldStrike);
}

[[nodiscard]] inline core::Vector3Double computeTectonicStrikeWorldUnitFromFabric(
    const core::Vector3Double& unitDirection, double lithosphereFabric) noexcept {
    const double clampedFabric = std::clamp(sanitizeFiniteDouble(lithosphereFabric, 0.0), -1.0, 1.0);
    const double fabricAngleRadians = clampedFabric * std::numbers::pi;
    return computeTectonicStrikeWorldUnitFromEastNorth(
        unitDirection, std::cos(fabricAngleRadians), std::sin(fabricAngleRadians), core::Vector3Double{0.0, 0.0, 0.0});
}

[[nodiscard]] inline double computeColumnSignedConvergencePerSecond(
    const simulation::planetColumns::PlanetColumns& columns, std::uint32_t columnIndex,
    double planetRadiusMeters) noexcept {
    if (!columns.grid || !(planetRadiusMeters > 0.0)) {
        return 0.0;
    }
    const auto& grid = *columns.grid;
    if (columnIndex >= grid.cellDirections.size() || columnIndex >= grid.cellEastTangents.size() ||
        columnIndex >= grid.cellNorthTangents.size() || columnIndex >= grid.cellPolygonVertexCounts.size() ||
        columnIndex >= columns.plateVelocityEastMetersPerSecond.size() ||
        columnIndex >= columns.plateVelocityNorthMetersPerSecond.size()) {
        return 0.0;
    }
    const core::Vector3Double centerDirection = sanitizeUnitDirectionVector(grid.cellDirections[columnIndex]);
    const double selfEast = readColumnScalarOrDefault(columns.plateVelocityEastMetersPerSecond, columnIndex, 0.0);
    const double selfNorth = readColumnScalarOrDefault(columns.plateVelocityNorthMetersPerSecond, columnIndex, 0.0);
    const core::Vector3Double selfVelocity =
        core::addVectors(core::scaleVector(grid.cellEastTangents[columnIndex], selfEast),
                         core::scaleVector(grid.cellNorthTangents[columnIndex], selfNorth));
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
    double radialDivergenceSum = 0.0;
    std::uint32_t validNeighbors = 0U;
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = grid.cellNeighborIndices[columnIndex][slot];
        if (neighborIndex >= grid.cellDirections.size() ||
            neighborIndex >= columns.plateVelocityEastMetersPerSecond.size() ||
            neighborIndex >= columns.plateVelocityNorthMetersPerSecond.size()) {
            continue;
        }
        const core::Vector3Double neighborDirection = sanitizeUnitDirectionVector(grid.cellDirections[neighborIndex]);
        const core::Vector3Double deltaChord =
            core::scaleVector(core::subtractVectors(neighborDirection, centerDirection), planetRadiusMeters);
        const core::Vector3Double tangentDelta = core::subtractVectors(
            deltaChord, core::scaleVector(centerDirection, core::computeDotProduct(deltaChord, centerDirection)));
        const double distanceSquared = core::computeVectorLengthSquared(tangentDelta);
        if (!(distanceSquared > 1.0)) {
            continue;
        }
        const double neighborEast =
            readColumnScalarOrDefault(columns.plateVelocityEastMetersPerSecond, neighborIndex, 0.0);
        const double neighborNorth =
            readColumnScalarOrDefault(columns.plateVelocityNorthMetersPerSecond, neighborIndex, 0.0);
        const core::Vector3Double neighborVelocity =
            core::addVectors(core::scaleVector(grid.cellEastTangents[neighborIndex], neighborEast),
                             core::scaleVector(grid.cellNorthTangents[neighborIndex], neighborNorth));
        const core::Vector3Double velocityDelta = core::subtractVectors(neighborVelocity, selfVelocity);
        radialDivergenceSum += core::computeDotProduct(velocityDelta, tangentDelta) / distanceSquared;
        ++validNeighbors;
    }
    if (validNeighbors == 0U) {
        return 0.0;
    }
    return sanitizeFiniteDouble((-2.0 / static_cast<double>(validNeighbors)) * radialDivergenceSum, 0.0);
}

} // namespace derivean::engine::terrainArchetypes::detail
