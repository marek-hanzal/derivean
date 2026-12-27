#include "column-tectonics/fn/EvaluateColumnDeformationField.hpp"

#include "column-tectonics/fn/CellStrainRateTensor.hpp"
#include "column-tectonics/fn/EvaluateColumnDeformationFieldInternal.hpp"
#include "column-tectonics/schema/CellDeformationStencilSample.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEdgeDamage.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnTectonics {

ColumnDeformationFieldSnapshot evaluateColumnDeformationField(const planetColumns::PlanetColumns& columns) {
    ColumnDeformationFieldSnapshot snapshot{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return snapshot;
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();

    snapshot.signedConvergencePerSecond.assign(cellCount, 0.0F);
    snapshot.deviatoricShearRatePerSecond.assign(cellCount, 0.0F);
    snapshot.principalStrikeEast.assign(cellCount, 1.0F);
    snapshot.principalStrikeNorth.assign(cellCount, 0.0F);
    snapshot.topographicGradientEast.assign(cellCount, 0.0F);
    snapshot.topographicGradientNorth.assign(cellCount, 0.0F);
    snapshot.scarpPolarityCrossStrike.assign(cellCount, 0.0F);
    snapshot.maximumIncidentEdgeDamage.assign(cellCount, 0.0F);
    snapshot.crustalThicknessMeters.assign(cellCount, 0.0F);
    snapshot.felsicSilicateFraction.assign(cellCount, 0.0F);

    const bool hasPlateVelocity = columns.plateVelocityEastMetersPerSecond.size() == cellCount &&
                                  columns.plateVelocityNorthMetersPerSecond.size() == cellCount;
    const bool hasElevation = columns.elevationMeters.size() == cellCount;
    const bool hasBasaltThickness = columns.basaltThicknessMeters.size() == cellCount;
    const bool hasFelsicThickness = columns.felsicThicknessMeters.size() == cellCount;
    const bool hasCrustalMasses = columns.basaltMassKilograms.size() == cellCount &&
                                  columns.felsicMassKilograms.size() == cellCount &&
                                  columns.surfaceIronMassKilograms.size() == cellCount;
    const bool hasLithosphereFabric = columns.lithosphereFabric.size() == cellCount;
    const bool hasSlabPull = columns.slabPullForceNewtonsPerMeter.size() == cellCount &&
                             columns.slabPullDirectionEast.size() == cellCount &&
                             columns.slabPullDirectionNorth.size() == cellCount;
    const bool hasBrittleDamage = columns.brittleDamage.size() == cellCount;

    const auto strainRateGeometry = acquireStaticStrainRateGeometry(grid);
    const auto* stencils = strainRateGeometry->cellStencils.data();
    const auto* edgeShearEntries = strainRateGeometry->edgeShearEntries.data();

    std::vector<core::Vector3Double> plateVelocityVectorsMetersPerSecond(cellCount);
    std::vector<double> crustalThicknessDoubleMeters(cellCount, 0.0);
    bool anyPositiveBrittleDamage = false;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (hasBrittleDamage && detail::sanitizeFiniteDouble(columns.brittleDamage[cellIndex]) > 0.0) {
            anyPositiveBrittleDamage = true;
        }
        if (hasPlateVelocity) {
            const double velocityEast =
                detail::sanitizeFiniteDouble(columns.plateVelocityEastMetersPerSecond[cellIndex]);
            const double velocityNorth =
                detail::sanitizeFiniteDouble(columns.plateVelocityNorthMetersPerSecond[cellIndex]);
            plateVelocityVectorsMetersPerSecond[cellIndex] =
                core::addVectors(core::scaleVector(grid.cellEastTangents[cellIndex], velocityEast),
                                 core::scaleVector(grid.cellNorthTangents[cellIndex], velocityNorth));
        }
        const double basaltThickness =
            hasBasaltThickness ? std::max(0.0, detail::sanitizeFiniteDouble(columns.basaltThicknessMeters[cellIndex]))
                               : 0.0;
        const double felsicThickness =
            hasFelsicThickness ? std::max(0.0, detail::sanitizeFiniteDouble(columns.felsicThicknessMeters[cellIndex]))
                               : 0.0;
        const double totalCrustalThickness = basaltThickness + felsicThickness;
        crustalThicknessDoubleMeters[cellIndex] = totalCrustalThickness;
        snapshot.crustalThicknessMeters[cellIndex] = static_cast<float>(totalCrustalThickness);

        double felsicFraction = 0.0;
        if (hasCrustalMasses) {
            const auto bulkProperties = planetColumns::computeColumnCrustBulkProperties(columns, cellIndex);
            if (bulkProperties.silicateMassKilograms > 0.0) {
                felsicFraction = detail::sanitizeFiniteDouble(bulkProperties.felsicSilicateFraction);
            }
        }
        if (felsicFraction == 0.0 && felsicThickness > 0.0 && totalCrustalThickness > 0.0) {
            const double basaltEquivalentMass =
                basaltThickness * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
            const double felsicEquivalentMass =
                felsicThickness * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
            felsicFraction = felsicEquivalentMass / (basaltEquivalentMass + felsicEquivalentMass);
        }
        snapshot.felsicSilicateFraction[cellIndex] = static_cast<float>(std::clamp(felsicFraction, 0.0, 1.0));
    }

    std::vector<CellVelocityGradient2D> intactCellVelocityGradientsPerSecond(cellCount);
    if (hasPlateVelocity) {
        std::vector<double> derivedEdgeDamage;
        if (anyPositiveBrittleDamage) {
            derivedEdgeDamage.resize(edgeCount);
            for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                derivedEdgeDamage[edgeIndex] = planetColumns::evaluatePairEdgeDamage(
                    detail::sanitizeFiniteDouble(columns.brittleDamage[edge.firstCellIndex]),
                    detail::sanitizeFiniteDouble(columns.brittleDamage[edge.secondCellIndex]));
            }
        }
        computeIntactWeightedCellVelocityGradientsPerSecond(grid, plateVelocityVectorsMetersPerSecond,
                                                            derivedEdgeDamage, intactCellVelocityGradientsPerSecond,
                                                            nullptr, strainRateGeometry.get());
    }

    std::vector<double> rawNematicOne(cellCount, 0.0);
    std::vector<double> rawNematicTwo(cellCount, 0.0);
    std::vector<double> asymmetryGuideEast(cellCount, 0.0);
    std::vector<double> asymmetryGuideNorth(cellCount, 0.0);

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& stencil = stencils[cellIndex];
        const auto& eastTangent = grid.cellEastTangents[cellIndex];
        const auto& northTangent = grid.cellNorthTangents[cellIndex];
        const double selfEastVelocity =
            hasPlateVelocity ? core::computeDotProduct(plateVelocityVectorsMetersPerSecond[cellIndex], eastTangent)
                             : 0.0;
        const double selfNorthVelocity =
            hasPlateVelocity ? core::computeDotProduct(plateVelocityVectorsMetersPerSecond[cellIndex], northTangent)
                             : 0.0;
        const double selfElevation =
            hasElevation ? detail::sanitizeFiniteDouble(columns.elevationMeters[cellIndex]) : 0.0;
        const double selfCrustalThickness = crustalThicknessDoubleMeters[cellIndex];
        const double selfFelsicThickness =
            hasFelsicThickness ? std::max(0.0, detail::sanitizeFiniteDouble(columns.felsicThicknessMeters[cellIndex]))
                               : 0.0;
        const double selfFabric =
            hasLithosphereFabric ? detail::sanitizeFiniteDouble(columns.lithosphereFabric[cellIndex]) : 0.0;
        const double selfBrittleDamage =
            hasBrittleDamage ? detail::sanitizeFiniteDouble(columns.brittleDamage[cellIndex]) : 0.0;

        double rateEastEast = 0.0;
        double rateEastNorth = 0.0;
        double rateNorthEast = 0.0;
        double rateNorthNorth = 0.0;
        double fabricGradientEast = 0.0;
        double fabricGradientNorth = 0.0;
        double maximumIncidentDamage = 0.0;
        double maximumIncidentTransformShear = 0.0;
        CellDeformationStencilSample sample{};

        for (std::uint8_t slot = 0U; slot < stencil.neighborCount; ++slot) {
            const std::uint32_t edgeIndex = stencil.edgeIndices[slot];
            const std::uint32_t neighborIndex = stencil.neighborIndices[slot];
            if (hasBrittleDamage && selfBrittleDamage > 0.0) {
                const double neighborBrittleDamage = detail::sanitizeFiniteDouble(columns.brittleDamage[neighborIndex]);
                maximumIncidentDamage =
                    std::max(maximumIncidentDamage,
                             planetColumns::evaluatePairEdgeDamage(selfBrittleDamage, neighborBrittleDamage));
            }
            if (hasPlateVelocity) {
                const auto& edge = grid.edges[edgeIndex];
                const double edgeTransformShear = computeKillingInvariantEdgeStrainRateFast(
                    edgeShearEntries[edgeIndex], edge.firstCellIndex, edge.secondCellIndex,
                    plateVelocityVectorsMetersPerSecond.data(), intactCellVelocityGradientsPerSecond.data(), 0.0);
                maximumIncidentTransformShear =
                    std::max(maximumIncidentTransformShear, detail::sanitizeFiniteDouble(edgeTransformShear));
            }
            if (stencil.unweightedValid == 0U) {
                continue;
            }
            const double weightEast = stencil.unweightedGradientWeightEast[slot];
            const double weightNorth = stencil.unweightedGradientWeightNorth[slot];
            if (hasPlateVelocity) {
                const auto& velocityNeighbor = plateVelocityVectorsMetersPerSecond[neighborIndex];
                const double cosineAngle = stencil.cosineAngles[slot];
                const double deltaVelocityEast =
                    core::computeDotProduct(velocityNeighbor, eastTangent) - cosineAngle * selfEastVelocity;
                const double deltaVelocityNorth =
                    core::computeDotProduct(velocityNeighbor, northTangent) - cosineAngle * selfNorthVelocity;
                rateEastEast += deltaVelocityEast * weightEast;
                rateEastNorth += deltaVelocityEast * weightNorth;
                rateNorthEast += deltaVelocityNorth * weightEast;
                rateNorthNorth += deltaVelocityNorth * weightNorth;
            }
            if (hasElevation) {
                const double deltaElevation =
                    detail::sanitizeFiniteDouble(columns.elevationMeters[neighborIndex]) - selfElevation;
                sample.elevationGradientEast += deltaElevation * weightEast;
                sample.elevationGradientNorth += deltaElevation * weightNorth;
            }
            const double deltaCrustalThickness = crustalThicknessDoubleMeters[neighborIndex] - selfCrustalThickness;
            sample.crustalThicknessGradientEast += deltaCrustalThickness * weightEast;
            sample.crustalThicknessGradientNorth += deltaCrustalThickness * weightNorth;
            if (hasFelsicThickness) {
                const double deltaFelsicThickness =
                    std::max(0.0, detail::sanitizeFiniteDouble(columns.felsicThicknessMeters[neighborIndex])) -
                    selfFelsicThickness;
                sample.felsicThicknessGradientEast += deltaFelsicThickness * weightEast;
                sample.felsicThicknessGradientNorth += deltaFelsicThickness * weightNorth;
            }
            if (hasLithosphereFabric) {
                const double deltaFabric =
                    detail::sanitizeFiniteDouble(columns.lithosphereFabric[neighborIndex]) - selfFabric;
                fabricGradientEast += deltaFabric * weightEast;
                fabricGradientNorth += deltaFabric * weightNorth;
            }
        }

        sample.signedConvergencePerSecond = detail::sanitizeFiniteDouble(-(rateEastEast + rateNorthNorth));
        sample.deviatoricNormalDifferencePerSecond = 0.5 * (rateEastEast - rateNorthNorth);
        sample.deviatoricShearComponentPerSecond = 0.5 * (rateEastNorth + rateNorthEast);
        sample.cellDeviatoricShearPerSecond = detail::sanitizeFiniteDouble(
            std::hypot(sample.deviatoricNormalDifferencePerSecond, sample.deviatoricShearComponentPerSecond));
        if (hasLithosphereFabric) {
            const double cellLengthMeters = std::sqrt(std::max(grid.cellAreasSquareMeters[cellIndex], 1.0));
            sample.dimensionlessFabricGradientEast = fabricGradientEast * cellLengthMeters;
            sample.dimensionlessFabricGradientNorth = fabricGradientNorth * cellLengthMeters;
        }
        if (hasSlabPull) {
            sample.slabPullForceNewtonsPerMeter =
                std::max(0.0, detail::sanitizeFiniteDouble(columns.slabPullForceNewtonsPerMeter[cellIndex]));
            sample.slabPullDirectionEast = detail::sanitizeFiniteDouble(columns.slabPullDirectionEast[cellIndex]);
            sample.slabPullDirectionNorth = detail::sanitizeFiniteDouble(columns.slabPullDirectionNorth[cellIndex]);
        }

        snapshot.signedConvergencePerSecond[cellIndex] = static_cast<float>(sample.signedConvergencePerSecond);
        snapshot.deviatoricShearRatePerSecond[cellIndex] =
            static_cast<float>(std::max(sample.cellDeviatoricShearPerSecond, maximumIncidentTransformShear));
        snapshot.topographicGradientEast[cellIndex] =
            static_cast<float>(detail::sanitizeFiniteDouble(sample.elevationGradientEast));
        snapshot.topographicGradientNorth[cellIndex] =
            static_cast<float>(detail::sanitizeFiniteDouble(sample.elevationGradientNorth));
        snapshot.maximumIncidentEdgeDamage[cellIndex] = static_cast<float>(maximumIncidentDamage);

        detail::buildCellNematicAndAsymmetryGuide(sample, rawNematicOne[cellIndex], rawNematicTwo[cellIndex],
                                                  asymmetryGuideEast[cellIndex], asymmetryGuideNorth[cellIndex]);
    }

    detail::resolveCoherentPrincipalStrikeAndPolarity(grid, *strainRateGeometry, rawNematicOne, rawNematicTwo,
                                                      asymmetryGuideEast, asymmetryGuideNorth, snapshot);
    return snapshot;
}

} // namespace derivean::simulation::columnTectonics
