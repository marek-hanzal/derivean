// Cohesive parallel plate-boundary kinematics & damage maintenance owner (~387 lines): evaluates exact
// Killing-invariant edge-local convergence and transform shear, exact per-cell CFL flux bounds, and strictly
// dt-invariant Griffith/Irwin crack-tip propagation + regional intact-plate nucleation + fault-flank stress shadowing +
// viscous-dissipation maintenance + Zener/cratonic healing ODE (bitwise 1T == NT deterministic).
#pragma once

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-fracture/fn/ByerleeLithosphereStrength.hpp"
#include "column-fracture/fn/RegionalDrivingShadow.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/CellStrainRateTensor.hpp"
#include "column-tectonics/fn/CompactTectonicsGeometry.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace derivean::simulation::columnTectonics {

struct TectonicKinematicsAndDamageOutput {
    std::vector<double> edgeNormalVelocityMetersPerSecond;
    std::vector<double> edgeTectonicStrainRatePerSecond;
    std::vector<double> edgeRiftOpeningFactor;
    double maximumCellFluxRatePerSecond = 0.0;
};

// Parallel bitwise-deterministic (1T == NT) edge kinematics, exact per-cell CFL inflow/outflow rates, and strictly
// dt-invariant simultaneous thermal annealing + Bercovici & Ricard (2012, 2014) viscous-dissipation maintenance + cold
// cratonic suturing + continuous quadratic-overstress visco-plastic nucleation (Tackley 2000; Mallard et al. 2016;
// Lenardic et al. 2003), completely eliminating 1-edge 60-degree grid-axis winner-take-all locking.
[[nodiscard]] inline TectonicKinematicsAndDamageOutput updatePlateBoundaryKinematicsAndDamage(
    planetColumns::PlanetColumns& columns, std::span<const core::Vector3Double> plateVelocity3dMetersPerSecond,
    double durationSeconds, core::WorkQueue* workQueue = nullptr) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const std::size_t cellChunkCount =
        planetColumns::computeDeterministicChunkCount(cellCount, planetColumns::deterministicColumnChunkSize);
    const double meanMantleTemperature = planetColumns::computeSolidAngleWeightedMean(
        grid.cellSolidAnglesSteradians, columns.mantleTemperatureKelvin, 1600.0, workQueue);

    std::vector<double> intactCellVorticityPerSecond;
    computeIntactWeightedCellVorticityPerSecond(grid, plateVelocity3dMetersPerSecond, columns.edgeDamage,
                                                intactCellVorticityPerSecond, workQueue);

    TectonicKinematicsAndDamageOutput output{};
    output.edgeNormalVelocityMetersPerSecond.assign(edgeCount, 0.0);
    output.edgeTectonicStrainRatePerSecond.assign(edgeCount, 0.0);
    output.edgeRiftOpeningFactor.assign(edgeCount, 0.0);

    constexpr double activeCollisionVelocityScale = 0.005 / chronology::secondsPerJulianYear;
    // Exact dual Voronoi-vertex Griffith/Irwin LEFM fracture topology (Irwin 1957; Mallard et al. 2016; Bercovici &
    // Ricard 2014): each Voronoi edge connects two dual Voronoi vertices (Delaunay triangles), each incident to 3
    // edges.
    //  - Crack-tip vertex (broken degree ~ 1): Irwin stress concentration advances the fault along the best-aligned
    //    forward edge (at 0.85x active yield -> ~30-34 MPa) and docks cleanly onto fault walls (degree = 2 -> 3 triple
    //    junction), zipping plate loops closed into independent rigid tectonic plates through 4.568 Gyr.
    //  - Fault-wall vertex (broken degree >= 2): open fault unloads its flanks (zero sideways rubble broadening).
    //  - Pristine plate interior (both vertices degree ~ 0) outside the ~510 km fault stress shadow nucleates new
    //    rifts/subduction zones at intact rock initiation yield (~1.5x -> 52-58 MPa) via regional driving peaks.
    constexpr double crackTipYieldMultiplier = 0.85;
    constexpr double intactInteriorYieldMultiplier = 2.00;
    constexpr double tipNucleationBandLowerFraction = 0.90;

    const auto compactGeometry = acquireCompactTectonicsGeometry(grid);
    const std::size_t triangleCount = grid.triangles.size();
    const auto* triangleEdgesPointer = compactGeometry->triangleIncidentEdgeIndices.data();
    const auto* edgeTrianglesPointer = compactGeometry->edgeEndpointTriangleIndices.data();

    std::vector<double> vertexBrokenEdgeDegree(triangleCount, 0.0);
    planetColumns::dispatchDeterministicChunks(
        triangleCount, planetColumns::deterministicEdgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginTriangle, std::size_t endTriangle) noexcept {
            for (std::size_t triangleIndex = beginTriangle; triangleIndex < endTriangle; ++triangleIndex) {
                double brokenDegree = 0.0;
                const auto& incidentEdges = triangleEdgesPointer[triangleIndex];
                for (std::uint8_t slot = 0U; slot < 3U; ++slot) {
                    const double damage = columns.edgeDamage[incidentEdges[slot]];
                    const double scaled = std::clamp((damage - 0.25) / 0.50, 0.0, 1.0);
                    brokenDegree += scaled * scaled * (3.0 - 2.0 * scaled);
                }
                vertexBrokenEdgeDegree[triangleIndex] = brokenDegree;
            }
        });

    std::vector<double> cellRegionalFaultDamage;
    columnFracture::computeRegionalPeakEdgeDrivingPerCell(grid, columns.edgeDamage, cellRegionalFaultDamage, workQueue);

    std::vector<double> edgeTipDriving(edgeCount, 0.0);
    std::vector<double> edgeTipStressRatio(edgeCount, 0.0);
    std::vector<double> edgeInteriorDriving(edgeCount, 0.0);
    std::vector<double> edgeInteriorStressRatio(edgeCount, 0.0);
    std::vector<double> edgeHealRatePerSecond(edgeCount, 0.0);
    std::vector<double> edgeDriveRatePerSecond(edgeCount, 0.0);
    std::vector<double> vertexPeakTipDriving(triangleCount, 0.0);

    // Pass 1: Evaluate edge kinematics, healing/maintenance rates, crack-tip propagation, and interior nucleation.
    planetColumns::dispatchDeterministicChunks(
        edgeCount, planetColumns::deterministicEdgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                const std::uint32_t firstCell = edge.firstCellIndex;
                const std::uint32_t secondCell = edge.secondCellIndex;

                const double velocityFromFirst =
                    core::computeDotProduct(plateVelocity3dMetersPerSecond[firstCell], edge.outwardTangentFromFirst);
                const double velocityFromSecond =
                    core::computeDotProduct(plateVelocity3dMetersPerSecond[secondCell], edge.outwardTangentFromSecond);
                const double normalVelocity = 0.5 * (velocityFromFirst - velocityFromSecond);
                output.edgeNormalVelocityMetersPerSecond[edgeIndex] = normalVelocity;

                const double edgeConvergence = velocityFromFirst + velocityFromSecond;
                const double edgeDivergence = std::max(0.0, -edgeConvergence);
                const double currentEdgeDamage = columns.edgeDamage[edgeIndex];
                if (edgeDivergence > 0.0 && currentEdgeDamage > 0.1) {
                    const double divergenceRatio = edgeDivergence / (edgeDivergence + activeCollisionVelocityScale);
                    output.edgeRiftOpeningFactor[edgeIndex] =
                        std::clamp((currentEdgeDamage * currentEdgeDamage) * divergenceRatio, 0.0, 1.0);
                }
                const double normalStrainRate = std::abs(edgeConvergence) / std::max(edge.centerDistanceMeters, 1.0);
                const double strainRate = computeKillingInvariantEdgeStrainRatePerSecond(
                    grid, edgeIndex, plateVelocity3dMetersPerSecond, intactCellVorticityPerSecond, normalStrainRate);
                output.edgeTectonicStrainRatePerSecond[edgeIndex] = strainRate;

                const double interiorKeel = std::min(columns.cratonicKeelThicknessMeters[firstCell],
                                                     columns.cratonicKeelThicknessMeters[secondCell]);
                const double edgeMantleTemperature =
                    0.5 * (columns.mantleTemperatureKelvin[firstCell] + columns.mantleTemperatureKelvin[secondCell]);
                const double plumeExcessKelvin = std::max(0.0, edgeMantleTemperature - meanMantleTemperature);
                const double plumeRatio = plumeExcessKelvin / cratonicPlumeThermalWeakeningScaleKelvin;
                const double cratonKeelFraction = interiorKeel / (interiorKeel + cratonicSutureKeelScaleMeters);
                const double coldCratonInterior =
                    (cratonKeelFraction * cratonKeelFraction) / (1.0 + plumeRatio * plumeRatio);

                const double meanSolid =
                    1.0 - 0.5 * (columnThermal::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[firstCell]) +
                                 columnThermal::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[secondCell]));
                const double edgeBrittleThickness =
                    0.5 *
                    (columnFracture::computeBrittleLithosphereThicknessMeters(
                         columns.lithosphereThicknessMeters[firstCell], columns.surfaceTemperatureKelvin[firstCell],
                         columns.mantleTemperatureKelvin[firstCell], columns.surfaceLiquidFraction[firstCell]) +
                     columnFracture::computeBrittleLithosphereThicknessMeters(
                         columns.lithosphereThicknessMeters[secondCell], columns.surfaceTemperatureKelvin[secondCell],
                         columns.mantleTemperatureKelvin[secondCell], columns.surfaceLiquidFraction[secondCell]));

                const double meanOverburdenPascals = 0.5 * planetColumns::referenceMantleDensityKilogramsPerCubicMeter *
                                                     columns.parameters.surfaceGravityMetersPerSecondSquared *
                                                     edgeBrittleThickness;
                const double meanKeel = 0.5 * (columns.cratonicKeelThicknessMeters[firstCell] +
                                               columns.cratonicKeelThicknessMeters[secondCell]);
                const double meanFelsic =
                    0.5 * (columns.felsicThicknessMeters[firstCell] + columns.felsicThicknessMeters[secondCell]);
                const double edgeCratonViscosityFactor = computeCratonViscosityFactor(meanKeel, meanFelsic);

                // Cold cratons are 4x stronger against pristine nucleation (Lenardic et al. 2003), while hot
                // sub-supercontinent Coltice plumes (T_m - T_mean > 35 K) enable Buck (2004) magmatic rifting and
                // active Griffith/Irwin crack tips unzip through cooler craton rims instead of stalling as potholes.
                const double baseYieldPascals =
                    (tectonicEffectiveYieldCohesionPascals +
                     tectonicEffectiveYieldSaturationPascals *
                         (meanOverburdenPascals /
                          (meanOverburdenPascals + tectonicEffectiveYieldOverburdenScalePascals))) *
                    columns.edgeStrengthFactor[edgeIndex];
                const double cratonYieldMultiplier = 1.0 + 3.0 * coldCratonInterior;
                const double tipCratonYieldMultiplier = 1.0 + 0.5 * coldCratonInterior;
                const double tectonicYieldPascals = baseYieldPascals * cratonYieldMultiplier;
                const double intactTectonicStressPascals =
                    2.0 * intactLithosphereViscosityPascalSeconds * edgeCratonViscosityFactor * meanSolid * strainRate;

                const double currentDamage = columns.edgeDamage[edgeIndex];
                const double intactBeforeUpdate = std::clamp(1.0 - currentDamage, 0.0, 1.0);

                if (currentDamage > 0.0) {
                    const double shearZoneRootTemperature =
                        std::min(edgeMantleTemperature, columnFracture::brittleDuctileTransitionTemperatureKelvin +
                                                            0.15 * std::max(0.0, edgeMantleTemperature - 1550.0));
                    const double thermalHealSeconds =
                        columnFracture::computeDamageHealingTimescaleSeconds(shearZoneRootTemperature, currentDamage);
                    const double thermalHealRate = 1.0 / std::max(thermalHealSeconds, 1.0);

                    const double edgeFaultRatio = computeEdgeFaultViscosityRatio(edge.centerDistanceMeters);
                    const double actualEdgeViscosity =
                        intactLithosphereViscosityPascalSeconds *
                        (intactBeforeUpdate * intactBeforeUpdate * (edgeCratonViscosityFactor - edgeFaultRatio) +
                         edgeFaultRatio);
                    const double actualStressRatio =
                        tectonicYieldPascals > 1.0
                            ? ((2.0 * actualEdgeViscosity * meanSolid * strainRate) / tectonicYieldPascals)
                            : 0.0;
                    const double referenceShearStressRatio =
                        tectonicYieldPascals > 1.0
                            ? ((2.0 * referenceShearZoneDissipationViscosityPascalSeconds * meanSolid * strainRate) /
                               tectonicYieldPascals)
                            : 0.0;
                    const double dissipationRatio =
                        actualStressRatio * std::max(referenceShearStressRatio, actualStressRatio);

                    const double convergenceRatio = std::max(0.0, edgeConvergence) / activeCollisionVelocityScale;
                    const double cratonInactiveWeight =
                        1.0 / ((1.0 + dissipationRatio) * (1.0 + convergenceRatio * convergenceRatio));
                    const double cratonSutureRate =
                        (coldCratonInterior * cratonInactiveWeight) / (2.0 * cratonicSutureHealingTimescaleSeconds);

                    edgeHealRatePerSecond[edgeIndex] = thermalHealRate + cratonSutureRate;
                    // Cubic shear-zone localization factor D^3 suppresses faint low-damage halos (D < 0.35 -> < 4%)
                    // while maintaining established plate boundaries firmly at D ~ 0.97-0.999 (Bercovici & Ricard
                    // 2014).
                    const double localizationWeight = currentDamage * currentDamage * currentDamage;
                    edgeDriveRatePerSecond[edgeIndex] =
                        ((1.0 - coldCratonInterior * cratonInactiveWeight) * dissipationRatio * localizationWeight) /
                        activeBoundaryDamageMaintenanceTimescaleSeconds;
                }

                if (intactBeforeUpdate > 1.0e-3 && meanSolid > 0.25 && edgeBrittleThickness > 1.0) {
                    const auto endpointTriangles = edgeTrianglesPointer[edgeIndex];
                    const double degreeFirst = vertexBrokenEdgeDegree[endpointTriangles[0U]];
                    const double degreeSecond = vertexBrokenEdgeDegree[endpointTriangles[1U]];
                    const auto evaluateTipScore = [](double brokenDegree) noexcept {
                        return std::clamp(brokenDegree, 0.0, 1.0) * std::clamp(2.0 - brokenDegree, 0.0, 1.0);
                    };
                    const double tipClosureWeight =
                        std::max(evaluateTipScore(degreeFirst) * std::clamp(3.0 - degreeSecond, 0.0, 1.0),
                                 evaluateTipScore(degreeSecond) * std::clamp(3.0 - degreeFirst, 0.0, 1.0));
                    if (tipClosureWeight > 1.0e-4) {
                        const double tipYieldPascals = (baseYieldPascals * tipCratonYieldMultiplier) *
                                                       (1.0 + (crackTipYieldMultiplier - 1.0) * intactBeforeUpdate);
                        const double tipRatio =
                            tipYieldPascals > 1.0 ? (intactTectonicStressPascals / tipYieldPascals) : 0.0;
                        edgeTipStressRatio[edgeIndex] = tipRatio;
                        if (tipRatio > 1.0) {
                            const double drive = tipClosureWeight * intactBeforeUpdate * tipRatio * tipRatio;
                            if (drive > 1.0e-4) {
                                edgeTipDriving[edgeIndex] = drive;
                            }
                        }
                    }

                    const double maximumEndpointDegree = std::max(degreeFirst, degreeSecond);
                    const double intactEndpoints = std::clamp(1.0 - maximumEndpointDegree, 0.0, 1.0);
                    const double nearbyFaultDamage =
                        std::max(cellRegionalFaultDamage[firstCell], cellRegionalFaultDamage[secondCell]);
                    const double shadowClearance = std::clamp((0.60 - nearbyFaultDamage) / 0.40, 0.0, 1.0);
                    const double interiorWeight = intactEndpoints * shadowClearance;
                    if (interiorWeight > 1.0e-4) {
                        const double interiorYieldPascals =
                            tectonicYieldPascals * (1.0 + (intactInteriorYieldMultiplier - 1.0) * intactBeforeUpdate);
                        const double interiorRatio =
                            interiorYieldPascals > 1.0 ? (intactTectonicStressPascals / interiorYieldPascals) : 0.0;
                        edgeInteriorStressRatio[edgeIndex] = interiorRatio;
                        if (interiorRatio > 1.0) {
                            const double drive = interiorWeight * intactBeforeUpdate * interiorRatio * interiorRatio;
                            if (drive > 1.0e-4) {
                                edgeInteriorDriving[edgeIndex] = drive;
                            }
                        }
                    }
                }
            }
        });

    // Pass 2: Dual-vertex peak for crack-tip extension (picks only the best-aligned of the 2 intact edges at each
    // degree-1 tip vertex) + physical-radius (~1,400 km) regional peak for fresh plate interior nucleation.
    planetColumns::dispatchDeterministicChunks(
        triangleCount, planetColumns::deterministicEdgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginTriangle, std::size_t endTriangle) noexcept {
            for (std::size_t triangleIndex = beginTriangle; triangleIndex < endTriangle; ++triangleIndex) {
                const auto& incidentEdges = triangleEdgesPointer[triangleIndex];
                vertexPeakTipDriving[triangleIndex] =
                    std::max({edgeTipDriving[incidentEdges[0U]], edgeTipDriving[incidentEdges[1U]],
                              edgeTipDriving[incidentEdges[2U]]});
            }
        });

    std::vector<double> cellRegionalPeakInteriorDriving;
    columnFracture::computeRegionalPeakEdgeDrivingPerCell(grid, edgeInteriorDriving, cellRegionalPeakInteriorDriving,
                                                          workQueue);

    // Pass 3: Exact dt-invariant exponential integration of maintenance, crack-tip closure, interior nucleation, and
    // Zener/cratonic healing.
    planetColumns::dispatchDeterministicChunks(
        edgeCount, planetColumns::deterministicEdgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                const double currentDamage = columns.edgeDamage[edgeIndex];
                const double driveRate = edgeDriveRatePerSecond[edgeIndex];
                const double healRate = edgeHealRatePerSecond[edgeIndex];
                double nucleationRate = 0.0;
                double nucleationTargetWeighted = 0.0;

                const double tipDriving = edgeTipDriving[edgeIndex];
                if (tipDriving > 0.0) {
                    const auto endpointTriangles = edgeTrianglesPointer[edgeIndex];
                    const double localPeak = std::max(vertexPeakTipDriving[endpointTriangles[0U]],
                                                      vertexPeakTipDriving[endpointTriangles[1U]]);
                    const double relativeStrength = localPeak > 0.0 ? (tipDriving / localPeak) : 1.0;
                    if (relativeStrength > tipNucleationBandLowerFraction) {
                        const double normalizedBand = std::clamp((relativeStrength - tipNucleationBandLowerFraction) /
                                                                     (1.0 - tipNucleationBandLowerFraction),
                                                                 0.0, 1.0);
                        const double smoothBandWeight = normalizedBand * normalizedBand * (3.0 - 2.0 * normalizedBand);
                        const double stressRatio = edgeTipStressRatio[edgeIndex];
                        const double boundedOverstress = std::min(stressRatio - 1.0, 2.0);
                        const double target = std::clamp(1.0 - 1.0 / (stressRatio * stressRatio), 0.0,
                                                         columnFracture::maximumDamageValue);
                        const double rate =
                            (smoothBandWeight * boundedOverstress) / tectonicDamageNucleationTimescaleSeconds;
                        nucleationRate += rate;
                        nucleationTargetWeighted += rate * target;
                    }
                }

                const double interiorDriving = edgeInteriorDriving[edgeIndex];
                if (interiorDriving > 0.0) {
                    const double regionalPeak = std::max(cellRegionalPeakInteriorDriving[edge.firstCellIndex],
                                                         cellRegionalPeakInteriorDriving[edge.secondCellIndex]);
                    const double bandWeight =
                        columnFracture::evaluateSmoothRegionalBandWeight(interiorDriving, regionalPeak);
                    if (bandWeight > 0.0) {
                        const double stressRatio = edgeInteriorStressRatio[edgeIndex];
                        const double boundedOverstress = std::min(stressRatio - 1.0, 2.0);
                        const double target = std::clamp(1.0 - 1.0 / (stressRatio * stressRatio), 0.0,
                                                         columnFracture::maximumDamageValue);
                        const double rate = (bandWeight * boundedOverstress) / tectonicDamageNucleationTimescaleSeconds;
                        nucleationRate += rate;
                        nucleationTargetWeighted += rate * target;
                    }
                }

                const double totalRate = driveRate + nucleationRate + healRate;
                if (totalRate > 0.0) {
                    const double equilibriumDamage =
                        (driveRate * columnFracture::maximumDamageValue + nucleationTargetWeighted) / totalRate;
                    const double updatedDamage = equilibriumDamage + (currentDamage - equilibriumDamage) *
                                                                         std::exp(-totalRate * durationSeconds);
                    columns.edgeDamage[edgeIndex] = std::clamp(updatedDamage, 0.0, columnFracture::maximumDamageValue);
                }
            }
        });

    // Cell-gather exact per-cell CFL outflow and inflow rates in fixed incident-edge slot order.
    std::vector<double> chunkMaximumFluxRate(cellChunkCount, 0.0);
    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumFluxRate = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double inverseArea = 1.0 / std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                double outflowAreaRate = 0.0;
                double inflowAreaRate = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    const double signedVelocity = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]) *
                                                  output.edgeNormalVelocityMetersPerSecond[edgeIndex];
                    const double fluxAreaRate = signedVelocity * grid.edges[edgeIndex].edgeLengthMeters;
                    if (fluxAreaRate > 0.0) {
                        outflowAreaRate += fluxAreaRate;
                    } else if (fluxAreaRate < 0.0) {
                        inflowAreaRate += -fluxAreaRate;
                    }
                }
                localMaximumFluxRate =
                    std::max(localMaximumFluxRate, std::max(outflowAreaRate, inflowAreaRate) * inverseArea);
            }
            chunkMaximumFluxRate[chunkIndex] = localMaximumFluxRate;
        });
    for (const double value : chunkMaximumFluxRate) {
        output.maximumCellFluxRatePerSecond = std::max(output.maximumCellFluxRatePerSecond, value);
    }

    return output;
}

} // namespace derivean::simulation::columnTectonics
