// Cohesive parallel subduction buoyancy, driving-force & trench-hinge channel-drag owner (403 lines): evaluates Ito &
// Kennedy / Cloos oceanic gabbro-to-eclogite maturity across <= 7 km oceanic basalt (Cloos 1993), Archimedes slab
// negative buoyancy, strict one-sided trench-directed subducting slab pull with read-only mid-Picard yield engagement,
// 0.50x Ra^(2/3)-scaled upper-mantle channel hinge viscous drag, and mature-continent-gated overriding-plate slab
// suction (bitwise 1T == NT).
#pragma once

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnTectonics {

// Ito & Kennedy (1971) / Cloos (1993) smooth oceanic gabbro-to-eclogite maturity fraction as a function of thermal
// lithosphere thickness H_L [m]: onset at eclogitizationMaturityLithosphereScaleMeters (18 km, transition width 10 km),
// preserving Cloos's ~15-20 Myr oceanic neutral-buoyancy crossover while keeping nascent ridge lids (< 18 km) buoyant.
[[nodiscard]] inline double computeEclogitizationMaturityFraction(double lithosphereThicknessMeters) noexcept {
    const double excessMaturityDepth =
        std::max(0.0, lithosphereThicknessMeters - eclogitizationMaturityLithosphereScaleMeters);
    const double maturityRatio = excessMaturityDepth / eclogitizationMaturityTransitionWidthMeters;
    return (maturityRatio * maturityRatio) / (1.0 + maturityRatio * maturityRatio);
}

// Pure Archimedes negative buoyancy load of a lithospheric column relative to underlying asthenosphere [kg/m^2]
// (Cloos 1993; Ito & Kennedy 1971; Turcotte & Schubert 2014 Ch. 6 Eq. 6.378):
//   B_slab = max(0, 0.5*rho_m*alpha_V*(T_m - T_s)*H_L + (rho_ecl - rho_m)*H_b_ecl
//                   - (rho_m - rho_b)*H_b_buoyant - (rho_m - rho_f)*H_f - dRho_k*H_k)
// Normal <= 7 km oceanic MORB basalt (equilibriumRidgeBasaltThicknessMeters; Cloos 1993, GSA Bull. 105:715-737,
// Table 1 & Fig. 4) transforms smoothly to dense eclogite as the thermal lithosphere matures past 18 km (giving Cloos's
// ~15-20 Myr oceanic neutral-buoyancy crossover), while excess overthickened plateau/arc basalt (> 7 km), thin young
// ridges (< 18 km), buoyant felsic continents, and cratonic keels remain positively buoyant (B_slab = 0).
[[nodiscard]] inline double computeColumnNegativeBuoyancyKilogramsPerSquareMeter(
    const planetColumns::PlanetColumns& columns, std::uint32_t columnIndex) noexcept {
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double alpha = planetColumns::mantleThermalExpansionCoefficientPerKelvin;
    const double lithosphereThickness = columns.lithosphereThicknessMeters[columnIndex];
    const double coolingContrast =
        std::max(0.0, columns.mantleTemperatureKelvin[columnIndex] - columns.surfaceTemperatureKelvin[columnIndex]);
    const double thermalExcessLoad = 0.5 * mantleDensity * alpha * coolingContrast * lithosphereThickness;
    // Cloos (1993, GSA Bull. 105:715-737, Table 1 & Fig. 4): normal <= 7 km oceanic MORB crust subducts past 60 km and
    // transforms to dense eclogite, whereas excess overthickened plateau/arc basalt (> 7 km) stays positively buoyant
    // at shallow trench depths and resists whole-plate subduction (recycling instead via vertical lower-crustal
    // eclogite delamination in DifferentiateCrustalColumns.hpp).
    const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
    const double subductableOceanicBasaltMeters = std::min(basaltThickness, equilibriumRidgeBasaltThicknessMeters);
    const double excessPlateauBasaltMeters = std::max(0.0, basaltThickness - subductableOceanicBasaltMeters);
    const double eclogitizedFraction = computeEclogitizationMaturityFraction(lithosphereThickness);
    const double buoyantBasaltThickness =
        subductableOceanicBasaltMeters * (1.0 - eclogitizedFraction) + excessPlateauBasaltMeters;
    const double eclogitizedBasaltThickness = subductableOceanicBasaltMeters * eclogitizedFraction;
    const double basaltBuoyancy =
        (mantleDensity - planetColumns::referenceBasaltDensityKilogramsPerCubicMeter) * buoyantBasaltThickness;
    const double eclogiteExcessLoad =
        std::max(0.0, thermodynamics::eclogiteEquationOfState.referenceDensityKilogramsPerCubicMeter - mantleDensity) *
        eclogitizedBasaltThickness;
    const double felsicBuoyancy = (mantleDensity - planetColumns::referenceFelsicDensityKilogramsPerCubicMeter) *
                                  columns.felsicThicknessMeters[columnIndex];
    const double area = std::max(columns.grid->cellAreasSquareMeters[columnIndex], 1.0);
    const double ironThickness = columns.surfaceIronMassKilograms[columnIndex] /
                                 (planetColumns::referenceIronDensityKilogramsPerCubicMeter * area);
    const double ironExcessLoad =
        std::max(0.0, planetColumns::referenceIronDensityKilogramsPerCubicMeter - mantleDensity) * ironThickness;
    const double keelBuoyancy = planetColumns::cratonicKeelDensityDeficitKilogramsPerCubicMeter *
                                columns.cratonicKeelThicknessMeters[columnIndex];
    return std::max(0.0, thermalExcessLoad + eclogiteExcessLoad + ironExcessLoad - basaltBuoyancy - felsicBuoyancy -
                             keelBuoyancy);
}

namespace detail {

// Resolves a single strictly antisymmetric signed subduction polarity in [-1, +1] for canonical edge (first, second):
//   > 0 : firstCell subducts beneath secondCell with strength +polarity
//   < 0 : secondCell subducts beneath firstCell with strength -polarity
//   = 0 : exact tie or neither side is negatively buoyant
// Guarantees that opposing sides of the same face can NEVER both subduct simultaneously, while preserving strict
// one-sided Archimedes dominance when |loadFirst - loadSecond| > 1e5 kg/m^2.
[[nodiscard]] inline double computeSignedFaceSubductionPolarity(
    double loadFirst, double loadSecond, double elevationFirst, double elevationSecond,
    const core::Vector3Double& mantleVelocityFirst, const core::Vector3Double& mantleVelocitySecond,
    const core::Vector3Double& outwardTangentFromFirst, const core::Vector3Double& outwardTangentFromSecond) noexcept {
    const bool firstNegativelyBuoyant = loadFirst > 1.0;
    const bool secondNegativelyBuoyant = loadSecond > 1.0;
    if (!firstNegativelyBuoyant && !secondNegativelyBuoyant) {
        return 0.0;
    }

    const double firstMantleInward = core::computeDotProduct(mantleVelocityFirst, outwardTangentFromFirst);
    const double secondMantleInward = core::computeDotProduct(mantleVelocitySecond, outwardTangentFromSecond);

    const auto oneSidedMagnitude = [&](double subductingLoad, double overridingLoad, double subductingElevation,
                                       double overridingElevation, double subductingInward,
                                       double overridingInward) noexcept -> double {
        const double buoyancyAdvantage = std::max(0.0, subductingLoad - overridingLoad);
        const double elevationAdvantage = std::max(0.0, overridingElevation - subductingElevation);
        const double mantleAdvantage = std::max(0.0, subductingInward - overridingInward);
        return std::clamp(buoyancyAdvantage / std::max(subductingLoad, 1.0) +
                              elevationAdvantage / oceanicBathymetryContrastScaleMeters +
                              mantleAdvantage / mantleConvergenceSymmetryVelocityMetersPerSecond,
                          0.0, 1.0);
    };

    if (!secondNegativelyBuoyant || loadFirst > loadSecond + 1.0e5) {
        return oneSidedMagnitude(loadFirst, loadSecond, elevationFirst, elevationSecond, firstMantleInward,
                                 secondMantleInward);
    }
    if (!firstNegativelyBuoyant || loadSecond > loadFirst + 1.0e5) {
        return -oneSidedMagnitude(loadSecond, loadFirst, elevationSecond, elevationFirst, secondMantleInward,
                                  firstMantleInward);
    }

    // Both plates are dense oceanic lithosphere within 1e5 kg/m^2: resolve one signed winner deterministically.
    const double maximumLoad = std::max(loadFirst, loadSecond);
    const double signedAdvantage =
        (loadFirst - loadSecond) / std::max(maximumLoad, 1.0) +
        (elevationSecond - elevationFirst) / oceanicBathymetryContrastScaleMeters +
        (firstMantleInward - secondMantleInward) / mantleConvergenceSymmetryVelocityMetersPerSecond;
    return std::clamp(signedAdvantage, -1.0, 1.0);
}

[[nodiscard]] inline double projectAndClampTangentForce(core::Vector3Double& forceVector,
                                                        const core::Vector3Double& surfaceNormal,
                                                        double maximumMagnitudeNewtons) noexcept {
    forceVector = core::subtractVectors(
        forceVector, core::scaleVector(surfaceNormal, core::computeDotProduct(forceVector, surfaceNormal)));
    double magnitude = core::computeVectorLength(forceVector);
    if (magnitude > maximumMagnitudeNewtons && maximumMagnitudeNewtons > 0.0) {
        forceVector = core::scaleVector(forceVector, maximumMagnitudeNewtons / magnitude);
        magnitude = maximumMagnitudeNewtons;
    }
    return magnitude;
}

// Internal read-only-capable subduction pull and channel hinge-drag evaluator for zero-mutation mid-Picard refresh.
inline void evaluateSlabPullForces(
    const planetColumns::PlanetColumns& columns, std::vector<core::Vector3Double>& outSlabPullForcesNewtons,
    double& outMaximumSlabPullLoad, core::WorkQueue* workQueue, std::span<const double> activeEdgeYieldFraction,
    std::vector<double>* outSlabDragStiffnessNewtonsSecondsPerMeter, bool recomputeBuoyancyLoad,
    std::span<const core::Vector3Double> overridePlateVelocity3dMetersPerSecond,
    planetColumns::PlanetColumns* diagnosticsColumnsOut, bool writeTrenchForceDiagnostics = true) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    outSlabPullForcesNewtons.assign(cellCount, core::Vector3Double{});
    if (outSlabDragStiffnessNewtonsSecondsPerMeter != nullptr) {
        outSlabDragStiffnessNewtonsSecondsPerMeter->assign(cellCount, 0.0);
    }

    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    const double mantleDepth = std::max(1000.0, columns.parameters.referenceRadiusMeters - columns.core.radiusMeters);
    const double effectiveSlabLength = std::min(referenceSubductedSlabLengthMeters, 0.20 * mantleDepth);
    const std::size_t slabChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, slabChunkSize);

    if (recomputeBuoyancyLoad && diagnosticsColumnsOut != nullptr) {
        outMaximumSlabPullLoad = 0.0;
        std::array<double, planetColumns::deterministicStackChunkCapacity> stackMaximumLoad{};
        std::vector<double> heapMaximumLoad;
        double* chunkMaximumLoad = stackMaximumLoad.data();
        if (chunkCount > planetColumns::deterministicStackChunkCapacity) {
            heapMaximumLoad.assign(chunkCount, 0.0);
            chunkMaximumLoad = heapMaximumLoad.data();
        }
        planetColumns::dispatchDeterministicChunks(
            cellCount, slabChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                double localMaximumLoad = 0.0;
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const std::uint32_t columnIndex = static_cast<std::uint32_t>(cellIndex);
                    const double load = computeColumnNegativeBuoyancyKilogramsPerSquareMeter(columns, columnIndex);
                    diagnosticsColumnsOut->slabPullLoadKilogramsPerSquareMeter[columnIndex] = load;
                    localMaximumLoad = std::max(localMaximumLoad, load);
                }
                chunkMaximumLoad[chunkIndex] = localMaximumLoad;
            });
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            outMaximumSlabPullLoad = std::max(outMaximumSlabPullLoad, chunkMaximumLoad[chunkIndex]);
        }
    }

    const bool hasOverrideVelocity = overridePlateVelocity3dMetersPerSecond.size() == cellCount;
    const auto resolvePlateVelocity = [&](std::size_t index) noexcept -> core::Vector3Double {
        if (hasOverrideVelocity) {
            return overridePlateVelocity3dMetersPerSecond[index];
        }
        return core::addVectors(
            core::scaleVector(grid.cellEastTangents[index], columns.plateVelocityEastMetersPerSecond[index]),
            core::scaleVector(grid.cellNorthTangents[index], columns.plateVelocityNorthMetersPerSecond[index]));
    };

    planetColumns::dispatchDeterministicChunks(
        cellCount, slabChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                const auto& cellEdges = grid.cellIncidentEdgeIndices[cellIndex];
                bool hasAnyDamagedIncidentEdge = false;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = cellEdges[slot];
                    const double yieldFraction =
                        edgeIndex < activeEdgeYieldFraction.size() ? activeEdgeYieldFraction[edgeIndex] : 0.0;
                    if (std::max(columns.edgeDamage[edgeIndex], yieldFraction) > 1.0e-3) {
                        hasAnyDamagedIncidentEdge = true;
                        break;
                    }
                }
                if (!hasAnyDamagedIncidentEdge) {
                    if (diagnosticsColumnsOut != nullptr && writeTrenchForceDiagnostics) {
                        diagnosticsColumnsOut->slabPullForceNewtonsPerMeter[cellIndex] = 0.0;
                        diagnosticsColumnsOut->slabPullDirectionEast[cellIndex] = 0.0;
                        diagnosticsColumnsOut->slabPullDirectionNorth[cellIndex] = 0.0;
                    }
                    continue;
                }

                const double loadSelf = columns.slabPullLoadKilogramsPerSquareMeter[cellIndex];
                const double elevationSelf = columns.elevationMeters[cellIndex];
                const core::Vector3Double mantleVelocitySelf =
                    core::addVectors(core::scaleVector(grid.cellEastTangents[cellIndex],
                                                       columns.mantleVelocityEastMetersPerSecond[cellIndex]),
                                     core::scaleVector(grid.cellNorthTangents[cellIndex],
                                                       columns.mantleVelocityNorthMetersPerSecond[cellIndex]));
                const core::Vector3Double plateVelocitySelf = resolvePlateVelocity(cellIndex);

                core::Vector3Double subductingPullForce{};
                core::Vector3Double overridingSuctionForce{};
                double maximumAdjacentSlabLoad = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = cellEdges[slot];
                    const double yieldFraction =
                        edgeIndex < activeEdgeYieldFraction.size() ? activeEdgeYieldFraction[edgeIndex] : 0.0;
                    const double damage = std::max(columns.edgeDamage[edgeIndex], yieldFraction);
                    if (!(damage > 1.0e-3)) {
                        continue;
                    }
                    const auto& edge = grid.edges[edgeIndex];
                    const bool isFirst = (edge.firstCellIndex == cellIndex);
                    const std::uint32_t neighborIndex = isFirst ? edge.secondCellIndex : edge.firstCellIndex;
                    const double loadNeighbor = columns.slabPullLoadKilogramsPerSquareMeter[neighborIndex];
                    if (!(loadSelf > 1.0) && !(loadNeighbor > 1.0)) {
                        continue;
                    }
                    const auto& tangent = isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                    const auto& neighborTangent =
                        isFirst ? edge.outwardTangentFromSecond : edge.outwardTangentFromFirst;

                    const core::Vector3Double plateVelocityNeighbor = resolvePlateVelocity(neighborIndex);
                    const core::Vector3Double mantleVelocityNeighbor =
                        core::addVectors(core::scaleVector(grid.cellEastTangents[neighborIndex],
                                                           columns.mantleVelocityEastMetersPerSecond[neighborIndex]),
                                         core::scaleVector(grid.cellNorthTangents[neighborIndex],
                                                           columns.mantleVelocityNorthMetersPerSecond[neighborIndex]));
                    const double plateConvergence = core::computeDotProduct(plateVelocitySelf, tangent) +
                                                    core::computeDotProduct(plateVelocityNeighbor, neighborTangent);
                    const double mantleConvergence = core::computeDotProduct(mantleVelocitySelf, tangent) +
                                                     core::computeDotProduct(mantleVelocityNeighbor, neighborTangent);
                    // Require actual non-divergent plate motion so stationary cells inside broad mantle downwellings
                    // cannot stack parallel phantom slab pulls; gentle 0.15 * mantleConvergence seeds nascent trenches.
                    if (plateConvergence < -1.0e-12) {
                        continue;
                    }
                    const double netConvergence = plateConvergence + 0.15 * std::max(0.0, mantleConvergence);
                    if (!(netConvergence > 0.0)) {
                        continue;
                    }
                    const double convergenceGate =
                        netConvergence / (netConvergence + slabPullConvergenceReferenceVelocityMetersPerSecond);
                    const double elevationNeighbor = columns.elevationMeters[neighborIndex];

                    // Resolve one canonical signed polarity per edge in (firstCellIndex, secondCellIndex) order so
                    // opposing sides of the same face can never both subduct simultaneously.
                    const double canonicalPolarity =
                        isFirst
                            ? detail::computeSignedFaceSubductionPolarity(
                                  loadSelf, loadNeighbor, elevationSelf, elevationNeighbor, mantleVelocitySelf,
                                  mantleVelocityNeighbor, tangent, neighborTangent)
                            : detail::computeSignedFaceSubductionPolarity(loadNeighbor, loadSelf, elevationNeighbor,
                                                                          elevationSelf, mantleVelocityNeighbor,
                                                                          mantleVelocitySelf, neighborTangent, tangent);
                    const double selfSubductionPolarity = isFirst ? canonicalPolarity : -canonicalPolarity;

                    // Case A: self is the unique winning dense subducting oceanic plate pulled trenchward (+tangent).
                    if (selfSubductionPolarity > 0.0 && loadSelf > 1.0) {
                        const double weight = (damage * damage) * convergenceGate * selfSubductionPolarity;
                        if (weight > 0.0) {
                            const double slabForceNewtons = slabPullTransmissionEfficiency * weight * loadSelf *
                                                            gravity * effectiveSlabLength * edge.edgeLengthMeters;
                            subductingPullForce =
                                core::addVectors(subductingPullForce, core::scaleVector(tangent, slabForceNewtons));
                        }
                    } else if (selfSubductionPolarity < 0.0 && slabSuctionToSlabPullRatio > 0.0 && loadNeighbor > 1.0 &&
                               loadNeighbor > loadSelf) {
                        // Case B: neighbor is the unique winning subducting slab pulling mature overriding continental
                        // plate self trenchward (+tangent = self -> neighbor; Conrad & Lithgow-Bertelloni 2004).
                        // Smoothly gated to mature buoyant continental lithosphere (H_f scale 18 km) so deep cratonic
                        // roots couple to wedge suction during supercontinent breakup without stretching nascent arcs.
                        const double selfFelsicRatio = columns.felsicThicknessMeters[cellIndex] / 18'000.0;
                        const double overridingPlateCoupling =
                            (selfFelsicRatio * selfFelsicRatio) / (1.0 + selfFelsicRatio * selfFelsicRatio);
                        if (overridingPlateCoupling > 1.0e-3) {
                            const double suctionWeight = overridingPlateCoupling * (damage * damage) * convergenceGate *
                                                         (-selfSubductionPolarity);
                            if (suctionWeight > 0.0) {
                                const double suctionForceNewtons =
                                    slabSuctionToSlabPullRatio * slabPullTransmissionEfficiency * suctionWeight *
                                    loadNeighbor * gravity * effectiveSlabLength * edge.edgeLengthMeters;
                                overridingSuctionForce = core::addVectors(
                                    overridingSuctionForce, core::scaleVector(tangent, suctionForceNewtons));
                                maximumAdjacentSlabLoad = std::max(maximumAdjacentSlabLoad, loadNeighbor);
                            }
                        }
                    }
                }

                const auto& normal = grid.cellDirections[cellIndex];
                const double cellWidthMeters = std::sqrt(std::max(grid.cellAreasSquareMeters[cellIndex], 1.0));
                const double maximumSingleSlabForceNewtons =
                    slabPullTransmissionEfficiency * loadSelf * gravity * effectiveSlabLength * cellWidthMeters;
                const double subductingPullMagnitude =
                    detail::projectAndClampTangentForce(subductingPullForce, normal, maximumSingleSlabForceNewtons);

                const double maximumSingleSuctionForceNewtons =
                    slabSuctionToSlabPullRatio * slabPullTransmissionEfficiency * maximumAdjacentSlabLoad * gravity *
                    effectiveSlabLength * cellWidthMeters;
                const double overridingSuctionMagnitude = detail::projectAndClampTangentForce(
                    overridingSuctionForce, normal, maximumSingleSuctionForceNewtons);

                if (outSlabDragStiffnessNewtonsSecondsPerMeter != nullptr) {
                    // Upper-mantle channel Stokes hinge viscous drag (residualSlabHingeStabilityDragFactor = 0.50 of
                    // the Ra^(2/3)-scaled effective channel viscosity; see ColumnTectonicsConstants.hpp): resists
                    // runaway Archean/Proterozoic subduction speeds while keeping mature terrestrial trenches at
                    // ~4-8 cm/yr and preserving L4..L7 resolution stability without anchoring subducting trenches.
                    const double subductingSlabAreaMetersSquared =
                        (loadSelf > 1.0 && subductingPullMagnitude > 0.0)
                            ? (subductingPullMagnitude / (slabPullTransmissionEfficiency * loadSelf * gravity))
                            : 0.0;
                    const double overridingWedgeAreaMetersSquared =
                        (maximumAdjacentSlabLoad > 1.0 && overridingSuctionMagnitude > 0.0)
                            ? (overridingSuctionMagnitude /
                               (slabPullTransmissionEfficiency * maximumAdjacentSlabLoad * gravity))
                            : 0.0;
                    const double totalSlabAreaMetersSquared =
                        subductingSlabAreaMetersSquared + overridingWedgeAreaMetersSquared;
                    if (totalSlabAreaMetersSquared > 0.0) {
                        const double mantleViscosity = columnMantle::computeEffectiveChannelViscosityPascalSeconds(
                            columns.mantleTemperatureKelvin[cellIndex]);
                        (*outSlabDragStiffnessNewtonsSecondsPerMeter)[cellIndex] =
                            residualSlabHingeStabilityDragFactor *
                            (mantleViscosity / columnMantle::asthenosphereChannelThicknessMeters) *
                            totalSlabAreaMetersSquared;
                    }
                }

                const core::Vector3Double totalDrivingForce =
                    core::addVectors(subductingPullForce, overridingSuctionForce);
                outSlabPullForcesNewtons[cellIndex] = totalDrivingForce;

                // Record strictly the subducting oceanic slab-pull force for trench flexural bending & diagnostics.
                if (diagnosticsColumnsOut != nullptr && writeTrenchForceDiagnostics) {
                    diagnosticsColumnsOut->slabPullForceNewtonsPerMeter[cellIndex] =
                        cellWidthMeters > 0.0 ? (subductingPullMagnitude / cellWidthMeters) : 0.0;
                    if (subductingPullMagnitude > 1.0e-6) {
                        const core::Vector3Double unitPull =
                            core::scaleVector(subductingPullForce, 1.0 / subductingPullMagnitude);
                        diagnosticsColumnsOut->slabPullDirectionEast[cellIndex] =
                            core::computeDotProduct(unitPull, grid.cellEastTangents[cellIndex]);
                        diagnosticsColumnsOut->slabPullDirectionNorth[cellIndex] =
                            core::computeDotProduct(unitPull, grid.cellNorthTangents[cellIndex]);
                    } else {
                        diagnosticsColumnsOut->slabPullDirectionEast[cellIndex] = 0.0;
                        diagnosticsColumnsOut->slabPullDirectionNorth[cellIndex] = 0.0;
                    }
                }
            }
        });
}

} // namespace detail

// Compute parallel bitwise-deterministic trench-directed slab-pull body force b_slab [N] on negatively buoyant
// subducting oceanic columns AND Conrad & Lithgow-Bertelloni (2004, JGR 109, B10407) trench-rollback slab suction
// pulling overriding plates (including continental margins) toward adjacent sinking slabs across damaged convergent
// trenches (zero on divergent ridges, 1T == NT deterministic).
inline void computeSlabPullForces(planetColumns::PlanetColumns& columns,
                                  std::vector<core::Vector3Double>& outSlabPullForcesNewtons,
                                  double& outMaximumSlabPullLoad, core::WorkQueue* workQueue = nullptr,
                                  std::span<const double> activeEdgeYieldFraction = {},
                                  std::vector<double>* outSlabDragStiffnessNewtonsSecondsPerMeter = nullptr,
                                  bool recomputeBuoyancyLoad = true) {
    detail::evaluateSlabPullForces(columns, outSlabPullForcesNewtons, outMaximumSlabPullLoad, workQueue,
                                   activeEdgeYieldFraction, outSlabDragStiffnessNewtonsSecondsPerMeter,
                                   recomputeBuoyancyLoad, {}, &columns);
}

} // namespace derivean::simulation::columnTectonics
