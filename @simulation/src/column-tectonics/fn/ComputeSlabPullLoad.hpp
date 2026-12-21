// Cohesive parallel subduction buoyancy, driving-force & Stokes slab-drag owner (~365 lines): evaluates Ito & Kennedy
// / Cloos oceanic gabbro-to-eclogite maturity, Archimedes slab negative buoyancy, strict one-sided trench-directed
// subducting slab pull with optional mid-Picard yield engagement, resolution-independent Stokes descending-slab
// upper-mantle viscous drag K_slab = (eta_m/H_asth)*A_slab (Forsyth & Uyeda 1975; Conrad & Lithgow-Bertelloni 2002;
// Buffett & Rowley 2006), and mature-continent-gated overriding-plate slab suction (bitwise 1T == NT).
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
//   B_slab = max(0, 0.5*rho_m*alpha_V*(T_m - T_s)*H_L - (rho_m - rho_b)*H_b_buoyant - (rho_m - rho_f)*H_f - dRho_k*H_k)
// Thin oceanic basalt (<= 7 km) in mature descending oceanic lithosphere transforms to dense eclogite below ~40-60 km
// depth, giving Cloos (1993)'s ~20-30 Myr oceanic neutral buoyancy crossover while thick oceanic plateaus (> 7 km
// basalt), buoyant felsic continents, and cratonic keels remain positively buoyant (B_slab = 0).
[[nodiscard]] inline double computeColumnNegativeBuoyancyKilogramsPerSquareMeter(
    const planetColumns::PlanetColumns& columns, std::uint32_t columnIndex) noexcept {
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double alpha = planetColumns::mantleThermalExpansionCoefficientPerKelvin;
    const double lithosphereThickness = columns.lithosphereThicknessMeters[columnIndex];
    const double coolingContrast =
        std::max(0.0, columns.mantleTemperatureKelvin[columnIndex] - columns.surfaceTemperatureKelvin[columnIndex]);
    const double thermalExcessLoad = 0.5 * mantleDensity * alpha * coolingContrast * lithosphereThickness;
    const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
    const double normalOceanicBasalt = std::min(basaltThickness, equilibriumRidgeBasaltThicknessMeters);
    const double plateauExcessBasalt = std::max(0.0, basaltThickness - equilibriumRidgeBasaltThicknessMeters);
    const double eclogitizedFraction = computeEclogitizationMaturityFraction(lithosphereThickness);
    const double buoyantBasaltThickness = normalOceanicBasalt * (1.0 - eclogitizedFraction) + plateauExcessBasalt;
    const double eclogitizedBasaltThickness = normalOceanicBasalt * eclogitizedFraction;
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

    if (recomputeBuoyancyLoad) {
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
                    columns.slabPullLoadKilogramsPerSquareMeter[columnIndex] = load;
                    localMaximumLoad = std::max(localMaximumLoad, load);
                }
                chunkMaximumLoad[chunkIndex] = localMaximumLoad;
            });
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            outMaximumSlabPullLoad = std::max(outMaximumSlabPullLoad, chunkMaximumLoad[chunkIndex]);
        }
    }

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
                    columns.slabPullForceNewtonsPerMeter[cellIndex] = 0.0;
                    columns.slabPullDirectionEast[cellIndex] = 0.0;
                    columns.slabPullDirectionNorth[cellIndex] = 0.0;
                    continue;
                }

                const double loadSelf = columns.slabPullLoadKilogramsPerSquareMeter[cellIndex];
                const double elevationSelf = columns.elevationMeters[cellIndex];
                const core::Vector3Double mantleVelocitySelf =
                    core::addVectors(core::scaleVector(grid.cellEastTangents[cellIndex],
                                                       columns.mantleVelocityEastMetersPerSecond[cellIndex]),
                                     core::scaleVector(grid.cellNorthTangents[cellIndex],
                                                       columns.mantleVelocityNorthMetersPerSecond[cellIndex]));
                const core::Vector3Double plateVelocitySelf =
                    core::addVectors(core::scaleVector(grid.cellEastTangents[cellIndex],
                                                       columns.plateVelocityEastMetersPerSecond[cellIndex]),
                                     core::scaleVector(grid.cellNorthTangents[cellIndex],
                                                       columns.plateVelocityNorthMetersPerSecond[cellIndex]));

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

                    const core::Vector3Double plateVelocityNeighbor =
                        core::addVectors(core::scaleVector(grid.cellEastTangents[neighborIndex],
                                                           columns.plateVelocityEastMetersPerSecond[neighborIndex]),
                                         core::scaleVector(grid.cellNorthTangents[neighborIndex],
                                                           columns.plateVelocityNorthMetersPerSecond[neighborIndex]));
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
                    // Stokes viscous upper-mantle drag on both faces of the descending 660 km slab across a ~400 km
                    // upper-mantle shear boundary layer (2 * eta_m / (2 * H_asth) = eta_m / H_asth; Forsyth & Uyeda
                    // 1975; Conrad & Lithgow-Bertelloni 2002; Buffett & Rowley 2006): cancels mesh edge length L_e
                    // identically across L4..L7, preventing 1/dx trench runaway while preserving active Earth-like
                    // ~4-12 cm/yr subduction across all epochs.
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
                        const double mantleViscosity = columnMantle::computeUpperMantleViscosityPascalSeconds(
                            columns.mantleTemperatureKelvin[cellIndex]);
                        (*outSlabDragStiffnessNewtonsSecondsPerMeter)[cellIndex] =
                            (mantleViscosity / columnMantle::asthenosphereChannelThicknessMeters) *
                            totalSlabAreaMetersSquared;
                    }
                }

                const core::Vector3Double totalDrivingForce =
                    core::addVectors(subductingPullForce, overridingSuctionForce);
                outSlabPullForcesNewtons[cellIndex] = totalDrivingForce;

                // Record strictly the subducting oceanic slab-pull force for trench flexural bending & diagnostics.
                columns.slabPullForceNewtonsPerMeter[cellIndex] =
                    cellWidthMeters > 0.0 ? (subductingPullMagnitude / cellWidthMeters) : 0.0;
                if (subductingPullMagnitude > 1.0e-6) {
                    const core::Vector3Double unitPull =
                        core::scaleVector(subductingPullForce, 1.0 / subductingPullMagnitude);
                    columns.slabPullDirectionEast[cellIndex] =
                        core::computeDotProduct(unitPull, grid.cellEastTangents[cellIndex]);
                    columns.slabPullDirectionNorth[cellIndex] =
                        core::computeDotProduct(unitPull, grid.cellNorthTangents[cellIndex]);
                } else {
                    columns.slabPullDirectionEast[cellIndex] = 0.0;
                    columns.slabPullDirectionNorth[cellIndex] = 0.0;
                }
            }
        });
}

} // namespace derivean::simulation::columnTectonics
