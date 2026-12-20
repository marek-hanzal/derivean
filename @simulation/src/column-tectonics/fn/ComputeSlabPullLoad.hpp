// Cohesive parallel subduction buoyancy & driving-force owner (~265 lines): evaluates Ito & Kennedy / Cloos oceanic
// gabbro-to-eclogite maturity, Archimedes slab negative buoyancy, trench-directed subducting slab pull, and mature-
// continent-gated Conrad & Lithgow-Bertelloni (2004) overriding-plate slab suction (bitwise 1T == NT deterministic).
#pragma once

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnTectonics {

// Ito & Kennedy (1971) / Cloos (1993) smooth oceanic gabbro-to-eclogite maturity fraction as a function of thermal
// lithosphere thickness H_L [m]: onset at 25 km (half-width 15 km), preserving Cloos's ~15-20 Myr oceanic neutral
// buoyancy crossover while preventing hot thin Archean lids (< 30 km) from choking the entire ocean with thin 6 km
// protocrust before mature cold-lid subduction ignites (Condie & Kroner 2008; Korenaga 2013).
[[nodiscard]] inline double computeEclogitizationMaturityFraction(double lithosphereThicknessMeters) noexcept {
    const double excessMaturityDepth =
        std::max(0.0, lithosphereThicknessMeters - eclogitizationMaturityLithosphereScaleMeters);
    const double maturityRatio = excessMaturityDepth / 15'000.0;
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
    const double keelBuoyancy = planetColumns::cratonicKeelDensityDeficitKilogramsPerCubicMeter *
                                columns.cratonicKeelThicknessMeters[columnIndex];
    return std::max(0.0, thermalExcessLoad + eclogiteExcessLoad - basaltBuoyancy - felsicBuoyancy - keelBuoyancy);
}

namespace detail {

[[nodiscard]] inline double computeSubductionPolarityFactor(double subductingLoad, double overridingLoad,
                                                            double subductingElevation, double overridingElevation,
                                                            const core::Vector3Double& subductingMantleVelocity,
                                                            const core::Vector3Double& trenchOutwardTangent) noexcept {
    const double buoyancyAdvantage = std::max(0.0, subductingLoad - overridingLoad);
    const double elevationAdvantage = std::max(0.0, overridingElevation - subductingElevation);
    const double mantleTowardTrench =
        std::max(0.0, core::computeDotProduct(subductingMantleVelocity, trenchOutwardTangent));
    return std::clamp(buoyancyAdvantage / std::max(subductingLoad, 1.0) +
                          elevationAdvantage / oceanicBathymetryContrastScaleMeters +
                          mantleTowardTrench / mantleConvergenceSymmetryVelocityMetersPerSecond,
                      0.0, 1.0);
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
                                  double& outMaximumSlabPullLoad, core::WorkQueue* workQueue = nullptr) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    outSlabPullForcesNewtons.assign(cellCount, core::Vector3Double{});
    outMaximumSlabPullLoad = 0.0;

    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    const double mantleDepth = std::max(1000.0, columns.parameters.referenceRadiusMeters - columns.core.radiusMeters);
    const double effectiveSlabLength = std::min(referenceSubductedSlabLengthMeters, 0.20 * mantleDepth);
    const std::size_t chunkCount =
        planetColumns::computeDeterministicChunkCount(cellCount, planetColumns::deterministicColumnChunkSize);
    std::vector<double> chunkMaximumLoad(chunkCount, 0.0);

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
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
    for (const double value : chunkMaximumLoad) {
        outMaximumSlabPullLoad = std::max(outMaximumSlabPullLoad, value);
    }

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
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
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    const double damage = columns.edgeDamage[edgeIndex];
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
                    const double netConvergence = plateConvergence + 0.5 * mantleConvergence;
                    if (!(netConvergence > 0.0)) {
                        continue;
                    }
                    const double convergenceGate =
                        netConvergence / (netConvergence + slabPullConvergenceReferenceVelocityMetersPerSecond);
                    const double elevationNeighbor = columns.elevationMeters[neighborIndex];

                    // Case A: self is the dense subducting oceanic plate pulled trenchward (+tangent).
                    if (loadSelf > 1.0) {
                        const double overridingFactor = detail::computeSubductionPolarityFactor(
                            loadSelf, loadNeighbor, elevationSelf, elevationNeighbor, mantleVelocitySelf, tangent);
                        const double weight = (damage * damage) * convergenceGate * overridingFactor;
                        if (weight > 0.0) {
                            const double slabForceNewtons = slabPullTransmissionEfficiency * weight * loadSelf *
                                                            gravity * effectiveSlabLength * edge.edgeLengthMeters;
                            subductingPullForce =
                                core::addVectors(subductingPullForce, core::scaleVector(tangent, slabForceNewtons));
                        }
                    }

                    // Case B: neighbor is a dense subducting oceanic slab pulling mature overriding continental plate
                    // self trenchward (+tangent = self -> neighbor; Conrad & Lithgow-Bertelloni 2004 slab suction).
                    // Smoothly gated to mature buoyant continental lithosphere (H_f scale 18 km) so deep cratonic
                    // roots couple to wedge suction during supercontinent breakup without stretching nascent thin arcs.
                    const double selfFelsicRatio = columns.felsicThicknessMeters[cellIndex] / 18'000.0;
                    const double overridingPlateCoupling =
                        (selfFelsicRatio * selfFelsicRatio) / (1.0 + selfFelsicRatio * selfFelsicRatio);
                    if (slabSuctionToSlabPullRatio > 0.0 && overridingPlateCoupling > 1.0e-3 && loadNeighbor > 1.0 &&
                        loadNeighbor > loadSelf) {
                        const double neighborSubductionFactor = detail::computeSubductionPolarityFactor(
                            loadNeighbor, loadSelf, elevationNeighbor, elevationSelf, mantleVelocityNeighbor,
                            neighborTangent);
                        const double suctionWeight =
                            overridingPlateCoupling * (damage * damage) * convergenceGate * neighborSubductionFactor;
                        if (suctionWeight > 0.0) {
                            const double suctionForceNewtons =
                                slabSuctionToSlabPullRatio * slabPullTransmissionEfficiency * suctionWeight *
                                loadNeighbor * gravity * effectiveSlabLength * edge.edgeLengthMeters;
                            overridingSuctionForce = core::addVectors(overridingSuctionForce,
                                                                      core::scaleVector(tangent, suctionForceNewtons));
                            maximumAdjacentSlabLoad = std::max(maximumAdjacentSlabLoad, loadNeighbor);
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
                static_cast<void>(detail::projectAndClampTangentForce(overridingSuctionForce, normal,
                                                                      maximumSingleSuctionForceNewtons));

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
