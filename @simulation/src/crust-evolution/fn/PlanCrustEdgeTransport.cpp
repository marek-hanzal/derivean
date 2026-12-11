#include "crust-evolution/fn/PlanCrustEdgeTransport.hpp"

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::crustEvolution {
namespace {

// Maximum fraction of a cell's area exported by advection and subduction in a single subcycle, leaving headroom for
// simultaneous tectonic erosion (<= 0.15) and lateral orogenic spreading (<= 0.06 * 6 = 0.36; sum = 0.96 < 1.0)
// so no cell column can ever become negative or require non-conservative clamping.
constexpr double maximumAdvectionOutflowAreaFraction = 0.45;

[[nodiscard]] double computeOrientedStokesFluxRate(const sphere::VoronoiSphereEdge& edge,
                                                   const math::Vector3Double& angularVelocity,
                                                   double radiusSquared) noexcept {
    // Exact Stokes theorem on a spherical Voronoi polygon edge:
    // integral((omega x r) . n ds) = R^2 * omega . (p_end - p_start) oriented with (r_mid x n_out).
    const math::Vector3Double rawChord = math::subtractVectors(edge.voronoiEndDirection, edge.voronoiStartDirection);
    const math::Vector3Double orientedTangent =
        math::computeCrossProduct(edge.midpointDirection, edge.outwardTangentFromFirst);
    const double sign = math::computeDotProduct(orientedTangent, rawChord) >= 0.0 ? 1.0 : -1.0;
    return math::computeDotProduct(angularVelocity, math::scaleVector(rawChord, sign * radiusSquared));
}

[[nodiscard]] double computeCollisionalStackingAcceptance(double receiverThicknessMeters) noexcept {
    if (receiverThicknessMeters <= collisionalStackingSofteningThicknessMeters) {
        return 1.0;
    }
    const double excessMeters = receiverThicknessMeters - collisionalStackingSofteningThicknessMeters;
    return 1.0 / (1.0 + excessMeters / collisionalStackingSofteningScaleMeters);
}

void planOpeningBasaltTransfer(double firstArea, double secondArea, double openingArea,
                               CrustEdgeTransportPlan& plan) noexcept {
    if (firstArea <= 0.0 && secondArea <= 0.0) {
        plan.newBasaltFirstArea = -firstArea;
        plan.newBasaltSecondArea = -secondArea;
    } else if (firstArea > 0.0) {
        plan.firstToSecondArea = firstArea;
        plan.newBasaltSecondArea = openingArea;
    } else {
        plan.secondToFirstArea = secondArea;
        plan.newBasaltFirstArea = openingArea;
    }
}

} // namespace

void precomputeCrustEdgeStokesFluxRates(const sphere::VoronoiSphereGrid& grid,
                                        const tectonicPlates::TectonicPlatePlanetState& plateState,
                                        std::span<const math::Vector3Double> cellAngularVelocities,
                                        std::vector<double>& edgeFirstStokesFluxRatesOut,
                                        std::vector<double>& edgeSecondStokesFluxRatesOut,
                                        std::vector<std::uint32_t>& activeBoundaryEdgeIndicesOut) {
    const std::size_t edgeCount = grid.edges.size();
    const double radiusSquared = grid.planetRadiusMeters * grid.planetRadiusMeters;
    edgeFirstStokesFluxRatesOut.assign(edgeCount, 0.0);
    edgeSecondStokesFluxRatesOut.assign(edgeCount, 0.0);
    activeBoundaryEdgeIndicesOut.clear();
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        if (plateState.edges[edgeIndex].boundaryKind != tectonicPlates::PlateBoundaryKind::Interior) {
            activeBoundaryEdgeIndicesOut.push_back(static_cast<std::uint32_t>(edgeIndex));
        }
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t firstCell = edge.firstCellIndex;
        const std::uint32_t secondCell = edge.secondCellIndex;
        // Fixed-grid shoreline no-flux boundary: crust stays on plated cells while unplated molten cells carry zero
        // Stokes transport (free-boundary moving-shoreline magma-raft advection is tracked separately in Backlog).
        if (plateState.cells[firstCell].plateIdentifier == 0U || plateState.cells[secondCell].plateIdentifier == 0U) {
            continue;
        }
        edgeFirstStokesFluxRatesOut[edgeIndex] =
            computeOrientedStokesFluxRate(edge, cellAngularVelocities[firstCell], radiusSquared);
        edgeSecondStokesFluxRatesOut[edgeIndex] =
            -computeOrientedStokesFluxRate(edge, cellAngularVelocities[secondCell], radiusSquared);
    }
}

double computeMaximumCellOutwardStokesRatePerSecond(const sphere::VoronoiSphereGrid& grid,
                                                    const tectonicPlates::TectonicPlatePlanetState& plateState,
                                                    std::span<const double> edgeFirstStokesFluxRates,
                                                    std::span<const double> edgeSecondStokesFluxRates,
                                                    std::vector<double>& scratchCellOutflowRates) {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    scratchCellOutflowRates.assign(cellCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t firstCell = edge.firstCellIndex;
        const std::uint32_t secondCell = edge.secondCellIndex;
        const std::uint32_t firstPlate = plateState.cells[firstCell].plateIdentifier;
        const std::uint32_t secondPlate = plateState.cells[secondCell].plateIdentifier;
        if (firstPlate == 0U || secondPlate == 0U) {
            continue;
        }
        const double firstRate = edgeFirstStokesFluxRates[edgeIndex];
        const double secondRate = edgeSecondStokesFluxRates[edgeIndex];
        if (firstPlate == secondPlate) {
            if (firstRate > 0.0) {
                scratchCellOutflowRates[firstCell] += firstRate;
            } else {
                scratchCellOutflowRates[secondCell] -= firstRate;
            }
        } else {
            const double meanRate = 0.5 * (firstRate - secondRate);
            const double convergenceRate = firstRate + secondRate;
            const double firstMaximumOutflow = std::max({0.0, firstRate, meanRate, convergenceRate});
            const double secondMaximumOutflow = std::max({0.0, secondRate, -meanRate, convergenceRate});
            scratchCellOutflowRates[firstCell] += firstMaximumOutflow;
            scratchCellOutflowRates[secondCell] += secondMaximumOutflow;
        }
    }
    double maximumOutwardFractionPerSecond = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        maximumOutwardFractionPerSecond =
            std::max(maximumOutwardFractionPerSecond,
                     scratchCellOutflowRates[cellIndex] * grid.cellInverseAreasPerSquareMeter[cellIndex]);
    }
    return maximumOutwardFractionPerSecond;
}

void planCrustEdgeTransport(const sphere::VoronoiSphereGrid& grid,
                            const tectonicPlates::TectonicPlatePlanetState& plateState,
                            const CrustPlanetState& crustState, std::span<const double> edgeFirstStokesFluxRates,
                            std::span<const double> edgeSecondStokesFluxRates, double subcycleDeltaSeconds,
                            std::vector<CrustEdgeTransportPlan>& edgePlans, std::vector<double>& cellTotalOutflowArea,
                            std::vector<double>& donorScales) {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();

    edgePlans.resize(edgeCount);
    cellTotalOutflowArea.assign(cellCount, 0.0);

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t firstCell = edge.firstCellIndex;
        const std::uint32_t secondCell = edge.secondCellIndex;
        const std::uint32_t firstPlate = plateState.cells[firstCell].plateIdentifier;
        const std::uint32_t secondPlate = plateState.cells[secondCell].plateIdentifier;
        CrustEdgeTransportPlan plan{};
        if (firstPlate == 0U || secondPlate == 0U) {
            edgePlans[edgeIndex] = plan;
            continue;
        }

        const double firstFluxRate = edgeFirstStokesFluxRates[edgeIndex];
        const double secondFluxRate = edgeSecondStokesFluxRates[edgeIndex];
        const auto& crustEdge = crustState.edges[edgeIndex];

        if (firstPlate == secondPlate || crustEdge.boundaryRole == CrustBoundaryRole::Interior) {
            const double areaFlux = firstFluxRate * subcycleDeltaSeconds;
            if (areaFlux > 0.0) {
                plan.firstToSecondArea = areaFlux;
            } else {
                plan.secondToFirstArea = -areaFlux;
            }
        } else if (crustEdge.boundaryRole == CrustBoundaryRole::TransformFault) {
            const double openingArea = std::max(0.0, -(firstFluxRate + secondFluxRate) * subcycleDeltaSeconds);
            if (openingArea > 0.0) {
                planOpeningBasaltTransfer(firstFluxRate * subcycleDeltaSeconds, secondFluxRate * subcycleDeltaSeconds,
                                          openingArea, plan);
            } else {
                const double meanAreaFlux = 0.5 * (firstFluxRate - secondFluxRate) * subcycleDeltaSeconds;
                if (meanAreaFlux > 0.0) {
                    plan.firstToSecondArea = meanAreaFlux;
                } else {
                    plan.secondToFirstArea = -meanAreaFlux;
                }
            }
        } else if (crustEdge.boundaryRole == CrustBoundaryRole::StationarySuture) {
            const double meanAreaFlux = 0.5 * (firstFluxRate - secondFluxRate) * subcycleDeltaSeconds;
            if (meanAreaFlux > 0.0) {
                plan.firstToSecondArea = meanAreaFlux;
            } else {
                plan.secondToFirstArea = -meanAreaFlux;
            }
        } else if (crustEdge.boundaryRole == CrustBoundaryRole::DivergentRidge ||
                   crustEdge.boundaryRole == CrustBoundaryRole::ContinentalRift) {
            const double openingArea = std::max(0.0, -(firstFluxRate + secondFluxRate) * subcycleDeltaSeconds);
            planOpeningBasaltTransfer(firstFluxRate * subcycleDeltaSeconds, secondFluxRate * subcycleDeltaSeconds,
                                      openingArea, plan);
        } else if (crustEdge.boundaryRole == CrustBoundaryRole::OceanicSubduction) {
            const double convergenceArea = std::max(0.0, (firstFluxRate + secondFluxRate) * subcycleDeltaSeconds);
            const double firstArea = firstFluxRate * subcycleDeltaSeconds;
            const double secondArea = secondFluxRate * subcycleDeltaSeconds;
            if (crustEdge.subductingSide < 0) {
                plan.subductFirstArea = convergenceArea;
                if (secondArea > 0.0) {
                    plan.secondToFirstArea = secondArea;
                } else if (secondArea < 0.0) {
                    plan.firstToSecondArea = -secondArea;
                }
            } else if (crustEdge.subductingSide > 0) {
                plan.subductSecondArea = convergenceArea;
                if (firstArea > 0.0) {
                    plan.firstToSecondArea = firstArea;
                } else if (firstArea < 0.0) {
                    plan.secondToFirstArea = -firstArea;
                }
            }
        } else if (crustEdge.boundaryRole == CrustBoundaryRole::ContinentalCollision) {
            // Thickened collisional mountain belts resist further vertical stacking on the suture cell and divert
            // shortening into broader foreland crust and lateral gravitational plateau spreading.
            const double firstArea = firstFluxRate * subcycleDeltaSeconds;
            const double secondArea = secondFluxRate * subcycleDeltaSeconds;
            if (secondArea < 0.0 && firstArea > -secondArea) {
                plan.firstToSecondArea = (-secondArea) * computeCollisionalStackingAcceptance(
                                                             crustState.cells[secondCell].crustThicknessMeters);
            } else if (firstArea < 0.0 && secondArea > -firstArea) {
                plan.secondToFirstArea = (-firstArea) * computeCollisionalStackingAcceptance(
                                                            crustState.cells[firstCell].crustThicknessMeters);
            }
        }

        edgePlans[edgeIndex] = plan;
        cellTotalOutflowArea[firstCell] += plan.firstToSecondArea + plan.subductFirstArea;
        cellTotalOutflowArea[secondCell] += plan.secondToFirstArea + plan.subductSecondArea;
    }

    donorScales.assign(cellCount, 1.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double maximumSafeOutflow = maximumAdvectionOutflowAreaFraction * grid.cellAreasSquareMeters[cellIndex];
        if (cellTotalOutflowArea[cellIndex] > maximumSafeOutflow && cellTotalOutflowArea[cellIndex] > 0.0) {
            donorScales[cellIndex] = maximumSafeOutflow / cellTotalOutflowArea[cellIndex];
        }
    }
}

} // namespace derivean::simulation::crustEvolution
