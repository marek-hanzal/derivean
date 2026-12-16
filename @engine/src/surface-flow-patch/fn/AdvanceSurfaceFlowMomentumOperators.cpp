#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] double sampleCenteredOrthogonalDischarge(bool horizontalEdge, std::uint32_t row, std::uint32_t column,
                                                       std::uint32_t side,
                                                       const std::vector<double>& discharges) noexcept {
    double sum = 0.0;
    int count = 0;
    if (horizontalEdge) {
        if (row > 0U) {
            sum += discharges[verticalInternalEdgeIndex(row - 1U, column, side)] +
                   discharges[verticalInternalEdgeIndex(row - 1U, column + 1U, side)];
            count += 2;
        }
        if (row + 1U < side) {
            sum += discharges[verticalInternalEdgeIndex(row, column, side)] +
                   discharges[verticalInternalEdgeIndex(row, column + 1U, side)];
            count += 2;
        }
    } else {
        if (column > 0U) {
            sum += discharges[horizontalInternalEdgeIndex(row, column - 1U, side)] +
                   discharges[horizontalInternalEdgeIndex(row + 1U, column - 1U, side)];
            count += 2;
        }
        if (column + 1U < side) {
            sum += discharges[horizontalInternalEdgeIndex(row, column, side)] +
                   discharges[horizontalInternalEdgeIndex(row + 1U, column, side)];
            count += 2;
        }
    }
    return count > 0 ? (sum / static_cast<double>(count)) : 0.0;
}

[[nodiscard]] double evaluateUpwindDifference(double centerValue, double courantNumber, bool hasBackward,
                                              double backwardValue, bool hasForward, double forwardValue) noexcept {
    if (courantNumber > 0.0 && hasBackward) {
        return courantNumber * (centerValue - backwardValue);
    }
    if (courantNumber < 0.0 && hasForward) {
        return courantNumber * (forwardValue - centerValue);
    }
    return 0.0;
}

} // namespace

double computeSurfaceFlowEdgeWetDepth(const LocalSurfaceFlowPatch& patch, std::size_t firstIndex,
                                      std::size_t secondIndex) noexcept {
    const auto& first = patch.state.cells[firstIndex];
    const auto& second = patch.state.cells[secondIndex];
    if (first.mobileDepthMeters <= simulation::surfaceFlow::defaultWettingThresholdMeters ||
        second.mobileDepthMeters <= simulation::surfaceFlow::defaultWettingThresholdMeters) {
        return 0.0;
    }
    const double sill = std::max(first.bedElevationMeters, second.bedElevationMeters);
    const double highestSurface = std::max(first.bedElevationMeters + first.mobileDepthMeters,
                                           second.bedElevationMeters + second.mobileDepthMeters);
    if (!(highestSurface > sill)) {
        return 0.0;
    }
    return std::min(0.5 * (first.mobileDepthMeters + second.mobileDepthMeters), highestSurface - sill);
}

void advancePatchMomentumPreStep(LocalSurfaceFlowPatch& patch, const LocalAstronomicalTidalForcing& forcing,
                                 double substepSeconds, std::vector<double>& scratchDischarges) {
    if (!patch.sharedGraph || !(substepSeconds > 0.0) || patch.gridSideCells < 2U) {
        return;
    }
    auto& discharges = patch.state.edgeUnitDischargesSquareMetersPerSecond;
    const bool anyNonzeroDischarge = std::ranges::any_of(discharges, [](double value) noexcept {
        return value != 0.0;
    });
    if (!anyNonzeroDischarge) {
        return;
    }

    const std::uint32_t side = patch.gridSideCells;
    const auto& edges = patch.sharedGraph->edges;
    const bool applyCoriolis = patch.enableAstronomicalForcing &&
                               std::abs(forcing.planetSpinAngularVelocityRadiansPerSecond) > 0.0 &&
                               patch.cellDirectionsUnit.size() == patch.state.cells.size();

    // 1. Exact energy-conserving Arakawa C-grid orthogonal Coriolis rotation.
    if (applyCoriolis) {
        scratchDischarges = discharges;
        for (std::uint32_t row = 0U; row < side; ++row) {
            for (std::uint32_t column = 0U; column < side; ++column) {
                const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
                if (column + 1U < side && computeSurfaceFlowEdgeWetDepth(patch, cellIndex, cellIndex + 1U) > 0.0) {
                    const std::size_t edgeIndex = horizontalInternalEdgeIndex(row, column, side);
                    const double latitudeSine =
                        0.5 * (patch.cellDirectionsUnit[cellIndex].y + patch.cellDirectionsUnit[cellIndex + 1U].y);
                    const double angle =
                        2.0 * forcing.planetSpinAngularVelocityRadiansPerSecond * latitudeSine * substepSeconds;
                    const double eastDischarge = scratchDischarges[edgeIndex];
                    const double southDischarge =
                        sampleCenteredOrthogonalDischarge(true, row, column, side, scratchDischarges);
                    discharges[edgeIndex] = std::cos(angle) * eastDischarge - std::sin(angle) * southDischarge;
                }
                if (row + 1U < side && computeSurfaceFlowEdgeWetDepth(patch, cellIndex, cellIndex + side) > 0.0) {
                    const std::size_t edgeIndex = verticalInternalEdgeIndex(row, column, side);
                    const double latitudeSine =
                        0.5 * (patch.cellDirectionsUnit[cellIndex].y + patch.cellDirectionsUnit[cellIndex + side].y);
                    const double angle =
                        2.0 * forcing.planetSpinAngularVelocityRadiansPerSecond * latitudeSine * substepSeconds;
                    const double southDischarge = scratchDischarges[edgeIndex];
                    const double eastDischarge =
                        sampleCenteredOrthogonalDischarge(false, row, column, side, scratchDischarges);
                    discharges[edgeIndex] = std::sin(angle) * eastDischarge + std::cos(angle) * southDischarge;
                }
            }
        }
    }

    // 2. Conservative Courant-bounded first-order upwind nonlinear momentum advection.
    scratchDischarges = discharges;
    constexpr double maximumCourant = defaultLocalFlowAdvectionMaximumCourantNumber;
    for (std::uint32_t row = 0U; row < side; ++row) {
        for (std::uint32_t column = 0U; column < side; ++column) {
            const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
            if (column + 1U < side) {
                const std::size_t edgeIndex = horizontalInternalEdgeIndex(row, column, side);
                const double wetDepth = computeSurfaceFlowEdgeWetDepth(patch, cellIndex, cellIndex + 1U);
                if (wetDepth > 0.0) {
                    const double spacing = std::max(edges[edgeIndex].centerDistanceMeters, 1.0e-3);
                    const double eastDischarge = scratchDischarges[edgeIndex];
                    const double southDischarge =
                        sampleCenteredOrthogonalDischarge(true, row, column, side, scratchDischarges);
                    const double courantEast = std::clamp((eastDischarge / wetDepth) * substepSeconds / spacing,
                                                          -maximumCourant, maximumCourant);
                    const double courantSouth = std::clamp((southDischarge / wetDepth) * substepSeconds / spacing,
                                                           -maximumCourant, maximumCourant);
                    const double westNeighbor =
                        column > 0U ? scratchDischarges[horizontalInternalEdgeIndex(row, column - 1U, side)] : 0.0;
                    const double eastNeighbor =
                        column + 2U < side ? scratchDischarges[horizontalInternalEdgeIndex(row, column + 1U, side)]
                                           : 0.0;
                    const double northNeighbor =
                        row > 0U ? scratchDischarges[horizontalInternalEdgeIndex(row - 1U, column, side)] : 0.0;
                    const double southNeighbor =
                        row + 1U < side ? scratchDischarges[horizontalInternalEdgeIndex(row + 1U, column, side)] : 0.0;
                    discharges[edgeIndex] = eastDischarge -
                                            evaluateUpwindDifference(eastDischarge, courantEast, column > 0U,
                                                                     westNeighbor, column + 2U < side, eastNeighbor) -
                                            evaluateUpwindDifference(eastDischarge, courantSouth, row > 0U,
                                                                     northNeighbor, row + 1U < side, southNeighbor);
                }
            }
            if (row + 1U < side) {
                const std::size_t edgeIndex = verticalInternalEdgeIndex(row, column, side);
                const double wetDepth = computeSurfaceFlowEdgeWetDepth(patch, cellIndex, cellIndex + side);
                if (wetDepth > 0.0) {
                    const double spacing = std::max(edges[edgeIndex].centerDistanceMeters, 1.0e-3);
                    const double southDischarge = scratchDischarges[edgeIndex];
                    const double eastDischarge =
                        sampleCenteredOrthogonalDischarge(false, row, column, side, scratchDischarges);
                    const double courantSouth = std::clamp((southDischarge / wetDepth) * substepSeconds / spacing,
                                                           -maximumCourant, maximumCourant);
                    const double courantEast = std::clamp((eastDischarge / wetDepth) * substepSeconds / spacing,
                                                          -maximumCourant, maximumCourant);
                    const double northNeighbor =
                        row > 0U ? scratchDischarges[verticalInternalEdgeIndex(row - 1U, column, side)] : 0.0;
                    const double southNeighbor =
                        row + 2U < side ? scratchDischarges[verticalInternalEdgeIndex(row + 1U, column, side)] : 0.0;
                    const double westNeighbor =
                        column > 0U ? scratchDischarges[verticalInternalEdgeIndex(row, column - 1U, side)] : 0.0;
                    const double eastNeighbor =
                        column + 1U < side ? scratchDischarges[verticalInternalEdgeIndex(row, column + 1U, side)] : 0.0;
                    discharges[edgeIndex] = southDischarge -
                                            evaluateUpwindDifference(southDischarge, courantSouth, row > 0U,
                                                                     northNeighbor, row + 2U < side, southNeighbor) -
                                            evaluateUpwindDifference(southDischarge, courantEast, column > 0U,
                                                                     westNeighbor, column + 1U < side, eastNeighbor);
                }
            }
        }
    }
}

} // namespace derivean::engine::surfaceFlowPatch
