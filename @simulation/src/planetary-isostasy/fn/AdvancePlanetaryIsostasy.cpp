#include "planetary-isostasy/fn/AdvancePlanetaryIsostasy.hpp"

#include "crust-evolution/fn/EvaluateCrustStratigraphy.hpp"
#include "crust-evolution/schema/CrustBoundaryRole.hpp"
#include "crust-evolution/schema/CrustColumnStratigraphy.hpp"
#include "planetary-isostasy/constant/PlanetaryIsostasyConstants.hpp"
#include "planetary-isostasy/fn/EvaluateColumnIsostasy.hpp"
#include "planetary-isostasy/fn/EvaluateTrenchFlexuralDistribution.hpp"
#include "planetary-isostasy/fn/SummarizePlanetaryIsostasy.hpp"

#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace derivean::simulation::planetaryIsostasy {

namespace {

[[nodiscard]] bool areIsostasyCellInputsFinite(const secularThermal::SecularThermalCellState& thermalCell,
                                               const crustEvolution::CrustCellState& crustCell) noexcept {
    return std::isfinite(thermalCell.surfaceTemperatureKelvin) &&
           std::isfinite(thermalCell.mantlePotentialTemperatureKelvin) &&
           std::isfinite(thermalCell.mantleMeltFraction) &&
           std::isfinite(thermalCell.thermalLithosphereThicknessMeters) &&
           std::isfinite(crustCell.oceanicBasaltMassPerSquareMeter) &&
           std::isfinite(crustCell.continentalFelsicMassPerSquareMeter) &&
           std::isfinite(crustCell.sedimentMassPerSquareMeter) && std::isfinite(crustCell.crustThicknessMeters) &&
           std::isfinite(crustCell.crustMeanTemperatureKelvin);
}

[[nodiscard]] bool hasAnyActiveSubductionEdge(const crustEvolution::CrustPlanetState& crustState,
                                              std::size_t expectedEdgeCount) noexcept {
    if (crustState.edges.size() != expectedEdgeCount) {
        return false;
    }
    for (const auto& crustEdge : crustState.edges) {
        if (crustEdge.boundaryRole == crustEvolution::CrustBoundaryRole::OceanicSubduction &&
            crustEdge.subductingSide != 0) {
            return true;
        }
    }
    return false;
}

} // namespace

PlanetaryIsostasyPlanetState initializePlanetaryIsostasyState(const sphere::VoronoiSphereGrid& grid) {
    PlanetaryIsostasyPlanetState state{};
    state.cells.resize(grid.totalCellCount);
    if (grid.totalCellCount > 0U && grid.totalSurfaceAreaSquareMeters > 0.0) {
        state.hypsometricAreaFractions[resolveHypsometricBinIndex(0.0)] = 1.0;
    }
    return state;
}

bool advancePlanetaryIsostasyPlanetState(const sphere::VoronoiSphereGrid& grid,
                                         std::span<const secularThermal::SecularThermalCellState> thermalCells,
                                         std::span<const tectonicPlates::TectonicPlateCellState> plateCells,
                                         const crustEvolution::CrustPlanetState& crustState,
                                         double meanMantlePotentialTemperatureKelvin,
                                         double surfaceGravityMetersPerSecondSquared, bool enableMantleConvection,
                                         bool enablePlanetaryIsostasy, double stepDeltaSeconds,
                                         PlanetaryIsostasyPlanetState& state) {
    const std::size_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || !std::isfinite(grid.totalSurfaceAreaSquareMeters) ||
        grid.totalSurfaceAreaSquareMeters <= 0.0 || grid.cellAreasSquareMeters.size() != cellCount ||
        thermalCells.size() != cellCount || plateCells.size() != cellCount || crustState.cells.size() != cellCount ||
        (!crustState.edges.empty() && crustState.edges.size() != grid.edges.size()) ||
        !std::isfinite(meanMantlePotentialTemperatureKelvin) || !std::isfinite(surfaceGravityMetersPerSecondSquared) ||
        surfaceGravityMetersPerSecondSquared < 0.0 || !std::isfinite(stepDeltaSeconds) || stepDeltaSeconds <= 0.0) {
        return false;
    }

    const double inverseTotalArea = 1.0 / grid.totalSurfaceAreaSquareMeters;
    const bool hasMatchingPreviousState = state.cells.size() == cellCount;
    double previousMeanElevationMeters = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = grid.cellAreasSquareMeters[cellIndex];
        if (!std::isfinite(area) || area <= 0.0 ||
            !areIsostasyCellInputsFinite(thermalCells[cellIndex], crustState.cells[cellIndex])) {
            return false;
        }
        if (hasMatchingPreviousState) {
            const double previousElevation = state.cells[cellIndex].surfaceElevationMeters;
            if (!std::isfinite(previousElevation)) {
                return false;
            }
            previousMeanElevationMeters += previousElevation * (area * inverseTotalArea);
        }
    }
    if (!std::isfinite(previousMeanElevationMeters)) {
        return false;
    }

    const bool evaluateTrenchFlexure =
        enablePlanetaryIsostasy && hasAnyActiveSubductionEdge(crustState, grid.edges.size());
    std::vector<crustEvolution::CrustColumnStratigraphy> cellStratigraphies;
    std::vector<double> distributedSlabPullForcesNewtons;
    if (evaluateTrenchFlexure) {
        cellStratigraphies.resize(cellCount);
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            cellStratigraphies[cellIndex] = crustEvolution::evaluateCrustColumnStratigraphy(
                crustState.cells[cellIndex], thermalCells[cellIndex].mantlePotentialTemperatureKelvin,
                thermalCells[cellIndex].surfaceTemperatureKelvin,
                thermalCells[cellIndex].thermalLithosphereThicknessMeters, surfaceGravityMetersPerSecondSquared);
        }
        if (!distributeSubductionTrenchFlexuralForces(grid, thermalCells, plateCells, crustState, cellStratigraphies,
                                                      surfaceGravityMetersPerSecondSquared,
                                                      distributedSlabPullForcesNewtons)) {
            return false;
        }
    }

    PlanetaryIsostasyPlanetState candidate = initializePlanetaryIsostasyState(grid);
    double meanRawEquilibriumMeters = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double rawPreviousElevation =
            hasMatchingPreviousState ? state.cells[cellIndex].surfaceElevationMeters : 0.0;
        // Enforce the thin-shell zero-mean datum consistently for all g >= 0 when isostasy is enabled so both centered
        // and uncentered reliefs stay continuous across g = 0 and g -> 0+ without injecting a datum-shift rate.
        const double baselineElevation =
            enablePlanetaryIsostasy ? (rawPreviousElevation - previousMeanElevationMeters) : rawPreviousElevation;
        const double distributedForceNewtons =
            evaluateTrenchFlexure ? distributedSlabPullForcesNewtons[cellIndex] : 0.0;
        PlanetaryIsostasyCellState evaluated =
            evaluateTrenchFlexure
                ? evaluateColumnEquilibriumIsostasyFromStratigraphy(
                      thermalCells[cellIndex], crustState.cells[cellIndex], cellStratigraphies[cellIndex],
                      meanMantlePotentialTemperatureKelvin, surfaceGravityMetersPerSecondSquared,
                      distributedForceNewtons, grid.cellAreasSquareMeters[cellIndex], enableMantleConvection,
                      enablePlanetaryIsostasy, grid.planetRadiusMeters)
                : evaluateColumnEquilibriumIsostasy(
                      thermalCells[cellIndex], crustState.cells[cellIndex], meanMantlePotentialTemperatureKelvin,
                      surfaceGravityMetersPerSecondSquared, 0.0, grid.cellAreasSquareMeters[cellIndex],
                      enableMantleConvection, enablePlanetaryIsostasy, grid.planetRadiusMeters);
        if (!std::isfinite(evaluated.equilibriumElevationMeters) || !std::isfinite(evaluated.mohoDepthMeters)) {
            return false;
        }
        if (!enablePlanetaryIsostasy) {
            evaluated.equilibriumElevationMeters = baselineElevation;
            evaluated.surfaceElevationMeters = baselineElevation;
            evaluated.isostaticAdjustmentRateMetersPerSecond = 0.0;
        } else {
            evaluated.surfaceElevationMeters = baselineElevation;
            meanRawEquilibriumMeters +=
                evaluated.equilibriumElevationMeters * (grid.cellAreasSquareMeters[cellIndex] * inverseTotalArea);
        }
        candidate.cells[cellIndex] = evaluated;
    }

    if (enablePlanetaryIsostasy) {
        // Deliberate thin-shell area-weighted zero-mean datum (sum A_i * h_i = 0):
        // The planar-column mantle/crust model (H = M / rho, M_m / (4 * pi * R^2)) omits radial spherical-shell
        // curvature (r^2 / R^2), whose volume-equivalent height offset ((R + h)^3 - R^3) / (3 * R^2) - h =
        // h^2 / R + h^3 / (3 * R^2) is ~1.41 m for equal-area +/-3 km relief at R = 6,371 km (O(h / R) ~ 4.7e-4).
        if (!std::isfinite(meanRawEquilibriumMeters)) {
            return false;
        }
        double relaxedMeanDriftMeters = 0.0;
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            auto& cell = candidate.cells[cellIndex];
            cell.equilibriumElevationMeters -= meanRawEquilibriumMeters;
            const double centeredPreviousElevation = cell.surfaceElevationMeters;
            const double relaxedElevation = computeGravityScaledRelaxedIsostaticElevationMeters(
                centeredPreviousElevation, cell.equilibriumElevationMeters, stepDeltaSeconds,
                surfaceGravityMetersPerSecondSquared, isostaticRelaxationTimescaleSeconds);
            const double adjustmentRate = (relaxedElevation - centeredPreviousElevation) / stepDeltaSeconds;
            if (!std::isfinite(relaxedElevation) || !std::isfinite(adjustmentRate)) {
                return false;
            }
            cell.surfaceElevationMeters = relaxedElevation;
            cell.isostaticAdjustmentRateMetersPerSecond = adjustmentRate;
            relaxedMeanDriftMeters += relaxedElevation * (grid.cellAreasSquareMeters[cellIndex] * inverseTotalArea);
        }

        // Remove residual floating-point rounding drift in relaxed elevation mean without injecting artificial rate.
        if (!std::isfinite(relaxedMeanDriftMeters)) {
            return false;
        }
        if (std::abs(relaxedMeanDriftMeters) > 0.0) {
            for (auto& cell : candidate.cells) {
                cell.surfaceElevationMeters -= relaxedMeanDriftMeters;
                if (!std::isfinite(cell.surfaceElevationMeters)) {
                    return false;
                }
            }
        }
    }

    summarizePlanetaryIsostasyState(grid, crustState, candidate);
    if (!std::isfinite(candidate.meanElevationMeters) || !std::isfinite(candidate.minimumElevationMeters) ||
        !std::isfinite(candidate.maximumElevationMeters)) {
        return false;
    }
    state = std::move(candidate);
    return true;
}

} // namespace derivean::simulation::planetaryIsostasy
