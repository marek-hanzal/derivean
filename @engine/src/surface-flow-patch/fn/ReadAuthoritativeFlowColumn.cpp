#include "surface-flow-patch/fn/ReadAuthoritativeFlowColumn.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "surface-flow/fn/EvaluateSurfaceFlowMixture.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceFlowPatch {
namespace {

void appendUniqueColumnIndex(std::vector<std::uint32_t>& columns, std::uint32_t columnIndex,
                             std::uint32_t totalColumns) {
    if (columnIndex >= totalColumns) {
        return;
    }
    if (std::ranges::find(columns, columnIndex) == columns.end()) {
        columns.push_back(columnIndex);
    }
}

[[nodiscard]] double computeSeriesInterfaceConductance(double firstHalfThicknessMeters,
                                                       double firstConductivityWattsPerMeterKelvin,
                                                       double secondHalfThicknessMeters,
                                                       double secondConductivityWattsPerMeterKelvin) noexcept {
    if (!(firstHalfThicknessMeters > 0.0) || !(secondHalfThicknessMeters > 0.0) ||
        !(firstConductivityWattsPerMeterKelvin > 0.0) || !(secondConductivityWattsPerMeterKelvin > 0.0)) {
        return 0.0;
    }
    const double thermalResistance = (firstHalfThicknessMeters / firstConductivityWattsPerMeterKelvin) +
                                     (secondHalfThicknessMeters / secondConductivityWattsPerMeterKelvin);
    return thermalResistance > 0.0 ? (1.0 / thermalResistance) : 0.0;
}

} // namespace

AuthoritativeFlowColumnData readAuthoritativeFlowColumnData(const planetRun::Snapshot& planetSnapshot,
                                                            std::uint32_t columnIndex) noexcept {
    AuthoritativeFlowColumnData columnData{};
    if (!planetSnapshot.sample || !planetSnapshot.sample->matter || !planetSnapshot.sample->matter->fields ||
        !planetSnapshot.sample->matter->grid) {
        return columnData;
    }

    const auto& matter = *planetSnapshot.sample->matter;
    const auto& fields = *matter.fields;
    const auto& grid = *matter.grid;
    if (columnIndex >= grid.totalCellCount || fields.radialLayerCount == 0U) {
        return columnData;
    }

    const std::uint32_t topCellIndex = world::surfaceCellIndex(columnIndex, fields.radialLayerCount);
    if (topCellIndex >= planetSnapshot.material.size() || topCellIndex >= planetSnapshot.mechanics.volumes.size()) {
        return columnData;
    }

    const double gravityMagnitude = core::computeVectorLength(
        planetSnapshot.mechanics.volumes[topCellIndex].meanAccelerationMetersPerSecondSquared);
    if (!std::isfinite(gravityMagnitude) || !(gravityMagnitude > 0.0)) {
        // Reject invalid gravity cleanly rather than silently substituting a hardcoded terrestrial constant.
        return columnData;
    }

    const auto& topState = planetSnapshot.material[topCellIndex];
    const auto laws = simulation::thermodynamics::defaultComponentLaws();
    const auto mixture = simulation::surfaceFlow::evaluateSurfaceFlowMixture(topState, laws);
    if (!mixture || !std::isfinite(topState.temperatureKelvin) || !(topState.temperatureKelvin > 0.0)) {
        return columnData;
    }

    const double outerRadiusMeters = fields.outerRadiusMeters[topCellIndex];
    const double innerRadiusMeters = fields.innerRadiusMeters[topCellIndex];
    const double surfaceColumnAreaSquareMeters =
        world::radialFaceAreaSquareMeters(grid.cellSolidAnglesSteradians[columnIndex], outerRadiusMeters);
    if (!std::isfinite(surfaceColumnAreaSquareMeters) || !(surfaceColumnAreaSquareMeters > 0.0)) {
        return columnData;
    }

    double ironMassKilograms = 0.0;
    for (const auto& phase : topState.components) {
        if (phase.component == simulation::thermodynamics::ironComponent) {
            ironMassKilograms += phase.solidMassKilograms + phase.liquidMassKilograms;
        }
    }

    const double totalMassKilograms = mixture->totalMassKilograms;
    const double cellVolumeCubicMeters = fields.volumeCubicMeters[topCellIndex];
    const double availableLiquidDepthMeters =
        std::max(0.0, mixture->liquidVolumeCubicMeters / surfaceColumnAreaSquareMeters);
    const double shellThicknessMeters = std::max(0.0, cellVolumeCubicMeters / surfaceColumnAreaSquareMeters);

    // Derive substrate temperature and conductance strictly from underlying radial cell (column, K - 2)
    // plus authoritative convective heat flux when available (zero algebraic q_rad / 400 K heat faucet).
    double substrateTemperatureKelvin = topState.temperatureKelvin;
    double substrateConductanceWattsPerSquareMeterKelvin = 0.0;
    if (fields.radialLayerCount >= 2U) {
        const std::uint32_t underlyingCellIndex =
            world::columnCellIndex(columnIndex, fields.radialLayerCount - 2U, fields.radialLayerCount);
        if (underlyingCellIndex < planetSnapshot.material.size()) {
            const auto& underlyingState = planetSnapshot.material[underlyingCellIndex];
            if (std::isfinite(underlyingState.temperatureKelvin) && underlyingState.temperatureKelvin > 0.0) {
                substrateTemperatureKelvin = underlyingState.temperatureKelvin;
            }
            const auto underlyingMixture = simulation::surfaceFlow::evaluateSurfaceFlowMixture(underlyingState, laws);
            const double underlyingConductivity = underlyingMixture
                                                      ? underlyingMixture->thermalConductivityWattsPerMeterKelvin
                                                      : mixture->thermalConductivityWattsPerMeterKelvin;
            const double topHalfThickness = 0.5 * std::max(outerRadiusMeters - innerRadiusMeters, 1.0e-3);
            const double underlyingHalfThickness = 0.5 * std::max(fields.outerRadiusMeters[underlyingCellIndex] -
                                                                      fields.innerRadiusMeters[underlyingCellIndex],
                                                                  1.0e-3);
            substrateConductanceWattsPerSquareMeterKelvin =
                computeSeriesInterfaceConductance(topHalfThickness, mixture->thermalConductivityWattsPerMeterKelvin,
                                                  underlyingHalfThickness, underlyingConductivity);
        }
    }

    if (planetSnapshot.tectonicSurface != nullptr && columnIndex < planetSnapshot.tectonicSurface->columns.size()) {
        const double convectiveHeatFlux =
            planetSnapshot.tectonicSurface->columns[columnIndex].convectiveHeatFluxWattsPerSquareMeter;
        const double temperatureGradientKelvin = substrateTemperatureKelvin - topState.temperatureKelvin;
        if (std::isfinite(convectiveHeatFlux) && convectiveHeatFlux > 0.0 && temperatureGradientKelvin > 1.0e-3) {
            substrateConductanceWattsPerSquareMeterKelvin += convectiveHeatFlux / temperatureGradientKelvin;
        }
    }

    columnData.elevationMeters = fields.surfaceRadiusMeters[columnIndex] - matter.reference.meanSurfaceRadiusMeters;
    columnData.temperatureKelvin = topState.temperatureKelvin;
    columnData.pressurePascals = std::max(0.0, topState.pressurePascals);
    columnData.ironFraction =
        totalMassKilograms > 0.0 ? std::clamp(ironMassKilograms / totalMassKilograms, 0.0, 1.0) : 0.0;
    columnData.liquidMassFraction =
        totalMassKilograms > 0.0 ? std::clamp(mixture->liquidMassKilograms / totalMassKilograms, 0.0, 1.0) : 0.0;
    columnData.availableLiquidDepthMeters = availableLiquidDepthMeters;
    columnData.shellThicknessMeters = shellThicknessMeters;
    columnData.gravityMetersPerSecondSquared = gravityMagnitude;
    columnData.substrateTemperatureKelvin = substrateTemperatureKelvin;
    columnData.substrateConductanceWattsPerSquareMeterKelvin = substrateConductanceWattsPerSquareMeterKelvin;
    columnData.mixture = *mixture;
    columnData.valid = true;
    return columnData;
}

void collectOverlappingPatchColumns(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                    const LocalSurfaceFlowPatch& patch, std::vector<std::uint32_t>& uniqueColumnsOut) {
    uniqueColumnsOut.clear();
    const std::uint32_t totalColumns = grid.totalCellCount;
    if (totalColumns == 0U || !(patch.planetRadiusMeters > 0.0)) {
        return;
    }

    const double halfExtentMeters = 0.5 * static_cast<double>(patch.gridSideCells) * patch.cellSpacingMeters;
    const double capHalfAngleRadians =
        (halfExtentMeters * std::sqrt(2.0) + patch.cellSpacingMeters) / patch.planetRadiusMeters;
    const double minimumCapCosine = std::cos(std::min(capHalfAngleRadians, 3.141592653589793));

    // 1. Include every Voronoi column whose center falls inside the patch's bounding spherical cap.
    for (std::uint32_t columnIndex = 0U; columnIndex < totalColumns; ++columnIndex) {
        const auto& cellDirection = grid.cellDirections[columnIndex];
        const double cosineAngle = cellDirection.coordinateX * patch.centerDirectionUnit.x +
                                   cellDirection.coordinateY * patch.centerDirectionUnit.y +
                                   cellDirection.coordinateZ * patch.centerDirectionUnit.z;
        if (cosineAngle >= minimumCapCosine) {
            appendUniqueColumnIndex(uniqueColumnsOut, columnIndex, totalColumns);
        }
    }

    // 2. Include every Delaunay triangle vertex enclosing the patch center and all four corners.
    constexpr std::array<std::pair<double, double>, 5> cornerOffsets{{
        {0.0, 0.0},
        {-1.0, -1.0},
        {1.0, -1.0},
        {-1.0, 1.0},
        {1.0, 1.0},
    }};
    std::uint32_t hint = std::numeric_limits<std::uint32_t>::max();
    for (const auto [eastScale, southScale] : cornerOffsets) {
        const glm::dvec3 direction =
            glm::normalize(patch.centerDirectionUnit +
                           patch.eastAxisUnit * ((eastScale * halfExtentMeters) / patch.planetRadiusMeters) +
                           patch.southAxisUnit * ((southScale * halfExtentMeters) / patch.planetRadiusMeters));
        const core::Vector3Double sphereDirection{direction.x, direction.y, direction.z};
        const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(grid, sphereDirection, hint);
        for (const std::uint32_t vertexColumn : location.vertexCellIndices) {
            appendUniqueColumnIndex(uniqueColumnsOut, vertexColumn, totalColumns);
        }
    }
}

} // namespace derivean::engine::surfaceFlowPatch
