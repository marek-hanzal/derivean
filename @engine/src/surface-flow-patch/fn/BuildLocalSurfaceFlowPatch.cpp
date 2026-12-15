#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "surface-flow-patch/fn/CarryOverLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "surface-flow/fn/SurfaceFlowGraph.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

using namespace simulation::surfaceFlow;

[[nodiscard]] double smoothstepUnit(double value) noexcept {
    const double clamped = std::clamp(value, 0.0, 1.0);
    return clamped * clamped * (3.0 - 2.0 * clamped);
}

[[nodiscard]] double fourthPower(double value) noexcept {
    const double squared = value * value;
    return squared * squared;
}

[[nodiscard]] double sampleMaximumPatchMeltFraction(const surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                                    const LocalSurfaceFlowPatch& patch,
                                                    const SurfaceMixtureProperties& mixture,
                                                    std::uint32_t& hint) noexcept {
    constexpr std::array<double, 3> offsets{-0.8, 0.0, 0.8};
    const double halfExtent = 0.5 * static_cast<double>(patch.gridSideCells) * patch.cellSpacingMeters;
    double maximumMelt = 0.0;
    for (const double southScale : offsets) {
        for (const double eastScale : offsets) {
            const glm::dvec3 direction = glm::normalize(
                patch.centerDirectionUnit + patch.eastAxisUnit * ((eastScale * halfExtent) / patch.planetRadiusMeters) +
                patch.southAxisUnit * ((southScale * halfExtent) / patch.planetRadiusMeters));
            const auto sample = surfaceExplorer::samplePlanetarySurfaceWithHint(planetary, direction, hint);
            const double melt =
                evaluateCellLiquidFraction(static_cast<double>(sample.surfaceTemperatureKelvin),
                                           mixture.solidusTemperatureKelvin, mixture.liquidusTemperatureKelvin);
            maximumMelt = std::max(maximumMelt, melt);
        }
    }
    return maximumMelt;
}

} // namespace

void initializeLocalSurfaceFlowPatch(LocalSurfaceFlowPatch& patch, const planetRun::Snapshot& planetSnapshot,
                                     const surfaceExplorer::SurfaceRelief& baseRelief, glm::dvec3 centerDirectionUnit,
                                     const simulation::time::SimulationClock& initialClock) {
    if (!surfaceExplorer::hasValidSurfaceSnapshot(planetSnapshot) || !baseRelief.planetaryCells) {
        patch.hasActiveMobileFlow = false;
        patch.snapshot.reset();
        return;
    }

    const auto& matter = *planetSnapshot.sample->matter;
    const auto& fields = *matter.fields;
    const double radiusMeters = matter.reference.meanSurfaceRadiusMeters;
    const std::uint32_t side = defaultLocalFlowGridSideCells;
    const std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    const double spacing = defaultLocalFlowCellSpacingMeters;
    const double halfExtent = 0.5 * static_cast<double>(side) * spacing;
    const glm::dvec3 requestedCenter = glm::normalize(centerDirectionUnit);

    const PreviousPatchCarryOver previous = capturePreviousPatchCarryOver(
        patch, planetSnapshot.runIdentity, fields.revision, requestedCenter, radiusMeters, side, spacing);

    patch.hasActiveMobileFlow = false;
    patch.snapshot.reset();
    patch.sourceRunIdentity = planetSnapshot.runIdentity;
    patch.sourceMatterRevision = fields.revision;
    patch.planetRadiusMeters = radiusMeters;
    patch.gridSideCells = side;
    patch.cellSpacingMeters = spacing;
    patch.edgeBlendMarginMeters = defaultLocalFlowEdgeBlendMarginMeters;
    configurePatchTangentFrame(patch, previous, requestedCenter, radiusMeters, spacing);

    std::uint32_t centerHint = surfaceExplorer::invalidDelaunayTriangleHint;
    const std::uint32_t centerColumn = surfaceExplorer::samplePlanetarySurfaceWithHint(
                                           *baseRelief.planetaryCells, patch.centerDirectionUnit, centerHint)
                                           .nearestColumnIndex;
    const auto centerProperties = surfaceExplorer::readSurfaceColumnProperties(planetSnapshot, centerColumn);
    const std::uint32_t centerTopCell = world::surfaceCellIndex(centerColumn, fields.radialLayerCount);
    if (centerTopCell >= planetSnapshot.material.size()) {
        return;
    }
    const SurfaceMixtureProperties mixture =
        evaluateSurfaceMixtureAtZeroPressure(planetSnapshot.material[centerTopCell]);
    patch.surfaceGravityMetersPerSecondSquared =
        centerProperties.gravityMetersPerSecondSquared > 0.1 ? centerProperties.gravityMetersPerSecondSquared : 9.81;
    patch.maximumLiquidFractionInPatch =
        sampleMaximumPatchMeltFraction(*baseRelief.planetaryCells, patch, mixture, centerHint);
    // Strictly zero mobile surface flow when the entire patch lies on frozen solid rock (zero fake waves!).
    if (!(patch.maximumLiquidFractionInPatch > 0.02)) {
        return;
    }

    if (patch.graph.cellAreasSquareMeters.size() != cellCount) {
        auto builtGraph = buildRegularGridSurfaceFlowGraph(side, side, spacing);
        if (!builtGraph) {
            return;
        }
        patch.graph = std::move(*builtGraph);
    }

    const auto forcing = evaluateLocalAstronomicalTidalForcing(patch, initialClock);
    const double rockConductance =
        mixture.thermalConductivityWattsPerMeterKelvin / defaultLocalFlowRockConductionSkinMeters;
    const double surfacePercolation =
        std::min(mixture.meltPercolationThreshold, defaultLocalFlowSurfacePercolationThreshold);
    const double spaceTemperatureFourth = fourthPower(defaultSpaceSinkTemperatureKelvin);

    patch.cellBaseElevationsMeters.resize(cellCount);
    patch.cellEquilibriumDepthsMeters.resize(cellCount);
    patch.cellInitialBedsMeters.resize(cellCount);
    patch.cellIronFractions.resize(cellCount);
    patch.cellOpenBoundaryMask.assign(cellCount, 0U);
    patch.state.cells.resize(cellCount);
    patch.state.edgeUnitDischargesSquareMetersPerSecond.assign(patch.graph.edges.size(), 0.0);

    std::vector<std::uint32_t> transferredOldIndices(cellCount, invalidCarriedCellIndex);
    std::vector<glm::dvec3> initialDischargeVectors(cellCount, glm::dvec3{0.0, 0.0, 0.0});
    std::uint32_t hint = centerHint;
    for (std::uint32_t row = 0U; row < side; ++row) {
        const double localSouth = (static_cast<double>(row) + 0.5) * spacing - halfExtent;
        for (std::uint32_t column = 0U; column < side; ++column) {
            const double localEast = (static_cast<double>(column) + 0.5) * spacing - halfExtent;
            const std::size_t index = static_cast<std::size_t>(row) * side + column;
            const glm::dvec3 direction =
                glm::normalize(patch.centerDirectionUnit + patch.eastAxisUnit * (localEast / radiusMeters) +
                               patch.southAxisUnit * (localSouth / radiusMeters));

            double baseElevation = 0.0;
            const auto sample = surfaceExplorer::samplePlanetarySurfaceWithHint(*baseRelief.planetaryCells, direction,
                                                                                hint, &baseElevation);
            const double planetTemperature = std::max(1.0, static_cast<double>(sample.surfaceTemperatureKelvin));
            const double planetMelt = evaluateCellLiquidFraction(planetTemperature, mixture.solidusTemperatureKelvin,
                                                                 mixture.liquidusTemperatureKelvin);
            const double equilibriumDepth = defaultLocalFlowMaximumOceanDepthMeters * smoothstepUnit(planetMelt / 0.35);
            const double bedElevation = baseElevation - equilibriumDepth;

            patch.cellBaseElevationsMeters[index] = baseElevation;
            patch.cellEquilibriumDepthsMeters[index] = equilibriumDepth;
            patch.cellInitialBedsMeters[index] = bedElevation;
            patch.cellIronFractions[index] = static_cast<float>(centerProperties.ironFraction);

            // Smooth transition from convective hot sub-crust beneath molten seas to realistic silicate rock
            // conduction (~20 W/(m^2*K)) where the planet itself approaches or drops below solidus.
            const double convectionWeight = smoothstepUnit((planetMelt - 0.08) / 0.16);
            const double mantleTemperature = planetTemperature + 400.0;
            const double equilibriumRadiation =
                mixture.surfaceEmissivity *
                simulation::material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                std::max(0.0, fourthPower(planetTemperature) - spaceTemperatureFourth);
            const double convectiveConductance = equilibriumRadiation / 400.0;
            const double solidSubstrateTemperature = std::max(300.0, planetTemperature - 80.0);
            const double substrateTemperature =
                solidSubstrateTemperature + convectionWeight * (mantleTemperature - solidSubstrateTemperature);
            const double substrateConductance =
                rockConductance + convectionWeight * (convectiveConductance - rockConductance);

            const bool onOuterRim = row < defaultLocalFlowOpenBoundaryWidthCells ||
                                    row + defaultLocalFlowOpenBoundaryWidthCells >= side ||
                                    column < defaultLocalFlowOpenBoundaryWidthCells ||
                                    column + defaultLocalFlowOpenBoundaryWidthCells >= side;
            const bool isOpenBoundary = onOuterRim && equilibriumDepth > 2.0;
            patch.cellOpenBoundaryMask[index] = isOpenBoundary ? 1U : 0U;

            const std::uint32_t oldIndex =
                previous.valid ? locateCarryOverCellIndex(previous, direction, radiusMeters, side, spacing, halfExtent)
                               : invalidCarriedCellIndex;
            double cellBedElevation = bedElevation;
            double cellMobileDepth = 0.0;
            double cellAccretedThickness = 0.0;
            double cellTemperature = planetTemperature;
            double cellDensity = mixture.densityKilogramsPerCubicMeter;
            double cellLiquidFraction = planetMelt;
            if (oldIndex != invalidCarriedCellIndex) {
                const auto& carried = previous.cells[oldIndex];
                cellBedElevation = carried.bedElevationMeters;
                cellMobileDepth = carried.mobileDepthMeters;
                cellAccretedThickness = carried.accretedBedThicknessMeters;
                cellTemperature = carried.temperatureKelvin;
                cellDensity = carried.densityKilogramsPerCubicMeter;
                cellLiquidFraction = carried.liquidMassFraction;
                transferredOldIndices[index] = oldIndex;
            } else if (equilibriumDepth > 0.0) {
                const auto wave = evaluateWorldSpaceSwellWave(
                    direction, radiusMeters, patch.surfaceGravityMetersPerSecondSquared, equilibriumDepth,
                    forcing.swellAmplitudeMeters, initialClock.localSeconds);
                cellMobileDepth = std::max(0.25 * equilibriumDepth, equilibriumDepth + wave.elevationMeters);
                initialDischargeVectors[index] = wave.dischargeVectorSquareMetersPerSecond;
            }

            patch.state.cells[index] = SurfaceFlowCellState{
                .bedElevationMeters = cellBedElevation,
                .mobileDepthMeters = cellMobileDepth,
                .accretedBedThicknessMeters = cellAccretedThickness,
                .temperatureKelvin = cellTemperature,
                .densityKilogramsPerCubicMeter = cellDensity,
                .liquidMassFraction = cellLiquidFraction,
                .specificHeatCapacityJoulesPerKilogramKelvin = mixture.specificHeatCapacityJoulesPerKilogramKelvin,
                .latentHeatOfFusionJoulesPerKilogram = mixture.latentHeatOfFusionJoulesPerKilogram,
                .solidusTemperatureKelvin = mixture.solidusTemperatureKelvin,
                .liquidusTemperatureKelvin = mixture.liquidusTemperatureKelvin,
                .liquidViscosityPascalSeconds = mixture.liquidViscosityPascalSeconds,
                .solidReferenceViscosityPascalSeconds = mixture.solidReferenceViscosityPascalSeconds,
                .meltPercolationThreshold = surfacePercolation,
                .thermalConductivityWattsPerMeterKelvin = mixture.thermalConductivityWattsPerMeterKelvin,
                .surfaceEmissivity = mixture.surfaceEmissivity,
                .surfaceAlbedo = mixture.surfaceAlbedo,
                .gravityMetersPerSecondSquared = patch.surfaceGravityMetersPerSecondSquared,
                .solarIrradianceWattsPerSquareMeter = forcing.solarIrradianceWattsPerSquareMeter,
                .substrateTemperatureKelvin = substrateTemperature,
                .substrateConductanceWattsPerSquareMeterKelvin = substrateConductance,
                .boundaryPrescribedHeadMeters = baseElevation,
                .boundaryRelaxationRatePerSecond = isOpenBoundary ? 1.6 : 0.0,
                .boundaryTemperatureKelvin = planetTemperature,
            };
        }
    }

    populateInitialPatchEdgeDischarges(patch, previous, transferredOldIndices, initialDischargeVectors);

    patch.solverConfiguration = SurfaceFlowConfiguration{
        .minimumSurfaceThermalSkinMeters = defaultSurfaceThermalSkinMeters,
        .conjugateGradientRelativeTolerance = 1.0e-9,
        .maximumConjugateGradientIterations = 128U,
        .coolDryBedSurface = true,
    };
    patch.hasActiveMobileFlow = true;
    patch.snapshot = publishLocalSurfaceFlowSnapshot(patch);
}

} // namespace derivean::engine::surfaceFlowPatch
