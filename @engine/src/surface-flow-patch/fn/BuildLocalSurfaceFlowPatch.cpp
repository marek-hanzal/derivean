#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "surface-flow/fn/SurfaceFlowGraph.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::surfaceFlowPatch {
namespace {

using namespace simulation::surfaceFlow;

void buildLocalTangentFrame(glm::dvec3 centerDirectionUnit, glm::dvec3& eastAxisUnit,
                            glm::dvec3& southAxisUnit) noexcept {
    const glm::dvec3 up = glm::normalize(centerDirectionUnit);
    const glm::dvec3 reference = std::abs(up.y) < 0.92 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    eastAxisUnit = glm::normalize(glm::cross(reference, up));
    southAxisUnit = glm::normalize(glm::cross(eastAxisUnit, up));
}

[[nodiscard]] double computeShoreHeadingRadians(const surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                                const LocalSurfaceFlowPatch& patch, std::uint32_t& hint) noexcept {
    double centerBaseElevation = 0.0;
    double eastSlopeElevation = 0.0;
    double southSlopeElevation = 0.0;
    const double probeArc = 40.0 / patch.planetRadiusMeters;
    static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(planetary, patch.centerDirectionUnit, hint,
                                                                      &centerBaseElevation));
    static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(
        planetary, glm::normalize(patch.centerDirectionUnit + patch.eastAxisUnit * probeArc), hint,
        &eastSlopeElevation));
    static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(
        planetary, glm::normalize(patch.centerDirectionUnit + patch.southAxisUnit * probeArc), hint,
        &southSlopeElevation));
    const double gradientEast = eastSlopeElevation - centerBaseElevation;
    const double gradientSouth = southSlopeElevation - centerBaseElevation;
    return (gradientEast * gradientEast + gradientSouth * gradientSouth > 1.0e-8)
               ? std::atan2(gradientSouth, gradientEast)
               : 0.35;
}

} // namespace

void initializeLocalSurfaceFlowPatch(LocalSurfaceFlowPatch& patch, const planetRun::Snapshot& planetSnapshot,
                                     const surfaceExplorer::SurfaceRelief& baseRelief, glm::dvec3 centerDirectionUnit,
                                     const simulation::time::SimulationClock& initialClock) {
    patch.hasActiveMobileFlow = false;
    patch.snapshot.reset();
    patch.localElapsedSeconds = 0.0;
    if (!surfaceExplorer::hasValidSurfaceSnapshot(planetSnapshot) || !baseRelief.planetaryCells) {
        return;
    }

    const auto& matter = *planetSnapshot.sample->matter;
    const auto& fields = *matter.fields;
    patch.sourceRunIdentity = planetSnapshot.runIdentity;
    patch.sourceMatterRevision = fields.revision;
    patch.centerDirectionUnit = glm::normalize(centerDirectionUnit);
    buildLocalTangentFrame(patch.centerDirectionUnit, patch.eastAxisUnit, patch.southAxisUnit);
    patch.planetRadiusMeters = matter.reference.meanSurfaceRadiusMeters;
    patch.gridSideCells = defaultLocalFlowGridSideCells;
    patch.cellSpacingMeters = defaultLocalFlowCellSpacingMeters;
    patch.edgeBlendMarginMeters = defaultLocalFlowEdgeBlendMarginMeters;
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
    patch.surfaceLiquidFractionAtCenter = evaluateCellLiquidFraction(
        centerProperties.temperatureKelvin, mixture.solidusTemperatureKelvin, mixture.liquidusTemperatureKelvin);
    patch.surfaceGravityMetersPerSecondSquared =
        centerProperties.gravityMetersPerSecondSquared > 0.1 ? centerProperties.gravityMetersPerSecondSquared : 9.81;
    // Strictly zero mobile surface flow on frozen solid rock planets (zero fake waves!).
    if (!(patch.surfaceLiquidFractionAtCenter > 0.02)) {
        return;
    }

    const std::uint32_t side = patch.gridSideCells;
    const std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    if (patch.graph.cellAreasSquareMeters.size() != cellCount) {
        auto builtGraph = buildRegularGridSurfaceFlowGraph(side, side, patch.cellSpacingMeters);
        if (!builtGraph) {
            return;
        }
        patch.graph = std::move(*builtGraph);
    }

    patch.shoreHeadingAngleRadians = computeShoreHeadingRadians(*baseRelief.planetaryCells, patch, centerHint);
    const double percolationTemperatureKelvin =
        mixture.solidusTemperatureKelvin +
        mixture.meltPercolationThreshold * (mixture.liquidusTemperatureKelvin - mixture.solidusTemperatureKelvin);
    // Keep the open molten sea above the Costa rheological percolation threshold (~1720 K) so waves roll crisply
    // with incandescent orange-gold emission while shallow shore run-up quenches into dark matte basalt.
    patch.openSeaTemperatureKelvin =
        std::clamp(std::max(centerProperties.temperatureKelvin + 140.0, percolationTemperatureKelvin + 85.0),
                   percolationTemperatureKelvin + 75.0, mixture.liquidusTemperatureKelvin - 220.0);
    patch.shoreCrustTemperatureKelvin = std::clamp(mixture.solidusTemperatureKelvin - 740.0, 500.0, 680.0);
    const double convectiveMantleTemperatureKelvin = patch.openSeaTemperatureKelvin + 520.0;
    const double seaTemperatureSquared = patch.openSeaTemperatureKelvin * patch.openSeaTemperatureKelvin;
    const double equilibriumSeaRadiationFlux =
        mixture.surfaceEmissivity * 5.670374419e-8 * seaTemperatureSquared * seaTemperatureSquared;
    const double deepSeaMantleConductance =
        equilibriumSeaRadiationFlux /
        std::max(convectiveMantleTemperatureKelvin - patch.openSeaTemperatureKelvin, 50.0);

    const auto forcing = evaluateLocalAstronomicalTidalForcing(patch, initialClock);
    const double halfExtent = 0.5 * static_cast<double>(side) * patch.cellSpacingMeters;
    const double shoreCosine = std::cos(patch.shoreHeadingAngleRadians);
    const double shoreSine = std::sin(patch.shoreHeadingAngleRadians);
    patch.cellBaseElevationsMeters.resize(cellCount);
    patch.cellInitialBedsMeters.resize(cellCount);
    patch.cellIronFractions.resize(cellCount);
    patch.cellOpenBoundaryMask.assign(cellCount, 0U);
    patch.state.cells.resize(cellCount);
    patch.state.edgeUnitDischargesSquareMetersPerSecond.assign(patch.graph.edges.size(), 0.0);

    std::uint32_t hint = centerHint;
    for (std::uint32_t row = 0U; row < side; ++row) {
        const double localSouth = (static_cast<double>(row) + 0.5) * patch.cellSpacingMeters - halfExtent;
        for (std::uint32_t column = 0U; column < side; ++column) {
            const double localEast = (static_cast<double>(column) + 0.5) * patch.cellSpacingMeters - halfExtent;
            const std::size_t index = static_cast<std::size_t>(row) * side + column;
            const glm::dvec3 direction =
                glm::normalize(patch.centerDirectionUnit + patch.eastAxisUnit * (localEast / patch.planetRadiusMeters) +
                               patch.southAxisUnit * (localSouth / patch.planetRadiusMeters));

            double baseElevation = 0.0;
            static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(*baseRelief.planetaryCells, direction,
                                                                              hint, &baseElevation));
            patch.cellBaseElevationsMeters[index] = baseElevation;
            patch.cellIronFractions[index] = static_cast<float>(centerProperties.ironFraction);

            const double shoreCoordinateMeters = localEast * shoreCosine + localSouth * shoreSine;
            const double alongShoreCoordinateMeters = -localEast * shoreSine + localSouth * shoreCosine;
            const double coveOffset = 9.0 * std::sin(alongShoreCoordinateMeters * 0.048) +
                                      4.5 * std::cos(alongShoreCoordinateMeters * 0.095 + 0.8);
            const double signedShore = shoreCoordinateMeters - (10.0 + coveOffset);
            const double shoalRipple = 1.2 * std::sin(localEast * 0.075) * std::cos(localSouth * 0.068);

            double bedOffset = 0.0;
            double equilibriumDepth = 0.0;
            if (signedShore < 0.0) {
                const double seaFraction = std::clamp(-signedShore / 78.0, 0.0, 1.0);
                equilibriumDepth = std::max(0.25, 15.5 * (seaFraction * seaFraction * (3.0 - 2.0 * seaFraction)) +
                                                      shoalRipple * seaFraction);
                bedOffset = -equilibriumDepth;
            } else {
                bedOffset =
                    std::min(signedShore * 0.135, 9.5) + 0.65 * shoalRipple * std::clamp(signedShore / 18.0, 0.0, 1.0);
            }

            const double bedElevation = baseElevation + bedOffset;
            patch.cellInitialBedsMeters[index] = bedElevation;

            double initialDepth = equilibriumDepth;
            if (equilibriumDepth > 1.5) {
                constexpr double waveNumber = 2.0 * std::numbers::pi / 72.0;
                const double swellEnvelope = std::clamp((equilibriumDepth - 1.5) / 5.0, 0.0, 1.0);
                const double wavePhase = waveNumber * shoreCoordinateMeters - 0.8;
                const double elevationBump =
                    0.55 * forcing.swellAmplitudeMeters * swellEnvelope *
                    (0.70 * std::cos(wavePhase) +
                     0.30 * std::cos(1.65 * wavePhase + 0.35 * alongShoreCoordinateMeters * waveNumber));
                initialDepth = std::max(0.3, equilibriumDepth + elevationBump);
            }

            const bool isDeepSea = equilibriumDepth > 3.2;
            const double temperature =
                isDeepSea ? patch.openSeaTemperatureKelvin
                          : (equilibriumDepth > 0.0
                                 ? (patch.openSeaTemperatureKelvin - 200.0 * (1.0 - equilibriumDepth / 3.2))
                                 : patch.shoreCrustTemperatureKelvin);
            const bool onOuterRim = row < defaultLocalFlowOpenBoundaryWidthCells ||
                                    row + defaultLocalFlowOpenBoundaryWidthCells >= side ||
                                    column < defaultLocalFlowOpenBoundaryWidthCells ||
                                    column + defaultLocalFlowOpenBoundaryWidthCells >= side;
            const bool isOffshoreOpenBoundary = onOuterRim && signedShore < -14.0 && equilibriumDepth > 3.5;
            patch.cellOpenBoundaryMask[index] = isOffshoreOpenBoundary ? 1U : 0U;

            patch.state.cells[index] = SurfaceFlowCellState{
                .bedElevationMeters = bedElevation,
                .mobileDepthMeters = initialDepth,
                .temperatureKelvin = temperature,
                .densityKilogramsPerCubicMeter = mixture.densityKilogramsPerCubicMeter,
                .liquidMassFraction = evaluateCellLiquidFraction(temperature, mixture.solidusTemperatureKelvin,
                                                                 mixture.liquidusTemperatureKelvin),
                .specificHeatCapacityJoulesPerKilogramKelvin = mixture.specificHeatCapacityJoulesPerKilogramKelvin,
                .latentHeatOfFusionJoulesPerKilogram = mixture.latentHeatOfFusionJoulesPerKilogram,
                .solidusTemperatureKelvin = mixture.solidusTemperatureKelvin,
                .liquidusTemperatureKelvin = mixture.liquidusTemperatureKelvin,
                .liquidViscosityPascalSeconds = mixture.liquidViscosityPascalSeconds,
                .solidReferenceViscosityPascalSeconds = mixture.solidReferenceViscosityPascalSeconds,
                .meltPercolationThreshold = mixture.meltPercolationThreshold,
                .thermalConductivityWattsPerMeterKelvin = mixture.thermalConductivityWattsPerMeterKelvin,
                .surfaceEmissivity = mixture.surfaceEmissivity,
                .surfaceAlbedo = mixture.surfaceAlbedo,
                .gravityMetersPerSecondSquared = patch.surfaceGravityMetersPerSecondSquared,
                .solarIrradianceWattsPerSquareMeter = forcing.solarIrradianceWattsPerSquareMeter,
                .substrateTemperatureKelvin =
                    isDeepSea ? convectiveMantleTemperatureKelvin : (patch.shoreCrustTemperatureKelvin - 60.0),
                .substrateConductanceWattsPerSquareMeterKelvin = isDeepSea ? deepSeaMantleConductance : 2400.0,
                .boundaryPrescribedHeadMeters = baseElevation,
                .boundaryRelaxationRatePerSecond = isOffshoreOpenBoundary ? 1.8 : 0.0,
                .boundaryTemperatureKelvin = patch.openSeaTemperatureKelvin,
            };
        }
    }

    for (std::size_t edgeIndex = 0U; edgeIndex < patch.graph.edges.size(); ++edgeIndex) {
        const auto& edge = patch.graph.edges[edgeIndex];
        const auto& first = patch.state.cells[edge.firstCellIndex];
        const auto& second = patch.state.cells[edge.secondCellIndex];
        if (first.mobileDepthMeters <= 2.0 || second.mobileDepthMeters <= 2.0) {
            continue;
        }
        const double shoreProjection = (edge.secondCellIndex == edge.firstCellIndex + 1U) ? shoreCosine : shoreSine;
        const double meanDepth = 0.5 * (first.mobileDepthMeters + second.mobileDepthMeters);
        const double firstAnomaly =
            first.bedElevationMeters + first.mobileDepthMeters - patch.cellBaseElevationsMeters[edge.firstCellIndex];
        const double secondAnomaly =
            second.bedElevationMeters + second.mobileDepthMeters - patch.cellBaseElevationsMeters[edge.secondCellIndex];
        patch.state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex] =
            std::sqrt(patch.surfaceGravityMetersPerSecondSquared * meanDepth) * 0.5 * (firstAnomaly + secondAnomaly) *
            shoreProjection;
    }

    patch.solverConfiguration = SurfaceFlowConfiguration{
        .conjugateGradientRelativeTolerance = 1.0e-9,
        .maximumConjugateGradientIterations = 128U,
        .coolDryBedSurface = true,
    };
    patch.hasActiveMobileFlow = true;
    patch.snapshot = publishLocalSurfaceFlowSnapshot(patch);
}

} // namespace derivean::engine::surfaceFlowPatch
