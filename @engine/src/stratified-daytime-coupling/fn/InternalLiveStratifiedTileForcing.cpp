#include "stratified-daytime-coupling/fn/InternalLiveStratifiedTileForcing.hpp"

#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/fn/InternalLiveTileHazardEvents.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {
namespace {

using namespace derivean::engine::stratifiedContinuum;

void populateAtmosphericForcingForTile(const StratifiedMatterVolumeTile& tile,
                                       const surfaceExplorer::SurfaceRelief* relief,
                                       const RecordedDaytimeQuantumEntry& recordedQuantum,
                                       StratifiedDaytimeStepParameters& parameters) noexcept {
    double precipitationFluxMetersPerSecond = 0.0;
    double ambientTemperatureKelvin = defaultAmbientAirTemperatureKelvin;
    double airDensityKilogramsPerCubicMeter = 0.0;
    double tileWindEastMetersPerSecond = 0.0;
    double tileWindNorthMetersPerSecond = 0.0;

    if (relief != nullptr && relief->planetaryCells && relief->planetaryCells->grid) {
        const auto& planetary = *relief->planetaryCells;
        const core::Vector3Double tileDirection{tile.centerDirectionUnit.x, tile.centerDirectionUnit.y,
                                                tile.centerDirectionUnit.z};
        const std::uint32_t cellIndex = world::voronoiSphere::locateVoronoiCell(*planetary.grid, tileDirection);
        if (cellIndex < planetary.cellSurfaceTemperaturesKelvin.size() &&
            std::isfinite(planetary.cellSurfaceTemperaturesKelvin[cellIndex]) &&
            planetary.cellSurfaceTemperaturesKelvin[cellIndex] > minimumTemperatureKelvin) {
            ambientTemperatureKelvin = static_cast<double>(planetary.cellSurfaceTemperaturesKelvin[cellIndex]);
        }
        if (planetary.processFields.valid && planetary.processFields.hasAtmosphere) {
            airDensityKilogramsPerCubicMeter = defaultSurfaceAirDensityKilogramsPerCubicMeter;
            if (planetary.processFields.hasSurfaceHydrosphere &&
                cellIndex < planetary.processFields.drainage.grossPrecipitationMetersPerSecond.size()) {
                const double sampledPrecipitation =
                    static_cast<double>(planetary.processFields.drainage.grossPrecipitationMetersPerSecond[cellIndex]);
                if (std::isfinite(sampledPrecipitation) && sampledPrecipitation > 0.0) {
                    precipitationFluxMetersPerSecond = sampledPrecipitation;
                }
            }
            if (cellIndex < planetary.processFields.surfaceWind.windEastMetersPerSecond.size() &&
                cellIndex < planetary.processFields.surfaceWind.windNorthMetersPerSecond.size()) {
                const double geographicWindEast =
                    static_cast<double>(planetary.processFields.surfaceWind.windEastMetersPerSecond[cellIndex]);
                const double geographicWindNorth =
                    static_cast<double>(planetary.processFields.surfaceWind.windNorthMetersPerSecond[cellIndex]);
                if (std::isfinite(geographicWindEast) && std::isfinite(geographicWindNorth)) {
                    glm::dvec3 sphereEast{1.0, 0.0, 0.0};
                    glm::dvec3 sphereNorth{0.0, 0.0, 1.0};
                    surfaceExplorer::detail::computeSphericalEastNorthAxes(tile.centerDirectionUnit, sphereEast,
                                                                           sphereNorth);
                    const glm::dvec3 worldWind = geographicWindEast * sphereEast + geographicWindNorth * sphereNorth;
                    tileWindEastMetersPerSecond = glm::dot(worldWind, tile.eastAxisUnit);
                    tileWindNorthMetersPerSecond = glm::dot(worldWind, tile.northAxisUnit);
                }
            }
        }
    }

    if (recordedQuantum.overridePrecipitationFluxMetersPerSecond.has_value()) {
        precipitationFluxMetersPerSecond = std::max(0.0, *recordedQuantum.overridePrecipitationFluxMetersPerSecond);
    }
    if (recordedQuantum.overrideWindVelocityEastNorthMetersPerSecond.has_value()) {
        airDensityKilogramsPerCubicMeter =
            std::max(airDensityKilogramsPerCubicMeter, defaultSurfaceAirDensityKilogramsPerCubicMeter);
        tileWindEastMetersPerSecond = recordedQuantum.overrideWindVelocityEastNorthMetersPerSecond->x;
        tileWindNorthMetersPerSecond = recordedQuantum.overrideWindVelocityEastNorthMetersPerSecond->y;
    }

    parameters.porousSurfaceCoupling.precipitationFluxMetersPerSecond = precipitationFluxMetersPerSecond;
    parameters.porousSurfaceCoupling.precipitationTemperatureKelvin = ambientTemperatureKelvin;
    parameters.porousSurfaceCoupling.ambientAirTemperatureKelvin = ambientTemperatureKelvin;
    parameters.porousSurfaceCoupling.enableRainfallInfiltration = precipitationFluxMetersPerSecond > 0.0;

    const double windSpeedMetersPerSecond = std::hypot(tileWindEastMetersPerSecond, tileWindNorthMetersPerSecond);
    if (airDensityKilogramsPerCubicMeter > 0.0 && windSpeedMetersPerSecond > 0.5) {
        parameters.aerodynamicDeflation.enableAerodynamicDeflation = true;
        parameters.aerodynamicDeflation.airDensityKilogramsPerCubicMeter = airDensityKilogramsPerCubicMeter;
        parameters.aerodynamicDeflation.meanWindVelocityEastMetersPerSecond = tileWindEastMetersPerSecond;
        parameters.aerodynamicDeflation.meanWindVelocityNorthMetersPerSecond = tileWindNorthMetersPerSecond;
    }
}

} // namespace

RecordedDaytimeQuantumEntry captureRecordedDaytimeQuantumEntry(std::uint64_t quantumIndex,
                                                               double effectivePhysicalEndSeconds,
                                                               const LiveStratifiedDaytimeStepInputs& inputs) {
    RecordedDaytimeQuantumEntry entry{
        .quantumIndex = quantumIndex,
        .effectivePhysicalEndSeconds = effectivePhysicalEndSeconds,
        .surfaceGravityMetersPerSecondSquared = inputs.surfaceGravityMetersPerSecondSquared,
        .overridePrecipitationFluxMetersPerSecond = inputs.overridePrecipitationFluxMetersPerSecond,
        .overrideWindVelocityEastNorthMetersPerSecond = inputs.overrideWindVelocityEastNorthMetersPerSecond,
    };
    if (inputs.liveSeismicSystem != nullptr && !inputs.liveSeismicSystem->activeWaves.empty()) {
        entry.seismicTimestamp = inputs.liveSeismicSystem->currentTimestamp;
        entry.activeSeismicWaves = inputs.liveSeismicSystem->activeWaves;
    }
    return entry;
}

StratifiedDaytimeStepParameters buildRecordedQuantumTileDaytimeStepParameters(
    const StratifiedMatterVolumeTile& tile, const surfaceExplorer::SurfaceRelief* relief,
    const RecordedDaytimeQuantumEntry& recordedQuantum, const StratifiedDaytimeSessionState& sessionState,
    bool hasCoupledSurfaceFlow, core::WorkQueue* workQueue, const TileEventApplicationOverlay* localOverlay,
    PendingTileEventApplications& pendingApplicationsOut) {
    StratifiedDaytimeStepParameters parameters{};
    parameters.stepDeltaSeconds = canonicalDaytimeQuantumSeconds;
    parameters.workQueue = workQueue;
    parameters.advanceCoupledSurfaceFlow = false;
    parameters.slopeInstability.enableSlopeInstability = true;
    parameters.enablePorousSurfaceCoupling = true;
    parameters.porousSurfaceCoupling.enableSurfaceFlowInfiltration = hasCoupledSurfaceFlow;
    parameters.porousSurfaceCoupling.enableLateralBankImbibition = hasCoupledSurfaceFlow;
    parameters.porousSurfaceCoupling.enablePerchedSpringSeepage = true;
    parameters.enableSubsurfaceContinuumStep = true;

    populateAtmosphericForcingForTile(tile, relief, recordedQuantum, parameters);
    appendIdempotentRecordedBolideExcavationsForTile(tile, recordedQuantum.quantumIndex, sessionState, localOverlay,
                                                     parameters, pendingApplicationsOut);
    appendIdempotentRecordedSeismicForcingForTile(tile, recordedQuantum, sessionState, localOverlay, parameters,
                                                  pendingApplicationsOut);
    // Live DayTime steps run at canonical sub-second cadence: skip slow geological cliff weathering
    // and avoid duplicate static overhang stress sweeps when no air gaps exist or coseismic loading runs.
    parameters.continuumEvolution.enableStressControlledWeathering = false;
    parameters.continuumEvolution.enableOverhangCollapse =
        tile.hasMultiSpanAirGaps && !parameters.coseismicLoading.enableCoseismicLoading;
    return parameters;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
