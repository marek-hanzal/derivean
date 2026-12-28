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
                                       const LiveStratifiedDaytimeStepInputs& inputs,
                                       StratifiedDaytimeStepParameters& parameters) noexcept {
    double precipitationFluxMetersPerSecond = 0.0;
    double ambientTemperatureKelvin = defaultAmbientAirTemperatureKelvin;
    double airDensityKilogramsPerCubicMeter = 0.0;
    double tileWindEastMetersPerSecond = 0.0;
    double tileWindNorthMetersPerSecond = 0.0;

    if (inputs.relief != nullptr && inputs.relief->planetaryCells && inputs.relief->planetaryCells->grid) {
        const auto& planetary = *inputs.relief->planetaryCells;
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

    if (inputs.overridePrecipitationFluxMetersPerSecond.has_value()) {
        precipitationFluxMetersPerSecond = std::max(0.0, *inputs.overridePrecipitationFluxMetersPerSecond);
    }
    if (inputs.overrideWindVelocityEastNorthMetersPerSecond.has_value()) {
        airDensityKilogramsPerCubicMeter =
            std::max(airDensityKilogramsPerCubicMeter, defaultSurfaceAirDensityKilogramsPerCubicMeter);
        tileWindEastMetersPerSecond = inputs.overrideWindVelocityEastNorthMetersPerSecond->x;
        tileWindNorthMetersPerSecond = inputs.overrideWindVelocityEastNorthMetersPerSecond->y;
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

StratifiedDaytimeStepParameters buildLiveTileDaytimeStepParameters(
    const StratifiedMatterVolumeTile& tile, const LiveStratifiedDaytimeStepInputs& inputs,
    const StratifiedDaytimeSessionState& sessionState, bool hasCoupledSurfaceFlow,
    PendingTileEventApplications& pendingApplicationsOut) {
    StratifiedDaytimeStepParameters parameters{};
    parameters.stepDeltaSeconds = inputs.stepDeltaSeconds;
    parameters.workQueue = inputs.workQueue;
    parameters.advanceCoupledSurfaceFlow = false;
    parameters.slopeInstability.enableSlopeInstability = true;
    parameters.enablePorousSurfaceCoupling = true;
    parameters.porousSurfaceCoupling.enableSurfaceFlowInfiltration = hasCoupledSurfaceFlow;
    parameters.porousSurfaceCoupling.enableLateralBankImbibition = hasCoupledSurfaceFlow;
    parameters.porousSurfaceCoupling.enablePerchedSpringSeepage = true;
    parameters.enableSubsurfaceContinuumStep = true;

    populateAtmosphericForcingForTile(tile, inputs, parameters);
    appendIdempotentBolideExcavationsForTile(tile, inputs.liveBolideCraterLedger, sessionState, parameters,
                                             pendingApplicationsOut);
    appendIdempotentSeismicForcingForTile(tile, inputs.liveSeismicSystem, sessionState, parameters,
                                          pendingApplicationsOut);
    // Live DayTime steps run at sub-second to few-second cadence: skip slow geological cliff weathering
    // and avoid duplicate static overhang stress sweeps when no air gaps exist or coseismic loading runs.
    parameters.continuumEvolution.enableStressControlledWeathering = false;
    parameters.continuumEvolution.enableOverhangCollapse =
        tile.hasMultiSpanAirGaps && !parameters.coseismicLoading.enableCoseismicLoading;
    return parameters;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
