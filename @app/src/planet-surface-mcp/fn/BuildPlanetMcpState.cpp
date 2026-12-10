#include "planet-surface-mcp/fn/BuildPlanetMcpState.hpp"

#include "eclipse-hud/constant/EclipseNames.hpp"
#include "lunar-hud/constant/LunarPhaseNames.hpp"
#include "planet-calendar/fn/ReadPlanetCalendarDate.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-chronology/fn/ClassifyGeologicalEon.hpp"
#include "planet-session/fn/PlanetSessionStageName.hpp"
#include "planet-surface-mcp/fn/ReadPlanetSurfaceMcp.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <nlohmann/json.hpp>

#include <limits>
#include <string>
#include <utility>

namespace derivean::application {

nlohmann::json buildPlanetMcpState(const PlanetMcpStateInput& input) {
    using namespace simulation::chronology;
    using namespace simulation::time;

    auto physics = readPlanetSurfaceMcp(
        input.coolingReadings,
        input.activeImpactSeed,
        input.playerRegionIndex,
        input.playerGroundElevationMeters,
        input.playerAltitudeMeters,
        input.regionalRelief,
        input.radiusMeters
    );
    const auto calendar = readPlanetCalendarDate(input.confirmedClock);
    const auto& moon = input.skyObservation.moon;
    const GeologicalEon eon = classifyGeologicalEon(input.confirmedClock);
    const double progressFraction = computePlanetGenerationProgressFraction(input.confirmedClock);

    return nlohmann::json{
        {"scene", "planet_surface"},
        {"status", input.failed ? "failed" : input.computing ? "computing" : "ready"},
        {"phase", calendar ? "live" : "generation"},
        {"sessionStage", std::string(planetSessionStageName(input.sessionStage))},
        {"generationInspector", input.launchMode == PlanetLaunchMode::GenerationInspector},
        {"eon", std::string(geologicalEonName(eon))},
        {"generationProgressFraction", progressFraction},
        {"generationEndSeconds", planetGenerationEnd.epochSeconds},
        {"maximumAdvanceSeconds", calendar ? maximumLiveAdvanceSeconds : std::numeric_limits<double>::max()},
        {"calendar", calendar ? nlohmann::json{
            {"year", calendar->year},
            {"month", calendar->month},
            {"day", calendar->dayOfMonth},
            {"secondOfDay", calendar->secondOfDay},
        } : nlohmann::json(nullptr)},
        {"running", input.runningClock},
        {"elapsedSeconds", toTotalSeconds(input.confirmedClock)},
        {"targetSeconds", toTotalSeconds(input.reportedTargetClock)},
        {"elapsedClock", {
            {"epochSeconds", input.confirmedClock.epochSeconds},
            {"localSeconds", input.confirmedClock.localSeconds},
        }},
        {"targetClock", {
            {"epochSeconds", input.reportedTargetClock.epochSeconds},
            {"localSeconds", input.reportedTargetClock.localSeconds},
        }},
        {"conservationLedger", {
            {"radiatedEnergyJoules", input.conservationLedger.radiatedEnergyJoules},
            {"absorbedSolarEnergyJoules", input.conservationLedger.absorbedSolarEnergyJoules},
            {"storedEnergyLossJoules", input.conservationLedger.storedEnergyLossJoules},
            {"energyBalanceResidualJoules", input.conservationLedger.energyBalanceResidualJoules},
            {"relativeEnergyBalanceResidual", input.conservationLedger.relativeEnergyBalanceResidual},
            {"minimumSurfaceTemperatureKelvin", input.conservationLedger.minimumSurfaceTemperatureKelvin},
            {"maximumSurfaceTemperatureKelvin", input.conservationLedger.maximumSurfaceTemperatureKelvin},
            {"areaWeightedMeanSurfaceTemperatureKelvin", input.conservationLedger.areaWeightedMeanSurfaceTemperatureKelvin},
            {"solidLidVolumeChangeCubicMeters", input.conservationLedger.solidLidVolumeChangeCubicMeters},
            {"energyBalanceWithinTolerance", input.conservationLedger.energyBalanceWithinTolerance},
        }},
        {"benchmark", {
            {"lastStepWallMilliseconds", input.benchmark.lastStepWallMilliseconds},
            {"cumulativeGenerationWallMilliseconds", input.benchmark.cumulativeGenerationWallMilliseconds},
            {"completedStepCount", input.benchmark.completedStepCount},
        }},
        {"probedCell", {
            {"regionIndex", input.probedCell.regionIndex},
            {"gridCellIndex", input.probedCell.gridCellIndex},
            {"gridTotalCellCount", input.probedCell.gridTotalCellCount},
            {"gridPolygonSideCount", input.probedCell.gridPolygonSideCount},
            {"gridCellAreaSquareKilometers", input.probedCell.gridCellAreaSquareKilometers},
            {"latitudeDegrees", input.probedCell.latitudeDegrees},
            {"longitudeDegrees", input.probedCell.longitudeDegrees},
            {"surfaceTemperatureKelvin", input.probedCell.surfaceTemperatureKelvin},
            {"projectedSurfaceTemperatureKelvin", input.probedCell.projectedSurfaceTemperatureKelvin},
            {"solidDepthMeters", input.probedCell.solidDepthMeters},
            {"elevationMeters", input.probedCell.elevationMeters},
        }},
        {"sun", {
            {"declinationRadians", input.astronomy.planet.solarDeclinationRadians},
            {"irradianceWattsPerSquareMeter", input.astronomy.planet.solarConstantWattsPerSquareMeter},
            {"directionUnit", {
                input.astronomy.planet.sunDirectionUnit.coordinateX,
                input.astronomy.planet.sunDirectionUnit.coordinateY,
                input.astronomy.planet.sunDirectionUnit.coordinateZ,
            }},
        }},
        {"moon", {
            {"phase", ui::nameOfLunarPhase(moon.phase)},
            {"illuminatedFraction", moon.illuminatedFraction},
            {"distanceMeters", moon.distanceMeters},
            {"angularRadiusRadians", moon.angularRadiusRadians},
            {"directionUnit", {
                moon.directionUnit.coordinateX,
                moon.directionUnit.coordinateY,
                moon.directionUnit.coordinateZ,
            }},
        }},
        {"eclipse", {
            {"solarKind", ui::nameOfSolarEclipse(input.skyObservation.solarEclipse.kind)},
            {"obscuredSolarDiscFraction", input.skyObservation.solarEclipse.obscuredSolarDiscFraction},
            {"solarAngularRadiusRadians", input.skyObservation.solarEclipse.solarAngularRadiusRadians},
            {"lunarKind", ui::nameOfLunarEclipse(input.skyObservation.lunarEclipse)},
            {"moonAboveHorizon", input.skyObservation.moonAboveHorizon},
        }},
        {"physics", std::move(physics)},
    };
}

} // namespace derivean::application
