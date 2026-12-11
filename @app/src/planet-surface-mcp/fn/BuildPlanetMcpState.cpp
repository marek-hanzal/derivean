#include "planet-surface-mcp/fn/BuildPlanetMcpState.hpp"

#include "eclipse-hud/constant/EclipseNames.hpp"
#include "lunar-hud/constant/LunarPhaseNames.hpp"
#include "planet-calendar/fn/ReadPlanetCalendarDate.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-chronology/fn/ClassifyGeologicalEon.hpp"
#include "planet-session/fn/PlanetSessionStageName.hpp"
#include "planet-surface-mcp/fn/BuildSecularThermalMcpJson.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <nlohmann/json.hpp>

#include <limits>
#include <string>

namespace derivean::application {

nlohmann::json buildPlanetMcpState(const PlanetMcpStateInput& input) {
    using namespace simulation::chronology;
    using namespace simulation::time;

    const auto calendar = readPlanetCalendarDate(input.confirmedClock);
    const auto& moon = input.skyObservation.moon;
    const GeologicalEon eon = classifyGeologicalEon(input.confirmedClock);
    const double progressFraction = computePlanetGenerationProgressFraction(input.confirmedClock);

    const auto secularThermalReadings = buildSecularThermalMcpJson(input.secularThermal);

    return nlohmann::json{
        {"scene", "planet_surface"},
        {"status", input.failed ? "failed" : input.computing ? "computing" : "ready"},
        {"worldRunIdentifier", input.worldRunIdentifier},
        {"snapshotRevision", input.snapshotRevision},
        {"acceptedTicks", input.acceptedTicks},
        {"completedTicks", input.completedTicks},
        {"impactSeed", std::to_string(input.activeImpactSeed)},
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
        {"elapsedSeconds", toApproximateTotalSeconds(input.confirmedClock)},
        {"targetSeconds", toApproximateTotalSeconds(input.reportedTargetClock)},
        {"elapsedClock", {
            {"epochSeconds", input.confirmedClock.epochSeconds},
            {"localSeconds", input.confirmedClock.localSeconds},
        }},
        {"targetClock", {
            {"epochSeconds", input.reportedTargetClock.epochSeconds},
            {"localSeconds", input.reportedTargetClock.localSeconds},
        }},
        {"benchmark", {
            {"lastStepWallMilliseconds", input.benchmark.lastStepWallMilliseconds},
            {"cumulativeGenerationWallMilliseconds", input.benchmark.cumulativeGenerationWallMilliseconds},
            {"completedStepCount", input.benchmark.completedStepCount},
        }},
        {"player", {
            {"cellIndex", input.playerCellIndex},
            {"surfaceTemperatureKelvin", input.playerSurfaceTemperatureKelvin},
            {"lithosphereThicknessMeters", input.playerLithosphereThicknessMeters},
            {"groundElevationMeters", input.playerGroundElevationMeters},
            {"altitudeMeters", input.playerAltitudeMeters},
        }},
        {"probedCell", {
            {"secularCellIndex", input.probedCell.secularCellIndex},
            {"gridCellIndex", input.probedCell.gridCellIndex},
            {"gridTotalCellCount", input.probedCell.gridTotalCellCount},
            {"gridPolygonSideCount", input.probedCell.gridPolygonSideCount},
            {"gridCellAreaSquareKilometers", input.probedCell.gridCellAreaSquareKilometers},
            {"latitudeDegrees", input.probedCell.latitudeDegrees},
            {"longitudeDegrees", input.probedCell.longitudeDegrees},
            {"surfaceTemperatureKelvin", input.probedCell.surfaceTemperatureKelvin},
            {"projectedSurfaceTemperatureKelvin", input.probedCell.projectedSurfaceTemperatureKelvin},
            {"lithosphereThicknessMeters", input.probedCell.lithosphereThicknessMeters},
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
        {"secularThermal", secularThermalReadings},
    };
}

} // namespace derivean::application
