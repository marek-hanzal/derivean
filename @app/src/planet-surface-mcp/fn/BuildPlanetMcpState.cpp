#include "planet-surface-mcp/fn/BuildPlanetMcpState.hpp"

#include "eclipse-hud/constant/EclipseNames.hpp"
#include "lunar-hud/constant/LunarPhaseNames.hpp"
#include "planet-calendar/fn/ReadPlanetCalendarDate.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-chronology/fn/ClassifyGeologicalEon.hpp"
#include "planet-probe/fn/DescribeThermalBudget.hpp"
#include "planet-probe/fn/DescribeVolume.hpp"
#include "planet-session/fn/PlanetSessionStageName.hpp"
#include "solar-orbit/fn/SolarIrradiance.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <nlohmann/json.hpp>

#include <limits>
#include <string>
#include <utility>

namespace derivean::application {

nlohmann::json buildPlanetMcpState(const PlanetMcpStateInput& input) {
    using namespace simulation::chronology;
    using namespace simulation::time;

    const auto calendar = readPlanetCalendarDate(input.confirmedClock);
    const auto& planet = input.astronomy.planet;
    const auto& orbit = planet.solarOrbit;
    using Source = simulation::astronomy::SolarOrbitElements::Source;
    const char* orbitSource = orbit.source == Source::La2004     ? "la2004"
                              : orbit.source == Source::Boundary ? "la2004-boundary"
                                                                 : "prescribed";
    const auto& direction = input.grid.cellDirections.at(input.probedCell.gridCellIndex);
    auto volume =
        simulation::planet::describeVolume(input.materials, direction, input.probedCell.volumeDepthMeters, 0, 0, {});
    if (volume.is_null()) {
        return nullptr;
    }
    const auto& moon = input.skyObservation.moon;
    const auto& lunarPosition = input.astronomy.moon.earthCenteredPositionMeters;
    const GeologicalEon eon = classifyGeologicalEon(input.confirmedClock);
    const double progressFraction = computePlanetGenerationProgressFraction(input.confirmedClock);

    nlohmann::json state{
        {"scene", "planet_surface"},
        {"status", input.failed ? "failed" : input.computing ? "computing" : "ready"},
        {"worldRunIdentifier", input.worldRunIdentifier},
        {"snapshotRevision", input.snapshotRevision},
        {"acceptedTicks", input.acceptedTicks},
        {"completedTicks", input.completedTicks},
        {"pendingStepProgressFraction", input.pendingStepProgressFraction},
        {"seed", std::to_string(input.seed)},
        {"thermalBudget", simulation::planet::describeThermalBudget(input.thermalBudget)},
        {"cellCount", input.grid.totalCellCount},
        {"planetRadiusMeters", input.grid.planetRadiusMeters},
        {"outerRadiusMeters", input.grid.outerRadiusMeters},
        {"panelWidth", input.grid.panelWidth},
        {"totalSurfaceAreaSquareMeters", input.grid.totalSurfaceAreaSquareMeters},
        {"solarEnergyIntervalSeconds", input.solarEnergyIntervalSeconds},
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
            {"groundElevationMeters", input.playerGroundElevationMeters},
            {"altitudeMeters", input.playerAltitudeMeters},
        }},
        {"probedCell", {
            {"voxel", std::move(volume.at("voxel"))},
            {"materialProfile", std::move(volume.at("materialProfile"))},
            {"gridCellIndex", input.probedCell.gridCellIndex},
            {"gridTotalCellCount", input.probedCell.gridTotalCellCount},
            {"gridCellAreaSquareKilometers", input.probedCell.gridCellAreaSquareKilometers},
            {"gridCellVolumeCubicMeters", input.probedCell.gridCellVolumeCubicMeters},
            {"surfaceHeightMeters", input.probedCell.surfaceHeightMeters},
            {"volumeDepthMeters", input.probedCell.volumeDepthMeters},
            {"incidentSolarIrradianceWattsPerSquareMeter", input.probedCell.incidentSolarIrradianceWattsPerSquareMeter},
            {"incidentSolarEnergyJoulesPerSquareMeter", input.probedCell.incidentSolarEnergyJoulesPerSquareMeter},
            {"latitudeDegrees", input.probedCell.latitudeDegrees},
            {"longitudeDegrees", input.probedCell.longitudeDegrees},
        }},
        {"sun", {
            {"declinationRadians", planet.solarDeclinationRadians},
            {"distanceMeters", planet.sunDistanceMeters},
            {"referenceIrradianceWattsPerSquareMeter", planet.referenceSolarIrradianceWattsPerSquareMeter},
            {"irradianceWattsPerSquareMeter", simulation::astronomy::solarIrradianceAtDistance(
                planet.referenceSolarIrradianceWattsPerSquareMeter, planet.sunDistanceMeters)},
            {"orbitalEccentricity", orbit.eccentricity},
            {"axialObliquityRadians", orbit.axialObliquityRadians},
            {"earthPerihelionLongitudeRadians", orbit.perihelionLongitudeRadians},
            {"orbitSource", orbitSource},
            {"solarLongitudeRadians", planet.wrappedOrbitalLongitudeRadians},
            {"meanSolarDaySeconds", planet.solarDaySeconds},
            {"directionUnit", {
                planet.sunDirectionUnit.coordinateX,
                planet.sunDirectionUnit.coordinateY,
                planet.sunDirectionUnit.coordinateZ,
            }},
        }},
        {"moon", {
            {"earthCenteredPositionMeters", {
                lunarPosition.coordinateX,
                lunarPosition.coordinateY,
                lunarPosition.coordinateZ,
            }},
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
    };
    for (const auto* field : {"faults", "hydrostatics", "lava", "magma", "plates", "relief", "supportDurationSeconds",
                              "shellThicknessMeters", "silicateStrength"}) {
        if (auto reading = volume.find(field); reading != volume.end()) {
            state.at("probedCell")[field] = std::move(*reading);
        }
    }
    return state;
}

} // namespace derivean::application
