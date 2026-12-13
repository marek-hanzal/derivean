#include "planet-surface-mcp/fn/BuildPlanetMcpState.hpp"
#include "planet-probe/fn/DescribeAtmosphere.hpp"
#include "planet-probe/fn/DescribeChemistry.hpp"
#include "planet-probe/fn/DescribeTransfers.hpp"
#include "planet-probe/fn/DescribeVoxel.hpp"

#include "eclipse-hud/constant/EclipseNames.hpp"
#include "lunar-hud/constant/LunarPhaseNames.hpp"
#include "material-mcp/fn/BuildMaterialReadings.hpp"
#include "material-mcp/fn/BuildPreImpactReadings.hpp"
#include "planet-calendar/fn/ReadPlanetCalendarDate.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-chronology/fn/ClassifyGeologicalEon.hpp"
#include "planet-probe/fn/DescribeMaterial.hpp"
#include "planet-session/fn/PlanetSessionStageName.hpp"
#include "solar-orbit/fn/SolarIrradiance.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <nlohmann/json.hpp>

#include <limits>
#include <numeric>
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
    const auto& liquidCore = input.materials.liquidCore;
    const auto& atmosphere = input.materials.atmosphere;
    const auto& magmaOcean = input.materials.magmaOcean;
    const auto volumeSample = world::sampleVolume(input.grid, input.materials.inventory->partition,
                                                  input.grid.cellDirections.at(input.probedCell.gridCellIndex),
                                                  input.probedCell.volumeDepthMeters);
    const auto probe = world::probeCube(input.grid, input.grid.cellDirections.at(input.probedCell.gridCellIndex),
                                        input.probedCell.volumeDepthMeters);
    auto materialProfile =
        volumeSample ? simulation::planet::describeMaterial(input.materials, volumeSample->address, probe.centerMeters)
                     : nlohmann::json(nullptr);
    const auto& probedMagma = magmaOcean.cells[input.probedCell.gridCellIndex];
    const auto& moon = input.skyObservation.moon;
    const auto& lunarPosition = input.astronomy.moon.earthCenteredPositionMeters;
    const GeologicalEon eon = classifyGeologicalEon(input.confirmedClock);
    const double progressFraction = computePlanetGenerationProgressFraction(input.confirmedClock);

    return nlohmann::json{
        {"scene", "planet_surface"},
        {"status", input.failed ? "failed" : input.computing ? "computing" : "ready"},
        {"worldRunIdentifier", input.worldRunIdentifier},
        {"snapshotRevision", input.snapshotRevision},
        {"acceptedTicks", input.acceptedTicks},
        {"completedTicks", input.completedTicks},
        {"chemistry", simulation::planet::describeChemistry(input.materials)},
        {"materialTransfers", simulation::planet::describeLatestTransfers(*input.materials.inventory)},
        {"pendingStepProgressFraction", input.pendingStepProgressFraction},
        {"seed", std::to_string(input.seed)},
        {"cellCount", input.grid.totalCellCount},
        {"planetRadiusMeters", input.grid.planetRadiusMeters},
        {"outerRadiusMeters", input.grid.outerRadiusMeters},
        {"panelWidth", input.grid.panelWidth},
        {"totalSurfaceAreaSquareMeters", input.grid.totalSurfaceAreaSquareMeters},
        {"solarEnergyIntervalSeconds", input.solarEnergyIntervalSeconds},
        {"preImpact", buildPreImpactReadings(input.materials.preImpact)},
        {"impact", buildImpactReadings(input.materials.impactBudget)},
        {"liquidCore", {
            {"initialStateOnly", true},
            {"radiusMeters", liquidCore.radiusMeters},
            {"boundaryTemperatureKelvin", liquidCore.boundaryTemperatureKelvin},
            {"boundaryPressurePascals", liquidCore.boundaryPressurePascals},
            {"massKilograms", std::accumulate(liquidCore.elements.begin(), liquidCore.elements.end(), 0.0)},
            {"elementMassesKilograms", buildElementMassReadings(liquidCore.elements)},
        }},
        {"atmosphere", simulation::planet::describeAtmosphere(atmosphere)},
        {"magmaOcean", {
            {"thermalBasis", "impact-heating-and-surface-exchange"},
            {"initialStateOnly", !magmaOcean.evolved && input.materials.inventory->history.empty()},
            {"layerCount", magmaOcean.layers.size()},
            {"upperLayerDepthMeters", magmaOcean.upperLayerDepthMeters},
            {"elementMassesKilograms", buildElementMassReadings(magmaOcean.elements)},
            {"silicateMassKilograms", magmaOcean.silicateMassKilograms},
            {"internalEnergyJoules", magmaOcean.internalEnergyJoules},
            {"internalEnergyReference", "Dry silicate solidus at 0 Pa plus dissolved formation offset at 298.15 K"},
            {"potentialEnthalpyJoules", magmaOcean.potentialEnthalpyJoules},
            {"assemblyReferenceChangeJoules", magmaOcean.assemblyReferenceChangeJoules},
            {"mechanicalChangeJoules", magmaOcean.mechanicalChangeJoules},
            {"gasBoundaryWorkJoules", magmaOcean.gasBoundaryWorkJoules},
            {"meanPotentialTemperatureKelvin", magmaOcean.meanPotentialTemperatureKelvin},
        }},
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
            {"voxel", simulation::planet::describeVoxel(*input.materials.inventory, input.materials.inventory->partition, probe)},
            {"gridCellIndex", input.probedCell.gridCellIndex},
            {"gridTotalCellCount", input.probedCell.gridTotalCellCount},
            {"gridCellAreaSquareKilometers", input.probedCell.gridCellAreaSquareKilometers},
            {"gridCellVolumeCubicMeters", input.probedCell.gridCellVolumeCubicMeters},
            {"volumeDepthMeters", input.probedCell.volumeDepthMeters},
            {"surfaceDisplacementMeters", input.probedCell.surfaceDisplacementMeters},
            {"materialProfile", std::move(materialProfile)},
            {"atmosphereColumn", simulation::planet::describeAtmosphereColumn(
                atmosphere.columns.at(input.probedCell.gridCellIndex),
                input.grid.cellAreasSquareMeters.at(input.probedCell.gridCellIndex))},
            {"contactTemperatureKelvin", input.probedCell.contactTemperatureKelvin},
            {"silicateVaporKilogramsPerSquareMeter", input.probedCell.silicateVaporKilogramsPerSquareMeter},
            {"incidentSolarIrradianceWattsPerSquareMeter", input.probedCell.incidentSolarIrradianceWattsPerSquareMeter},
            {"incidentSolarEnergyJoulesPerSquareMeter", input.probedCell.incidentSolarEnergyJoulesPerSquareMeter},
            {"silicateMassKilograms", input.probedCell.silicateMassKilograms},
            {"elementMassesKilograms", buildElementMassReadings(probedMagma.elements)},
            {"upperLayerBuoyancyMetersPerSecondSquared", probedMagma.upperLayerBuoyancyMetersPerSecondSquared},
            {"internalEnergyJoules", input.probedCell.internalEnergyJoules},
            {"potentialEnthalpyJoules", probedMagma.potentialEnthalpyJoules},
            {"potentialTemperatureKelvin", input.probedCell.potentialTemperatureKelvin},
            {"meltFraction", input.probedCell.meltFraction},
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
}

} // namespace derivean::application
