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

    auto physics = readPlanetSurfaceMcp(input.coolingReadings, input.activeImpactSeed, input.playerRegionIndex,
                                        input.playerGroundElevationMeters, input.playerAltitudeMeters,
                                        input.regionalRelief, input.radiusMeters);
    const auto calendar = readPlanetCalendarDate(input.confirmedClock);
    const auto& moon = input.skyObservation.moon;
    const GeologicalEon eon = classifyGeologicalEon(input.confirmedClock);
    const double progressFraction = computePlanetGenerationProgressFraction(input.confirmedClock);

    const auto secularThermalReadings = input.secularThermal != nullptr ? nlohmann::json{
        {"meanMantlePotentialTemperatureKelvin", input.secularThermal->meanMantlePotentialTemperatureKelvin},
        {"meanLowerMantlePotentialTemperatureKelvin", input.secularThermal->meanLowerMantlePotentialTemperatureKelvin},
        {"mantlePotentialTemperatureContrastKelvin", input.secularThermal->mantlePotentialTemperatureContrastKelvin},
        {"meanSurfaceTemperatureKelvin", input.secularThermal->meanSurfaceTemperatureKelvin},
        {"meanGeothermalHeatFluxWattsPerSquareMeter", input.secularThermal->meanGeothermalHeatFluxWattsPerSquareMeter},
        {"totalGeothermalPowerWatts", input.secularThermal->totalGeothermalPowerWatts},
        {"meanMantleMeltFraction", input.secularThermal->meanMantleMeltFraction},
        {"radiogenicPowerWatts", input.secularThermal->radiogenicPowerWatts},
        {"coreMantleBoundaryTemperatureKelvin", input.secularThermal->coreMantleBoundaryTemperatureKelvin},
        {"coreMantleBoundaryTotalPowerWatts", input.secularThermal->coreMantleBoundaryTotalPowerWatts},
        {"innerCoreRadiusMeters", input.secularThermal->innerCoreRadiusMeters},
        {"solarConstantWattsPerSquareMeter", input.secularThermal->solarConstantWattsPerSquareMeter},
        {"rootMeanSquareMantleSpeedMetersPerSecond", input.secularThermal->rootMeanSquareMantleSpeedMetersPerSecond},
        {"maximumMantleSpeedMetersPerSecond", input.secularThermal->maximumMantleSpeedMetersPerSecond},
        {"maximumMantleUpwellingVelocityMetersPerSecond",
            input.secularThermal->maximumMantleUpwellingVelocityMetersPerSecond},
        {"maximumMantleDownwellingVelocityMetersPerSecond",
            input.secularThermal->maximumMantleDownwellingVelocityMetersPerSecond},
        {"upwellingAreaFraction", input.secularThermal->upwellingAreaFraction},
        {"activePlumeCount", input.secularThermal->activePlumeCount},
        {"relativeEnergyBalanceResidual", input.secularThermal->relativeEnergyBalanceResidual},
        {"lastSubstepEnergyResidualJoules", input.secularThermal->lastSubstepEnergyResidualJoules},
        {"lastSubstepRelativeEnergyResidual", input.secularThermal->lastSubstepRelativeEnergyResidual},
        {"maximumSubstepAbsoluteEnergyResidualJoules",
            input.secularThermal->maximumSubstepAbsoluteEnergyResidualJoules},
        {"maximumSubstepRelativeEnergyResidual", input.secularThermal->maximumSubstepRelativeEnergyResidual},
        {"accumulatedAbsoluteSubstepEnergyResidualJoules",
            input.secularThermal->accumulatedAbsoluteSubstepEnergyResidualJoules},
        {"accumulatedAbsoluteRelativeEnergyResidual",
            input.secularThermal->accumulatedAbsoluteRelativeEnergyResidual},
        {"allSubstepsWithinEnergyTolerance", input.secularThermal->allSubstepsWithinEnergyTolerance},
        {"energyBalanceWithinTolerance", input.secularThermal->energyBalanceWithinTolerance},
        {"isMagmaOceanLockedUp", input.secularThermal->isMagmaOceanLockedUp},
        {"magmaOceanLockupAgeYears", input.secularThermal->magmaOceanLockupAgeYears
            ? nlohmann::json(*input.secularThermal->magmaOceanLockupAgeYears) : nlohmann::json(nullptr)},
        {"innerCoreNucleationAgeYears", input.secularThermal->innerCoreNucleationAgeYears
            ? nlohmann::json(*input.secularThermal->innerCoreNucleationAgeYears) : nlohmann::json(nullptr)},
        {"probedSecularCellIndex", input.secularThermal->probedSecularCellIndex
            ? nlohmann::json(*input.secularThermal->probedSecularCellIndex) : nlohmann::json(nullptr)},
        {"secularTotalCellCount", input.secularThermal->secularTotalCellCount},
        {"probedMantlePotentialTemperatureKelvin", input.secularThermal->probedMantlePotentialTemperatureKelvin},
        {"probedLowerMantlePotentialTemperatureKelvin",
            input.secularThermal->probedLowerMantlePotentialTemperatureKelvin},
        {"probedGeothermalHeatFluxWattsPerSquareMeter", input.secularThermal->probedGeothermalHeatFluxWattsPerSquareMeter},
        {"probedMantleMeltFraction", input.secularThermal->probedMantleMeltFraction},
        {"probedThermalLithosphereThicknessMeters", input.secularThermal->probedThermalLithosphereThicknessMeters},
        {"probedMantleDynamicViscosityPascalSeconds", input.secularThermal->probedMantleDynamicViscosityPascalSeconds},
        {"probedMantleHorizontalSpeedMetersPerSecond", input.secularThermal->probedMantleHorizontalSpeedMetersPerSecond},
        {"probedMantleUpwellingVelocityMetersPerSecond",
            input.secularThermal->probedMantleUpwellingVelocityMetersPerSecond},
        {"tectonicPlates", {
            {"activePlateCount", input.secularThermal->activePlateCount},
            {"rootMeanSquarePlateSpeedMetersPerSecond",
                input.secularThermal->rootMeanSquarePlateSpeedMetersPerSecond},
            {"maximumPlateSpeedMetersPerSecond", input.secularThermal->maximumPlateSpeedMetersPerSecond},
            {"netLithosphereRotationRadiansPerSecond", input.secularThermal->netLithosphereRotationRadiansPerSecond},
            {"divergentBoundaryLengthMeters", input.secularThermal->divergentBoundaryLengthMeters},
            {"convergentBoundaryLengthMeters", input.secularThermal->convergentBoundaryLengthMeters},
            {"transformBoundaryLengthMeters", input.secularThermal->transformBoundaryLengthMeters},
            {"meanLithosphereStressPascals", input.secularThermal->meanLithosphereStressPascals},
            {"maximumLithosphereStressPascals", input.secularThermal->maximumLithosphereStressPascals},
            {"meanLithosphereDamage", input.secularThermal->meanLithosphereDamage},
            {"rupturedEdgeFraction", input.secularThermal->rupturedEdgeFraction},
            {"plateTectonicsOnsetAgeYears", input.secularThermal->plateTectonicsOnsetAgeYears
                ? nlohmann::json(*input.secularThermal->plateTectonicsOnsetAgeYears) : nlohmann::json(nullptr)},
            {"probedPlateIdentifier", input.secularThermal->probedPlateIdentifier},
            {"probedPlateSpeedMetersPerSecond", input.secularThermal->probedPlateSpeedMetersPerSecond},
            {"probedLithosphereStressPascals", input.secularThermal->probedLithosphereStressPascals},
            {"probedLithosphereYieldStrengthPascals", input.secularThermal->probedLithosphereYieldStrengthPascals},
            {"probedLithosphereDamage", input.secularThermal->probedLithosphereDamage},
        }},
    } : nlohmann::json(nullptr);

    return nlohmann::json{
        {"scene", "planet_surface"},
        {"status", input.failed ? "failed" : input.computing ? "computing" : "ready"},
        {"worldRunIdentifier", input.worldRunIdentifier},
        {"snapshotRevision", input.snapshotRevision},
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
        {"secularThermal", secularThermalReadings},
        {"physics", std::move(physics)},
    };
}

} // namespace derivean::application
