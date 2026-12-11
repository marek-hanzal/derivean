#include "planet-surface/fn/PublishPlanetCoolingSnapshot.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "planet-surface-astronomy/fn/KeepGlobeCameraOutsideMoon.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "tectonic-events/fn/ReadTectonicPlanetEvents.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <utility>
#include <vector>

namespace derivean::application {

namespace {

using namespace engine::surfaceExplorer;
using namespace simulation::time;
constexpr double planetSurfaceRadiusMeters = simulation::secularThermal::planetReferenceRadiusMeters;

bool planetaryReliefChanged(const std::optional<PlanetarySurfaceRelief>& previous,
                            const PlanetarySurfaceRelief& next) noexcept {
    if (!previous || previous->grid.get() != next.grid.get() ||
        previous->cellColumns.size() != next.cellColumns.size()) {
        return true;
    }
    for (std::size_t index = 0U; index < next.cellColumns.size(); ++index) {
        if (previous->cellColumns[index].topLayer != next.cellColumns[index].topLayer) {
            return true;
        }
    }
    return false;
}

} // namespace

simulation::secularThermal::SecularThermalPlanetState makeInitialPlanetSecularThermalState(std::uint64_t impactSeed) {
    simulation::secularThermal::SecularThermalConfiguration configuration{};
    configuration.impactSeed = impactSeed;
    configuration.subdivisionLevel = simulation::sphere::standardPlanetarySubdivisionLevel;
    return simulation::secularThermal::initializeSecularThermalPlanet(configuration);
}

engine::surfaceExplorer::PlanetarySurfaceRelief buildSecularPlanetarySurfaceRelief(
    const simulation::secularThermal::SecularThermalPlanetState& secularState) {
    std::vector<double> cellElevationsMeters;
    std::vector<double> cellTemperaturesKelvin;
    if (secularState.grid != nullptr) {
        const std::size_t cellCount = secularState.grid->totalCellCount;
        if (secularState.isostasy.cells.size() == cellCount) {
            cellElevationsMeters.resize(cellCount, 0.0);
            for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                cellElevationsMeters[cellIndex] = secularState.isostasy.cells[cellIndex].surfaceElevationMeters;
            }
        }
        if (secularState.cells.size() == cellCount) {
            cellTemperaturesKelvin.resize(cellCount, 0.0);
            for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                cellTemperaturesKelvin[cellIndex] = secularState.cells[cellIndex].surfaceTemperatureKelvin;
            }
        }
    }
    return buildPlanetarySurfaceRelief(secularState.grid, cellElevationsMeters, cellTemperaturesKelvin);
}

render::world::PlanetSurfaceMap buildActivePlanetSurfaceMap(PlanetSurfaceSessionState& session) {
    const std::uint64_t revision = session.nextSurfaceMapRevision++;
    auto targetGrid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        session.navigation.globeSubdivisionLevel, planetSurfaceRadiusMeters);
    return render::world::buildPlanetSurfaceMap(std::move(targetGrid), session.secularThermalState,
                                                session.navigation.mapMode, revision, session.worldRunIdentifier,
                                                session.snapshotRevision);
}

void publishPlanetOriginSummary(ui::DiagnosticHud& inspector,
                                const simulation::secularThermal::SecularThermalPlanetState& initialState) {
    double minimumTemperatureKelvin = 0.0;
    double maximumTemperatureKelvin = 0.0;
    if (!initialState.cells.empty()) {
        minimumTemperatureKelvin = initialState.cells.front().surfaceTemperatureKelvin;
        maximumTemperatureKelvin = initialState.cells.front().surfaceTemperatureKelvin;
        for (const auto& cell : initialState.cells) {
            minimumTemperatureKelvin = std::min(minimumTemperatureKelvin, cell.surfaceTemperatureKelvin);
            maximumTemperatureKelvin = std::max(maximumTemperatureKelvin, cell.surfaceTemperatureKelvin);
        }
    }
    inspector.publishPostImpactPlanetOrigin(initialState.configuration.impactSeed, minimumTemperatureKelvin,
                                            maximumTemperatureKelvin);
}

void preparePlanetCoolingSnapshot(PlanetSurfaceSessionState& session,
                                  simulation::secularThermal::SecularThermalPlanetState secularState,
                                  bool refreshPlanet) {
    const double previousGround =
        readSurfaceExplorerGroundElevationMeters(session.explorer, planetSurfaceRadiusMeters, &session.terrain);
    session.secularThermalState = std::move(secularState);
    auto nextRelief = buildSecularPlanetarySurfaceRelief(session.secularThermalState);
    const bool reliefChanged = planetaryReliefChanged(session.terrain.planetaryCells, nextRelief);
    session.terrain.planetaryCells = std::move(nextRelief);
    if (reliefChanged) {
        ++session.terrain.revision;
    }
    if (refreshPlanet) {
        session.surfaceMap = buildActivePlanetSurfaceMap(session);
    } else {
        session.surfaceMap.worldRunIdentifier = session.worldRunIdentifier;
        session.surfaceMap.snapshotRevision = session.snapshotRevision;
    }
    session.planetEvents =
        engine::planetEvent::readTectonicPlanetEvents(session.secularThermalState, &*session.terrain.planetaryCells);
    if (session.explorer.flying || session.explorer.altitudeMeters > 0.0) {
        const double ground =
            readSurfaceExplorerGroundElevationMeters(session.explorer, planetSurfaceRadiusMeters, &session.terrain);
        session.explorer.altitudeMeters = std::max(0.0, session.explorer.altitudeMeters + previousGround - ground);
        if (session.explorer.altitudeMeters == 0.0) {
            session.explorer.radialVelocityMetersPerSecond = 0.0;
        }
    }
}

void publishPlanetCoolingSnapshot(PlanetSurfaceSessionState& session,
                                  simulation::secularThermal::SecularThermalPlanetState secularState,
                                  bool refreshPlanet) {
    const auto revision = session.terrain.revision;
    preparePlanetCoolingSnapshot(session, std::move(secularState), refreshPlanet);
    if (refreshPlanet) {
        session.inspector->publishPlanetSize(planetSurfaceRadiusMeters);
    }
    if (session.terrain.revision != revision) {
        session.collision->invalidateTerrain();
        session.teleport->cancel();
    }
}

void synchronizePlanetAstronomy(PlanetSurfaceSessionState& session) {
    if (areSimulationClocksEqual(session.timeline.confirmedClock, session.astronomyClock)) {
        return;
    }
    const auto nextAstronomy =
        simulation::astronomy::evaluatePlanetSkyAstronomy(session.orbitConfiguration, session.timeline.confirmedClock);
    if (session.navigation.opened && !session.navigation.camera.orbitalFlatMapEnabled) {
        constexpr double revolutionRadians = 2.0 * std::numbers::pi;
        session.navigation.camera.orbitalAzimuthRadians = std::remainder(
            session.navigation.camera.orbitalAzimuthRadians + nextAstronomy.planet.wrappedSpinPhaseRadians -
                session.astronomy.planet.wrappedSpinPhaseRadians,
            revolutionRadians);
    }
    session.astronomy = nextAstronomy;
    session.astronomyClock = session.timeline.confirmedClock;
    if (session.navigation.opened) {
        keepGlobeCameraOutsideMoon(session.navigation.camera, session.astronomy.moon, planetSurfaceRadiusMeters);
    }
}

} // namespace derivean::application
