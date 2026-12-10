#include "planet-surface/fn/PublishPlanetCoolingSnapshot.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "planet-conservation/fn/ComputePlanetConservationLedger.hpp"
#include "planet-surface-astronomy/fn/KeepGlobeCameraOutsideMoon.hpp"
#include "planet-surface-map/fn/AttachSecularThermalLayers.hpp"
#include "planet-surface-map/fn/BuildProjectedPlanetSurfaceMap.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "regional-lid-events/fn/ReadRegionalLidEvents.hpp"
#include "regional-surface-relief/fn/BuildRegionalSurfaceRelief.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <utility>

namespace derivean::application {

namespace {

using namespace engine::surfaceExplorer;
using namespace simulation::time;
constexpr double planetSurfaceRadiusMeters = simulation::postImpact::surfaceRadiusMeters;

} // namespace

simulation::secularThermal::SecularThermalPlanetState makeInitialPlanetSecularThermalState(std::uint64_t impactSeed) {
    simulation::secularThermal::SecularThermalConfiguration configuration{};
    configuration.impactSeed = impactSeed;
    configuration.subdivisionLevel = simulation::sphere::standardPlanetarySubdivisionLevel;
    return simulation::secularThermal::initializeSecularThermalPlanet(configuration);
}

render::world::PlanetSurfaceMap buildActivePlanetSurfaceMap(
    PlanetSurfaceSessionState& session, const simulation::postImpact::PostImpactPlanetCooling& readings,
    const RegionalSurfaceRelief& regionalRelief) {
    const std::uint64_t revision = session.nextSurfaceMapRevision++;
    auto targetGrid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        session.navigation.globeSubdivisionLevel, planetSurfaceRadiusMeters);
    auto builtMap =
        render::world::buildProjectedPlanetSurfaceMap(std::move(targetGrid), readings, regionalRelief, revision, false);
    builtMap.worldRunIdentifier = session.worldRunIdentifier;
    builtMap.snapshotRevision = session.snapshotRevision;
    render::world::attachSecularThermalLayers(session.secularThermalState, session.navigation.mapMode, builtMap);
    return builtMap;
}

void publishPlanetCoolingSnapshot(PlanetSurfaceSessionState& session,
                                  const simulation::postImpact::PostImpactPlanetCooling& readings, bool refreshPlanet) {
    const double previousGround =
        readSurfaceExplorerGroundElevationMeters(session.explorer, planetSurfaceRadiusMeters, &session.terrain);
    session.coolingReadings = readings;
    session.conservationLedger = simulation::planetConservation::computePlanetConservationLedger(
        session.coolingReadings, simulation::postImpact::postImpactPlanetGrid());
    session.terrain.regions = buildRegionalSurfaceRelief(session.coolingReadings, planetSurfaceRadiusMeters);
    if (refreshPlanet) {
        session.surfaceMap = buildActivePlanetSurfaceMap(session, readings, *session.terrain.regions);
        session.inspector->publishPlanetSize(readings);
    } else {
        session.surfaceMap.worldRunIdentifier = session.worldRunIdentifier;
        session.surfaceMap.snapshotRevision = session.snapshotRevision;
    }
    session.planetEvents =
        engine::planetEvent::readRegionalLidEvents(readings, *session.terrain.regions, planetSurfaceRadiusMeters);
    session.collision->invalidateTerrain();
    if (session.explorer.flying || session.explorer.altitudeMeters > 0.0) {
        const double ground =
            readSurfaceExplorerGroundElevationMeters(session.explorer, planetSurfaceRadiusMeters, &session.terrain);
        session.explorer.altitudeMeters = std::max(0.0, session.explorer.altitudeMeters + previousGround - ground);
        if (session.explorer.altitudeMeters == 0.0) {
            session.explorer.radialVelocityMetersPerSecond = 0.0;
        }
    }
}

void synchronizePlanetAstronomy(PlanetSurfaceSessionState& session) {
    if (areSimulationClocksEqual(session.confirmedClock, session.astronomyClock)) {
        return;
    }
    const auto nextAstronomy =
        simulation::astronomy::evaluatePlanetSkyAstronomy(session.orbitConfiguration, session.confirmedClock);
    if (session.navigation.opened && !session.navigation.camera.orbitalFlatMapEnabled) {
        constexpr double revolutionRadians = 2.0 * std::numbers::pi;
        session.navigation.camera.orbitalAzimuthRadians = static_cast<float>(std::remainder(
            session.navigation.camera.orbitalAzimuthRadians + nextAstronomy.planet.wrappedSpinPhaseRadians -
                session.astronomy.planet.wrappedSpinPhaseRadians,
            revolutionRadians));
    }
    session.astronomy = nextAstronomy;
    session.astronomyClock = session.confirmedClock;
    if (session.navigation.opened) {
        keepGlobeCameraOutsideMoon(session.navigation.camera, session.astronomy.moon, planetSurfaceRadiusMeters);
    }
}

} // namespace derivean::application
