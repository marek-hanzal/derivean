#include "planet/fn/SurfaceContext.hpp"
#include "geometry/constant/Sphere.hpp"
#include "seismology/fn/GeoEvents.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "planet/type/World.hpp"
#include "tsunami/fn/Tsunami.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>

namespace {

using namespace derivean;
using namespace derivean::planet;

void expect(bool condition, const char* message) {
    if (condition) return;
    std::cerr << "[Tsunami] " << message << '\n';
    std::exit(1);
}

World basin() {
    World world;
    auto& planet = world.planet;
    planet.seed = 42;
    planet.ocean.surfaceWater = 1.0;
    planet.tectonics.nucleated = true;
    planet.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(5));
    const size_t cells = size_t(planet.grid->cells);
    planet.topography.elevation.assign(cells, -4000.0f);
    planet.ocean.oceanWet.assign(cells, 1);
    planet.lid.divergence.resize(cells);
    planet.lid.strainRate.resize(cells);
    planet.crust.basement.resize(cells);
    return world;
}

void refreshWorldTsunamis(World& world, bool bathymetryChanged = false) {
    const double now = world.instant.seconds;
    if (!tsunami::tsunamiCatalogueDue(world.tsunamis, now, bathymetryChanged)) return;
    const auto catalog = seismology::recentTsunamiSources((world.planet).seed, world.geoSites,
        now + tsunami::TsunamiCatalogueStepSeconds,
        tsunami::TsunamiHistorySeconds + tsunami::TsunamiCatalogueStepSeconds);
    std::vector<tsunami::TsunamiEvent> events;
    events.reserve(catalog.size());
    for (const auto& ev : catalog) events.push_back({ev.id, ev.startSeconds, ev.magnitude, ev.cell});
    tsunami::updateTsunamis(world.tsunamis, world.planet.grid.get(), world.planet.ocean,
                            world.planet.topography.elevation, now, events, bathymetryChanged);
}

void wetRoutesAndSources() {
    auto world = basin();
    auto& planet = world.planet;
    const auto& grid = *planet.grid;
    const int32_t source = 0, next = grid.neighbors[0][0];
    const double length = grid.edges[size_t(grid.cellEdges[0][0])].distance;
    const auto deep = tsunami::routeTsunami(planet.grid.get(), planet.ocean, planet.topography.elevation, source);
    expect(std::abs(deep.arrival[size_t(next)].seconds - length / std::sqrt(9.81 * 4000.0)) < 1e-9,
           "Uniform 4000-m water must give the shallow-water travel time, including in the near field");
    world.tsunamis.routes.push_back(deep);
    world.tsunamis.sources.push_back({1, 0, 0.0, 300.0, 1.0, 4000.0, 25000.0});
    const geometry::Vec3 origin = grid.centre[0], neighbor = grid.centre[size_t(next)];
    const geometry::Vec3 bearing = normalized(neighbor - origin * dot(origin, neighbor));
    const double angle = 100000.0 / geometry::PlanetRadius;
    const auto nearField = origin * std::cos(angle) + bearing * std::sin(angle);
    const double nearTime = 100000.0 / std::sqrt(9.81 * 4000.0);
    expect(tsunami::sampleTsunami(world.tsunamis, planet.grid.get(), planet.ocean, planet.topography.elevation, nearField, 4000.0, 0.0).height == 0.0,
           "100 km cannot be reached at the time of rupture");
    const auto signals = tsunami::tsunamiSignals(world.tsunamis, planet.grid.get(), planet.ocean, planet.topography.elevation, nearField, nearTime + 100.0);
    expect(signals.size() == 1 && std::abs(signals[0].age - 100.0) < 1.0,
           "The 100-km point sees the deep-water arrival at about 505 seconds");

    planet.topography.elevation[size_t(next)] = -10.0f;
    const auto shelf = tsunami::routeTsunami(planet.grid.get(), planet.ocean, planet.topography.elevation, source);
    expect(std::abs(shelf.arrival[size_t(next)].seconds
                    - 2.0 * length / (std::sqrt(9.81 * 4000.0) + std::sqrt(9.81 * 10.0))) < 1e-9,
           "An abrupt change of depth along an edge changes its integrated travel time");
    for (int k = 0; k < grid.degree[0]; ++k) planet.ocean.oceanWet[size_t(grid.neighbors[0][k])] = 0;
    expect(tsunami::routeTsunami(planet.grid.get(), planet.ocean, planet.topography.elevation, source).arrival[size_t(next)].upstream == -1,
           "A route must never cross land even immediately adjacent to the source");

    planet.ocean.oceanWet[0] = 0;
    planet.ocean.oceanWet[size_t(next)] = 1;
    planet.topography.elevation[0] = 2500.0f;
    planet.lid.strainRate[0] = 1e-9f;
    auto sites = planet::extractWorldGeoSites(planet);
    expect(sites.size() == 1 && !sites.front().submarine && !sites.front().thrust,
           "Dry strain next to a wet cell does not make a tsunami source");
    planet.ocean.oceanWet[0] = 1;
    planet.topography.elevation[0] = -4000.0f;
    sites = planet::extractWorldGeoSites(planet);
    expect(sites.size() == 1 && sites.front().submarine && !sites.front().thrust,
           "A wet transform-like site is not a thrust tsunami source");
    planet.lid.divergence[0] = -1e-9f;
    sites = planet::extractWorldGeoSites(planet);
    expect(sites.size() == 1 && sites.front().submarine && sites.front().thrust,
           "Submerged convergence selects a thrust source");
}

void calendarAndPulse() {
    auto world = basin();
    const auto& grid = *world.planet.grid;
    world.geoSites = {{.unitDir = grid.centre[0], .cell = 0, .submarine = true, .activity = 0.7, .thrust = true}};
    seismology::GeoEvent quake{};
    for (double time = 0.0; quake.magnitude == 0.0 && time < 20.0 * 365.0 * 86400.0; time += 21600.0) {
        for (const auto& candidate : seismology::recentTsunamiSources((world.planet).seed, world.geoSites, time, 21600.0)) {
            if (candidate.magnitude >= 7.6 && candidate.magnitude <= 8.0) {
                quake = candidate;
                break;
            }
        }
    }
    expect(quake.magnitude > 0.0, "Deterministic catalogue fixture must produce a large earthquake");
    world.instant.seconds = quake.startSeconds + quake.durationSec + 1.0;
    expect(planet::activeWorldGeoEvents(world.planet, world.geoSites, world.instant.seconds).empty(),
           "The earthquake marker must have expired in the selected fixture");
    refreshWorldTsunamis(world);
    const auto source = std::find_if(world.tsunamis.sources.begin(), world.tsunamis.sources.end(),
                                     [&](auto& s) { return s.id == quake.id; });
    expect(source != world.tsunamis.sources.end(), "The wave remains alive after earthquake expiry");
    const auto& route = world.tsunamis.routes[source->route];
    int32_t receiver = -1;
    for (int32_t i = 0; i < grid.cells; ++i) {
        if (std::abs(route.arrival[size_t(i)].seconds - 14500.0) < 20.0) { receiver = i; break; }
    }
    expect(receiver >= 0, "Route must reach a distant receiver at about four hours");
    const auto u = grid.centre[size_t(receiver)];
    const double arrival = source->start + route.arrival[size_t(receiver)].seconds;
    const double period = source->period;
    const auto sample = [](const World& w, geometry::Vec3 dir, double depth, double sec) {
        return tsunami::sampleTsunami(w.tsunamis, w.planet.grid.get(), w.planet.ocean,
                                      w.planet.topography.elevation, dir, depth, sec);
    };
    world.instant.seconds = arrival - 1.0;
    expect(sample(world, u, 10.0, world.instant.seconds).height == 0.0, "The wave cannot act before wet-path arrival");
    world.instant.seconds = arrival + period / 3.0;
    const auto trough = sample(world, u, 10.0, world.instant.seconds);
    world.instant.seconds = arrival + period * 2.0 / 3.0;
    const auto crest = sample(world, u, 10.0, world.instant.seconds);
    expect(trough.height < 0.0 && crest.height > 0.0 && std::abs(trough.height + crest.height) < 1e-9,
           "The packet has an equal leading trough and following crest");
    expect(std::abs(length(crest.velocity) * 10.0 / crest.height - std::sqrt(9.81 * 10.0)) < 1e-8,
           "Depth-averaged water velocity satisfies linear shallow-water continuity at 10 m");
    auto jumped = basin();
    jumped.geoSites = world.geoSites;
    jumped.instant.seconds = world.instant.seconds;
    refreshWorldTsunamis(jumped);
    refreshWorldTsunamis(world);
    expect(sample(jumped, u, 10.0, jumped.instant.seconds).height == sample(world, u, 10.0, world.instant.seconds).height,
           "A headless calendar jump and an already-running world produce the same incident wave");
    world.instant.seconds += period;
    expect(sample(world, u, 10.0, world.instant.seconds).height == 0.0, "Visiting after passage cannot replay the wave");
}

} // namespace

void testTsunami() {
    wetRoutesAndSources();
    calendarAndPulse();
    std::cout << "PASS [Tsunami] source gate, wet-path celerity, separate lifetime, signed pulse, clock invariance\n";
}
