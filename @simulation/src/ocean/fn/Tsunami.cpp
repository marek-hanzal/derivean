#include "ocean/fn/Tsunami.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "seismology/fn/GeoEvents.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <queue>

namespace derivean::ocean {
namespace {

constexpr double Gravity = 9.81;
constexpr double HistorySeconds = 48.0 * 3600.0;
constexpr double TwoPi = 2.0 * std::numbers::pi;
constexpr double PulseNormalization = 8.0 / (3.0 * 1.7320508075688772);

double waterDepth(const planet::Planet& planet, int32_t cell) {
    if (!planet.ocean.oceanWet[size_t(cell)]) return 0.0;
    return std::max(0.0, planet.ocean.seaLevel - double(planet.topography.elevation[size_t(cell)]));
}

geometry::Vec3 incomingDirection(const grid::IcoGrid& grid, const TsunamiArrival& arrival, int32_t cell) {
    if (arrival.upstream < 0 || arrival.upstream == cell) return {};
    const geometry::Vec3 up = grid.centre[size_t(cell)], from = grid.centre[size_t(arrival.upstream)];
    return normalized(up * dot(from, up) - from);
}

TsunamiSignal signalAt(const sim::SphereWorld& world, const TsunamiSource& source, const TsunamiRoute& route,
                       geometry::Vec3 u, const grid::TriangleSample& triangle, double calendarSeconds) {
    const auto& planet = world.planet;
    const auto& grid = *planet.grid;
    double weight = 0.0, travel = 0.0, range = 0.0, depth = 0.0;
    geometry::Vec3 slowness{};
    for (size_t i = 0; i < triangle.v.size(); ++i) {
        const int32_t cell = triangle.v[i];
        const auto& a = route.arrival[size_t(cell)];
        if (a.upstream < 0 || triangle.w[i] <= 0.0) continue;
        const double h = waterDepth(planet, cell);
        const double c = std::sqrt(Gravity * std::max(1.0, h));
        const geometry::Vec3 delta = (u - grid.centre[size_t(cell)]) * geometry::PlanetRadius;
        const geometry::Vec3 dir = a.upstream == cell ? normalized(delta) : incomingDirection(grid, a, cell);
        const double along = dot(dir, delta);
        const double w = triangle.w[i];
        weight += w;
        travel += w * std::max(0.0, a.seconds + along / c);
        range += w * std::max(0.0, a.distance + along);
        depth += w * h;
        slowness = slowness + dir * (w / c);
    }
    if (weight <= 0.0) return {};
    travel /= weight;
    range /= weight;
    depth /= weight;
    slowness = (slowness - u * dot(slowness, u)) * (1.0 / weight);

    const double spreading = std::sqrt(source.radius / (source.radius + range));
    return {calendarSeconds - source.start - travel, source.period,
            source.amplitude * spreading * std::sqrt(std::sqrt(source.depth / std::max(1.0, depth))),
            std::max(1.0, depth), slowness};
}

TsunamiSource sourceFrom(const planet::Planet& planet, const seismology::GeoEvent& event, size_t route) {
    // Wells & Coppersmith (reverse rupture area) and scalar moment M0 = mu*A*slip.
    // Use an idealized 15-degree thrust and split the initial vertical slip into outgoing waves.
    // All source and propagation approximations are recorded in docs/credits/planet.md.
    const double area = 1.0e6 * core::exact::pow(10.0, -3.99 + 0.98 * event.magnitude);
    const double moment = core::exact::pow(10.0, 1.5 * event.magnitude + 9.1);
    const double depth = waterDepth(planet, event.cell);
    const double radius = std::sqrt(area / std::numbers::pi);
    const double amplitude = 0.5 * (moment / (30.0e9 * area)) * core::exact::sin(std::numbers::pi / 12.0);
    const double period = 2.0 * radius / std::sqrt(Gravity * std::max(1.0, depth));
    return {event.id, route, event.startSeconds, period, amplitude, depth, radius};
}

} // namespace

TsunamiRoute routeTsunami(const planet::Planet& planet, int32_t source) {
    TsunamiRoute route{.source = source, .arrival = {}};
    if (!planet.grid || source < 0 || source >= planet.grid->cells
        || planet.ocean.oceanWet.size() != size_t(planet.grid->cells)
        || planet.topography.elevation.size() != size_t(planet.grid->cells) || waterDepth(planet, source) <= 0.0) return route;
    const auto& grid = *planet.grid;
    route.arrival.resize(size_t(grid.cells), {std::numeric_limits<double>::infinity(), 0.0, -1});
    using Entry = std::pair<double, int32_t>;
    std::priority_queue<Entry, std::vector<Entry>, std::greater<>> pending;
    route.arrival[size_t(source)] = {0.0, 0.0, source};
    pending.emplace(0.0, source);
    while (!pending.empty()) {
        const auto [seconds, cell] = pending.top();
        pending.pop();
        const auto& head = route.arrival[size_t(cell)];
        if (seconds != head.seconds) continue;
        const double c0 = std::sqrt(Gravity * std::max(1.0, waterDepth(planet, cell)));
        for (uint8_t i = 0; i < grid.degree[size_t(cell)]; ++i) {
            const int32_t next = grid.neighbors[size_t(cell)][i];
            const double h1 = waterDepth(planet, next);
            if (h1 <= 0.0) continue;
            const double length = grid.edges[size_t(grid.cellEdges[size_t(cell)][i])].distance;
            const double c1 = std::sqrt(Gravity * std::max(1.0, h1));
            // Integral of ds/sqrt(g*h) along an edge with linearly varying depth.
            const double t = seconds + 2.0 * length / (c0 + c1);
            auto& nextArrival = route.arrival[size_t(next)];
            if (t >= nextArrival.seconds || t >= HistorySeconds) continue;
            nextArrival = {t, head.distance + length, cell};
            pending.emplace(t, next);
        }
    }
    return route;
}

void updateTsunamis(sim::SphereWorld& world, bool bathymetryChanged) {
    auto& state = world.tsunamis;
    if (!bathymetryChanged && state.initialized && world.instant.seconds < state.nextCatalogueCheck) return;
    if (bathymetryChanged) state.routes.clear();
    state.initialized = true;
    // Refresh against the exact next onset, including between arbitrary calendar jumps.
    const double now = world.instant.seconds;
    auto catalog = seismology::recentTsunamiSources(world.planet, world.geoSites, now + 60.0, HistorySeconds + 60.0);
    state.sources.clear();
    state.nextCatalogueCheck = now + 60.0;
    for (const auto& event : catalog) {
        if (event.startSeconds > now) {
            state.nextCatalogueCheck = std::min(state.nextCatalogueCheck, event.startSeconds);
            continue;
        }
        const double expiry = event.startSeconds + HistorySeconds;
        if (expiry <= now) continue;
        state.nextCatalogueCheck = std::min(state.nextCatalogueCheck, expiry);
        auto it = std::find_if(state.routes.begin(), state.routes.end(),
                               [&](const auto& route) { return route.source == event.cell; });
        const size_t route = size_t(it - state.routes.begin());
        if (it == state.routes.end()) state.routes.push_back(routeTsunami(world.planet, event.cell));
        if (!state.routes[route].arrival.empty()) state.sources.push_back(sourceFrom(world.planet, event, route));
    }
}

std::vector<TsunamiSignal> tsunamiSignals(const sim::SphereWorld& world, geometry::Vec3 unitDir,
                                          double calendarSeconds, double marginMeters) {
    std::vector<TsunamiSignal> signals;
    if (world.tsunamis.sources.empty() || !world.planet.grid) return signals;
    const geometry::Vec3 u = normalized(unitDir);
    const auto triangle = grid::locateTriangle(*world.planet.grid, u);
    for (const auto& source : world.tsunamis.sources) {
        const auto signal = signalAt(world, source, world.tsunamis.routes[source.route], u, triangle, calendarSeconds);
        const double margin = marginMeters * length(signal.slowness);
        if (signal.amplitude > 0.0 && signal.age > -margin && signal.age < signal.period + margin)
            signals.push_back(signal);
    }
    return signals;
}

TsunamiSample sampleTsunami(const sim::SphereWorld& world, geometry::Vec3 unitDir,
                            double depth, double calendarSeconds) {
    TsunamiSample sample{};
    if (depth <= 0.0) return sample;
    double envelope = 0.0;
    for (const auto& signal : tsunamiSignals(world, unitDir, calendarSeconds)) {
        const double q = signal.age / signal.period;
        if (q <= 0.0 || q >= 1.0) continue;
        // Green's law, capped before linear theory would leave no wet column.
        const double shoaling = std::sqrt(std::sqrt(signal.depth / std::max(0.1, depth)));
        const double amplitude = std::min(signal.amplitude * shoaling, 0.44 * depth) * PulseNormalization;
        const double s = core::exact::sin(0.5 * TwoPi * q);
        const double carrier = core::exact::sin(TwoPi * q);
        const double height = -amplitude * carrier * s * s;
        envelope += std::abs(height);
        sample.height += height;
        // Linear shallow-water continuity: u = eta*c/h, with local c = sqrt(g*h).
        sample.velocity = sample.velocity + normalized(signal.slowness) * (height * std::sqrt(Gravity / depth));
    }
    const double limit = 0.44 * depth;
    if (envelope > limit) {
        const double scale = limit / envelope;
        sample.height *= scale;
        sample.velocity = sample.velocity * scale;
    }
    return sample;
}

} // namespace derivean::ocean
