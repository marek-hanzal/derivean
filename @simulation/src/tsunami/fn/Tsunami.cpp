#include "tsunami/fn/Tsunami.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <queue>

namespace derivean::tsunami {
namespace {

constexpr double Gravity = 9.81;
constexpr double TwoPi = 2.0 * std::numbers::pi;
constexpr double PulseNormalization = 8.0 / (3.0 * 1.7320508075688772);

struct RouteSample {
    bool reachable{};
    double travelSeconds{};
    double pathDistanceM{};
    double depthM{};
    geometry::Vec3 slowness{};
};

double waterDepth(const ocean::OceanState& ocean, std::span<const float> elevation, int32_t cell) {
    if (!ocean.oceanWet[size_t(cell)]) return 0.0;
    return std::max(0.0, ocean.seaLevel - double(elevation[size_t(cell)]));
}

geometry::Vec3 incomingDirection(const grid::IcoGrid& grid, const TsunamiArrival& arrival, int32_t cell) {
    if (arrival.upstream < 0 || arrival.upstream == cell) return {};
    const geometry::Vec3 up = grid.centre[size_t(cell)], from = grid.centre[size_t(arrival.upstream)];
    return normalized(up * dot(from, up) - from);
}

RouteSample sampleRouteAt(const grid::IcoGrid& grid, const ocean::OceanState& ocean,
                          std::span<const float> elevation, const TsunamiRoute& route,
                          geometry::Vec3 u, const grid::TriangleSample& triangle) {
    if (route.arrival.size() != size_t(grid.cells)) return {};
    double weight = 0.0, travel = 0.0, range = 0.0, depth = 0.0;
    geometry::Vec3 slowness{};
    for (size_t i = 0; i < triangle.v.size(); ++i) {
        const int32_t cell = triangle.v[i];
        if (cell < 0 || cell >= grid.cells) continue;
        const auto& a = route.arrival[size_t(cell)];
        if (a.upstream < 0 || triangle.w[i] <= 0.0) continue;
        const double h = waterDepth(ocean, elevation, cell);
        if (h <= 0.0) continue;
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
    const double invW = 1.0 / weight;
    return {true, travel * invW, range * invW, depth * invW, (slowness - u * dot(slowness, u)) * invW};
}

TsunamiSignal signalAt(const grid::IcoGrid& grid, const ocean::OceanState& ocean, std::span<const float> elevation,
                       const TsunamiSource& source, const TsunamiRoute& route,
                       geometry::Vec3 u, const grid::TriangleSample& triangle, double calendarSeconds) {
    const RouteSample s = sampleRouteAt(grid, ocean, elevation, route, u, triangle);
    if (!s.reachable) return {};
    const double spreading = std::sqrt(source.radius / (source.radius + s.pathDistanceM));
    return {calendarSeconds - source.start - s.travelSeconds, source.period,
            source.amplitude * spreading * std::sqrt(std::sqrt(source.depth / std::max(1.0, s.depthM))),
            std::max(1.0, s.depthM), s.slowness};
}

TsunamiRoute routeTsunamiInternal(const grid::IcoGrid* gridPtr, const ocean::OceanState& ocean,
                                  std::span<const float> elevation, int32_t source,
                                  const std::array<int32_t, 3>* stopCells) {
    TsunamiRoute route{.source = source, .arrival = {}};
    if (!gridPtr || source < 0 || source >= gridPtr->cells || ocean.oceanWet.size() != size_t(gridPtr->cells)
        || elevation.size() != size_t(gridPtr->cells) || waterDepth(ocean, elevation, source) <= 0.0) return route;
    const auto& grid = *gridPtr;
    int remainingStops = 0;
    std::array<int32_t, 3> targets{-1, -1, -1};
    if (stopCells) {
        for (int32_t c : *stopCells) {
            if (c >= 0 && c < grid.cells && waterDepth(ocean, elevation, c) > 0.0
                && std::find(targets.begin(), targets.begin() + remainingStops, c) == targets.begin() + remainingStops)
                targets[size_t(remainingStops++)] = c;
        }
        if (remainingStops == 0) return route;
    }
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
        if (stopCells) {
            for (int k = 0; k < remainingStops; ++k)
                if (targets[size_t(k)] == cell) { targets[size_t(k)] = targets[size_t(--remainingStops)]; break; }
            if (remainingStops == 0) break;
        }
        const double c0 = std::sqrt(Gravity * std::max(1.0, waterDepth(ocean, elevation, cell)));
        for (uint8_t i = 0; i < grid.degree[size_t(cell)]; ++i) {
            const int32_t next = grid.neighbors[size_t(cell)][i];
            const double h1 = waterDepth(ocean, elevation, next);
            if (h1 <= 0.0) continue;
            const double length = grid.edges[size_t(grid.cellEdges[size_t(cell)][i])].distance;
            const double c1 = std::sqrt(Gravity * std::max(1.0, h1));
            // Integral of ds/sqrt(g*h) along an edge with linearly varying depth (NOAA shallow-water c = sqrt(g*h)).
            const double t = seconds + 2.0 * length / (c0 + c1);
            auto& nextArrival = route.arrival[size_t(next)];
            if (t >= nextArrival.seconds || t >= TsunamiHistorySeconds) continue;
            nextArrival = {t, head.distance + length, cell};
            pending.emplace(t, next);
        }
    }
    return route;
}

TsunamiSource sourceFrom(const ocean::OceanState& ocean, std::span<const float> elevation,
                         const TsunamiEvent& event, size_t route) {
    // Wells & Coppersmith (reverse rupture area) and scalar moment M0 = mu*A*slip.
    // Use an idealized 15-degree thrust and split the initial vertical slip into outgoing waves.
    // All source and propagation approximations are recorded in docs/credits/planet.md.
    const double area = 1.0e6 * core::exact::pow(10.0, -3.99 + 0.98 * event.magnitude);
    const double moment = core::exact::pow(10.0, 1.5 * event.magnitude + 9.1);
    const double depth = waterDepth(ocean, elevation, event.cell);
    const double radius = std::sqrt(area / std::numbers::pi);
    const double amplitude = 0.5 * (moment / (30.0e9 * area)) * core::exact::sin(std::numbers::pi / 12.0);
    const double period = 2.0 * radius / std::sqrt(Gravity * std::max(1.0, depth));
    return {event.id, route, event.startSeconds, period, amplitude, depth, radius};
}

} // namespace

TsunamiRoute routeTsunami(const grid::IcoGrid* gridPtr, const ocean::OceanState& ocean,
                          std::span<const float> elevation, int32_t source) {
    return routeTsunamiInternal(gridPtr, ocean, elevation, source, nullptr);
}

TsunamiPropagation queryTsunamiPropagation(const TsunamiRoute& route, const grid::IcoGrid* grid,
                                           const ocean::OceanState& ocean, std::span<const float> elevation,
                                           geometry::Vec3 observerUnitDir) {
    if (!grid || route.arrival.size() != size_t(grid->cells)
        || ocean.oceanWet.size() != size_t(grid->cells)
        || elevation.size() != size_t(grid->cells)) return {};
    const geometry::Vec3 u = normalized(observerUnitDir);
    const auto triangle = grid::locateTriangle(*grid, u);
    const RouteSample s = sampleRouteAt(*grid, ocean, elevation, route, u, triangle);
    return {s.reachable, s.travelSeconds, s.pathDistanceM};
}

TsunamiPropagation queryTsunamiPropagation(const grid::IcoGrid* grid, const ocean::OceanState& ocean,
                                           std::span<const float> elevation, int32_t sourceCell,
                                           geometry::Vec3 observerUnitDir) {
    if (!grid || ocean.oceanWet.size() != size_t(grid->cells)
        || elevation.size() != size_t(grid->cells)) return {};
    const geometry::Vec3 u = normalized(observerUnitDir);
    const auto triangle = grid::locateTriangle(*grid, u);
    const TsunamiRoute route = routeTsunamiInternal(grid, ocean, elevation, sourceCell, &triangle.v);
    const RouteSample s = sampleRouteAt(*grid, ocean, elevation, route, u, triangle);
    return {s.reachable, s.travelSeconds, s.pathDistanceM};
}

void updateTsunamis(TsunamiState& state, const grid::IcoGrid* grid, const ocean::OceanState& ocean,
                    std::span<const float> elevation, double calendarSeconds,
                    std::span<const TsunamiEvent> events, bool bathymetryChanged) {
    if (!tsunamiCatalogueDue(state, calendarSeconds, bathymetryChanged)) return;
    if (bathymetryChanged) state.routes.clear();
    state.initialized = true;
    // Refresh against the exact next onset, including between arbitrary calendar jumps.
    const double now = calendarSeconds;
    state.sources.clear();
    state.nextCatalogueCheck = now + TsunamiCatalogueStepSeconds;
    for (const auto& event : events) {
        if (event.startSeconds > now) {
            state.nextCatalogueCheck = std::min(state.nextCatalogueCheck, event.startSeconds);
            continue;
        }
        const double expiry = event.startSeconds + TsunamiHistorySeconds;
        if (expiry <= now) continue;
        state.nextCatalogueCheck = std::min(state.nextCatalogueCheck, expiry);
        auto it = std::find_if(state.routes.begin(), state.routes.end(),
                               [&](const auto& route) { return route.source == event.cell; });
        const size_t route = size_t(it - state.routes.begin());
        if (it == state.routes.end()) state.routes.push_back(routeTsunami(grid, ocean, elevation, event.cell));
        if (!state.routes[route].arrival.empty()) state.sources.push_back(sourceFrom(ocean, elevation, event, route));
    }
}

std::vector<TsunamiSignal> tsunamiSignals(const TsunamiState& state, const grid::IcoGrid* grid,
                                          const ocean::OceanState& ocean, std::span<const float> elevation,
                                          geometry::Vec3 unitDir, double calendarSeconds, double marginMeters) {
    std::vector<TsunamiSignal> signals;
    if (state.sources.empty() || !grid) return signals;
    const geometry::Vec3 u = normalized(unitDir);
    const auto triangle = grid::locateTriangle(*grid, u);
    for (const auto& source : state.sources) {
        const auto signal = signalAt(*grid, ocean, elevation, source, state.routes[source.route], u, triangle, calendarSeconds);
        const double margin = marginMeters * length(signal.slowness);
        if (signal.amplitude > 0.0 && signal.age > -margin && signal.age < signal.period + margin)
            signals.push_back(signal);
    }
    return signals;
}

TsunamiSample sampleTsunami(const TsunamiState& state, const grid::IcoGrid* grid,
                            const ocean::OceanState& ocean, std::span<const float> elevation,
                            geometry::Vec3 unitDir, double depth, double calendarSeconds) {
    TsunamiSample sample{};
    if (depth <= 0.0) return sample;
    double envelope = 0.0;
    for (const auto& signal : tsunamiSignals(state, grid, ocean, elevation, unitDir, calendarSeconds)) {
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

} // namespace derivean::tsunami
