#pragma once

#include "geometry/type/Vec3.hpp"
#include "planet/type/EventLedger.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::planet {

struct Planet;
struct World;

enum class ActiveGlobalEventKind : uint8_t {
    Eruption = 0,
    MajorEarthquake = 1,
    Tsunami = 2,
    MajorStorm = 3,
};

// Observer-relative Day-Time active planetary hazard/event for far-field HUD radar and teleconnections.
struct ActiveGlobalEvent {
    uint64_t id{};
    ActiveGlobalEventKind kind{ActiveGlobalEventKind::Eruption};
    geometry::Vec3 unitDir{};   // ECEF unit direction of source on S^2
    double angularDistRad{};    // great-circle angular separation from observer [0, pi] (rad)
    double distanceKm{};        // great-circle surface distance = angularDistRad * PlanetRadius * 1e-3 (km)
    double magnitudeOrEnergy{}; // VEI (Eruption), Mw (Quake/Tsunami), peak wind m/s (MajorStorm)
    double secondaryMetric{};   // ash/eruption kg/s (Eruption), energy J (Quake), wave amp m (Tsunami), rMax km (Storm)
    double etaSeconds{};        // remaining seconds until physical wave arrival (0 when arrived or !hasEta)
    bool hasEta{false};         // true for propagating seismic/tsunami waves with physical arrival time
    bool arrived{false};        // true when wave/event has reached the observer
    double intensity{};         // normalized [0..1] severity / prominence
    uint8_t subtype{};          // StormKind (0=Hurr,1=Cyclone,2=Supercell) or submarine flag (0/1)

    bool operator==(const ActiveGlobalEvent& o) const {
        return id == o.id && kind == o.kind
            && unitDir.x == o.unitDir.x && unitDir.y == o.unitDir.y && unitDir.z == o.unitDir.z
            && angularDistRad == o.angularDistRad && distanceKm == o.distanceKm
            && magnitudeOrEnergy == o.magnitudeOrEnergy && secondaryMetric == o.secondaryMetric
            && etaSeconds == o.etaSeconds && hasEta == o.hasEta && arrived == o.arrived
            && intensity == o.intensity && subtype == o.subtype;
    }
};

// Aggregates all live Day-Time planetary events (eruptions, M8+ earthquakes, propagating tsunamis, major storms)
// relative to `observerUnitDir`, sorted deterministically by arrival urgency, ETA, distance, and intensity.
[[nodiscard]] std::vector<ActiveGlobalEvent> queryActiveGlobalEvents(
    const World& world, geometry::Vec3 observerUnitDir);

// Returns all Deep-Time shocks projected into unified DeepTimeShock records in chronological (age, id) order.
[[nodiscard]] std::vector<DeepTimeShock> planetDeepTimeShocks(const Planet& planet);

// Returns up to `maxCount` most recent Deep-Time shocks sorted newest-first.
[[nodiscard]] std::vector<DeepTimeShock> recentDeepTimeShocks(const Planet& planet, size_t maxCount = 16);

// Returns up to `maxCount` category-balanced recent Deep-Time shocks (round-robin across shock kinds so
// abundant early Hadean super-eruptions never drown out impact craters, LIPs, megathrusts, or megafloods).
[[nodiscard]] std::vector<DeepTimeShock> balancedDeepTimeShocks(const Planet& planet, size_t maxCount = 6);

// Deterministic Phase-2 hook to record a planetary-scale outburst megaflood on a Planet's EventLedger.
DeepTimeShock recordMegafloodShock(Planet& planet, double ageYears, geometry::Vec3 unitDir,
                                   double volumeM3, double peakDischargeM3S,
                                   double energyJoules, double radiusM = 0.0);

} // namespace derivean::planet
