#pragma once

#include "geometry/type/Vec3.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::sim {

enum class PlanetaryEventKind : uint8_t {
    LargeImpact = 0,
    SuperEruption = 1,
    LargeIgneousProvince = 2,
    MegathrustQuake = 3,
    ExtremeStorm = 4,
};

// Authoritative record of a major planetary shock for Deep-Time teleconnections and Day-Time tracking.
struct PlanetaryEvent {
    uint64_t id{};
    PlanetaryEventKind kind{PlanetaryEventKind::LargeImpact};
    double ageYears{};       // Planetary age when the shock occurred (yr)
    geometry::Vec3 unitDir{};          // ECEF unit direction on S²
    double energyJoules{};   // Total kinetic, thermal, or seismic energy (J)
    double emittedMassKg{};  // Ejecta, volcanic mass, or ruptured mass (kg)
    double magnitude{};      // Kind-specific scale: crater km (Impact), erupted km³ (Volcanic/LIP), Mw (Quake)

    bool operator==(const PlanetaryEvent& o) const {
        return id == o.id && kind == o.kind && ageYears == o.ageYears
            && unitDir.x == o.unitDir.x && unitDir.y == o.unitDir.y && unitDir.z == o.unitDir.z
            && energyJoules == o.energyJoules && emittedMassKg == o.emittedMassKg && magnitude == o.magnitude;
    }
};

struct EventLedger {
    static constexpr size_t MaxStoredEvents = 512;

    std::vector<PlanetaryEvent> events;
    uint64_t nextId{1};

    void record(PlanetaryEventKind kind, double ageYears, geometry::Vec3 unitDir,
                double energyJoules, double emittedMassKg, double magnitude) {
        events.push_back(PlanetaryEvent{
            .id = nextId++,
            .kind = kind,
            .ageYears = ageYears,
            .unitDir = unitDir,
            .energyJoules = energyJoules,
            .emittedMassKg = emittedMassKg,
            .magnitude = magnitude,
        });
        if (events.size() > MaxStoredEvents) {
            events.erase(events.begin(), events.begin() + std::ptrdiff_t(events.size() - MaxStoredEvents));
        }
    }

    // Spatial & temporal continuity clustering for multi-step volcanic provinces / LIPs / super-eruptions:
    // merges actual integrated energy, mass, and erupted volume (magnitude) into an existing event of the
    // same kind within (minCosSeparation, maxTimeGapYears), or records a new event when magnitude >= minNewMagnitude.
    bool recordOrMerge(PlanetaryEventKind kind, double ageYears, geometry::Vec3 unitDir,
                       double energyJoules, double emittedMassKg, double magnitude,
                       double minCosSeparation, double maxTimeGapYears, double minNewMagnitude) {
        for (auto it = events.rbegin(); it != events.rend(); ++it) {
            if (it->kind != kind) continue;
            const double dt = ageYears - it->ageYears;
            if (dt < 0.0 || dt > maxTimeGapYears) continue;
            if (dot(it->unitDir, unitDir) >= minCosSeparation) {
                const double totalMass = it->emittedMassKg + emittedMassKg;
                if (totalMass > 0.0) {
                    const geometry::Vec3 blended = it->unitDir * it->emittedMassKg + unitDir * emittedMassKg;
                    const double len = length(blended);
                    if (len > 0.0) it->unitDir = blended * (1.0 / len);
                }
                it->ageYears = ageYears;
                it->energyJoules += energyJoules;
                it->emittedMassKg = totalMass;
                it->magnitude += magnitude;
                return true;
            }
        }
        if (magnitude < minNewMagnitude) return false;
        record(kind, ageYears, unitDir, energyJoules, emittedMassKg, magnitude);
        return true;
    }

    bool operator==(const EventLedger&) const = default;
};

} // namespace derivean::sim
