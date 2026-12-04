#pragma once

#include "impacts/type/ImpactShock.hpp"
#include "magmatism/type/ProvinceEruption.hpp"
#include "tectonics/type/MegathrustRupture.hpp"
#include "weather/type/ExtremeStormEvent.hpp"

#include <cstddef>
#include <cstdint>
#include <utility>
#include <variant>
#include <vector>

namespace derivean::planet {

using EventPayload = std::variant<
    impacts::ImpactShock,
    magmatism::ProvinceEruption,
    tectonics::MegathrustRupture,
    weather::ExtremeStormEvent>;

// Authoritative discriminated record of a major planetary shock for Deep-Time teleconnections and Day-Time tracking.
struct PlanetaryEvent {
    uint64_t id{};
    EventPayload payload;

    bool operator==(const PlanetaryEvent&) const = default;
};

struct EventLedger {
    static constexpr size_t MaxStoredEvents = 512;

    std::vector<PlanetaryEvent> events;
    uint64_t nextId{1};

    void record(EventPayload payload) {
        events.push_back(PlanetaryEvent{
            .id = nextId++,
            .payload = std::move(payload),
        });
        if (events.size() > MaxStoredEvents) {
            events.erase(events.begin(), events.begin() + std::ptrdiff_t(events.size() - MaxStoredEvents));
        }
    }

    // Spatial & temporal continuity clustering for multi-step volcanic provinces / LIPs / super-eruptions:
    // merges actual integrated energy, mass, and erupted volume into an existing eruption of the
    // same kind within (minCosSeparation, maxTimeGapYears), or records a new event when eruptedKm3 >= minNewVolumeKm3.
    bool recordOrMerge(const magmatism::ProvinceEruptionPulse& pulse) {
        const auto& incoming = pulse.eruption;
        for (auto it = events.rbegin(); it != events.rend(); ++it) {
            auto* existing = std::get_if<magmatism::ProvinceEruption>(&it->payload);
            if (!existing || existing->kind != incoming.kind) continue;
            const double dt = incoming.ageYears - existing->ageYears;
            if (dt < 0.0 || dt > pulse.maxTimeGapYears) continue;
            if (dot(existing->unitDir, incoming.unitDir) >= pulse.minCosSeparation) {
                const double totalMass = existing->eruptedMassKg + incoming.eruptedMassKg;
                if (totalMass > 0.0) {
                    const geometry::Vec3 blended = existing->unitDir * existing->eruptedMassKg
                                                 + incoming.unitDir * incoming.eruptedMassKg;
                    const double len = length(blended);
                    if (len > 0.0) existing->unitDir = blended * (1.0 / len);
                }
                existing->ageYears = incoming.ageYears;
                existing->thermalEnergyJ += incoming.thermalEnergyJ;
                existing->eruptedMassKg = totalMass;
                existing->eruptedKm3 += incoming.eruptedKm3;
                return true;
            }
        }
        if (incoming.eruptedKm3 < pulse.minNewVolumeKm3) return false;
        record(incoming);
        return true;
    }

    // Records a great megathrust rupture subject to the slab-residence cooldown window.
    bool recordMegathrust(const tectonics::MegathrustRupture& rupture,
                          double cooldownYears = tectonics::MegathrustCooldownYears) {
        double lastQuakeAge = -1e30;
        for (auto it = events.rbegin(); it != events.rend(); ++it) {
            if (const auto* prev = std::get_if<tectonics::MegathrustRupture>(&it->payload)) {
                lastQuakeAge = prev->ageYears;
                break;
            }
        }
        if (rupture.ageYears - lastQuakeAge < cooldownYears) return false;
        record(rupture);
        return true;
    }

    bool operator==(const EventLedger&) const = default;
};

} // namespace derivean::planet
