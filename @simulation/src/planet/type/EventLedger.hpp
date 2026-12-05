#pragma once

#include "core/fn/Exact.hpp"
#include "impacts/type/ImpactShock.hpp"
#include "magmatism/type/ProvinceEruption.hpp"
#include "tectonics/type/MegathrustRupture.hpp"
#include "weather/type/ExtremeStormEvent.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <utility>
#include <variant>
#include <vector>

namespace derivean::planet {

enum class ShockKind : uint8_t {
    LargeImpact = 0,
    SuperEruption = 1,
    LargeIgneousProvince = 2,
    MegathrustEarthquake = 3,
    ExtremeStorm = 4,
    MegafloodOutburst = 5,
};

// Outburst megaflood record (Zanclean strait breach / glacial dam failure; Garcia-Castellanos et al. 2009).
struct MegafloodOutburst {
    double ageYears{};         // planetary age when the outburst occurred (yr)
    geometry::Vec3 unitDir{};  // ECEF unit direction of breach / spillway on S^2
    double energyJoules{};     // dissipated gravitational potential energy (J)
    double volumeM3{};         // released flood water volume (m^3)
    double peakDischargeM3S{}; // peak spillway discharge (m^3/s)
    double radiusM{};          // floodway / affected basin footprint radius (m)

    bool operator==(const MegafloodOutburst& o) const {
        return ageYears == o.ageYears
            && unitDir.x == o.unitDir.x && unitDir.y == o.unitDir.y && unitDir.z == o.unitDir.z
            && energyJoules == o.energyJoules && volumeM3 == o.volumeM3
            && peakDischargeM3S == o.peakDischargeM3S && radiusM == o.radiusM;
    }
};

using EventPayload = std::variant<
    impacts::ImpactShock,
    magmatism::ProvinceEruption,
    tectonics::MegathrustRupture,
    weather::ExtremeStormEvent,
    MegafloodOutburst>;

inline double eventAgeYears(const EventPayload& payload) {
    return std::visit([](const auto& p) { return p.ageYears; }, payload);
}

// Unified Deep-Time shock record combining provenance with atmospheric/radiative forcing quantities.
struct DeepTimeShock {
    uint64_t id{};
    ShockKind kind{ShockKind::LargeImpact};
    double timeYears{};        // planetary age when the shock occurred (yr)
    geometry::Vec3 unitDir{};  // ECEF unit direction on S^2
    double energyJ{};          // kinetic, thermal, seismic, or gravitational energy (J)
    double volumeM3{};         // erupted magma or released flood water volume (m^3)
    double emittedAshKg{};     // fine airborne ejecta / volcanic tephra-ash mass (kg)
    double emittedCo2Mol{};    // shock-degassed / volcanically outgassed CO2 (mol)
    double radiusM{};          // physical crater, province, fault, storm, or floodway radius (m)

    bool operator==(const DeepTimeShock& o) const {
        return id == o.id && kind == o.kind && timeYears == o.timeYears
            && unitDir.x == o.unitDir.x && unitDir.y == o.unitDir.y && unitDir.z == o.unitDir.z
            && energyJ == o.energyJ && volumeM3 == o.volumeM3
            && emittedAshKg == o.emittedAshKg && emittedCo2Mol == o.emittedCo2Mol && radiusM == o.radiusM;
    }
};

// Authoritative discriminated record of a major planetary shock for Deep-Time teleconnections and Day-Time tracking.
struct PlanetaryEvent {
    uint64_t id{};
    EventPayload payload;
    double emittedAshKg{};   // fine airborne ejecta / volcanic tephra-ash mass (kg)
    double emittedCo2Mol{};  // shock-degassed / volcanically outgassed CO2 (mol)
    double radiusM{};        // physical shock footprint radius (m)

    bool operator==(const PlanetaryEvent&) const = default;
};

// Deterministic physical derivation of ash, CO2, and footprint radius from payload quantities:
// Toon et al. (1997), Melosh (1989), Bryan & Ernst (2008), Mason et al. (2004), Wells & Coppersmith (1994).
inline void populateDerivedShockPhysics(PlanetaryEvent& e, bool force = false) {
    if (!force && (e.emittedAshKg > 0.0 || e.emittedCo2Mol > 0.0 || e.radiusM > 0.0)) return;
    std::visit([&](const auto& p) {
        using T = std::decay_t<decltype(p)>;
        e.emittedAshKg = 0.0;
        e.emittedCo2Mol = 0.0;
        e.radiusM = 0.0;
        if constexpr (std::is_same_v<T, impacts::ImpactShock>) {
            e.radiusM = std::max(0.0, 500.0 * p.craterDiameterKm);
            e.emittedAshKg = 0.25 * std::max(0.0, p.ejectaMassKg);
            e.emittedCo2Mol = std::max(0.0, p.kineticEnergyJ) * (0.15 / 1.3e7) * 0.08;
        } else if constexpr (std::is_same_v<T, magmatism::ProvinceEruption>) {
            const double massKg = std::max(0.0, p.eruptedMassKg);
            e.emittedAshKg = massKg * (p.isLip() ? 0.02 : 0.35);
            e.emittedCo2Mol = massKg * (p.isLip() ? 0.1136 : 0.0568);
            const double volM3 = std::max(0.0, p.eruptedKm3) * 1.0e9;
            if (volM3 > 0.0) {
                const double hM = p.isLip() ? 1000.0 : 250.0;
                e.radiusM = std::clamp(std::sqrt(volM3 / (std::numbers::pi * hM)), 15'000.0, 2'500'000.0);
            }
        } else if constexpr (std::is_same_v<T, tectonics::MegathrustRupture>) {
            if (p.momentMagnitudeMw > 0.0) {
                const double areaM2 = 1.0e6 * core::exact::pow(10.0, -3.99 + 0.98 * std::clamp(p.momentMagnitudeMw, 5.0, 10.0));
                e.radiusM = std::sqrt(areaM2 / std::numbers::pi);
            }
        } else if constexpr (std::is_same_v<T, weather::ExtremeStormEvent>) {
            if (p.peakWindMs > 0.0) e.radiusM = std::clamp(250'000.0 + 4000.0 * p.peakWindMs, 150'000.0, 1'200'000.0);
        } else if constexpr (std::is_same_v<T, MegafloodOutburst>) {
            e.radiusM = p.radiusM > 0.0
                ? p.radiusM
                : (p.volumeM3 > 0.0 ? std::clamp(std::sqrt(p.volumeM3 / (std::numbers::pi * 100.0)), 10'000.0, 1'500'000.0) : 0.0);
        }
    }, e.payload);
}

inline DeepTimeShock toDeepTimeShock(const PlanetaryEvent& raw) {
    PlanetaryEvent e = raw;
    populateDerivedShockPhysics(e, false);
    DeepTimeShock out{
        .id = e.id, .emittedAshKg = e.emittedAshKg, .emittedCo2Mol = e.emittedCo2Mol, .radiusM = e.radiusM};
    std::visit([&](const auto& p) {
        using T = std::decay_t<decltype(p)>;
        out.timeYears = p.ageYears;
        out.unitDir = p.unitDir;
        if constexpr (std::is_same_v<T, impacts::ImpactShock>) {
            out.kind = ShockKind::LargeImpact; out.energyJ = p.kineticEnergyJ;
        } else if constexpr (std::is_same_v<T, magmatism::ProvinceEruption>) {
            out.kind = p.isLip() ? ShockKind::LargeIgneousProvince : ShockKind::SuperEruption;
            out.energyJ = p.thermalEnergyJ; out.volumeM3 = p.eruptedKm3 * 1.0e9;
        } else if constexpr (std::is_same_v<T, tectonics::MegathrustRupture>) {
            out.kind = ShockKind::MegathrustEarthquake; out.energyJ = p.seismicEnergyJ;
        } else if constexpr (std::is_same_v<T, weather::ExtremeStormEvent>) {
            out.kind = ShockKind::ExtremeStorm; out.energyJ = p.energyJoules;
        } else if constexpr (std::is_same_v<T, MegafloodOutburst>) {
            out.kind = ShockKind::MegafloodOutburst; out.energyJ = p.energyJoules; out.volumeM3 = p.volumeM3;
        }
    }, e.payload);
    return out;
}

struct EventLedger {
    static constexpr size_t MaxStoredEvents = 512;

    std::vector<PlanetaryEvent> events;
    uint64_t nextId{1};
    double lastMegathrustAgeYears{-1.0e30};

    static bool orderedBefore(const PlanetaryEvent& a, const PlanetaryEvent& b) {
        const double ageA = eventAgeYears(a.payload), ageB = eventAgeYears(b.payload);
        return ageA != ageB ? (ageA < ageB) : (a.id < b.id);
    }

    void maintainOrderAndCap() {
        for (auto& e : events) populateDerivedShockPhysics(e, false);
        std::sort(events.begin(), events.end(), orderedBefore);
        if (events.size() > MaxStoredEvents) {
            events.erase(events.begin(), events.begin() + std::ptrdiff_t(events.size() - MaxStoredEvents));
        }
    }

    void record(EventPayload payload) {
        PlanetaryEvent ev{.id = nextId++, .payload = std::move(payload)};
        populateDerivedShockPhysics(ev, true);
        events.push_back(std::move(ev));
        maintainOrderAndCap();
    }

    // Spatial & temporal continuity clustering for multi-step volcanic provinces / LIPs / super-eruptions.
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
                populateDerivedShockPhysics(*it, true);
                maintainOrderAndCap();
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
        double lastQuakeAge = lastMegathrustAgeYears;
        for (auto it = events.rbegin(); it != events.rend(); ++it) {
            if (const auto* prev = std::get_if<tectonics::MegathrustRupture>(&it->payload)) {
                lastQuakeAge = std::max(lastQuakeAge, prev->ageYears);
                break;
            }
        }
        if (rupture.ageYears - lastQuakeAge < cooldownYears) return false;
        lastMegathrustAgeYears = std::max(lastMegathrustAgeYears, rupture.ageYears);
        record(rupture);
        return true;
    }

    // Deterministic Phase-2 hook for outburst megafloods (Zanclean / glacial dam breach).
    DeepTimeShock recordMegafloodShock(double ageYears, geometry::Vec3 unitDir, double volumeM3,
                                       double peakDischargeM3S, double energyJoules, double radiusM = 0.0) {
        const double len = length(unitDir);
        const geometry::Vec3 dir = len > 1e-12 ? unitDir * (1.0 / len) : geometry::Vec3{0.0, 0.0, 1.0};
        const double vol = std::max(0.0, volumeM3);
        const double effR = radiusM > 0.0 ? radiusM
            : (vol > 0.0 ? std::clamp(std::sqrt(vol / (std::numbers::pi * 100.0)), 10'000.0, 1'500'000.0) : 0.0);
        const uint64_t assignedId = nextId;
        record(MegafloodOutburst{
            .ageYears = ageYears, .unitDir = dir, .energyJoules = std::max(0.0, energyJoules),
            .volumeM3 = vol, .peakDischargeM3S = std::max(0.0, peakDischargeM3S), .radiusM = effR});
        for (auto it = events.rbegin(); it != events.rend(); ++it) {
            if (it->id == assignedId) return toDeepTimeShock(*it);
        }
        return {};
    }

    bool operator==(const EventLedger&) const = default;
};

} // namespace derivean::planet
