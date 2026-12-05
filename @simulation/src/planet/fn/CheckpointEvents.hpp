#pragma once

#include "planet/fn/CheckpointCodec.hpp"

#include <cmath>
#include <cstdint>
#include <type_traits>
#include <variant>

namespace derivean::planet {

// Explicit stable wire tags for EventPayload variants (independent of std::variant alternative order).
enum class EventWireTag : uint8_t {
    ImpactShock = 0,
    ProvinceEruption = 1,
    MegathrustRupture = 2,
    ExtremeStorm = 3,
    MegafloodOutburst = 4,
};

inline void writeEvent(BinWriter& w, const PlanetaryEvent& e) {
    w.pod(e.id);
    std::visit([&](const auto& p) {
        using T = std::decay_t<decltype(p)>;
        if constexpr (std::is_same_v<T, impacts::ImpactShock>) {
            w.pod(uint8_t(EventWireTag::ImpactShock));
            w.pod(p.ageYears); w.pod(p.unitDir); w.pod(p.kineticEnergyJ);
            w.pod(p.ejectaMassKg); w.pod(p.craterDiameterKm);
        } else if constexpr (std::is_same_v<T, magmatism::ProvinceEruption>) {
            w.pod(uint8_t(EventWireTag::ProvinceEruption));
            w.pod(p.kind); w.pod(p.ageYears); w.pod(p.unitDir);
            w.pod(p.thermalEnergyJ); w.pod(p.eruptedMassKg); w.pod(p.eruptedKm3);
        } else if constexpr (std::is_same_v<T, tectonics::MegathrustRupture>) {
            w.pod(uint8_t(EventWireTag::MegathrustRupture));
            w.pod(p.ageYears); w.pod(p.unitDir); w.pod(p.seismicEnergyJ);
            w.pod(p.rupturedMassKg); w.pod(p.momentMagnitudeMw);
        } else if constexpr (std::is_same_v<T, weather::ExtremeStormEvent>) {
            w.pod(uint8_t(EventWireTag::ExtremeStorm));
            w.pod(p.ageYears); w.pod(p.unitDir); w.pod(p.energyJoules);
            w.pod(p.massKg); w.pod(p.peakWindMs);
        } else if constexpr (std::is_same_v<T, MegafloodOutburst>) {
            w.pod(uint8_t(EventWireTag::MegafloodOutburst));
            w.pod(p.ageYears); w.pod(p.unitDir); w.pod(p.energyJoules);
            w.pod(p.volumeM3); w.pod(p.peakDischargeM3S); w.pod(p.radiusM);
        }
    }, e.payload);
    w.pod(e.emittedAshKg);
    w.pod(e.emittedCo2Mol);
    w.pod(e.radiusM);
}

inline void readEvent(BinReader& r, PlanetaryEvent& e) {
    r.pod(e.id);
    uint8_t tag = 0;
    r.pod(tag);
    switch (EventWireTag(tag)) {
        case EventWireTag::ImpactShock: {
            impacts::ImpactShock p{};
            r.pod(p.ageYears); r.pod(p.unitDir); r.pod(p.kineticEnergyJ);
            r.pod(p.ejectaMassKg); r.pod(p.craterDiameterKm);
            e.payload = p;
            break;
        }
        case EventWireTag::ProvinceEruption: {
            magmatism::ProvinceEruption p{};
            r.pod(p.kind); r.pod(p.ageYears); r.pod(p.unitDir);
            r.pod(p.thermalEnergyJ); r.pod(p.eruptedMassKg); r.pod(p.eruptedKm3);
            if (uint8_t(p.kind) > 1) r.ok = false;
            e.payload = p;
            break;
        }
        case EventWireTag::MegathrustRupture: {
            tectonics::MegathrustRupture p{};
            r.pod(p.ageYears); r.pod(p.unitDir); r.pod(p.seismicEnergyJ);
            r.pod(p.rupturedMassKg); r.pod(p.momentMagnitudeMw);
            e.payload = p;
            break;
        }
        case EventWireTag::ExtremeStorm: {
            weather::ExtremeStormEvent p{};
            r.pod(p.ageYears); r.pod(p.unitDir); r.pod(p.energyJoules);
            r.pod(p.massKg); r.pod(p.peakWindMs);
            e.payload = p;
            break;
        }
        case EventWireTag::MegafloodOutburst: {
            MegafloodOutburst p{};
            r.pod(p.ageYears); r.pod(p.unitDir); r.pod(p.energyJoules);
            r.pod(p.volumeM3); r.pod(p.peakDischargeM3S); r.pod(p.radiusM);
            if (!std::isfinite(p.ageYears) || !std::isfinite(p.unitDir.x)
                || !std::isfinite(p.unitDir.y) || !std::isfinite(p.unitDir.z)
                || !std::isfinite(p.energyJoules) || p.energyJoules < 0.0
                || !std::isfinite(p.volumeM3) || p.volumeM3 < 0.0
                || !std::isfinite(p.peakDischargeM3S) || p.peakDischargeM3S < 0.0
                || !std::isfinite(p.radiusM) || p.radiusM < 0.0) {
                r.ok = false;
            }
            e.payload = p;
            break;
        }
        default:
            r.ok = false;
            break;
    }
    r.pod(e.emittedAshKg);
    r.pod(e.emittedCo2Mol);
    r.pod(e.radiusM);
    if (!std::isfinite(e.emittedAshKg) || e.emittedAshKg < 0.0
        || !std::isfinite(e.emittedCo2Mol) || e.emittedCo2Mol < 0.0
        || !std::isfinite(e.radiusM) || e.radiusM < 0.0) {
        r.ok = false;
    }
}

} // namespace derivean::planet
