#pragma once

#include "planet/fn/Checkpoint.hpp"

#include <array>
#include <cstdint>
#include <cstring>
#include <span>
#include <type_traits>
#include <variant>
#include <vector>

namespace derivean::planet {

inline constexpr std::array<uint8_t, 4> kCheckpointMagic{'D', 'R', 'V', 'C'};
inline constexpr size_t kCheckpointHeaderSize = CheckpointHeaderBytes; // 4+4+4+8+12+8+8+8+4 = 60 bytes
static_assert(kCheckpointHeaderSize == 60);
inline constexpr uint64_t kMaxCheckpointRawPayloadBytes = 512ULL * 1024ULL * 1024ULL;

struct BinWriter {
    std::vector<uint8_t> buf;

    template<class T>
    void pod(const T& v) {
        static_assert(std::is_trivially_copyable_v<T>);
        const auto* p = reinterpret_cast<const uint8_t*>(&v);
        buf.insert(buf.end(), p, p + sizeof(T));
    }

    void flag(bool b) { pod(uint8_t(b ? 1 : 0)); }

    template<class T>
    void vecPod(const std::vector<T>& v) {
        static_assert(std::is_trivially_copyable_v<T>);
        pod(uint64_t(v.size()));
        if (!v.empty()) {
            const auto* p = reinterpret_cast<const uint8_t*>(v.data());
            buf.insert(buf.end(), p, p + v.size() * sizeof(T));
        }
    }
};

struct BinReader {
    std::span<const uint8_t> data;
    size_t pos{};
    bool ok{true};

    template<class T>
    void pod(T& v) {
        static_assert(std::is_trivially_copyable_v<T>);
        if (!ok || sizeof(T) > data.size() - pos) {
            ok = false;
            return;
        }
        std::memcpy(&v, data.data() + pos, sizeof(T));
        pos += sizeof(T);
    }

    void flag(bool& b) {
        uint8_t u = 0;
        pod(u);
        b = u != 0;
    }

    template<class T>
    void vecPod(std::vector<T>& v, size_t maxCount = 16'000'000) {
        static_assert(std::is_trivially_copyable_v<T>);
        uint64_t count = 0;
        pod(count);
        if (!ok || count > maxCount || count > (data.size() - pos) / sizeof(T)) {
            ok = false;
            return;
        }
        v.resize(size_t(count));
        if (count > 0) {
            std::memcpy(v.data(), data.data() + pos, size_t(count) * sizeof(T));
            pos += size_t(count) * sizeof(T);
        }
    }
};

inline void writeCarbon(BinWriter& w, const carbon::CarbonState& c) {
    w.pod(c.inventoryMol); w.pod(c.mantleMol); w.pod(c.dissolvedMol);
    w.pod(c.carbonateMol); w.pod(c.buriedCarbonateMol); w.pod(c.slabMol);
    w.pod(c.calciumInventoryMol); w.pod(c.silicateCalciumMol); w.pod(c.dissolvedCalciumMol);
    w.pod(c.reactiveSeafloorCaMol); w.pod(c.oceanPH); w.pod(c.calciteSaturation);
    w.pod(c.equilibratingMol);
    w.vecPod(c.reactiveSeafloorCaCellMol);
}

inline void readCarbon(BinReader& r, carbon::CarbonState& c) {
    r.pod(c.inventoryMol); r.pod(c.mantleMol); r.pod(c.dissolvedMol);
    r.pod(c.carbonateMol); r.pod(c.buriedCarbonateMol); r.pod(c.slabMol);
    r.pod(c.calciumInventoryMol); r.pod(c.silicateCalciumMol); r.pod(c.dissolvedCalciumMol);
    r.pod(c.reactiveSeafloorCaMol); r.pod(c.oceanPH); r.pod(c.calciteSaturation);
    r.pod(c.equilibratingMol);
    r.vecPod(c.reactiveSeafloorCaCellMol);
}

inline void writeState(BinWriter& w, const PlanetaryState& s) {
    w.pod(s.co2Bar); w.pod(s.oxygenBar); w.pod(s.mantlePotentialKelvin);
    w.pod(s.coreKelvin); w.pod(s.innerCoreRadiusM); w.pod(s.magneticFieldMicroT);
    w.pod(s.cmbHeatFlux); w.pod(s.equilibratingMeltKgM2);
    w.flag(s.magmaOceanClosed);
    w.pod(s.heatPipeFlux); w.pod(s.magmaExtractionFlux); w.pod(s.volcanicExtrusionKgM2s);
    w.pod(s.ridgeMagmaKm3Yr); w.pod(s.arcMagmaKm3Yr); w.pod(s.plumeMagmaKm3Yr);
    w.pod(s.mantleHeatFlux); w.pod(s.surfaceThermalResponse); w.pod(s.surfacePressurePa);
    w.pod(s.boilingKelvin); w.pod(s.bondAlbedo); w.pod(s.lithosphereM); w.pod(s.felsicMaturity);
    w.pod(s.marineBio); w.pod(s.landFlora); w.pod(s.pelagicChalk);
}

inline void readState(BinReader& r, PlanetaryState& s) {
    r.pod(s.co2Bar); r.pod(s.oxygenBar); r.pod(s.mantlePotentialKelvin);
    r.pod(s.coreKelvin); r.pod(s.innerCoreRadiusM); r.pod(s.magneticFieldMicroT);
    r.pod(s.cmbHeatFlux); r.pod(s.equilibratingMeltKgM2);
    r.flag(s.magmaOceanClosed);
    r.pod(s.heatPipeFlux); r.pod(s.magmaExtractionFlux); r.pod(s.volcanicExtrusionKgM2s);
    r.pod(s.ridgeMagmaKm3Yr); r.pod(s.arcMagmaKm3Yr); r.pod(s.plumeMagmaKm3Yr);
    r.pod(s.mantleHeatFlux); r.pod(s.surfaceThermalResponse); r.pod(s.surfacePressurePa);
    r.pod(s.boilingKelvin); r.pod(s.bondAlbedo); r.pod(s.lithosphereM); r.pod(s.felsicMaturity);
    r.pod(s.marineBio); r.pod(s.landFlora); r.pod(s.pelagicChalk);
}

inline void writeCrater(BinWriter& w, const impacts::ImpactCrater& c) {
    w.pod(c.id); w.pod(c.unitDir); w.pod(c.impactDirTangent); w.pod(c.kind);
    w.pod(c.formedAtYears); w.pod(c.impactAngleDeg); w.pod(c.ellipticity);
    w.pod(c.radiusM); w.pod(c.depthM); w.pod(c.rimHeightM); w.pod(c.centralPeakM);
    w.pod(c.peakRingM); w.pod(c.ejectaRadiusM); w.pod(c.meltThicknessM);
    w.pod(c.survivingMassKg); w.pod(c.cosReach); w.pod(c.energyJoules); w.pod(c.freshness);
    w.flag(c.excavationAttempted); w.flag(c.excavatedOnGrid);
}

inline void readCrater(BinReader& r, impacts::ImpactCrater& c) {
    r.pod(c.id); r.pod(c.unitDir); r.pod(c.impactDirTangent); r.pod(c.kind);
    r.pod(c.formedAtYears); r.pod(c.impactAngleDeg); r.pod(c.ellipticity);
    r.pod(c.radiusM); r.pod(c.depthM); r.pod(c.rimHeightM); r.pod(c.centralPeakM);
    r.pod(c.peakRingM); r.pod(c.ejectaRadiusM); r.pod(c.meltThicknessM);
    r.pod(c.survivingMassKg); r.pod(c.cosReach); r.pod(c.energyJoules); r.pod(c.freshness);
    r.flag(c.excavationAttempted); r.flag(c.excavatedOnGrid);
}

inline void writeVent(BinWriter& w, const volcanism::VolcanicVent& v) {
    const auto& s = v.site;
    w.pod(s.unitDir); w.pod(s.cell); w.pod(s.kind); w.flag(s.submarine);
    w.pod(s.activity); w.flag(s.thrust); w.pod(s.ventElevationM); w.flag(s.silicic);
    w.pod(s.chamberM3); w.pod(s.magmaSupplyM3S); w.pod(s.chamberBirthSeconds); w.pod(s.silicaMassFraction);
}

inline void readVent(BinReader& r, volcanism::VolcanicVent& v) {
    auto& s = v.site;
    r.pod(s.unitDir); r.pod(s.cell); r.pod(s.kind); r.flag(s.submarine);
    r.pod(s.activity); r.flag(s.thrust); r.pod(s.ventElevationM); r.flag(s.silicic);
    r.pod(s.chamberM3); r.pod(s.magmaSupplyM3S); r.pod(s.chamberBirthSeconds); r.pod(s.silicaMassFraction);
}

// Explicit stable wire tags for EventPayload variants (independent of std::variant alternative order).
enum class EventWireTag : uint8_t {
    ImpactShock = 0,
    ProvinceEruption = 1,
    MegathrustRupture = 2,
    ExtremeStorm = 3,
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
        }
    }, e.payload);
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
        default:
            r.ok = false;
            break;
    }
}

bool readPlanetSurface(BinReader& r, Planet& p);

} // namespace derivean::planet
