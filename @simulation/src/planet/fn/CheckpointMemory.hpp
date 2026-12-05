#pragma once

#include "planet/fn/CheckpointCodec.hpp"
#include "tectonics/type/StructuralFabric.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <unordered_set>
#include <vector>

namespace derivean::planet {

inline bool isValidUnitVec3(geometry::Vec3 v) noexcept {
    if (!std::isfinite(v.x) || !std::isfinite(v.y) || !std::isfinite(v.z)) return false;
    const double n2 = dot(v, v);
    return std::abs(n2 - 1.0) <= 1.0e-4;
}

inline bool isValidZeroOrUnitVec3(geometry::Vec3 v) noexcept {
    if (!std::isfinite(v.x) || !std::isfinite(v.y) || !std::isfinite(v.z)) return false;
    const double n2 = dot(v, v);
    return n2 == 0.0 || std::abs(n2 - 1.0) <= 1.0e-4;
}

inline void writeStructuralFamily(BinWriter& w, const tectonics::StructuralFamily& f) {
    w.pod(f.strikeAxis);
    w.pod(f.dipRad);
    w.pod(f.dipAzimuthSign);
    w.pod(f.intensity);
    w.pod(f.spacingM);
    w.pod(f.continuity);
    w.pod(f.competenceContrast);
    w.pod(f.phaseAgeYears);
    w.pod(uint8_t(f.kind));
}

inline bool readStructuralFamily(BinReader& r, tectonics::StructuralFamily& f) {
    constexpr float MaxDipRad = float(0.5 * std::numbers::pi + 1.0e-4);
    r.pod(f.strikeAxis);
    r.pod(f.dipRad);
    r.pod(f.dipAzimuthSign);
    r.pod(f.intensity);
    r.pod(f.spacingM);
    r.pod(f.continuity);
    r.pod(f.competenceContrast);
    r.pod(f.phaseAgeYears);
    uint8_t kind = 0;
    r.pod(kind);
    if (!r.ok || kind > uint8_t(tectonics::StructuralFamilyKind::FaultCleavage)) return false;
    f.kind = tectonics::StructuralFamilyKind(kind);
    return isValidUnitVec3(f.strikeAxis)
        && std::isfinite(f.dipRad) && f.dipRad >= 0.0f && f.dipRad <= MaxDipRad
        && (f.dipAzimuthSign == 1.0f || f.dipAzimuthSign == -1.0f)
        && std::isfinite(f.intensity) && f.intensity >= 0.0f && f.intensity <= 1.0f
        && std::isfinite(f.spacingM) && f.spacingM > 0.0f
        && std::isfinite(f.continuity) && f.continuity >= 0.0f && f.continuity <= 1.0f
        && std::isfinite(f.competenceContrast) && f.competenceContrast >= 0.0f && f.competenceContrast <= 1.0f
        && std::isfinite(f.phaseAgeYears) && f.phaseAgeYears >= 0.0f;
}

inline void writeStratigraphicUnit(BinWriter& w, const tectonics::StratigraphicUnit& u) {
    w.pod(u.unitId);
    w.pod(uint8_t(u.lithology));
    w.pod(uint8_t(u.grainClass));
    w.pod(u.depositionAgeYears);
    w.pod(u.thicknessM);
    w.pod(u.provenanceFelsicShare);
    w.pod(u.porosity);
    w.pod(u.cementation);
    w.pod(u.competence);
    w.pod(u.peakPressurePa);
    w.pod(u.peakTempK);
    w.pod(u.beddingDipRad);
    w.pod(u.beddingStrike);
    w.pod(u.hydrothermalAlteration);
    w.pod(u.intrusivePulseTempK);
    w.pod(u.intrusivePulseAgeYears);
}

inline bool readStratigraphicUnit(BinReader& r, tectonics::StratigraphicUnit& u) {
    constexpr float MaxDipRad = float(0.5 * std::numbers::pi + 1.0e-4);
    r.pod(u.unitId);
    uint8_t lith = 0, grain = 0;
    r.pod(lith);
    r.pod(grain);
    r.pod(u.depositionAgeYears);
    r.pod(u.thicknessM);
    r.pod(u.provenanceFelsicShare);
    r.pod(u.porosity);
    r.pod(u.cementation);
    r.pod(u.competence);
    r.pod(u.peakPressurePa);
    r.pod(u.peakTempK);
    r.pod(u.beddingDipRad);
    r.pod(u.beddingStrike);
    r.pod(u.hydrothermalAlteration);
    r.pod(u.intrusivePulseTempK);
    r.pod(u.intrusivePulseAgeYears);
    if (!r.ok || lith > uint8_t(tectonics::StratigraphicLithology::Metamorphic)
        || grain > uint8_t(tectonics::StratigraphicGrainClass::Volcanic))
        return false;
    u.lithology = tectonics::StratigraphicLithology(lith);
    u.grainClass = tectonics::StratigraphicGrainClass(grain);
    return std::isfinite(u.depositionAgeYears) && u.depositionAgeYears >= 0.0f
        && std::isfinite(u.thicknessM) && u.thicknessM >= 0.0f
        && std::isfinite(u.provenanceFelsicShare) && u.provenanceFelsicShare >= 0.0f && u.provenanceFelsicShare <= 1.0f
        && std::isfinite(u.porosity) && u.porosity >= 0.0f && u.porosity <= 1.0f
        && std::isfinite(u.cementation) && u.cementation >= 0.0f && u.cementation <= 1.0f
        && std::isfinite(u.competence) && u.competence >= 0.0f && u.competence <= 1.0f
        && std::isfinite(u.peakPressurePa) && u.peakPressurePa >= 0.0f
        && std::isfinite(u.peakTempK) && u.peakTempK >= 0.0f
        && std::isfinite(u.beddingDipRad) && u.beddingDipRad >= 0.0f && u.beddingDipRad <= MaxDipRad
        && isValidZeroOrUnitVec3(u.beddingStrike)
        && std::isfinite(u.hydrothermalAlteration) && u.hydrothermalAlteration >= 0.0f && u.hydrothermalAlteration <= 1.0f
        && std::isfinite(u.intrusivePulseTempK) && u.intrusivePulseTempK >= 0.0f
        && std::isfinite(u.intrusivePulseAgeYears) && u.intrusivePulseAgeYears >= 0.0f;
}

inline void writeAdvectedFaults(BinWriter& w, const tectonics::StructuralFabric& fabric) {
    w.pod(fabric.nextFaultId);
    w.pod(uint64_t(fabric.faults.size()));
    for (const auto& f : fabric.faults) {
        w.pod(f.id);
        w.pod(f.pA);
        w.pod(f.pB);
        w.pod(f.hangNormal);
        w.pod(f.cumulativeThrowM);
        w.pod(f.cumulativeStrikeSlipM);
        w.pod(f.cumulativeThrustM);
        w.pod(f.cumulativeNormalM);
        w.pod(f.cumulativeStrikeSlipAbsM);
        w.pod(f.dipRad);
        w.pod(f.formationAgeYears);
        w.pod(f.sourceEdge);
        w.pod(uint8_t(f.boundary));
        w.pod(uint8_t(f.active ? 1 : 0));
    }
}

inline bool readAdvectedFaults(BinReader& r, tectonics::StructuralFabric& fabric, size_t expectedEdges) {
    constexpr float MaxDipRad = float(0.5 * std::numbers::pi + 1.0e-4);
    r.pod(fabric.nextFaultId);
    uint64_t faultCount = 0;
    r.pod(faultCount);
    if (!r.ok || fabric.nextFaultId == 0 || faultCount > 65536) return false;
    fabric.faults.resize(size_t(faultCount));
    std::unordered_set<uint64_t> seenIds;
    seenIds.reserve(size_t(faultCount));
    std::vector<uint8_t> seenEdge(expectedEdges, 0);
    for (auto& f : fabric.faults) {
        r.pod(f.id);
        r.pod(f.pA);
        r.pod(f.pB);
        r.pod(f.hangNormal);
        r.pod(f.cumulativeThrowM);
        r.pod(f.cumulativeStrikeSlipM);
        r.pod(f.cumulativeThrustM);
        r.pod(f.cumulativeNormalM);
        r.pod(f.cumulativeStrikeSlipAbsM);
        r.pod(f.dipRad);
        r.pod(f.formationAgeYears);
        r.pod(f.sourceEdge);
        uint8_t bnd = 0, act = 0;
        r.pod(bnd);
        r.pod(act);
        if (!r.ok || f.id == 0 || f.id >= fabric.nextFaultId || !seenIds.insert(f.id).second
            || bnd > uint8_t(tectonics::BoundaryClass::PullApart) || act > 1
            || f.sourceEdge < -1 || (f.sourceEdge >= 0 && size_t(f.sourceEdge) >= expectedEdges))
            return false;
        if (f.sourceEdge >= 0) {
            if (seenEdge[size_t(f.sourceEdge)]) return false;
            seenEdge[size_t(f.sourceEdge)] = 1;
        }
        f.boundary = tectonics::BoundaryClass(bnd);
        f.active = act != 0;
        if (!isValidUnitVec3(f.pA) || !isValidUnitVec3(f.pB) || !isValidUnitVec3(f.hangNormal)
            || dot(f.pA, f.pB) <= -0.9999
            || !std::isfinite(f.cumulativeThrowM) || !std::isfinite(f.cumulativeStrikeSlipM)
            || !std::isfinite(f.cumulativeThrustM) || f.cumulativeThrustM < 0.0f
            || !std::isfinite(f.cumulativeNormalM) || f.cumulativeNormalM < 0.0f
            || !std::isfinite(f.cumulativeStrikeSlipAbsM) || f.cumulativeStrikeSlipAbsM < 0.0f
            || !std::isfinite(f.dipRad) || f.dipRad < 0.0f || f.dipRad > MaxDipRad
            || !std::isfinite(f.formationAgeYears) || f.formationAgeYears < 0.0f)
            return false;
    }
    return r.ok;
}

} // namespace derivean::planet
