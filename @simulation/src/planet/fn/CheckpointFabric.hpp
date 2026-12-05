#pragma once

#include "planet/fn/CheckpointCodec.hpp"
#include "planet/fn/CheckpointMemory.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::planet {

inline void writeStructuralFabric(BinWriter& w, const tectonics::StructuralFabric& fabric) {
    w.pod(uint64_t(fabric.cells.size()));
    for (const auto& c : fabric.cells) {
        w.pod(c.principalAxis);
        w.pod(c.anisotropy);
        w.pod(c.cumulativeThrustM);
        w.pod(c.cumulativeNormalM);
        w.pod(c.cumulativeStrikeSlipM);
        w.pod(c.currentBurialM);
        w.pod(c.peakBurialM);
        w.pod(c.peakPressurePa);
        w.pod(c.peakTempK);
        w.pod(c.cumulativeExhumationM);
        w.pod(c.volcanicEdificeM);
        w.pod(c.coastalRetreatM);
        w.pod(uint8_t(c.boundary));
        w.pod(uint8_t(c.regime));
        w.pod(c.facies.marineCarbonate);
        w.pod(c.facies.marineClastic);
        w.pod(c.facies.forelandFlyschMolasse);
        w.pod(c.facies.riftLacustrineEvaporite);
        w.pod(c.facies.volcanicEdifice);
        const uint8_t famCount = std::min<uint8_t>(c.familyCount, uint8_t(tectonics::MaxStructuralFamilies));
        w.pod(famCount);
        for (uint8_t fi = 0; fi < famCount; ++fi) writeStructuralFamily(w, c.families[fi]);
        const uint8_t strCount = std::min<uint8_t>(c.strataCount, uint8_t(tectonics::MaxStratigraphicUnits));
        w.pod(strCount);
        for (uint8_t si = 0; si < strCount; ++si) writeStratigraphicUnit(w, c.strata[si]);
        w.pod(c.erodedStrataTopM);
        w.pod(c.truncatedUnitId);
        w.pod(c.truncatedAgeYears);
    }
    w.pod(uint64_t(fabric.edges.size()));
    for (const auto& e : fabric.edges) {
        w.pod(e.cumulativeThrowM);
        w.pod(e.cumulativeStrikeSlipM);
        w.pod(e.cumulativeThrustM);
        w.pod(e.cumulativeNormalM);
        w.pod(e.cumulativeStrikeSlipAbsM);
        w.pod(e.hangingWallSign);
        w.pod(uint8_t(e.boundary));
    }
    writeAdvectedFaults(w, fabric);
}

inline bool readStructuralFabric(BinReader& r, tectonics::StructuralFabric& fabric,
                                 size_t expectedCells, size_t expectedEdges) {
    uint64_t cellCount = 0;
    r.pod(cellCount);
    if (!r.ok || (cellCount != 0 && cellCount != expectedCells)) return false;
    fabric.cells.resize(size_t(cellCount));
    for (auto& c : fabric.cells) {
        c = {};
        r.pod(c.principalAxis);
        r.pod(c.anisotropy);
        r.pod(c.cumulativeThrustM);
        r.pod(c.cumulativeNormalM);
        r.pod(c.cumulativeStrikeSlipM);
        r.pod(c.currentBurialM);
        r.pod(c.peakBurialM);
        r.pod(c.peakPressurePa);
        r.pod(c.peakTempK);
        r.pod(c.cumulativeExhumationM);
        r.pod(c.volcanicEdificeM);
        r.pod(c.coastalRetreatM);
        uint8_t bnd = 0, reg = 0;
        r.pod(bnd);
        r.pod(reg);
        if (!r.ok || bnd > uint8_t(tectonics::BoundaryClass::PullApart)
            || reg > uint8_t(tectonics::TectonicRegime::TransformBelt))
            return false;
        c.boundary = tectonics::BoundaryClass(bnd);
        c.regime = tectonics::TectonicRegime(reg);
        r.pod(c.facies.marineCarbonate);
        r.pod(c.facies.marineClastic);
        r.pod(c.facies.forelandFlyschMolasse);
        r.pod(c.facies.riftLacustrineEvaporite);
        r.pod(c.facies.volcanicEdifice);
        r.pod(c.familyCount);
        if (!r.ok || c.familyCount > tectonics::MaxStructuralFamilies) return false;
        for (uint8_t fi = 0; fi < c.familyCount; ++fi)
            if (!readStructuralFamily(r, c.families[fi])) return false;
        r.pod(c.strataCount);
        if (!r.ok || c.strataCount > tectonics::MaxStratigraphicUnits) return false;
        for (uint8_t si = 0; si < c.strataCount; ++si)
            if (!readStratigraphicUnit(r, c.strata[si])) return false;
        r.pod(c.erodedStrataTopM);
        r.pod(c.truncatedUnitId);
        r.pod(c.truncatedAgeYears);
        if (!isValidZeroOrUnitVec3(c.principalAxis)
            || !std::isfinite(c.anisotropy) || c.anisotropy < 0.0f || c.anisotropy > 1.0f
            || !std::isfinite(c.cumulativeThrustM) || c.cumulativeThrustM < 0.0f
            || !std::isfinite(c.cumulativeNormalM) || c.cumulativeNormalM < 0.0f
            || !std::isfinite(c.cumulativeStrikeSlipM)
            || !std::isfinite(c.currentBurialM) || c.currentBurialM < 0.0f
            || !std::isfinite(c.peakBurialM) || c.peakBurialM < c.currentBurialM
            || !std::isfinite(c.peakPressurePa) || c.peakPressurePa < 0.0f
            || !std::isfinite(c.peakTempK) || c.peakTempK < 0.0f
            || !std::isfinite(c.cumulativeExhumationM) || c.cumulativeExhumationM < 0.0f
            || !std::isfinite(c.volcanicEdificeM) || c.volcanicEdificeM < 0.0f
            || !std::isfinite(c.coastalRetreatM) || c.coastalRetreatM < 0.0f
            || !std::isfinite(c.erodedStrataTopM) || c.erodedStrataTopM < 0.0f
            || !std::isfinite(c.truncatedAgeYears)
            || !std::isfinite(c.facies.marineCarbonate) || c.facies.marineCarbonate < 0.0f
            || !std::isfinite(c.facies.marineClastic) || c.facies.marineClastic < 0.0f
            || !std::isfinite(c.facies.forelandFlyschMolasse) || c.facies.forelandFlyschMolasse < 0.0f
            || !std::isfinite(c.facies.riftLacustrineEvaporite) || c.facies.riftLacustrineEvaporite < 0.0f
            || !std::isfinite(c.facies.volcanicEdifice) || c.facies.volcanicEdifice < 0.0f)
            return false;
    }
    uint64_t edgeCount = 0;
    r.pod(edgeCount);
    if (!r.ok || (edgeCount != 0 && edgeCount != expectedEdges)) return false;
    fabric.edges.resize(size_t(edgeCount));
    for (auto& e : fabric.edges) {
        r.pod(e.cumulativeThrowM);
        r.pod(e.cumulativeStrikeSlipM);
        r.pod(e.cumulativeThrustM);
        r.pod(e.cumulativeNormalM);
        r.pod(e.cumulativeStrikeSlipAbsM);
        r.pod(e.hangingWallSign);
        uint8_t bnd = 0;
        r.pod(bnd);
        if (!r.ok || !std::isfinite(e.cumulativeThrowM) || !std::isfinite(e.cumulativeStrikeSlipM)
            || !std::isfinite(e.cumulativeThrustM) || e.cumulativeThrustM < 0.0f
            || !std::isfinite(e.cumulativeNormalM) || e.cumulativeNormalM < 0.0f
            || !std::isfinite(e.cumulativeStrikeSlipAbsM) || e.cumulativeStrikeSlipAbsM < 0.0f
            || e.hangingWallSign < -1 || e.hangingWallSign > 1
            || bnd > uint8_t(tectonics::BoundaryClass::PullApart))
            return false;
        e.boundary = tectonics::BoundaryClass(bnd);
    }
    return readAdvectedFaults(r, fabric, expectedEdges);
}

inline void writeIceState(BinWriter& w, const glaciology::IceState& ice) {
    w.vecPod(ice.thicknessM);
    w.vecPod(ice.giaEffectiveLoadM);
    w.vecPod(ice.occupancyYears);
    w.vecPod(ice.fluxIntegralM2);
    w.vecPod(ice.flowFluxVecM2);
    w.vecPod(ice.ablationMeltM3Yr);
    w.vecPod(ice.basalSlideSpeedMYr);
    w.vecPod(ice.basalMeltMYr);
}

inline bool readIceState(BinReader& r, glaciology::IceState& ice, size_t expectedCells) {
    r.vecPod(ice.thicknessM);
    r.vecPod(ice.giaEffectiveLoadM);
    r.vecPod(ice.occupancyYears);
    r.vecPod(ice.fluxIntegralM2);
    r.vecPod(ice.flowFluxVecM2);
    r.vecPod(ice.ablationMeltM3Yr);
    r.vecPod(ice.basalSlideSpeedMYr);
    r.vecPod(ice.basalMeltMYr);
    if (!r.ok) return false;
    const auto validField = [&](const std::vector<float>& v, bool nonNegative = false) {
        if (!v.empty() && v.size() != expectedCells) return false;
        for (float x : v) if (!std::isfinite(x) || (nonNegative && x < 0.0f)) return false;
        return true;
    };
    const auto validDoubleField = [&](const std::vector<double>& v) {
        if (!v.empty() && v.size() != expectedCells) return false;
        for (double x : v) if (!std::isfinite(x) || x < 0.0) return false;
        return true;
    };
    const auto validVec = [&](const std::vector<geometry::Vec3>& v) {
        if (!v.empty() && v.size() != expectedCells) return false;
        for (const auto& q : v) if (!std::isfinite(q.x) || !std::isfinite(q.y) || !std::isfinite(q.z)) return false;
        return true;
    };
    return validField(ice.thicknessM) && validField(ice.giaEffectiveLoadM)
        && validField(ice.occupancyYears) && validField(ice.fluxIntegralM2)
        && validVec(ice.flowFluxVecM2) && validDoubleField(ice.ablationMeltM3Yr)
        && validField(ice.basalSlideSpeedMYr, true) && validField(ice.basalMeltMYr, true);
}

inline void writeOceanCirculation(BinWriter& w, const ocean::OceanCirculationState& oc) {
    w.vecPod(oc.oceanCurrent);
    w.vecPod(oc.seaSurfaceTemp);
    w.vecPod(oc.oceanSalinity);
    w.vecPod(oc.oceanUpwelling);
    w.vecPod(oc.seaIce);
    w.vecPod(oc.saltMassKg);
    w.vecPod(oc.prevMarineDepthM);
    w.pod(oc.overturningStrength);
    w.vecPod(oc.convergenceFog);
    w.vecPod(oc.deepVentilation);
    w.vecPod(oc.anoxiaIndex);
    w.vecPod(oc.blackShaleDepositedM);
}

inline bool readOceanCirculation(BinReader& r, ocean::OceanCirculationState& oc, size_t expectedCells) {
    r.vecPod(oc.oceanCurrent);
    r.vecPod(oc.seaSurfaceTemp);
    r.vecPod(oc.oceanSalinity);
    r.vecPod(oc.oceanUpwelling);
    r.vecPod(oc.seaIce);
    r.vecPod(oc.saltMassKg);
    r.vecPod(oc.prevMarineDepthM);
    r.pod(oc.overturningStrength);
    r.vecPod(oc.convergenceFog);
    r.vecPod(oc.deepVentilation);
    r.vecPod(oc.anoxiaIndex);
    r.vecPod(oc.blackShaleDepositedM);
    if (!r.ok || !std::isfinite(oc.overturningStrength) || oc.overturningStrength < 0.0f) return false;
    if (!oc.saltMassKg.empty() && oc.saltMassKg.size() != expectedCells) return false;
    if (!oc.prevMarineDepthM.empty() && oc.prevMarineDepthM.size() != expectedCells) return false;
    const auto validFloatField = [&](const std::vector<float>& v, bool nonNegative) {
        if (!v.empty() && v.size() != expectedCells) return false;
        for (float x : v) if (!std::isfinite(x) || (nonNegative && x < 0.0f)) return false;
        return true;
    };
    return validFloatField(oc.convergenceFog, true) && validFloatField(oc.deepVentilation, true)
        && validFloatField(oc.anoxiaIndex, true) && validFloatField(oc.blackShaleDepositedM, true);
}

} // namespace derivean::planet
