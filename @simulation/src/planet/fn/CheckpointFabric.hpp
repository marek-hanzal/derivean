#pragma once

#include "planet/fn/CheckpointCodec.hpp"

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
        w.pod(c.peakBurialM);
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
    }
    w.pod(uint64_t(fabric.edges.size()));
    for (const auto& e : fabric.edges) {
        w.pod(e.cumulativeThrowM);
        w.pod(e.cumulativeStrikeSlipM);
        w.pod(uint8_t(e.boundary));
    }
}

inline bool readStructuralFabric(BinReader& r, tectonics::StructuralFabric& fabric,
                                 size_t expectedCells, size_t expectedEdges) {
    uint64_t cellCount = 0;
    r.pod(cellCount);
    if (!r.ok || (cellCount != 0 && cellCount != expectedCells)) return false;
    fabric.cells.resize(size_t(cellCount));
    for (auto& c : fabric.cells) {
        r.pod(c.principalAxis);
        r.pod(c.anisotropy);
        r.pod(c.cumulativeThrustM);
        r.pod(c.cumulativeNormalM);
        r.pod(c.cumulativeStrikeSlipM);
        r.pod(c.peakBurialM);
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
        if (!std::isfinite(c.principalAxis.x) || !std::isfinite(c.principalAxis.y)
            || !std::isfinite(c.principalAxis.z) || !std::isfinite(c.anisotropy)
            || !std::isfinite(c.cumulativeThrustM) || !std::isfinite(c.cumulativeNormalM)
            || !std::isfinite(c.cumulativeStrikeSlipM) || !std::isfinite(c.peakBurialM)
            || !std::isfinite(c.cumulativeExhumationM) || !std::isfinite(c.volcanicEdificeM)
            || !std::isfinite(c.coastalRetreatM) || !std::isfinite(c.facies.marineCarbonate)
            || !std::isfinite(c.facies.marineClastic) || !std::isfinite(c.facies.forelandFlyschMolasse)
            || !std::isfinite(c.facies.riftLacustrineEvaporite) || !std::isfinite(c.facies.volcanicEdifice))
            return false;
    }
    uint64_t edgeCount = 0;
    r.pod(edgeCount);
    if (!r.ok || (edgeCount != 0 && edgeCount != expectedEdges)) return false;
    fabric.edges.resize(size_t(edgeCount));
    for (auto& e : fabric.edges) {
        r.pod(e.cumulativeThrowM);
        r.pod(e.cumulativeStrikeSlipM);
        uint8_t bnd = 0;
        r.pod(bnd);
        if (!r.ok || !std::isfinite(e.cumulativeThrowM) || !std::isfinite(e.cumulativeStrikeSlipM)
            || bnd > uint8_t(tectonics::BoundaryClass::PullApart))
            return false;
        e.boundary = tectonics::BoundaryClass(bnd);
    }
    return r.ok;
}

inline void writeIceState(BinWriter& w, const glaciology::IceState& ice) {
    w.vecPod(ice.thicknessM);
    w.vecPod(ice.giaEffectiveLoadM);
    w.vecPod(ice.occupancyYears);
    w.vecPod(ice.fluxIntegralM2);
}

inline bool readIceState(BinReader& r, glaciology::IceState& ice, size_t expectedCells) {
    r.vecPod(ice.thicknessM);
    r.vecPod(ice.giaEffectiveLoadM);
    r.vecPod(ice.occupancyYears);
    r.vecPod(ice.fluxIntegralM2);
    if (!r.ok) return false;
    const auto validField = [&](const std::vector<float>& v) {
        if (!v.empty() && v.size() != expectedCells) return false;
        for (float x : v) if (!std::isfinite(x)) return false;
        return true;
    };
    return validField(ice.thicknessM) && validField(ice.giaEffectiveLoadM)
        && validField(ice.occupancyYears) && validField(ice.fluxIntegralM2);
}

} // namespace derivean::planet
