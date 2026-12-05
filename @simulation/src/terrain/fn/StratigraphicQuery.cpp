#include "terrain/fn/StratigraphicQuery.hpp"

#include "tectonics/fn/GeologicalMemory.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::terrain {
namespace {

bool cellContainsUnit(const tectonics::CellFabric& cell, const tectonics::StratigraphicUnit& probe) {
    const uint8_t n = std::min<uint8_t>(cell.strataCount, uint8_t(tectonics::MaxStratigraphicUnits));
    for (uint8_t i = 0; i < n; ++i) {
        const auto& u = cell.strata[i];
        if (!(u.thicknessM > 1.0e-5f)) continue;
        if (probe.unitId != 0 && u.unitId == probe.unitId) return true;
        if (probe.unitId == 0 && u.unitId == 0 && u.lithology == probe.lithology
            && u.grainClass == probe.grainClass
            && std::abs(double(u.depositionAgeYears) - double(probe.depositionAgeYears)) <= 25.0e6)
            return true;
    }
    return false;
}

bool cellTruncatedUnit(const tectonics::CellFabric& cell, const tectonics::StratigraphicUnit& probe) {
    if (cellContainsUnit(cell, probe)) return false;
    if (probe.unitId != 0 && cell.truncatedUnitId == probe.unitId) return true;
    if (cell.truncatedAgeYears >= 0.0f && probe.depositionAgeYears >= cell.truncatedAgeYears) return true;
    if (cell.strataCount == 0 && cell.erodedStrataTopM > 0.0f) return true;
    return false;
}

struct AccumUnit {
    tectonics::StratigraphicUnit unit{};
    double thicknessSum{};
    double propWeight{};
    double ageSum{};
    double provSum{};
    double poroSum{};
    double cemSum{};
    double compSum{};
    double dipSum{};
    geometry::Vec3 strikeSum{};
    double strikeWeight{};
    uint8_t vertexMask{}; // bit k set once vertex k has contributed a bed (prevents self-merging distinct cycles)
    uint8_t stackOrder{}; // vertical bottom-to-top index tie-breaker for equal-age beds
};

void mergeAccumPair(AccumUnit& a, const AccumUnit& b) {
    if (b.thicknessSum > a.thicknessSum) {
        a.unit.unitId = b.unit.unitId;
        a.unit.lithology = b.unit.lithology;
        a.unit.grainClass = b.unit.grainClass;
    }
    a.thicknessSum += b.thicknessSum;
    a.propWeight += b.propWeight;
    a.ageSum += b.ageSum;
    a.provSum += b.provSum;
    a.poroSum += b.poroSum;
    a.cemSum += b.cemSum;
    a.compSum += b.compSum;
    a.dipSum += b.dipSum;
    a.unit.peakPressurePa = std::max(a.unit.peakPressurePa, b.unit.peakPressurePa);
    a.unit.peakTempK = std::max(a.unit.peakTempK, b.unit.peakTempK);
    a.unit.hydrothermalAlteration = std::max(a.unit.hydrothermalAlteration, b.unit.hydrothermalAlteration);
    a.unit.intrusivePulseTempK = std::max(a.unit.intrusivePulseTempK, b.unit.intrusivePulseTempK);
    a.unit.intrusivePulseAgeYears = std::max(a.unit.intrusivePulseAgeYears, b.unit.intrusivePulseAgeYears);
    a.vertexMask = uint8_t(a.vertexMask | b.vertexMask);
    a.stackOrder = std::min(a.stackOrder, b.stackOrder);
    if (b.strikeWeight > 0.0) {
        const geometry::Vec3 aligned = (a.strikeWeight > 0.0 && dot(a.strikeSum, b.strikeSum) < 0.0)
            ? -b.strikeSum : b.strikeSum;
        a.strikeSum = a.strikeSum + aligned;
        a.strikeWeight += b.strikeWeight;
    }
}

} // namespace

void sampleStratigraphicStack(const grid::IcoGrid& grid,
                              std::span<const tectonics::CellFabric> cells,
                              const grid::TriangleSample& tri,
                              std::size_t domCell,
                              double /*domWeight*/,
                              geometry::Vec3 unitDir,
                              std::array<tectonics::StratigraphicUnit, tectonics::MaxStratigraphicUnits>& outStrata,
                              uint8_t& outCount,
                              uint32_t& outTruncatedUnitId,
                              float& outSurfaceCompetence,
                              float& outMaxContrast) {
    outStrata = {};
    outCount = 0;
    outTruncatedUnitId = cells[domCell].truncatedUnitId;

    std::array<AccumUnit, tectonics::MaxStratigraphicUnits * 3> accum{};
    std::size_t accumCount = 0;

    for (int k = 0; k < 3; ++k) {
        const double w = tri.w[k];
        if (!(w > 0.0)) continue;
        const std::size_t vi = std::size_t(tri.v[k]);
        const auto& cell = cells[vi];
        const uint8_t n = std::min<uint8_t>(cell.strataCount, uint8_t(tectonics::MaxStratigraphicUnits));
        const geometry::Vec3 vNormal = grid.centre[vi];
        for (uint8_t s = 0; s < n; ++s) {
            const auto& u = cell.strata[s];
            const double h = std::max(0.0, double(u.thicknessM));
            if (!(h > 1.0e-5)) continue;

            // Non-regenerating multi-bed & triple-junction erosional truncation guard:
            // suppress any unit whose combined barycentric eroded/truncated support across
            // the containing triangle is >= 0.5 (never regenerate removed beds from neighbors).
            double erodedWeight = 0.0;
            for (int m = 0; m < 3; ++m) {
                if (tri.w[m] > 0.0 && cellTruncatedUnit(cells[std::size_t(tri.v[m])], u))
                    erodedWeight += tri.w[m];
            }
            if (erodedWeight >= 0.5) continue;

            std::size_t slot = accumCount;
            const uint8_t vBit = uint8_t(1u << k);
            for (std::size_t a = 0; a < accumCount; ++a) {
                if ((accum[a].vertexMask & vBit) != 0u) continue;
                const bool idMatch = (u.unitId != 0 && accum[a].unit.unitId == u.unitId);
                const bool compatMatch = (u.unitId == 0 && accum[a].unit.unitId == 0
                    && accum[a].unit.lithology == u.lithology && accum[a].unit.grainClass == u.grainClass
                    && std::abs(double(accum[a].unit.depositionAgeYears) - double(u.depositionAgeYears)) <= 25.0e6);
                if (idMatch || compatMatch) { slot = a; break; }
            }
            const double contribH = w * h;
            if (slot == accumCount) {
                if (accumCount >= accum.size()) continue;
                accum[accumCount++] = {
                    .unit = u, .thicknessSum = contribH, .propWeight = contribH,
                    .ageSum = contribH * double(u.depositionAgeYears), .provSum = contribH * double(u.provenanceFelsicShare),
                    .poroSum = contribH * double(u.porosity), .cemSum = contribH * double(u.cementation),
                    .compSum = contribH * double(u.competence), .dipSum = contribH * double(u.beddingDipRad),
                    .vertexMask = vBit, .stackOrder = s,
                };
                if (length(u.beddingStrike) > 0.5) {
                    const geometry::Vec3 st = tectonics::parallelTransportTangentS2(u.beddingStrike, vNormal, unitDir);
                    if (length(st) > 0.5) { accum[slot].strikeSum = st * contribH; accum[slot].strikeWeight = contribH; }
                }
            } else {
                auto& dst = accum[slot];
                dst.vertexMask = uint8_t(dst.vertexMask | vBit);
                dst.stackOrder = std::min(dst.stackOrder, s);
                dst.thicknessSum += contribH; dst.propWeight += contribH;
                dst.ageSum += contribH * double(u.depositionAgeYears); dst.provSum += contribH * double(u.provenanceFelsicShare);
                dst.poroSum += contribH * double(u.porosity); dst.cemSum += contribH * double(u.cementation);
                dst.compSum += contribH * double(u.competence); dst.dipSum += contribH * double(u.beddingDipRad);
                dst.unit.peakPressurePa = std::max(dst.unit.peakPressurePa, u.peakPressurePa);
                dst.unit.peakTempK = std::max(dst.unit.peakTempK, u.peakTempK);
                dst.unit.hydrothermalAlteration = std::max(dst.unit.hydrothermalAlteration, u.hydrothermalAlteration);
                dst.unit.intrusivePulseTempK = std::max(dst.unit.intrusivePulseTempK, u.intrusivePulseTempK);
                dst.unit.intrusivePulseAgeYears = std::max(dst.unit.intrusivePulseAgeYears, u.intrusivePulseAgeYears);
                if (length(u.beddingStrike) > 0.5) {
                    const geometry::Vec3 st = tectonics::parallelTransportTangentS2(u.beddingStrike, vNormal, unitDir);
                    if (length(st) > 0.5) {
                        const geometry::Vec3 aligned = (dst.strikeWeight > 0.0 && dot(dst.strikeSum, st) < 0.0) ? -st : st;
                        dst.strikeSum = dst.strikeSum + aligned * contribH;
                        dst.strikeWeight += contribH;
                    }
                }
            }
        }
    }

    std::sort(accum.begin(), accum.begin() + std::ptrdiff_t(accumCount),
              [](const AccumUnit& a, const AccumUnit& b) {
                  const double ageA = a.propWeight > 0.0 ? a.ageSum / a.propWeight : 0.0;
                  const double ageB = b.propWeight > 0.0 ? b.ageSum / b.propWeight : 0.0;
                  return ageA != ageB ? ageA < ageB
                      : (a.stackOrder != b.stackOrder ? a.stackOrder < b.stackOrder : a.unit.unitId < b.unit.unitId);
              });

    // When crossing two basins with > MaxStratigraphicUnits total beds, merge the most compatible
    // adjacent older beds so youngest surface cap units are never silently truncated.
    while (accumCount > tectonics::MaxStratigraphicUnits) {
        std::size_t bestIdx = 0;
        double bestCost = std::numeric_limits<double>::infinity();
        for (std::size_t i = 0; i + 1 < accumCount; ++i) {
            const double cA = accum[i].propWeight > 0.0 ? accum[i].compSum / accum[i].propWeight : 0.5;
            const double cB = accum[i + 1].propWeight > 0.0 ? accum[i + 1].compSum / accum[i + 1].propWeight : 0.5;
            const double cost = (accum[i].unit.lithology == accum[i + 1].unit.lithology ? 0.0 : 100.0)
                + 20.0 * std::abs(cA - cB) + 0.5 * double(i);
            if (cost < bestCost) { bestCost = cost; bestIdx = i; }
        }
        mergeAccumPair(accum[bestIdx], accum[bestIdx + 1]);
        for (std::size_t i = bestIdx + 1; i + 1 < accumCount; ++i) accum[i] = accum[i + 1];
        --accumCount;
    }

    for (std::size_t i = 0; i < accumCount && outCount < tectonics::MaxStratigraphicUnits; ++i) {
        const auto& a = accum[i];
        if (!(a.thicknessSum > 1.0e-4) || !(a.propWeight > 0.0)) continue;
        tectonics::StratigraphicUnit u = a.unit;
        const double invW = 1.0 / a.propWeight;
        u.thicknessM = float(a.thicknessSum);
        u.depositionAgeYears = float(a.ageSum * invW);
        u.provenanceFelsicShare = float(std::clamp(a.provSum * invW, 0.0, 1.0));
        u.porosity = float(std::clamp(a.poroSum * invW, 0.0, 1.0));
        u.cementation = float(std::clamp(a.cemSum * invW, 0.0, 1.0));
        u.competence = float(std::clamp(a.compSum * invW, 0.05, 0.98));
        u.beddingDipRad = float(std::max(0.0, a.dipSum * invW));
        if (a.strikeWeight > 0.0) {
            const geometry::Vec3 t = a.strikeSum - unitDir * dot(a.strikeSum, unitDir);
            if (length(t) > 1.0e-12) u.beddingStrike = normalized(t);
        }
        outStrata[outCount++] = u;
    }

    outSurfaceCompetence = outCount > 0 ? outStrata[outCount - 1].competence : 0.75f;
    outMaxContrast = 0.0f;
    for (uint8_t i = 0; i + 1 < outCount; ++i)
        outMaxContrast = std::max(outMaxContrast, std::abs(outStrata[i + 1].competence - outStrata[i].competence));
}

material::Material stratigraphicMaterialOf(const tectonics::StratigraphicUnit& u) {
    // Contact metamorphism from magmatic intrusion pulses (#20; Jaeger 1957);
    // extrusive volcanic caps retain their igneous lithology rather than turning into hornfels.
    const bool isVolcanicCap = u.lithology == tectonics::StratigraphicLithology::VolcanicBasalt
                            || u.lithology == tectonics::StratigraphicLithology::VolcanicFelsic;
    if (u.intrusivePulseTempK >= 820.0f && !isVolcanicCap) {
        return u.lithology == tectonics::StratigraphicLithology::Limestone
            ? material::Material::Marble : material::Material::Hornfels;
    }
    if (u.hydrothermalAlteration >= 0.65f) return material::Material::OreVein;

    switch (u.lithology) {
    case tectonics::StratigraphicLithology::Limestone:
        return u.peakTempK >= 773.0f ? material::Material::Marble : material::Material::Limestone;
    case tectonics::StratigraphicLithology::Mudstone:
        if (u.peakTempK >= 673.0f) return material::Material::Schist;
        return u.cementation >= 0.45f ? material::Material::Shale : material::Material::Mudstone;
    case tectonics::StratigraphicLithology::Sandstone:
        return u.peakTempK >= 723.0f ? material::Material::Quartzite : material::Material::Sandstone;
    case tectonics::StratigraphicLithology::Conglomerate: return material::Material::Conglomerate;
    case tectonics::StratigraphicLithology::Evaporite: return material::Material::RockSalt;
    case tectonics::StratigraphicLithology::VolcanicBasalt: return material::Material::Basalt;
    case tectonics::StratigraphicLithology::VolcanicFelsic: return material::Material::Rhyolite;
    case tectonics::StratigraphicLithology::Hornfels: return material::Material::Hornfels;
    case tectonics::StratigraphicLithology::Metamorphic: return material::Material::Gneiss;
    }
    return material::Material::Mudstone;
}

} // namespace derivean::terrain
