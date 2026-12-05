#include "tectonics/fn/CrustTransportInternal.hpp"

#include "tectonics/fn/GeologicalMemory.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::tectonics {
namespace {

void mergeStrataUnitInto(StratigraphicUnit& dst, double& dstW,
                         const StratigraphicUnit& src, double srcW,
                         geometry::Vec3 srcNormal, geometry::Vec3 dstNormal) {
    const double wTot = dstW + srcW;
    if (!(wTot > 0.0)) return;
    const double invW = 1.0 / wTot;
    dst.depositionAgeYears = float((double(dst.depositionAgeYears) * dstW + double(src.depositionAgeYears) * srcW) * invW);
    dst.provenanceFelsicShare = float(std::clamp(
        (double(dst.provenanceFelsicShare) * dstW + double(src.provenanceFelsicShare) * srcW) * invW, 0.0, 1.0));
    dst.porosity = float(std::clamp((double(dst.porosity) * dstW + double(src.porosity) * srcW) * invW, 0.0, 1.0));
    dst.cementation = float(std::clamp((double(dst.cementation) * dstW + double(src.cementation) * srcW) * invW, 0.0, 1.0));
    dst.competence = float(std::clamp((double(dst.competence) * dstW + double(src.competence) * srcW) * invW, 0.05, 0.98));
    dst.peakPressurePa = std::max(dst.peakPressurePa, src.peakPressurePa);
    dst.peakTempK = std::max(dst.peakTempK, src.peakTempK);
    dst.beddingDipRad = float((double(dst.beddingDipRad) * dstW + double(src.beddingDipRad) * srcW) * invW);
    if (length(src.beddingStrike) > 0.5) {
        const geometry::Vec3 transported = parallelTransportTangentS2(src.beddingStrike, srcNormal, dstNormal);
        if (length(dst.beddingStrike) > 0.5 && length(transported) > 0.5) {
            const geometry::Vec3 aligned = dot(dst.beddingStrike, transported) >= 0.0 ? transported : -transported;
            const geometry::Vec3 sum = dst.beddingStrike * dstW + aligned * srcW;
            const geometry::Vec3 proj = sum - dstNormal * dot(sum, dstNormal);
            if (length(proj) > 1.0e-12) dst.beddingStrike = normalized(proj);
        } else if (length(transported) > 0.5) {
            dst.beddingStrike = transported;
        }
    }
    dst.hydrothermalAlteration = std::max(dst.hydrothermalAlteration, src.hydrothermalAlteration);
    dst.intrusivePulseTempK = std::max(dst.intrusivePulseTempK, src.intrusivePulseTempK);
    dst.intrusivePulseAgeYears = std::max(dst.intrusivePulseAgeYears, src.intrusivePulseAgeYears);
    if (srcW > dstW) {
        dst.lithology = src.lithology;
        dst.grainClass = src.grainClass;
        if (src.unitId != 0) dst.unitId = src.unitId;
    }
    dstW = wTot;
}

void mergeStrataSlot(ColumnFabric& dst, const StratigraphicUnit& srcUnit, double srcWeight,
                     geometry::Vec3 srcNormal, geometry::Vec3 dstNormal) {
    if (!(srcWeight > 0.0)) return;
    // 1. Exact regional unitId match preserves cross-tile formations and exact layering without mixing.
    for (uint8_t i = 0; i < dst.strataCount; ++i) {
        auto& d = dst.strata[i];
        const bool idMatch = (srcUnit.unitId != 0 && d.unitId == srcUnit.unitId);
        const bool compatMatch = (srcUnit.unitId == 0 && d.unitId == 0
            && d.lithology == srcUnit.lithology && d.grainClass == srcUnit.grainClass
            && std::abs(double(d.depositionAgeYears) - double(srcUnit.depositionAgeYears)) <= 30.0e6);
        if (idMatch || compatMatch) {
            mergeStrataUnitInto(d, dst.strataWeight[i], srcUnit, srcWeight, srcNormal, dstNormal);
            return;
        }
    }

    StratigraphicUnit clean = srcUnit;
    if (length(clean.beddingStrike) > 0.5 && length(srcNormal) > 0.5)
        clean.beddingStrike = parallelTransportTangentS2(clean.beddingStrike, srcNormal, dstNormal);

    // 2. If full, prefer merging same-lithology beds (adjacent first, then closest/oldest
    // non-adjacent) to preserve rock-type volume totals; merge dissimilar beds only as a last resort.
    if (dst.strataCount == MaxStratigraphicUnits) {
        std::size_t bestI = 0, bestJ = 1;
        double bestCost = std::numeric_limits<double>::infinity();
        bool foundSameLith = false;
        for (std::size_t i = 0; i < MaxStratigraphicUnits; ++i) {
            for (std::size_t j = i + 1; j < MaxStratigraphicUnits; ++j) {
                if (dst.strata[i].lithology != dst.strata[j].lithology) continue;
                const double gapPen = 10.0 * double(j - i - 1);
                const double compPen = 20.0 * std::abs(double(dst.strata[i].competence) - double(dst.strata[j].competence));
                const double agePen = std::abs(double(dst.strata[i].depositionAgeYears) - double(dst.strata[j].depositionAgeYears)) * 1.0e-8;
                const double cost = gapPen + compPen + agePen + 0.5 * double(i);
                if (!foundSameLith || cost < bestCost) {
                    foundSameLith = true;
                    bestCost = cost;
                    bestI = i;
                    bestJ = j;
                }
            }
        }
        if (!foundSameLith) {
            for (std::size_t k = 0; k + 1 < MaxStratigraphicUnits; ++k) {
                const double compPen = 20.0 * std::abs(double(dst.strata[k].competence) - double(dst.strata[k + 1].competence));
                const double agePen = std::abs(double(dst.strata[k].depositionAgeYears) - double(dst.strata[k + 1].depositionAgeYears)) * 1.0e-8;
                const double cost = compPen + agePen + 0.5 * double(k);
                if (cost < bestCost) { bestCost = cost; bestI = k; bestJ = k + 1; }
            }
        }
        StratigraphicUnit merged = dst.strata[bestI];
        double mergedW = dst.strataWeight[bestI];
        mergeStrataUnitInto(merged, mergedW, dst.strata[bestJ], dst.strataWeight[bestJ], dstNormal, dstNormal);
        std::array<StratigraphicUnit, MaxStratigraphicUnits> kept{};
        std::array<double, MaxStratigraphicUnits> keptW{};
        std::size_t keptCount = 0;
        for (std::size_t k = 0; k < MaxStratigraphicUnits; ++k) {
            if (k == bestI || k == bestJ) continue;
            kept[keptCount] = dst.strata[k];
            keptW[keptCount] = dst.strataWeight[k];
            ++keptCount;
        }
        std::size_t mpos = keptCount;
        while (mpos > 0 && kept[mpos - 1].depositionAgeYears >= merged.depositionAgeYears) {
            kept[mpos] = kept[mpos - 1];
            keptW[mpos] = keptW[mpos - 1];
            --mpos;
        }
        kept[mpos] = merged;
        keptW[mpos] = mergedW;
        ++keptCount;
        for (std::size_t k = 0; k < keptCount; ++k) {
            dst.strata[k] = kept[k];
            dst.strataWeight[k] = keptW[k];
        }
        dst.strataCount = uint8_t(keptCount);
    }

    // 3. Insert in chronological bottom-to-top order (ascending depositionAgeYears).
    uint8_t pos = dst.strataCount;
    while (pos > 0 && dst.strata[pos - 1].depositionAgeYears > clean.depositionAgeYears) {
        dst.strata[pos] = dst.strata[pos - 1];
        dst.strataWeight[pos] = dst.strataWeight[pos - 1];
        --pos;
    }
    dst.strata[pos] = clean;
    dst.strataWeight[pos] = srcWeight;
    ++dst.strataCount;
}

} // namespace

void splitFabricMemoryShare(ColumnFabric& rem, ColumnFabric& out, double familyFrac, double strataFrac) {
    out.familyCount = rem.familyCount;
    for (uint8_t k = 0; k < rem.familyCount; ++k) {
        out.families[k] = rem.families[k];
        const double v = rem.familyWeight[k] * familyFrac;
        rem.familyWeight[k] -= v;
        out.familyWeight[k] = v;
    }
    out.strataCount = rem.strataCount;
    for (uint8_t k = 0; k < rem.strataCount; ++k) {
        out.strata[k] = rem.strata[k];
        const double v = rem.strataWeight[k] * strataFrac;
        rem.strataWeight[k] -= v;
        out.strataWeight[k] = v;
    }
    out.truncatedUnitId = rem.truncatedUnitId;
    out.truncatedAgeYears = rem.truncatedAgeYears;
    out.sourceNormal = rem.sourceNormal;
}

void mergeFabricMemoryInto(ColumnFabric& dst, const ColumnFabric& src, geometry::Vec3 dstNormal) {
    const geometry::Vec3 srcNormal = length(src.sourceNormal) > 0.5 ? src.sourceNormal : dstNormal;
    for (uint8_t k = 0; k < src.familyCount; ++k) {
        if (!(src.familyWeight[k] > 0.0)) continue;
        StructuralFamily transported = src.families[k];
        transported.strikeAxis = parallelTransportTangentS2(transported.strikeAxis, srcNormal, dstNormal);
        mergeWeightedFamilies(dst.families, dst.familyWeight, dst.familyCount,
                              dstNormal, transported, src.familyWeight[k]);
    }
    for (uint8_t k = 0; k < src.strataCount; ++k) {
        if (!(src.strataWeight[k] > 0.0)) continue;
        mergeStrataSlot(dst, src.strata[k], src.strataWeight[k], srcNormal, dstNormal);
    }
}

void unpackFabricMemory(const ColumnFabric& acc, double invSupport, double invArea, CellFabric& out) {
    out.familyCount = 0;
    for (uint8_t k = 0; k < acc.familyCount && k < MaxStructuralFamilies; ++k) {
        const float inten = float(std::clamp(acc.familyWeight[k] * invSupport, 0.0, 1.0));
        if (!(inten > 1.0e-4f)) continue;
        StructuralFamily f = acc.families[k];
        f.intensity = inten;
        out.families[out.familyCount++] = f;
    }
    sortStructuralFamilies(out.families, out.familyCount);

    out.strataCount = 0;
    for (uint8_t k = 0; k < acc.strataCount && k < MaxStratigraphicUnits; ++k) {
        const double thick = std::max(0.0, acc.strataWeight[k] * invArea);
        if (!(thick > 1.0e-4)) continue;
        StratigraphicUnit u = acc.strata[k];
        u.thicknessM = thick;
        out.strata[out.strataCount++] = u;
    }
    out.truncatedUnitId = acc.truncatedUnitId;
    out.truncatedAgeYears = acc.truncatedAgeYears;
}

} // namespace derivean::tectonics
