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

void mergeStrataSlot(ColumnFabricMemory& dstMem, uint8_t& dstStrataCount,
                     const StratigraphicUnit& srcUnit, double srcWeight,
                     geometry::Vec3 srcNormal, geometry::Vec3 dstNormal) {
    if (!(srcWeight > 0.0)) return;
    // 1. Exact regional unitId match preserves cross-tile formations and exact layering without mixing.
    for (uint8_t i = 0; i < dstStrataCount; ++i) {
        auto& d = dstMem.strata[i];
        const bool idMatch = (srcUnit.unitId != 0 && d.unitId == srcUnit.unitId);
        const bool compatMatch = (srcUnit.unitId == 0 && d.unitId == 0
            && d.lithology == srcUnit.lithology && d.grainClass == srcUnit.grainClass
            && std::abs(double(d.depositionAgeYears) - double(srcUnit.depositionAgeYears)) <= 30.0e6);
        if (idMatch || compatMatch) {
            mergeStrataUnitInto(d, dstMem.strataWeight[i], srcUnit, srcWeight, srcNormal, dstNormal);
            return;
        }
    }

    StratigraphicUnit clean = srcUnit;
    if (length(clean.beddingStrike) > 0.5 && length(srcNormal) > 0.5)
        clean.beddingStrike = parallelTransportTangentS2(clean.beddingStrike, srcNormal, dstNormal);

    // 2. If full, index all 7 beds in-place (avoiding full StratigraphicUnit[7]/[6] array copies),
    // choosing the best same-lithology merge first (adjacent, then closest/oldest non-adjacent).
    if (dstStrataCount == MaxStratigraphicUnits) {
        constexpr std::size_t Total = MaxStratigraphicUnits + 1;
        constexpr uint8_t CleanTag = uint8_t(MaxStratigraphicUnits);
        constexpr uint8_t MergedTag = uint8_t(MaxStratigraphicUnits + 1);
        std::array<uint8_t, Total> order{0, 1, 2, 3, 4, 5, CleanTag};
        std::size_t ins = MaxStratigraphicUnits;
        while (ins > 0 && dstMem.strata[order[ins - 1]].depositionAgeYears > clean.depositionAgeYears) {
            order[ins] = order[ins - 1];
            --ins;
        }
        order[ins] = CleanTag;

        const auto unitAt = [&](uint8_t id) -> const StratigraphicUnit& {
            return id < MaxStratigraphicUnits ? dstMem.strata[id] : clean;
        };
        const auto weightAt = [&](uint8_t id) -> double {
            return id < MaxStratigraphicUnits ? dstMem.strataWeight[id] : srcWeight;
        };

        std::size_t bestI = 0, bestJ = 1;
        double bestCost = std::numeric_limits<double>::infinity();
        bool foundSameLith = false;
        for (std::size_t i = 0; i < Total; ++i) {
            const auto& uI = unitAt(order[i]);
            for (std::size_t j = i + 1; j < Total; ++j) {
                const auto& uJ = unitAt(order[j]);
                if (uI.lithology != uJ.lithology) continue;
                const double surfacePen = (j == Total - 1) ? 1000.0 : 0.0;
                const double gapPen = 10.0 * double(j - i - 1);
                const double compPen = 20.0 * std::abs(double(uI.competence) - double(uJ.competence));
                const double agePen = std::abs(double(uI.depositionAgeYears) - double(uJ.depositionAgeYears)) * 1.0e-8;
                const double cost = surfacePen + gapPen + compPen + agePen + 0.5 * double(i);
                if (!foundSameLith || cost < bestCost) {
                    foundSameLith = true; bestCost = cost; bestI = i; bestJ = j;
                }
            }
        }
        if (!foundSameLith) {
            for (std::size_t k = 0; k + 2 < Total; ++k) {
                const auto& uA = unitAt(order[k]);
                const auto& uB = unitAt(order[k + 1]);
                const double compPen = 20.0 * std::abs(double(uA.competence) - double(uB.competence));
                const double agePen = std::abs(double(uA.depositionAgeYears) - double(uB.depositionAgeYears)) * 1.0e-8;
                const double cost = compPen + agePen + 0.5 * double(k);
                if (cost < bestCost) { bestCost = cost; bestI = k; bestJ = k + 1; }
            }
        }

        StratigraphicUnit merged = unitAt(order[bestI]);
        double mergedW = weightAt(order[bestI]);
        const auto& uBestJ = unitAt(order[bestJ]);
        mergeStrataUnitInto(merged, mergedW, uBestJ, weightAt(order[bestJ]), dstNormal, dstNormal);
        if (bestJ == Total - 1) {
            merged.depositionAgeYears = uBestJ.depositionAgeYears;
            if (uBestJ.unitId != 0) merged.unitId = uBestJ.unitId;
        }

        std::array<uint8_t, MaxStratigraphicUnits> keptIdx{};
        std::size_t keptCount = 0;
        for (std::size_t k = 0; k < Total; ++k)
            if (k != bestI && k != bestJ) keptIdx[keptCount++] = order[k];
        std::size_t mpos = keptCount;
        while (mpos > 0 && unitAt(keptIdx[mpos - 1]).depositionAgeYears > merged.depositionAgeYears) {
            keptIdx[mpos] = keptIdx[mpos - 1];
            --mpos;
        }
        keptIdx[mpos] = MergedTag;

        // Surviving existing indices in keptIdx are strictly increasing, so left-shifts (src > dst)
        // and right-shifts (src < dst) are mutually non-overlapping and execute safely in-place.
        for (std::size_t p = 0; p < MaxStratigraphicUnits; ++p)
            if (const uint8_t src = keptIdx[p]; src < MaxStratigraphicUnits && src > p) {
                dstMem.strata[p] = dstMem.strata[src]; dstMem.strataWeight[p] = dstMem.strataWeight[src];
            }
        for (std::size_t p = MaxStratigraphicUnits; p-- > 0;)
            if (const uint8_t src = keptIdx[p]; src < MaxStratigraphicUnits && src < p) {
                dstMem.strata[p] = dstMem.strata[src]; dstMem.strataWeight[p] = dstMem.strataWeight[src];
            }
        for (std::size_t p = 0; p < MaxStratigraphicUnits; ++p) {
            if (keptIdx[p] == CleanTag) { dstMem.strata[p] = clean; dstMem.strataWeight[p] = srcWeight; }
            else if (keptIdx[p] == MergedTag) { dstMem.strata[p] = merged; dstMem.strataWeight[p] = mergedW; }
        }
        dstStrataCount = uint8_t(MaxStratigraphicUnits);
        return;
    }

    // 3. Insert in chronological bottom-to-top order (ascending depositionAgeYears).
    uint8_t pos = dstStrataCount;
    while (pos > 0 && dstMem.strata[pos - 1].depositionAgeYears > clean.depositionAgeYears) {
        dstMem.strata[pos] = dstMem.strata[pos - 1];
        dstMem.strataWeight[pos] = dstMem.strataWeight[pos - 1];
        --pos;
    }
    dstMem.strata[pos] = clean;
    dstMem.strataWeight[pos] = srcWeight;
    ++dstStrataCount;
}

} // namespace

void splitFabricMemoryShare(const ColumnFabricMemory& initialMem, ColumnFabricMemory& remMem,
                            ColumnFabricMemory& outMem, uint8_t familyCount, uint8_t strataCount,
                            double familyFrac, const StrataShipFracs& strataFracs,
                            std::array<double, MaxStratigraphicUnits>* remStrataF,
                            std::array<double, MaxStratigraphicUnits>* remStrataB) {
    for (uint8_t k = 0; k < familyCount; ++k) {
        outMem.families[k] = remMem.families[k];
        const double v = remMem.familyWeight[k] * familyFrac;
        remMem.familyWeight[k] -= v; outMem.familyWeight[k] = v;
    }
    for (uint8_t k = 0; k < strataCount; ++k) {
        outMem.strata[k] = remMem.strata[k];
        const auto lith = remMem.strata[k].lithology;
        if (lith == StratigraphicLithology::VolcanicFelsic || lith == StratigraphicLithology::VolcanicBasalt) {
            const bool isF = (lith == StratigraphicLithology::VolcanicFelsic);
            const double frac = isF ? strataFracs.felsicRock : strataFracs.basaltRock;
            const bool drain = strataFracs.drainAll || (isF ? strataFracs.drainFelsicRock : strataFracs.drainBasaltRock);
            const double v = drain ? remMem.strataWeight[k] : std::min(remMem.strataWeight[k], initialMem.strataWeight[k] * frac);
            remMem.strataWeight[k] -= v; outMem.strataWeight[k] = v;
        } else {
            const double f0 = std::clamp(double(initialMem.strata[k].provenanceFelsicShare), 0.0, 1.0);
            const double initW = initialMem.strataWeight[k];
            const double curShare = std::clamp(double(remMem.strata[k].provenanceFelsicShare), 0.0, 1.0);
            const double curF = remStrataF ? (*remStrataF)[k] : remMem.strataWeight[k] * curShare;
            const double curB = remStrataB ? (*remStrataB)[k] : remMem.strataWeight[k] * (1.0 - curShare);
            const double sF = (strataFracs.drainAll || strataFracs.drainFelsicSed) ? curF : std::min(curF, initW * f0 * strataFracs.felsicSed);
            const double sB = (strataFracs.drainAll || strataFracs.drainBasaltSed) ? curB : std::min(curB, initW * (1.0 - f0) * strataFracs.basaltSed);
            const double newRemF = curF - sF, newRemB = curB - sB;
            if (remStrataF) (*remStrataF)[k] = newRemF;
            if (remStrataB) (*remStrataB)[k] = newRemB;
            const double shipW = sF + sB, remW = newRemF + newRemB;
            outMem.strataWeight[k] = shipW; remMem.strataWeight[k] = remW;
            if (shipW > 0.0) outMem.strata[k].provenanceFelsicShare = float(std::clamp(sF / shipW, 0.0, 1.0));
            if (remW > 0.0) remMem.strata[k].provenanceFelsicShare = float(std::clamp(newRemF / remW, 0.0, 1.0));
        }
    }
}

void mergeFabricMemoryInto(ColumnFabricMemory& dstMem, uint8_t& dstFamCount, uint8_t& dstStrataCount,
                           std::array<geometry::Vec3, MaxStructuralFamilies>& dstFamNormals, uint8_t& cachedNormalCount,
                           const ColumnFabricMemory& srcMem, uint8_t srcFamCount, uint8_t srcStrataCount,
                           geometry::Vec3 srcNormal, geometry::Vec3 dstNormal) {
    const geometry::Vec3 fromNormal = length(srcNormal) > 0.5 ? srcNormal : dstNormal;
    for (uint8_t k = 0; k < srcFamCount; ++k) {
        if (!(srcMem.familyWeight[k] > 0.0)) continue;
        StructuralFamily transported = srcMem.families[k];
        transported.strikeAxis = parallelTransportTangentS2(transported.strikeAxis, fromNormal, dstNormal);
        mergeWeightedFamiliesCached(dstMem.families, dstMem.familyWeight, dstFamCount,
                                    dstFamNormals, cachedNormalCount, dstNormal, transported, srcMem.familyWeight[k]);
    }
    for (uint8_t k = 0; k < srcStrataCount; ++k)
        if (srcMem.strataWeight[k] > 0.0)
            mergeStrataSlot(dstMem, dstStrataCount, srcMem.strata[k], srcMem.strataWeight[k], fromNormal, dstNormal);
}

void unpackFabricMemory(const ColumnFabricCore& accCore, const ColumnFabricMemory* accMem,
                        double invSupport, double invArea, CellFabric& out) {
    out.familyCount = 0; out.strataCount = 0;
    if (accMem) {
        for (uint8_t k = 0; k < accCore.familyCount && k < MaxStructuralFamilies; ++k) {
            const float inten = float(std::clamp(accMem->familyWeight[k] * invSupport, 0.0, 1.0));
            if (!(inten > 1.0e-4f)) continue;
            StructuralFamily f = accMem->families[k]; f.intensity = inten;
            out.families[out.familyCount++] = f;
        }
        sortStructuralFamilies(out.families, out.familyCount);
        for (uint8_t k = 0; k < accCore.strataCount && k < MaxStratigraphicUnits; ++k) {
            const double thick = std::max(0.0, accMem->strataWeight[k] * invArea);
            if (!(thick > 1.0e-4)) continue;
            StratigraphicUnit u = accMem->strata[k]; u.thicknessM = thick;
            out.strata[out.strataCount++] = u;
        }
    }
    out.truncatedUnitId = accCore.truncatedUnitId; out.truncatedAgeYears = accCore.truncatedAgeYears;
}

} // namespace derivean::tectonics
