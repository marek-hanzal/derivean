#include "tectonics/fn/GeologicalMemory.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::tectonics {
namespace {

constexpr double HalfPi = 0.5 * std::numbers::pi;
constexpr double EpisodeMergeWindowYears = 25.0e6;

StratigraphicUnit mergeAdjacentUnits(const StratigraphicUnit& a, const StratigraphicUnit& b) {
    const double tA = std::max(0.0, double(a.thicknessM));
    const double tB = std::max(0.0, double(b.thicknessM));
    const double tTot = tA + tB;
    if (!(tTot > 0.0)) return b;
    const double invT = 1.0 / tTot;
    StratigraphicUnit out = (tB >= tA) ? b : a;
    out.thicknessM = tTot;
    out.depositionAgeYears = float((double(a.depositionAgeYears) * tA + double(b.depositionAgeYears) * tB) * invT);
    out.provenanceFelsicShare = float(std::clamp(
        (double(a.provenanceFelsicShare) * tA + double(b.provenanceFelsicShare) * tB) * invT, 0.0, 1.0));
    out.porosity = float(std::clamp((double(a.porosity) * tA + double(b.porosity) * tB) * invT, 0.0, 1.0));
    out.cementation = float(std::clamp((double(a.cementation) * tA + double(b.cementation) * tB) * invT, 0.0, 1.0));
    out.competence = float(std::clamp((double(a.competence) * tA + double(b.competence) * tB) * invT, 0.0, 1.0));
    out.peakPressurePa = std::max(a.peakPressurePa, b.peakPressurePa);
    out.peakTempK = std::max(a.peakTempK, b.peakTempK);
    out.beddingDipRad = float(std::clamp(
        (double(a.beddingDipRad) * tA + double(b.beddingDipRad) * tB) * invT, 0.0, HalfPi));
    out.hydrothermalAlteration = std::max(a.hydrothermalAlteration, b.hydrothermalAlteration);
    out.intrusivePulseTempK = std::max(a.intrusivePulseTempK, b.intrusivePulseTempK);
    out.intrusivePulseAgeYears = std::max(a.intrusivePulseAgeYears, b.intrusivePulseAgeYears);
    return out;
}

} // namespace

void syncFaciesFromStrata(CellFabric& cell) {
    const uint8_t n = std::min<uint8_t>(cell.strataCount, uint8_t(MaxStratigraphicUnits));
    if (n == 0) return;
    double carb = 0.0, clast = 0.0, flysch = 0.0, evap = 0.0, volc = 0.0;
    for (uint8_t i = 0; i < n; ++i) {
        const auto& u = cell.strata[i];
        const double h = std::max(0.0, double(u.thicknessM));
        if (!(h > 0.0)) continue;
        switch (u.lithology) {
        case StratigraphicLithology::Limestone: carb += h; break;
        case StratigraphicLithology::Mudstone: clast += h; break;
        case StratigraphicLithology::Sandstone:
        case StratigraphicLithology::Conglomerate: flysch += h; break;
        case StratigraphicLithology::Evaporite: evap += h; break;
        case StratigraphicLithology::VolcanicBasalt:
        case StratigraphicLithology::VolcanicFelsic: volc += h; break;
        case StratigraphicLithology::Hornfels:
        case StratigraphicLithology::Metamorphic: flysch += 0.5 * h; clast += 0.5 * h; break;
        }
    }
    const double sum = carb + clast + flysch + evap + volc;
    if (!(sum > 0.0)) return;
    const double inv = 1.0 / sum;
    cell.facies = {float(carb * inv), float(clast * inv), float(flysch * inv), float(evap * inv), float(volc * inv)};
}

void depositStratigraphicUnit(CellFabric& cell, const StratigraphicUnit& deposit) {
    if (!(deposit.thicknessM > 1.0e-5f)) return;
    StratigraphicUnit clean = deposit;
    clean.porosity = float(std::clamp(double(clean.porosity), 0.0, 0.9));
    clean.cementation = float(std::clamp(double(clean.cementation), 0.0, 1.0));
    clean.competence = clean.competence > 0.0f
        ? float(std::clamp(double(clean.competence), 0.05, 0.98))
        : lithologyCompetence(clean.lithology, clean.cementation, clean.peakTempK, clean.intrusivePulseTempK);
    clean.beddingDipRad = float(std::clamp(double(clean.beddingDipRad), 0.0, HalfPi));
    if (clean.unitId != 0 && cell.truncatedUnitId == clean.unitId) cell.truncatedUnitId = 0;

    cell.strataCount = std::min<uint8_t>(cell.strataCount, uint8_t(MaxStratigraphicUnits));
    if (cell.strataCount > 0) {
        auto& top = cell.strata[cell.strataCount - 1];
        const bool sameId = (clean.unitId != 0 && top.unitId == clean.unitId);
        const bool sameEpisode = (clean.unitId == 0 || top.unitId == 0)
            && std::abs(double(clean.depositionAgeYears) - double(top.depositionAgeYears)) <= EpisodeMergeWindowYears;
        if (top.lithology == clean.lithology && top.grainClass == clean.grainClass && (sameId || sameEpisode)) {
            top = mergeAdjacentUnits(top, clean);
            cell.currentBurialM += float(clean.thicknessM);
            cell.peakBurialM = std::max(cell.peakBurialM, cell.currentBurialM);
            syncFaciesFromStrata(cell);
            return;
        }
    }

    if (cell.strataCount == MaxStratigraphicUnits) {
        // Include the incoming 7th bed in the same-lithology merge search (adjacent first,
        // then closest/oldest non-adjacent) to preserve exact rock-type thickness totals;
        // merge dissimilar adjacent beds only when all 7 beds have distinct lithologies.
        constexpr std::size_t Total = MaxStratigraphicUnits + 1;
        std::array<StratigraphicUnit, Total> all{};
        for (std::size_t k = 0; k < MaxStratigraphicUnits; ++k) all[k] = cell.strata[k];
        std::size_t ins = MaxStratigraphicUnits;
        while (ins > 0 && all[ins - 1].depositionAgeYears > clean.depositionAgeYears) {
            all[ins] = all[ins - 1];
            --ins;
        }
        all[ins] = clean;

        std::size_t bestI = 0, bestJ = 1;
        double bestCost = std::numeric_limits<double>::infinity();
        bool foundSameLith = false;
        for (std::size_t i = 0; i < Total; ++i) {
            for (std::size_t j = i + 1; j < Total; ++j) {
                if (all[i].lithology != all[j].lithology) continue;
                const double surfacePen = (j == Total - 1) ? 1000.0 : 0.0;
                const double gapPen = 10.0 * double(j - i - 1);
                const double grainPen = (all[i].grainClass == all[j].grainClass) ? 0.0 : 5.0;
                const double compPen = 20.0 * std::abs(double(all[i].competence) - double(all[j].competence));
                const double cost = surfacePen + gapPen + grainPen + compPen + 0.5 * double(i);
                if (!foundSameLith || cost < bestCost) {
                    foundSameLith = true;
                    bestCost = cost;
                    bestI = i;
                    bestJ = j;
                }
            }
        }
        if (!foundSameLith) {
            // Merge buried adjacent dissimilar beds first so a fresh youngest surface bed is never
            // collapsed into an older dissimilar bed beneath it.
            for (std::size_t k = 0; k + 2 < Total; ++k) {
                const auto& a = all[k];
                const auto& b = all[k + 1];
                const double cost = 20.0 * std::abs(double(a.competence) - double(b.competence))
                    + 0.5 * double(k);
                if (cost < bestCost) { bestCost = cost; bestI = k; bestJ = k + 1; }
            }
        }
        StratigraphicUnit merged = mergeAdjacentUnits(all[bestI], all[bestJ]);
        if (bestJ == Total - 1) {
            // Preserve surface superposition order: a same-lithology merge involving the youngest
            // surface bed stays on top rather than being demoted beneath an older dissimilar bed.
            merged.depositionAgeYears = all[bestJ].depositionAgeYears;
            if (all[bestJ].unitId != 0) merged.unitId = all[bestJ].unitId;
        }
        std::array<StratigraphicUnit, MaxStratigraphicUnits> kept{};
        std::size_t keptCount = 0;
        for (std::size_t k = 0; k < Total; ++k)
            if (k != bestI && k != bestJ) kept[keptCount++] = all[k];
        std::size_t pos = keptCount;
        while (pos > 0 && kept[pos - 1].depositionAgeYears > merged.depositionAgeYears) {
            kept[pos] = kept[pos - 1];
            --pos;
        }
        kept[pos] = merged;
        ++keptCount;
        for (std::size_t k = 0; k < keptCount; ++k) cell.strata[k] = kept[k];
        cell.strataCount = uint8_t(keptCount);
        cell.currentBurialM += float(clean.thicknessM);
        cell.peakBurialM = std::max(cell.peakBurialM, cell.currentBurialM);
        syncFaciesFromStrata(cell);
        return;
    }

    cell.strata[cell.strataCount++] = clean;
    cell.currentBurialM += float(clean.thicknessM);
    cell.peakBurialM = std::max(cell.peakBurialM, cell.currentBurialM);
    syncFaciesFromStrata(cell);
}

void erodeStratigraphicColumn(CellFabric& cell, double erodedM) {
    if (!(erodedM > 0.0)) return;
    cell.currentBurialM = float(std::max(0.0, double(cell.currentBurialM) - erodedM));
    cell.erodedStrataTopM += float(erodedM);
    cell.strataCount = std::min<uint8_t>(cell.strataCount, uint8_t(MaxStratigraphicUnits));

    double rem = erodedM;
    while (rem > 1.0e-6 && cell.strataCount > 0) {
        auto& top = cell.strata[cell.strataCount - 1];
        const double h = std::max(0.0, top.thicknessM);
        if (rem >= h - 1.0e-5) {
            rem = std::max(0.0, rem - h);
            if (top.unitId != 0) cell.truncatedUnitId = top.unitId;
            if (cell.truncatedAgeYears < 0.0f || top.depositionAgeYears < cell.truncatedAgeYears)
                cell.truncatedAgeYears = std::max(0.0f, top.depositionAgeYears);
            top = {};
            --cell.strataCount;
        } else {
            top.thicknessM = h - rem;
            rem = 0.0;
        }
    }
    syncFaciesFromStrata(cell);
}

} // namespace derivean::tectonics
