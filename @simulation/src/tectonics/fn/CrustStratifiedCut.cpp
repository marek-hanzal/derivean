#include "tectonics/fn/CrustCut.hpp"

#include "tectonics/fn/GeologicalMemory.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/StructuralFabric.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::tectonics {
namespace {

constexpr std::array<double, 4> FelsicCoarseShares{0.0, 0.0, 0.80, 0.20};
constexpr std::array<double, 4> FelsicFineShares{1.0 / 3.0, 2.0 / 3.0, 0.0, 0.0};
constexpr std::array<double, 4> FelsicDefaultShares{0.25, 0.50, 0.20, 0.05};
constexpr std::array<double, 4> BasaltCoarseShares{0.0, 0.0, 0.75, 0.25};
constexpr std::array<double, 4> BasaltFineShares{0.4375, 0.5625, 0.0, 0.0};
constexpr std::array<double, 4> BasaltDefaultShares{0.35, 0.45, 0.15, 0.05};

double removeRockStock(double& stock, double volume) {
    const double before = stock;
    const double wanted = std::min(stock, volume);
    stock -= wanted;
    if (before - stock > wanted) stock = std::nextafter(stock, before);
    return before - stock;
}

double unitFelsicShare(const StratigraphicUnit& u) {
    if (u.lithology == StratigraphicLithology::VolcanicFelsic) return 1.0;
    if (u.lithology == StratigraphicLithology::VolcanicBasalt) return 0.0;
    return std::clamp(double(u.provenanceFelsicShare), 0.0, 1.0);
}

std::array<double, 4> unitGrainShares(const StratigraphicUnit& u, bool basalt) {
    switch (u.grainClass) {
    case StratigraphicGrainClass::FelsicCoarse:
    case StratigraphicGrainClass::BasaltCoarse:
        return basalt ? BasaltCoarseShares : FelsicCoarseShares;
    case StratigraphicGrainClass::FelsicFine:
    case StratigraphicGrainClass::BasaltFine:
    case StratigraphicGrainClass::Chemical:
        return basalt ? BasaltFineShares : FelsicFineShares;
    case StratigraphicGrainClass::Volcanic:
        return basalt ? BasaltDefaultShares : FelsicDefaultShares;
    }
    return basalt ? BasaltDefaultShares : FelsicDefaultShares;
}

void writeScaledGrains(std::array<double, 4>& dst, const std::array<double, 4>& raw,
                       double total, const std::array<double, 4>& fallback) {
    dst = {};
    if (!(total > 0.0)) return;
    const double sum = raw[0] + raw[1] + raw[2] + raw[3];
    const auto& src = sum > 0.0 ? raw : fallback;
    const double inv = sum > 0.0 ? (1.0 / sum) : 1.0;
    std::size_t lastActive = 3;
    for (std::size_t c = 4; c-- > 0;)
        if (src[c] > 0.0) { lastActive = c; break; }
    double rem = total;
    for (std::size_t c = 0; c < 4; ++c) {
        if (c == lastActive || !(src[c] > 0.0)) continue;
        const double part = std::min(rem, total * (src[c] * inv));
        dst[c] = part;
        rem -= part;
    }
    dst[lastActive] = std::max(0.0, rem);
}

void syncCoverGrainsFromRemainingStrata(CrustState& crust, std::size_t cell,
                                        const CellFabric& fabricCell, double topSkipM) {
    const bool hasF = cell < crust.surfaceGrainShares.size();
    const bool hasB = cell < crust.basaltSurfaceGrainShares.size();
    if (!hasF && !hasB) return;
    const double remF = crust.sediment[cell];
    const double remB = crust.basaltSediment.empty() ? 0.0 : crust.basaltSediment[cell];
    if (hasF && !(remF > 0.0)) crust.surfaceGrainShares[cell] = {};
    if (hasB && !(remB > 0.0)) crust.basaltSurfaceGrainShares[cell] = {};
    if (!(remF > 0.0) && !(remB > 0.0)) return;
    std::array<double, 4> fAcc{}, bAcc{};
    double skip = std::max(0.0, topSkipM);
    const uint8_t n = std::min<uint8_t>(fabricCell.strataCount, uint8_t(MaxStratigraphicUnits));
    for (int k = int(n) - 1; k >= 0; --k) {
        const auto& u = fabricCell.strata[std::size_t(k)];
        const double h = std::max(0.0, u.thicknessM);
        if (skip >= h) { skip -= h; continue; }
        const double hRem = h - skip;
        skip = 0.0;
        const double p = unitFelsicShare(u);
        const auto fSh = unitGrainShares(u, false), bSh = unitGrainShares(u, true);
        for (std::size_t c = 0; c < 4; ++c) {
            fAcc[c] += hRem * p * fSh[c];
            bAcc[c] += hRem * (1.0 - p) * bSh[c];
        }
    }
    if (hasF && remF > 0.0) {
        const double s = fAcc[0] + fAcc[1] + fAcc[2] + fAcc[3];
        if (s > 0.0) {
            const double inv = 1.0 / s;
            crust.surfaceGrainShares[cell] = {
                float(fAcc[0] * inv), float(fAcc[1] * inv), float(fAcc[2] * inv), float(fAcc[3] * inv),
            };
        }
    }
    if (hasB && remB > 0.0) {
        const double s = bAcc[0] + bAcc[1] + bAcc[2] + bAcc[3];
        if (s > 0.0) {
            const double inv = 1.0 / s;
            crust.basaltSurfaceGrainShares[cell] = {
                float(bAcc[0] * inv), float(bAcc[1] * inv), float(bAcc[2] * inv), float(bAcc[3] * inv),
            };
        }
    }
}

SurfaceCut cutCoverStratified(CrustState& crust, std::size_t cell, double volume, double cellArea,
                              const CellFabric& fabricCell, CellFabric* mutableFabric, double topOffsetM,
                              std::array<double, 4>* outFelsicGrains,
                              std::array<double, 4>* outBasaltGrains) {
    const double availF = std::max(0.0, crust.sediment[cell]);
    const double availB = crust.basaltSediment.empty() ? 0.0 : std::max(0.0, crust.basaltSediment[cell]);
    const double cover = sedimentVolume(availF, availB);
    if (cover <= 0.0 || volume <= 0.0) {
        if (outFelsicGrains) *outFelsicGrains = {};
        if (outBasaltGrains) *outBasaltGrains = {};
        return {};
    }
    const uint8_t n = std::min<uint8_t>(fabricCell.strataCount, uint8_t(MaxStratigraphicUnits));
    if (n == 0 || !(cellArea > 0.0)) {
        const auto cut = cutCover(crust, cell, volume);
        if (mutableFabric && cellArea > 0.0 && (cut.felsic + cut.basalt) > 0.0)
            erodeStratigraphicColumn(*mutableFabric, (cut.felsic + cut.basalt) / cellArea);
        if (outFelsicGrains) writeScaledGrains(*outFelsicGrains, {}, cut.felsic, FelsicDefaultShares);
        if (outBasaltGrains) writeScaledGrains(*outBasaltGrains, {}, cut.basalt, BasaltDefaultShares);
        return cut;
    }

    double remVol = std::min(cover, volume);
    double wantF = 0.0, wantB = 0.0;
    std::array<double, 4> fGrains{}, bGrains{};
    double skip = std::max(0.0, topOffsetM);
    for (int k = int(n) - 1; k >= 0 && remVol > 0.0; --k) {
        const auto& u = fabricCell.strata[std::size_t(k)];
        const double hFull = std::max(0.0, u.thicknessM);
        if (skip >= hFull) { skip -= hFull; continue; }
        const double hAvail = hFull - skip;
        skip = 0.0;
        const double p = unitFelsicShare(u);
        const double solidM3 = hAvail * cellArea;
        const double takeF = std::min(std::max(0.0, availF - wantF), solidM3 * p);
        const double takeB = std::min(std::max(0.0, availB - wantB), solidM3 * (1.0 - p));
        const double layerBulk = sedimentVolume(takeF, takeB);
        if (!(layerBulk > 0.0)) continue;
        const bool fullLayer = remVol >= layerBulk * (1.0 - 1.0e-12);
        const double frac = fullLayer ? 1.0 : (remVol / layerBulk);
        const double dF = takeF * frac, dB = takeB * frac;
        wantF += dF;
        wantB += dB;
        remVol = fullLayer ? std::max(0.0, remVol - layerBulk) : 0.0;
        if (outFelsicGrains && dF > 0.0) {
            const auto sh = unitGrainShares(u, false);
            for (std::size_t c = 0; c < 4; ++c) fGrains[c] += dF * sh[c];
        }
        if (outBasaltGrains && dB > 0.0) {
            const auto sh = unitGrainShares(u, true);
            for (std::size_t c = 0; c < 4; ++c) bGrains[c] += dB * sh[c];
        }
    }
    if (remVol > 0.0) {
        const double leftF = std::max(0.0, availF - wantF);
        const double leftB = std::max(0.0, availB - wantB);
        const double leftBulk = sedimentVolume(leftF, leftB);
        if (leftBulk > 0.0) {
            const double frac = std::min(1.0, remVol / leftBulk);
            const double dF = leftF * frac, dB = leftB * frac;
            wantF += dF;
            wantB += dB;
            if (outFelsicGrains && dF > 0.0)
                for (std::size_t c = 0; c < 4; ++c) fGrains[c] += dF * FelsicDefaultShares[c];
            if (outBasaltGrains && dB > 0.0)
                for (std::size_t c = 0; c < 4; ++c) bGrains[c] += dB * BasaltDefaultShares[c];
        }
    }
    const double felsic = removeRockStock(crust.sediment[cell], wantF);
    const double basalt = crust.basaltSediment.empty() ? 0.0
        : removeRockStock(crust.basaltSediment[cell], wantB);
    const double erodedM = (felsic + basalt) / cellArea;
    if (mutableFabric && erodedM > 0.0) {
        erodeStratigraphicColumn(*mutableFabric, erodedM);
        syncCoverGrainsFromRemainingStrata(crust, cell, *mutableFabric, 0.0);
    } else {
        syncCoverGrainsFromRemainingStrata(crust, cell, fabricCell, topOffsetM + erodedM);
    }
    if (outFelsicGrains) writeScaledGrains(*outFelsicGrains, fGrains, felsic, FelsicDefaultShares);
    if (outBasaltGrains) writeScaledGrains(*outBasaltGrains, bGrains, basalt, BasaltDefaultShares);
    return {felsic, basalt, 0.0, sedimentVolume(felsic, basalt)};
}

} // namespace

SurfaceCut cutCover(CrustState& crust, std::size_t cell, double volume, double cellArea,
                    CellFabric& fabricCell,
                    std::array<double, 4>* outFelsicGrains,
                    std::array<double, 4>* outBasaltGrains) {
    return cutCoverStratified(crust, cell, volume, cellArea, fabricCell, &fabricCell, 0.0,
                              outFelsicGrains, outBasaltGrains);
}

SurfaceCut cutCoverProfiled(CrustState& crust, std::size_t cell, double volume, double cellArea,
                            const CellFabric& fabricCell, double topOffsetM,
                            std::array<double, 4>* outFelsicGrains,
                            std::array<double, 4>* outBasaltGrains) {
    return cutCoverStratified(crust, cell, volume, cellArea, fabricCell, nullptr, topOffsetM,
                              outFelsicGrains, outBasaltGrains);
}

SurfaceCut cutSurface(CrustState& crust, std::span<const double> cellArea, std::size_t cell, double volume,
                      CellFabric& fabricCell) {
    const double coverVolume = sedimentVolume(crust, cell);
    const auto cover = cutCover(crust, cell, volume, cellArea[cell], fabricCell);
    const auto rock = cutBedrock(crust, cellArea, cell, volume - coverVolume);
    if ((rock.felsic + rock.basalt) > 0.0 && cellArea[cell] > 0.0)
        erodeStratigraphicColumn(fabricCell, (rock.felsic + rock.basalt) / cellArea[cell]);
    return {cover.felsic + rock.felsic, cover.basalt + rock.basalt, rock.water, cover.volume + rock.volume};
}

} // namespace derivean::tectonics
