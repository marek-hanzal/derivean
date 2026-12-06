#include "glaciology/fn/ShallowIceFlow.hpp"
#include "glaciology/fn/ShallowIceImplicit.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "glaciology/constant/Ice.hpp"
#include "glaciology/fn/GlacialBasalHeat.hpp"
#include "grid/type/IcoGrid.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::glaciology {
namespace {

constexpr double RhoG = IceDensityKgM3 * physics::Gravity;
constexpr double RhoG3 = RhoG * RhoG * RhoG;
constexpr double CreepCoeff = 2.0 / (GlenExponentN + 2.0); // 2/(n+2) = 2/5 for n = 3 (Glen 1955)

template<class Fn> void parFor(size_t count, core::Workers* workers, Fn&& fn) {
    if (workers && count >= 2048) workers->parallelFor(int(count), fn, 512); else fn(0, int(count));
}

inline double wetSurfaceAt(std::span<const float> bedElevationM, std::span<const double> waterSurfaceM, double seaLevelM, size_t idx) noexcept {
    return std::max(double(bedElevationM[idx]), waterSurfaceM.empty() ? seaLevelM : waterSurfaceM[idx]);
}

void evaluateConductances(const grid::IcoGrid& grid, std::span<const float> bedElevationM,
                          std::span<const uint8_t> oceanWet, double seaLevelM, std::span<const double> waterSurfaceM,
                          std::span<const double> iceSurfTempK, std::span<const double> geothermalWm2,
                          std::span<const double> hState, std::span<const double> basalWarmFactor,
                          ShallowIceScratch& sc, core::Workers* workers) {
    const size_t n = size_t(grid.cells), nEdges = grid.edges.size();
    const bool hasWet = oceanWet.size() == n;
    const auto wsSpan = waterSurfaceM.size() == n ? waterSurfaceM : std::span<const double>{};
    parFor(nEdges, workers, [&](int begin, int end) {
        for (int idx = begin; idx < end; ++idx) {
            const size_t eIdx = size_t(idx);
            sc.edgeRateM3Yr[eIdx] = 0.0; sc.edgeConductanceM2Yr[eIdx] = 0.0; sc.edgeCalvingM2Yr[eIdx] = 0.0;
            const grid::IcoEdge& e = grid.edges[eIdx];
            const size_t a = size_t(e.left), b = size_t(e.right);
            const bool wetA = hasWet && oceanWet[a] != 0, wetB = hasWet && oceanWet[b] != 0;
            if (wetA && wetB) continue;
            const double hA = wetA ? 0.0 : std::max(0.0, hState[a]), hB = wetB ? 0.0 : std::max(0.0, hState[b]);
            if (!(hA > 0.0) && !(hB > 0.0)) continue;
            const double sA = wetA ? wetSurfaceAt(bedElevationM, wsSpan, seaLevelM, a) : (double(bedElevationM[a]) + hA);
            const double sB = wetB ? wetSurfaceAt(bedElevationM, wsSpan, seaLevelM, b) : (double(bedElevationM[b]) + hB);
            const double dS = sA - sB;
            if (dS == 0.0) continue;
            const bool leftToRight = dS > 0.0;
            const size_t donor = leftToRight ? a : b;
            const bool donorWet = leftToRight ? wetA : wetB, recvWet = leftToRight ? wetB : wetA;
            const double hDonor = leftToRight ? hA : hB;
            if (donorWet || !(hDonor > 0.0)) continue;
            const double hEdge = recvWet ? hDonor : 0.5 * (hA + hB), absSlope = std::abs(dS) / std::max(1.0, e.distance);
            const double tEdge = recvWet ? iceSurfTempK[donor] : 0.5 * (iceSurfTempK[a] + iceSurfTempK[b]);
            // Glen (1955) / Bueler et al. (2005) / Cuffey & Paterson (2010 Eq. 8.35) SIA diffusivity.
            const double aGlenYr = glenRateFactorPa3S(tEdge) * astronomy::JulianYear, h2 = hEdge * hEdge;
            const double dCreep = CreepCoeff * aGlenYr * RhoG3 * (h2 * h2 * hEdge) * absSlope * absSlope;
            const double tauBPa = std::min(IceBasalYieldStressPa, RhoG * hEdge * absSlope);
            const double warmFactor = basalWarmFactor.size() == n ? basalWarmFactor[donor]
                : evaluateBasalThermalWithCreep(hEdge, iceSurfTempK[donor], geothermalWm2[donor], tauBPa).warmBedFactor;
            const double dSlide = (warmFactor > 0.0 && absSlope > 0.0) ? (hEdge * WeertmanSlidingCoeff * tauBPa * tauBPa * warmFactor) / absSlope : 0.0;
            const double condM2Yr = (dCreep + dSlide) * e.weight, qM3Yr = condM2Yr * std::abs(dS);
            (recvWet ? sc.edgeCalvingM2Yr[eIdx] : sc.edgeConductanceM2Yr[eIdx]) = condM2Yr;
            sc.edgeRateM3Yr[eIdx] = leftToRight ? qM3Yr : -qM3Yr;
        }
    });
}

// Converts implicit solution `sc.sol` into strictly conservative, positivity-preserving fluxes.
double applyImplicitFluxes(const grid::IcoGrid& grid, std::span<const float> bedElevationM, std::span<const uint8_t> oceanWet,
                           double seaLevelM, std::span<const double> waterSurfaceM, std::span<const double> lakeCapM2,
                           double dtSub, ShallowIceScratch& sc, std::span<double> hOut, std::span<float> fluxIntegralM2,
                           std::span<geometry::Vec3> flowFluxVecM2, std::span<double> calvedAccM3, bool recordMetrics,
                           core::Workers* workers) {
    const size_t n = size_t(grid.cells), nEdges = grid.edges.size();
    const bool hasWet = oceanWet.size() == n, hasLakeCap = lakeCapM2.size() == n;
    const auto wsSpan = waterSurfaceM.size() == n ? waterSurfaceM : std::span<const double>{};
    parFor(nEdges, workers, [&](int begin, int end) {
        for (int idx = begin; idx < end; ++idx) {
            const size_t eIdx = size_t(idx);
            const double cDry = sc.edgeConductanceM2Yr[eIdx], cCalv = sc.edgeCalvingM2Yr[eIdx];
            if (cDry <= 0.0 && cCalv <= 0.0) { sc.edgeVolM3[eIdx] = 0.0; continue; }
            const grid::IcoEdge& e = grid.edges[eIdx];
            const size_t a = size_t(e.left), b = size_t(e.right);
            const bool wetA = hasWet && oceanWet[a] != 0, wetB = hasWet && oceanWet[b] != 0;
            const bool fixA = wetA && !(hasLakeCap && lakeCapM2[a] > 0.0), fixB = wetB && !(hasLakeCap && lakeCapM2[b] > 0.0);
            const double sA = fixA ? wetSurfaceAt(bedElevationM, wsSpan, seaLevelM, a) : (double(bedElevationM[a]) + sc.sol[a]);
            const double sB = fixB ? wetSurfaceAt(bedElevationM, wsSpan, seaLevelM, b) : (double(bedElevationM[b]) + sc.sol[b]);
            double vol = (cDry > 0.0 ? cDry : cCalv) * (sA - sB) * dtSub;
            if (wetB && vol < 0.0) vol = 0.0; // calving is strictly one-way (land -> water)
            if (wetA && vol > 0.0) vol = 0.0;
            sc.edgeVolM3[eIdx] = vol;
        }
    });
    parFor(n, workers, [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            if (hasWet && oceanWet[i] != 0) { sc.cellScale[i] = 1.0; continue; }
            const double avail = sc.hPrev[i] * grid.area[i];
            if (!(avail > 0.0)) { sc.cellScale[i] = 0.0; continue; }
            double outVol = 0.0;
            for (uint8_t k = 0; k < grid.degree[i]; ++k) {
                const size_t eIdx = size_t(grid.cellEdges[i][k]);
                const double sOut = (grid.edges[eIdx].left == c) ? sc.edgeVolM3[eIdx] : -sc.edgeVolM3[eIdx];
                if (sOut > 0.0) outVol += sOut;
            }
            sc.cellScale[i] = outVol > avail ? (avail / outVol) : 1.0;
        }
    });
    parFor(n, workers, [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const bool wetI = hasWet && oceanWet[i] != 0;
            const geometry::Vec3 u = grid.centre[i];
            double netVol = 0.0, unitFluxM2 = 0.0;
            geometry::Vec3 fluxVec{};
            for (uint8_t k = 0; k < grid.degree[i]; ++k) {
                const size_t eIdx = size_t(grid.cellEdges[i][k]);
                const grid::IcoEdge& e = grid.edges[eIdx];
                const double raw = sc.edgeVolM3[eIdx];
                if (raw == 0.0) continue;
                const size_t donor = raw > 0.0 ? size_t(e.left) : size_t(e.right);
                const double scaled = raw * sc.cellScale[donor];
                netVol += (e.left == c) ? -scaled : scaled;
                if (recordMetrics) {
                    const double qLen = scaled / std::max(1.0, e.length);
                    unitFluxM2 += std::abs(qLen);
                    fluxVec = fluxVec + (e.normal - u * dot(e.normal, u)) * (0.5 * qLen);
                }
            }
            if (wetI) {
                const double calvedCell = std::max(0.0, netVol);
                sc.calvedByCell[i] = calvedCell;
                if (recordMetrics && calvedAccM3.size() == n && calvedCell > 0.0) calvedAccM3[i] += calvedCell;
                hOut[i] = 0.0;
            } else {
                sc.calvedByCell[i] = 0.0;
                hOut[i] = std::max(0.0, sc.hPrev[i] + netVol / grid.area[i]);
                if (recordMetrics && fluxIntegralM2.size() == n && unitFluxM2 > 0.0) fluxIntegralM2[i] += float(0.5 * unitFluxM2);
                if (recordMetrics && flowFluxVecM2.size() == n && unitFluxM2 > 0.0) flowFluxVecM2[i] = flowFluxVecM2[i] + fluxVec;
            }
        }
    });

    double calved = 0.0;
    if (recordMetrics) for (size_t i = 0; i < n; ++i) calved += sc.calvedByCell[i];
    return calved;
}

} // namespace

ShallowIceStepResult stepShallowIceFlow(const grid::IcoGrid& grid, std::span<const float> bedElevationM,
                                        std::span<const uint8_t> oceanWet, double seaLevelM,
                                        std::span<const double> iceSurfTempK, std::span<const double> geothermalWm2,
                                        std::span<double> hIceM, std::span<float> fluxIntegralM2, double dtYears,
                                        ShallowIceScratch& sc, core::Workers* workers, std::span<const double> basalWarmFactor,
                                        std::span<geometry::Vec3> flowFluxVecM2, int maxCgIters,
                                        std::span<double> waterSurfaceM, std::span<double> calvedIceByCellM3,
                                        std::span<const uint8_t> wetKind) {
    const size_t n = size_t(grid.cells), nEdges = grid.edges.size();
    if (!(dtYears > 0.0) || n == 0 || nEdges == 0) return {};

    sc.edgeRateM3Yr.resize(nEdges); sc.edgeConductanceM2Yr.resize(nEdges); sc.edgeCalvingM2Yr.resize(nEdges);
    sc.edgeVolM3.resize(nEdges); sc.cellRateYr.resize(n); sc.cellScale.resize(n); sc.calvedByCell.resize(n);
    sc.hPrev.resize(n); sc.hMid.resize(n); sc.hTrial.resize(n); sc.hWork.resize(n);
    std::copy_n(hIceM.data(), n, sc.hWork.data());
    const bool trackFlux = fluxIntegralM2.size() == n, trackFlow = flowFluxVecM2.size() == n;
    const bool trackCalved = calvedIceByCellM3.size() == n, hasWet = oceanWet.size() == n;
    const bool coupleLakes = hasWet && waterSurfaceM.size() == n && wetKind.size() == n && hasFreshwaterCells(wetKind);
    if (trackFlux) sc.fluxWork.assign(fluxIntegralM2.begin(), fluxIntegralM2.end());
    if (trackFlow) sc.flowWork.assign(flowFluxVecM2.begin(), flowFluxVecM2.end());
    if (trackCalved) sc.calvedWork.assign(calvedIceByCellM3.begin(), calvedIceByCellM3.end());
    if (coupleLakes) {
        sc.wsPrev.resize(n); sc.wsMid.resize(n); sc.wsTrial.resize(n);
        sc.wsWork.assign(waterSurfaceM.begin(), waterSurfaceM.end()); sc.lakeCapM2.assign(n, 0.0);
    } else sc.lakeCapM2.clear();
    const std::span<float> fluxSpan = trackFlux ? std::span<float>(sc.fluxWork) : std::span<float>{};
    const std::span<geometry::Vec3> flowSpan = trackFlow ? std::span<geometry::Vec3>(sc.flowWork) : std::span<geometry::Vec3>{};
    const std::span<double> calvedSpan = trackCalved ? std::span<double>(sc.calvedWork) : std::span<double>{};
    const std::span<const double> lakeCapSpan = coupleLakes ? std::span<const double>(sc.lakeCapM2) : std::span<const double>{};

    // Adaptive implicit Backward-Euler + midpoint Picard stepping: <= 15% fractional change per substep.
    constexpr double AccuracyTargetFrac = 0.15;
    constexpr int MaxImplicitSubsteps = 128;
    ShallowIceStepResult result{};
    double remYears = dtYears;
    for (int sub = 0; sub < MaxImplicitSubsteps && remYears > 0.0; ++sub) {
        std::copy_n(sc.hWork.data(), n, sc.hPrev.data());
        if (coupleLakes) std::copy_n(sc.wsWork.data(), n, sc.wsPrev.data());
        const std::span<const double> wsPrevSpan = coupleLakes ? std::span<const double>(sc.wsPrev) : std::span<const double>(waterSurfaceM);
        evaluateConductances(grid, bedElevationM, oceanWet, seaLevelM, wsPrevSpan, iceSurfTempK, geothermalWm2, sc.hPrev, basalWarmFactor, sc, workers);
        auto evalDrain = [&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t i = size_t(c);
                const double avail = (hasWet && oceanWet[i] != 0) ? 0.0 : sc.hPrev[i] * grid.area[i];
                if (!(avail > 0.0)) { sc.cellRateYr[i] = 0.0; continue; }
                double outRate = 0.0;
                for (uint8_t k = 0; k < grid.degree[i]; ++k) {
                    const size_t eIdx = size_t(grid.cellEdges[i][k]);
                    const double sOut = (grid.edges[eIdx].left == c) ? sc.edgeRateM3Yr[eIdx] : -sc.edgeRateM3Yr[eIdx];
                    if (sOut > 0.0) outRate += sOut;
                }
                sc.cellRateYr[i] = outRate / avail;
            }
        };
        if (workers && n >= 2048) workers->parallelFor(int(n), evalDrain, 512); else evalDrain(0, int(n));
        double maxDrainRateYr = coupleLakes ? prepareFreshwaterLakeCoupling(
            grid, bedElevationM, wetKind, sc.hPrev, wsPrevSpan, sc.edgeCalvingM2Yr, sc.edgeRateM3Yr, sc.lakeCapM2, sc.lake) : 0.0;
        for (size_t i = 0; i < n; ++i) maxDrainRateYr = std::max(maxDrainRateYr, sc.cellRateYr[i]);
        if (!(maxDrainRateYr > 0.0)) { remYears = 0.0; break; }

        const double dtSub = std::min(remYears, AccuracyTargetFrac / maxDrainRateYr);
        remYears = std::max(0.0, remYears - dtSub);
        const auto pred = solveShallowIceImplicitStep(grid, bedElevationM, oceanWet, seaLevelM, dtSub, sc, workers, maxCgIters, wsPrevSpan, lakeCapSpan);
        result.totalCgIterations += pred.iterations; result.maxRelativeResidual = std::max(result.maxRelativeResidual, pred.relativeResidual);
        if (!pred.converged) { result.converged = false; break; }
        applyImplicitFluxes(grid, bedElevationM, oceanWet, seaLevelM, wsPrevSpan, lakeCapSpan, dtSub, sc, sc.hTrial, {}, {}, {}, false, workers);
        for (size_t i = 0; i < n; ++i) sc.hMid[i] = 0.5 * (sc.hPrev[i] + sc.hTrial[i]);
        std::span<const double> wsMidSpan = wsPrevSpan;
        if (coupleLakes) {
            advanceFreshwaterLakeHeads(grid, bedElevationM, wetKind, sc.hTrial, wsPrevSpan, sc.calvedByCell, sc.wsTrial, sc.lake);
            for (size_t i = 0; i < n; ++i) sc.wsMid[i] = 0.5 * (sc.wsPrev[i] + sc.wsTrial[i]);
            wsMidSpan = sc.wsMid;
        }
        evaluateConductances(grid, bedElevationM, oceanWet, seaLevelM, wsMidSpan, iceSurfTempK, geothermalWm2, sc.hMid, basalWarmFactor, sc, workers);
        if (coupleLakes) prepareFreshwaterLakeCoupling(grid, bedElevationM, wetKind, sc.hMid, wsMidSpan, sc.edgeCalvingM2Yr, sc.edgeRateM3Yr, sc.lakeCapM2, sc.lake);
        const auto corr = solveShallowIceImplicitStep(grid, bedElevationM, oceanWet, seaLevelM, dtSub, sc, workers, maxCgIters, wsPrevSpan, lakeCapSpan);
        result.totalCgIterations += corr.iterations; result.maxRelativeResidual = std::max(result.maxRelativeResidual, corr.relativeResidual);
        if (!corr.converged) { result.converged = false; break; }
        result.calvedIceVolM3 += applyImplicitFluxes(grid, bedElevationM, oceanWet, seaLevelM, wsPrevSpan, lakeCapSpan, dtSub, sc, sc.hWork, fluxSpan, flowSpan, calvedSpan, true, workers);
        if (coupleLakes) advanceFreshwaterLakeHeads(grid, bedElevationM, wetKind, sc.hWork, wsPrevSpan, sc.calvedByCell, sc.wsWork, sc.lake);
        ++result.substepsUsed;
    }
    if (result.converged && remYears > 1.0e-12 * dtYears) result.converged = false;
    if (result.converged) {
        std::copy_n(sc.hWork.data(), n, hIceM.data());
        if (coupleLakes) std::copy_n(sc.wsWork.data(), n, waterSurfaceM.data());
        if (trackFlux) std::copy_n(sc.fluxWork.data(), n, fluxIntegralM2.data());
        if (trackFlow) std::copy_n(sc.flowWork.data(), n, flowFluxVecM2.data());
        if (trackCalved) std::copy_n(sc.calvedWork.data(), n, calvedIceByCellM3.data());
    } else result.calvedIceVolM3 = 0.0;
    return result;
}

} // namespace derivean::glaciology
