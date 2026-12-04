#include "glaciology/fn/ShallowIceFlow.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "glaciology/constant/Ice.hpp"
#include "glaciology/fn/GlacialBasalHeat.hpp"
#include "grid/type/IcoGrid.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::glaciology {

ShallowIceStepResult stepShallowIceFlow(const grid::IcoGrid& grid,
                                        std::span<const float> bedElevationM,
                                        std::span<const uint8_t> oceanWet,
                                        double seaLevelM,
                                        std::span<const double> iceSurfTempK,
                                        std::span<const double> geothermalWm2,
                                        std::span<double> hIceM,
                                        std::span<float> fluxIntegralM2,
                                        double dtYears,
                                        ShallowIceScratch& scratch,
                                        core::Workers* workers,
                                        std::span<const double> basalWarmFactor) {
    const size_t n = size_t(grid.cells);
    const size_t nEdges = grid.edges.size();
    if (!(dtYears > 0.0) || n == 0 || nEdges == 0) return {};

    scratch.edgeRateM3Yr.resize(nEdges);
    scratch.edgeConductanceM2Yr.resize(nEdges);
    scratch.edgeVolM3.resize(nEdges);
    scratch.cellRateYr.resize(n);
    scratch.cellScale.resize(n);
    scratch.calvedByCell.resize(n);

    const bool hasWet = oceanWet.size() == n;
    constexpr double RhoG = IceDensityKgM3 * physics::Gravity;
    constexpr double RhoG3 = RhoG * RhoG * RhoG;
    constexpr double CreepCoeff = 2.0 / (GlenExponentN + 2.0); // 2/(n+2) = 2/5 for n = 3 (Glen 1955)
    // Explicit Voronoi-dual SIA diffusive CFL limit (Bueler & Brown 2009 Eq. 11):
    // nonlinear H^5 |grad S|^2 diffusivity requires conservative safety (0.06) so each substep
    // limits peak thinning to <= 6%, avoiding multi-edge overshoot and matching fine refinement.
    constexpr double DiffusiveCflSafety = 0.06;
    constexpr int MaxSiaSubsteps = 256;

    double calvedTotal = 0.0;
    double remYears = dtYears;
    for (int sub = 0; sub < MaxSiaSubsteps && remYears > 0.0; ++sub) {
        // Pass 1: Evaluate instantaneous SIA + temperate-sliding edge flux rates (m^3/yr) & diffusive conductances (m^2/yr).
        const auto evalEdges = [&](int begin, int end) {
            for (int idx = begin; idx < end; ++idx) {
                const size_t eIdx = size_t(idx);
                scratch.edgeRateM3Yr[eIdx] = 0.0;
                scratch.edgeConductanceM2Yr[eIdx] = 0.0;
                const grid::IcoEdge& e = grid.edges[eIdx];
                const size_t a = size_t(e.left);
                const size_t b = size_t(e.right);
                const bool wetA = hasWet && oceanWet[a] != 0;
                const bool wetB = hasWet && oceanWet[b] != 0;
                if (wetA && wetB) continue;

                const double hA = wetA ? 0.0 : hIceM[a];
                const double hB = wetB ? 0.0 : hIceM[b];
                if (!(hA > 0.0) && !(hB > 0.0)) continue;

                const double sA = wetA ? std::max(double(bedElevationM[a]), seaLevelM) : (double(bedElevationM[a]) + hA);
                const double sB = wetB ? std::max(double(bedElevationM[b]), seaLevelM) : (double(bedElevationM[b]) + hB);
                const double dS = sA - sB;
                if (dS == 0.0) continue;

                const bool leftToRight = dS > 0.0;
                const size_t donor = leftToRight ? a : b;
                const bool donorWet = leftToRight ? wetA : wetB;
                const bool recvWet = leftToRight ? wetB : wetA;
                const double hDonor = leftToRight ? hA : hB;
                if (donorWet || !(hDonor > 0.0)) continue;

                const double hEdge = recvWet ? hDonor : 0.5 * (hA + hB);
                const double dist = std::max(1.0, e.distance);
                const double absSlope = std::abs(dS) / dist;
                const double tEdge = recvWet ? iceSurfTempK[donor] : 0.5 * (iceSurfTempK[a] + iceSurfTempK[b]);

                // Glen (1955) / Cuffey & Paterson (2010 Eq. 8.35) SIA creep diffusivity D = (2A/(n+2))(rho g)^3 H^5 |grad S|^2.
                const double aGlenYr = glenRateFactorPa3S(tEdge) * astronomy::JulianYear;
                const double h2 = hEdge * hEdge;
                const double h5 = h2 * h2 * hEdge;
                const double dCreep = CreepCoeff * aGlenYr * RhoG3 * h5 * absSlope * absSlope;

                const double tauBPa = std::min(IceBasalYieldStressPa, RhoG * hEdge * absSlope);
                double warmFactor = 0.0;
                if (basalWarmFactor.size() == n) {
                    warmFactor = basalWarmFactor[donor];
                } else {
                    const double uDefMYr = CreepCoeff * aGlenYr * (tauBPa * tauBPa * tauBPa) * hEdge;
                    const double qDefWm2 = tauBPa * (uDefMYr / astronomy::JulianYear);
                    warmFactor = evaluateBasalThermalState({
                        .iceThicknessM = hEdge,
                        .surfaceKelvin = iceSurfTempK[donor],
                        .geothermalFluxWm2 = geothermalWm2[donor],
                        .frictionalFluxWm2 = qDefWm2,
                    }).warmBedFactor;
                }
                double dSlide = 0.0;
                if (warmFactor > 0.0 && absSlope > 0.0) {
                    const double uSlideMYr = WeertmanSlidingCoeff * tauBPa * tauBPa * warmFactor;
                    dSlide = (hEdge * uSlideMYr) / absSlope;
                }

                const double condM2Yr = (dCreep + dSlide) * e.weight;
                const double qM3Yr = condM2Yr * std::abs(dS);
                scratch.edgeConductanceM2Yr[eIdx] = recvWet ? 0.0 : condM2Yr;
                scratch.edgeRateM3Yr[eIdx] = leftToRight ? qM3Yr : -qM3Yr;
            }
        };
        if (workers && nEdges >= 2048) workers->parallelFor(int(nEdges), evalEdges, 512);
        else evalEdges(0, int(nEdges));

        // Pass 2: Deterministic per-cell explicit diffusive & donor-depletion CFL rate (1/yr).
        const auto evalRates = [&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t i = size_t(c);
                if (hasWet && oceanWet[i] != 0) { scratch.cellRateYr[i] = 0.0; continue; }
                const double area = grid.area[i];
                const double avail = hIceM[i] * area;
                double condSum = 0.0, outRate = 0.0;
                const uint8_t deg = grid.degree[i];
                for (uint8_t k = 0; k < deg; ++k) {
                    const size_t eIdx = size_t(grid.cellEdges[i][k]);
                    condSum += scratch.edgeConductanceM2Yr[eIdx];
                    const double r = scratch.edgeRateM3Yr[eIdx];
                    const double signedOut = (grid.edges[eIdx].left == c) ? r : -r;
                    if (signedOut > 0.0) outRate += signedOut;
                }
                const double diffRate = area > 0.0 ? (condSum / area) : 0.0;
                const double drainRate = avail > 0.0 ? (outRate / avail) : 0.0;
                scratch.cellRateYr[i] = std::max(diffRate, drainRate);
            }
        };
        if (workers && n >= 2048) workers->parallelFor(int(n), evalRates, 512);
        else evalRates(0, int(n));

        double maxRateYr = 0.0;
        for (size_t i = 0; i < n; ++i) maxRateYr = std::max(maxRateYr, scratch.cellRateYr[i]);
        if (!(maxRateYr > 0.0)) break;

        const bool finalSlot = (sub + 1 == MaxSiaSubsteps);
        const double dtCfl = DiffusiveCflSafety / maxRateYr;
        const double dtSub = finalSlot ? remYears : std::min(remYears, dtCfl);
        remYears = finalSlot ? 0.0 : std::max(0.0, remYears - dtSub);

        // Pass 3: Convert edge rates to bounded substep volumes and compute positivity-preserving donor scales.
        const auto evalEdgeVol = [&](int begin, int end) {
            for (int idx = begin; idx < end; ++idx) {
                const size_t eIdx = size_t(idx);
                const double r = scratch.edgeRateM3Yr[eIdx];
                if (r == 0.0) { scratch.edgeVolM3[eIdx] = 0.0; continue; }
                const grid::IcoEdge& e = grid.edges[eIdx];
                const size_t a = size_t(e.left), b = size_t(e.right);
                const bool wetA = hasWet && oceanWet[a] != 0;
                const bool wetB = hasWet && oceanWet[b] != 0;
                const bool leftToRight = r > 0.0;
                const size_t donor = leftToRight ? a : b;
                const bool recvWet = leftToRight ? wetB : wetA;
                const double sA = wetA ? std::max(double(bedElevationM[a]), seaLevelM) : (double(bedElevationM[a]) + hIceM[a]);
                const double sB = wetB ? std::max(double(bedElevationM[b]), seaLevelM) : (double(bedElevationM[b]) + hIceM[b]);
                const double vEq = recvWet
                    ? (hIceM[donor] * grid.area[donor])
                    : (std::abs(sA - sB) / (1.0 / grid.area[a] + 1.0 / grid.area[b]));
                const double vol = std::min(std::abs(r) * dtSub, 0.45 * vEq);
                scratch.edgeVolM3[eIdx] = leftToRight ? vol : -vol;
            }
        };
        if (workers && nEdges >= 2048) workers->parallelFor(int(nEdges), evalEdgeVol, 512);
        else evalEdgeVol(0, int(nEdges));

        const auto evalScales = [&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t i = size_t(c);
                if (hasWet && oceanWet[i] != 0) { scratch.cellScale[i] = 1.0; continue; }
                const double avail = hIceM[i] * grid.area[i];
                if (!(avail > 0.0)) { scratch.cellScale[i] = 0.0; continue; }
                double outVol = 0.0;
                const uint8_t deg = grid.degree[i];
                for (uint8_t k = 0; k < deg; ++k) {
                    const size_t eIdx = size_t(grid.cellEdges[i][k]);
                    const double v = scratch.edgeVolM3[eIdx];
                    const double signedOut = (grid.edges[eIdx].left == c) ? v : -v;
                    if (signedOut > 0.0) outVol += signedOut;
                }
                scratch.cellScale[i] = outVol > avail ? (avail / outVol) : 1.0;
            }
        };
        if (workers && n >= 2048) workers->parallelFor(int(n), evalScales, 512);
        else evalScales(0, int(n));

        // Pass 4: Apply conservative scaled fluxes per cell and accumulate calving & unit-flux integral.
        const auto applyCells = [&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t i = size_t(c);
                const bool wetI = hasWet && oceanWet[i] != 0;
                double netVol = 0.0, unitFluxM2 = 0.0;
                const uint8_t deg = grid.degree[i];
                for (uint8_t k = 0; k < deg; ++k) {
                    const size_t eIdx = size_t(grid.cellEdges[i][k]);
                    const grid::IcoEdge& e = grid.edges[eIdx];
                    const double raw = scratch.edgeVolM3[eIdx];
                    if (raw == 0.0) continue;
                    const size_t donor = raw > 0.0 ? size_t(e.left) : size_t(e.right);
                    const double scaled = raw * scratch.cellScale[donor];
                    netVol += (e.left == c) ? -scaled : scaled;
                    unitFluxM2 += std::abs(scaled) / std::max(1.0, e.length);
                }
                if (wetI) {
                    scratch.calvedByCell[i] = std::max(0.0, netVol);
                } else {
                    scratch.calvedByCell[i] = 0.0;
                    hIceM[i] = std::max(0.0, hIceM[i] + netVol / grid.area[i]);
                    if (fluxIntegralM2.size() == n && unitFluxM2 > 0.0)
                        fluxIntegralM2[i] += float(0.5 * unitFluxM2);
                }
            }
        };
        if (workers && n >= 2048) workers->parallelFor(int(n), applyCells, 512);
        else applyCells(0, int(n));

        for (size_t i = 0; i < n; ++i) calvedTotal += scratch.calvedByCell[i];
    }
    return {calvedTotal};
}

} // namespace derivean::glaciology
