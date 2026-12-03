// Cohesive tectonic substep coordinator (407 lines): mantle-lid feedback projection,
// sparse down-dip slab deposition, CFL-bounded rheology, subduction and crust transport.
#include "sphere/fn/SphereTectonics.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/ApproxAngle.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/LidStrength.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SpectralBasis.hpp"
#include "sphere/fn/SphereCrust.hpp"
#include "sphere/fn/SphereMantle.hpp"
#include "sphere/fn/SphereProfile.hpp"
#include "sphere/fn/SphereRheology.hpp"
#include "sphere/fn/SphereSlabPath.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>

namespace derivean::sim {

double slabVolumeAt(const SpherePlanet& planet, std::size_t cell) {
    if (planet.tectonics.slabBasalt.empty()) return 0.0;
    const auto& attached = planet.tectonics.slabBasalt[cell];
    return std::accumulate(attached.begin(), attached.end(), 0.0);
}

void projectTectonicFeedbackToMantle(const SpherePlanet& planet, double boundaryM,
                                    std::vector<double>& conductance, std::vector<double>& slabCooling,
                                    std::vector<double>* plateVelEast, std::vector<double>* plateVelNorth,
                                    std::vector<double>* crustalHeatFlux, Workers* workers) {
    if (!planet.mantleSurfaceSamples || !planet.mantle.basis || !planet.grid) return;
    const auto& samples = *planet.mantleSurfaceSamples;
    const SpectralBasis& mb = planet.mantle.spectralBasis();
    const bool basisMatches = mb.nLat > 0 && mb.nLon > 0
        && samples.size() == size_t(mb.nLat) * size_t(mb.nLon)
        && mb.mu.size() == size_t(mb.nLat) && mb.cosLat.size() == size_t(mb.nLat)
        && mb.sinLon.size() == size_t(mb.nLon) && mb.cosLon.size() == size_t(mb.nLon);
    const bool wantVel = plateVelEast != nullptr && plateVelNorth != nullptr
        && basisMatches && planet.grid && planet.velocity.size() == size_t(planet.grid->cells);
    conductance.resize(samples.size());
    slabCooling.assign(samples.size(), 0.0);
    if (crustalHeatFlux) crustalHeatFlux->assign(samples.size(), 0.0);
    if (wantVel) {
        plateVelEast->assign(samples.size(), 0.0);
        plateVelNorth->assign(samples.size(), 0.0);
    } else {
        if (plateVelEast) plateVelEast->clear();
        if (plateVelNorth) plateVelNorth->clear();
    }

    struct FeedbackWorkspace {
        std::vector<double> cellCond;
        std::vector<double> cellFlux;
        int cachedNLat{0}, cachedNLon{0};
        std::vector<Vec3> nodeDirs;
        std::vector<std::pair<size_t, double>> hits;
    };
    static thread_local FeedbackWorkspace tlsFb;
    auto& fb = tlsFb;

    // Precompute per-cell conductance and crustal radiogenic flux once per grid cell
    // instead of recomputing 3x per mantle sample (~10x fewer evaluations on L4).
    const size_t nCells = size_t(planet.grid->cells);
    const double radFactor = radiogenicHeatAt(planet.time);
    const bool hasFelsic = !planet.felsic.empty();
    const bool hasSed = !planet.sediment.empty();
    fb.cellCond.resize(nCells);
    if (crustalHeatFlux) fb.cellFlux.resize(nCells);
    const auto buildCellThermal = [&](int begin, int end) {
        const double* __restrict areaPtr = planet.grid->area.data();
        double* __restrict condPtr = fb.cellCond.data();
        double* __restrict fluxPtr = crustalHeatFlux ? fb.cellFlux.data() : nullptr;
        for (int c = begin; c < end; ++c) {
            const size_t cell = size_t(c);
            const double area = areaPtr[cell];
            const double lidM = std::max(boundaryM, lithosphereDepthAt(planet, cell));
            const double felsicVol = (hasFelsic ? planet.felsic[cell] : 0.0)
                                   + (hasSed ? planet.sediment[cell] : 0.0);
            const double felsicM = area > 0.0 ? std::clamp(felsicVol / area, 0.0, lidM) : 0.0;
            const double rf = felsicM / FelsicConductivity;
            const double rm = (lidM - felsicM) / SilicateConductivity;
            const double rLid = rf + rm;
            condPtr[cell] = rLid > 0.0 ? 1.0 / rLid : 0.0;
            if (fluxPtr) {
                const double cellRad = felsicM > 0.0
                    ? crustalRadiogenicProductionWm3(radFactor, cratonShareAt(planet, cell)) : 0.0;
                fluxPtr[cell] = (rLid > 0.0 && felsicM > 0.0) ? (0.5 * rf / rLid) * cellRad * felsicM : 0.0;
            }
        }
    };
    if (workers && int(nCells) >= 2048) workers->parallelFor(int(nCells), buildCellThermal, 512);
    else buildCellThermal(0, int(nCells));

    const auto projectSamples = [&](int begin, int end) {
        const double* __restrict condPtr = fb.cellCond.data();
        const double* __restrict fluxPtr = crustalHeatFlux ? fb.cellFlux.data() : nullptr;
        for (int si = begin; si < end; ++si) {
            const size_t i = size_t(si);
            const TriangleSample& sample = samples[i];
            const auto [a, b, c] = sample.v;
            const double ca = condPtr[size_t(a)], cb = condPtr[size_t(b)], cc = condPtr[size_t(c)];
            conductance[i] = ca + sample.w[1] * (cb - ca) + sample.w[2] * (cc - ca);
            if (crustalHeatFlux) {
                const double ra = fluxPtr[size_t(a)], rb = fluxPtr[size_t(b)], rc = fluxPtr[size_t(c)];
                (*crustalHeatFlux)[i] = ra + sample.w[1] * (rb - ra) + sample.w[2] * (rc - ra);
            }
            if (wantVel) {
                const Vec3 vel = planet.velocity[size_t(a)] * sample.w[0]
                               + planet.velocity[size_t(b)] * sample.w[1]
                               + planet.velocity[size_t(c)] * sample.w[2];
                const int j = si / mb.nLon;
                const int lonIdx = si - j * mb.nLon;
                const double sinLat = mb.mu[size_t(j)], cosLat = mb.cosLat[size_t(j)];
                const double sinLon = mb.sinLon[size_t(lonIdx)], cosLon = mb.cosLon[size_t(lonIdx)];
                const Vec3 east{-sinLon, cosLon, 0.0};
                const Vec3 north{-sinLat * cosLon, -sinLat * sinLon, cosLat};
                (*plateVelEast)[i] = dot(vel, east);
                (*plateVelNorth)[i] = dot(vel, north);
            }
        }
    };
    if (workers && int(samples.size()) >= 1024) workers->parallelFor(int(samples.size()), projectSamples, 256);
    else projectSamples(0, int(samples.size()));

    // Physical down-dip slab enthalpy flux (W/m²) centered SlabArcOffsetM past the trench
    // under the overriding plate, normalized conservatively on Gauss-Legendre node areas.
    if (basisMatches && planet.grid && !planet.tectonics.slabBasalt.empty()) {
        const IcoGrid& grid = *planet.grid;
        const double tp = planet.state.mantlePotentialKelvin;
        const double ts = planet.surfaceKelvin;
        const double lidBottomK = std::min(PrimordialSolidusK, tp);
        const double deltaTLid = std::max(0.0, tp - 0.5 * (ts + lidBottomK));
        if (deltaTLid > 0.0) {
            // Exact thermal energy conservation for subducted slabs (McKenzie 1969; Stein & Stein 1996;
            // Syracuse et al. 2010; White, McKenzie & O'Nions 1992, credits/planet.md):
            // 1. Drain timescale matches the exact 24 Myr residence time of slabBasalt in SphereSubduction.cpp
            //    so time-integrated slab cooling never exceeds 100% of subducted slab enthalpy deficit.
            // 2. ~35% of the slab's thermal deficit equilibrates in the 660 km upper mantle before
            //    the cold slab core sinks into the lower mantle (McKenzie 1969; Stein & Stein 1996;
            //    Syracuse et al. 2010), preventing sub-continental freezing while keeping trench
            //    downwellings active for continental arc accretion.
            // 3. Oceanic crust thickness is floored at standard 7 km MORB crust so depleted donor cells
            //    cannot fabricate phantom slab lithosphere volume.
            constexpr double SlabDrainSec = DeepSlabResidenceYears * JulianYear;
            constexpr double UpperMantleSlabFraction = 0.35;
            constexpr double StandardOceanBasaltM = 7000.0;
            constexpr double ArcAngle = SlabArcOffsetM / PlanetRadius;
            static const double cosArc = exact::cos(ArcAngle);
            static const double sinArc = exact::sin(ArcAngle);
            const double kernelRad = std::max(0.08, 1.15 * std::numbers::pi / double(mb.nLat));
            const double maxChord = 2.0 * exact::sin(0.5 * kernelRad);
            const double invMaxChordSq = 1.0 / (maxChord * maxChord);
            const double dLon = 2.0 * std::numbers::pi / double(mb.nLon);
            const double invDLon = double(mb.nLon) / (2.0 * std::numbers::pi);
            const double r2 = PlanetRadius * PlanetRadius;

            if (tlsFb.cachedNLat != mb.nLat || tlsFb.cachedNLon != mb.nLon || tlsFb.nodeDirs.size() != samples.size()) {
                tlsFb.cachedNLat = mb.nLat;
                tlsFb.cachedNLon = mb.nLon;
                tlsFb.nodeDirs.resize(samples.size());
                for (int j = 0; j < mb.nLat; ++j) {
                    const double cosLat = mb.cosLat[size_t(j)], sinLat = mb.mu[size_t(j)];
                    for (int lonIdx = 0; lonIdx < mb.nLon; ++lonIdx) {
                        tlsFb.nodeDirs[size_t(j) * size_t(mb.nLon) + size_t(lonIdx)] =
                            {cosLat * mb.cosLon[size_t(lonIdx)], cosLat * mb.sinLon[size_t(lonIdx)], sinLat};
                    }
                }
            }
            const auto& nodeDirs = tlsFb.nodeDirs;
            auto& hits = tlsFb.hits;
            if (hits.capacity() < 32) hits.reserve(32);
            for (int donor = 0; donor < grid.cells; ++donor) {
                const uint8_t deg = grid.degree[size_t(donor)];
                const auto& donorSlabs = planet.tectonics.slabBasalt[size_t(donor)];
                bool anySlab = false;
                for (uint8_t k = 0; k < deg; ++k) {
                    if (donorSlabs[k] > 0.0) { anySlab = true; break; }
                }
                if (!anySlab) continue;
                const double lidM = lithosphereDepthAt(planet, size_t(donor));
                if (!(lidM > 0.0)) continue;

                const double area = grid.area[size_t(donor)];
                const double rawBasaltM = (!planet.basalt.empty() && area > 0.0) ? planet.basalt[size_t(donor)] / area : 0.0;
                const double hb = std::max(StandardOceanBasaltM, rawBasaltM);
                const double coeff = UpperMantleSlabFraction * MantleDensity * SilicateHeatCapacity
                    * deltaTLid * (lidM / hb) / SlabDrainSec;

                for (uint8_t k = 0; k < deg; ++k) {
                    const double slabVol = donorSlabs[k];
                    if (!(slabVol > 0.0)) continue;
                    const int overriding = grid.neighbors[size_t(donor)][k];
                    const Vec3 cDonor = grid.centre[size_t(donor)];
                    const Vec3 cOver = grid.centre[size_t(overriding)];
                    const Vec3 trenchMid = normalized(cDonor + cOver);
                    const Vec3 rawToward = cOver - trenchMid * dot(cOver, trenchMid);
                    const double towardLenSq = dot(rawToward, rawToward);
                    const Vec3 dipCenter = towardLenSq > 0.0
                        ? normalized(trenchMid * cosArc + rawToward * (sinArc / std::sqrt(towardLenSq)))
                        : cOver;
                    const double qDotW = coeff * slabVol;

                    // Restrict scan to the angular window [lat +/- kernelRad] x [lon +/- dLonSpan].
                    const double dipHoriz = std::sqrt(std::max(0.0, 1.0 - dipCenter.z * dipCenter.z));
                    const double dipLon = dipHoriz > 1.0e-12 ? approx::atan2(dipCenter.y, dipCenter.x) : 0.0;
                    const double wrappedLon = dipLon < 0.0 ? dipLon + 2.0 * std::numbers::pi : dipLon;
                    const int centerLonIdx = int(std::floor(wrappedLon * invDLon + 0.5)) % mb.nLon;

                    hits.clear();
                    double weightSum = 0.0;
                    size_t bestIdx = 0;
                    double bestDot = -2.0;
                    for (int j = 0; j < mb.nLat; ++j) {
                        const double sinLat = mb.mu[size_t(j)];
                        const double dZ = dipCenter.z - sinLat;
                        if (dZ * dZ * invMaxChordSq > 1.0 && std::abs(sinLat) < 0.99) continue;
                        const double cosLat = mb.cosLat[size_t(j)];
                        const double nodeArea = mb.weight[size_t(j)] * dLon * r2;
                        const double minCos = std::min(cosLat, dipHoriz);
                        int lonHalfSpan = mb.nLon / 2;
                        if (minCos > maxChord) {
                            const double lonAngle = approx::asin(std::min(1.0, maxChord / minCos));
                            lonHalfSpan = std::min(mb.nLon / 2, int(std::ceil(lonAngle * invDLon)) + 2);
                        }
                        const size_t rowBase = size_t(j) * size_t(mb.nLon);
                        const int spanCount = (2 * lonHalfSpan + 1 >= mb.nLon) ? mb.nLon : (2 * lonHalfSpan + 1);
                        const int startLon = spanCount == mb.nLon ? 0 : (centerLonIdx - lonHalfSpan + mb.nLon) % mb.nLon;
                        for (int step = 0; step < spanCount; ++step) {
                            const int lonIdx = (startLon + step) % mb.nLon;
                            const size_t idx = rowBase + size_t(lonIdx);
                            const double dp = dot(dipCenter, nodeDirs[idx]);
                            if (dp > bestDot) { bestDot = dp; bestIdx = idx; }
                            const double chordSq = std::max(0.0, 2.0 * (1.0 - dp));
                            const double u = chordSq * invMaxChordSq;
                            if (u < 1.0) {
                                const double kernel = (1.0 - u) * (1.0 - u);
                                hits.emplace_back(idx, kernel);
                                weightSum += kernel * nodeArea;
                            }
                        }
                    }
                    if (weightSum > 0.0) {
                        const double scale = qDotW / weightSum;
                        for (const auto& [idx, w] : hits) slabCooling[idx] += w * scale;
                    } else if (bestDot > -2.0) {
                        const size_t bestJ = bestIdx / size_t(mb.nLon);
                        const double bestArea = mb.weight[bestJ] * dLon * r2;
                        slabCooling[bestIdx] += qDotW / bestArea;
                    }
                }
            }
        }
    }
}

void stepSphereTectonics(SpherePlanet& planet, double dtYears, LidHeat lidHeat, Workers* workers,
                         SphereTectonicsScratch* externalScratch) {
    SphereProfile* prof = activeSphereProfile();
    SphereTectonicsScratch localScratch;
    SphereTectonicsScratch& sc = externalScratch ? *externalScratch : localScratch;
    if (!sc.rheology) sc.rheology = makeSphereRheologyWorkspace();
    if (!sc.subduction) sc.subduction = makeSphereSubductionScratch();

    {
        ScopedSphereTimer timer(prof ? &prof->rheologyUs : nullptr);
        solveSphereRheology(planet, dtYears, lidHeat, workers, sc.flow, sc.rheology.get());
    }
    planet.tectonics.nucleated = planet.state.lithosphereM > 0.0;
    if (dtYears <= 0.0) return;
    remeltOpenCrust(planet);
    if (!planet.tectonics.nucleated) {
        planet.tectonics.slabPullMass.clear();
        if (!planet.tectonics.underthrust.empty()) {
            ScopedSphereTimer timer(prof ? &prof->subductionUs : nullptr);
            subductSphereCrustInto(planet, dtYears, planet.tectonics.arcSupply, workers, {}, sc.flow.openedCells,
                                   {}, {}, nullptr, sc.subduction.get());
        }
        return;
    }
    // Couple subduction withdrawal and finite-volume crust transport in substeps
    // keeping per-substep outflow CFL <= 0.5 so trench donor cells replenish smoothly.
    const IcoGrid& grid = *planet.grid;
    double maxOutflowFrac = 0.0;
    for (int i = 0; i < grid.cells; ++i) {
        double out = 0.0;
        const uint8_t deg = grid.degree[size_t(i)];
        for (uint8_t k = 0; k < deg; ++k) {
            const int e = grid.cellEdges[size_t(i)][k];
            const double outward = grid.edges[size_t(e)].left == i ? sc.flow.flux[size_t(e)] : -sc.flow.flux[size_t(e)];
            if (outward > 0.0) out += outward;
        }
        maxOutflowFrac = std::max(maxOutflowFrac, out * dtYears / grid.area[size_t(i)]);
    }
    const int substeps = std::isfinite(maxOutflowFrac)
        ? std::clamp(int(std::ceil(maxOutflowFrac / 0.5)), 1, 16) : 16;
    const double subDt = dtYears / double(substeps);
    sc.flux.resize(sc.flow.flux.size());
    sc.stepEdgeSlip.assign(grid.edges.size(), 0.0);
    // Plate velocity is constant across all subduction/transport substeps: precompute
    // per-edge closing speed once to enable O(1) early-exits and stalled-slab deferrals.
    const int edgeCount = int(grid.edges.size());
    sc.edgeClosing.resize(size_t(edgeCount));
    const auto computeClosing = [&](int begin, int end) {
        for (int e = begin; e < end; ++e) {
            const auto& edge = grid.edges[size_t(e)];
            sc.edgeClosing[size_t(e)] = dot(planet.velocity[size_t(edge.left)] - planet.velocity[size_t(edge.right)], edge.normal);
        }
    };
    if (workers && edgeCount >= 8192) workers->parallelFor(edgeCount, computeClosing, 4096);
    else computeClosing(0, edgeCount);
    for (int s = 0; s < substeps; ++s) {
        std::copy(sc.flow.flux.begin(), sc.flow.flux.end(), sc.flux.begin());
        {
            ScopedSphereTimer timer(prof ? &prof->subductionUs : nullptr);
            subductSphereCrustInto(planet, subDt, sc.totalArc, workers, sc.flow.compression, sc.flow.openedCells,
                                   sc.flux, sc.flow.localizedClosing, &sc.stepEdgeSlip, sc.subduction.get(),
                                   s == 0 ? std::span<const SphereColumnLoad>(sc.flow.columnLoads)
                                          : std::span<const SphereColumnLoad>{},
                                   s + 1 == substeps,
                                   sc.edgeClosing,
                                   s == 0,
                                   s > 0);
        }
        {
            ScopedSphereTimer timer(prof ? &prof->crustTransportUs : nullptr);
            moveSphereCrust(planet, sc.flux, subDt, workers, false);
        }
    }
    // Restore true kinematic surface divergence from the undeducted plate flux:
    // moveSphereCrust ran on subduction-deducted sc.flux to avoid double-advecting
    // subducted crust, which would otherwise zero planet.divergence along active trenches.
    if (planet.divergence.size() == size_t(grid.cells) && sc.flow.flux.size() == grid.edges.size()) {
        const auto restoreDiv = [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                double net = 0.0;
                const uint8_t deg = grid.degree[size_t(i)];
                const auto& cEdges = grid.cellEdges[size_t(i)];
                for (uint8_t k = 0; k < deg; ++k) {
                    const int e = cEdges[k];
                    net += grid.edges[size_t(e)].left == i ? sc.flow.flux[size_t(e)] : -sc.flow.flux[size_t(e)];
                }
                planet.divergence[size_t(i)] = float(net / grid.area[size_t(i)]);
            }
        };
        if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, restoreDiv, 512);
        else restoreDiv(0, grid.cells);
    }
    recordStepMegathrustQuake(planet, sc.stepEdgeSlip, workers);
    // Accumulate and thermally heal localized plastic fault slip (Li & Gurnis 2024;
    // Buck et al. 2005, credits/planet.md): convergent shear zones on coherent plates (>= 22 km)
    // and localized extensional rifts on thick continental crust (>= 14 km felsic) retain brittle
    // weakening across tectonic cycles once plastic damage has nucleated.
    if (!sc.flow.localizedClosing.empty() || !sc.flow.localizedOpening.empty()) {
        auto& history = planet.tectonics.faultPlasticSlipM;
        if (history.size() != size_t(grid.cells)) history.assign(size_t(grid.cells), 0.0f);
        const bool hasClosing = sc.flow.localizedClosing.size() == grid.edges.size();
        const bool hasOpening = sc.flow.localizedOpening.size() == grid.edges.size();
        const bool hasMantleTemp = planet.mantleTemp.size() == size_t(grid.cells);
        const bool hasDamage = planet.tectonics.damage.size() == size_t(grid.cells);
        const auto updateFaultSlip = [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                const double lidM = lithosphereDepthAt(planet, size_t(i));
                if (lidM <= 0.0 || planet.magmaShare[size_t(i)] >= 1.0f) {
                    history[size_t(i)] = 0.0f;
                    continue;
                }
                double rate = 0.0;
                const double lidGate = std::clamp(lidM / 25'000.0, 0.0, 1.0);
                if (lidGate > 0.0 && hasDamage && planet.tectonics.damage[size_t(i)] > 0.0f) {
                    const bool continentalRift = hasOpening && (planet.felsic[size_t(i)] / grid.area[size_t(i)]) >= 8'000.0;
                    const uint8_t deg = grid.degree[size_t(i)];
                    const auto& cEdges = grid.cellEdges[size_t(i)];
                    for (uint8_t k = 0; k < deg; ++k) {
                        const size_t e = size_t(cEdges[k]);
                        if (hasClosing) {
                            const double locClose = sc.flow.localizedClosing[e];
                            if (locClose > rate) {
                                const double closing = std::max(0.0, sc.edgeClosing[e]);
                                const double edgeRate = std::min(locClose, closing);
                                if (edgeRate > rate) rate = edgeRate;
                            }
                        }
                        if (continentalRift) {
                            const double locOpen = sc.flow.localizedOpening[e];
                            if (locOpen > rate) rate = locOpen;
                        }
                    }
                    rate *= lidGate;
                }
                if (history[size_t(i)] == 0.0f && rate == 0.0) continue;
                const double anomaly = hasMantleTemp ? double(planet.mantleTemp[size_t(i)]) : 0.0;
                const double localSurface = planet.surfaceKelvin + planet.state.surfaceThermalResponse * anomaly;
                const double ambientK = planet.state.mantlePotentialKelvin + anomaly;
                const double interval = dtYears * lidDamageRecoveryPerYear(localSurface, ambientK);
                const double healed = -exact::expm1(-interval);
                const double added = rate * dtYears * (interval > 0.0 ? healed / interval : 1.0);
                const double next = double(history[size_t(i)]) * (1.0 - healed) + added;
                history[size_t(i)] = float(std::clamp(next, 0.0, SlabFaultWeakeningSlipM));
            }
        };
        if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, updateFaultSlip, 512);
        else updateFaultSlip(0, grid.cells);
    }
    planet.tectonics.arcSupply.swap(sc.totalArc);
    {
        ScopedSphereTimer timer(prof ? &prof->crustExchangeUs : nullptr);
        exchangeSphereCrust(planet, dtYears, workers);
    }
}

} // namespace derivean::sim
