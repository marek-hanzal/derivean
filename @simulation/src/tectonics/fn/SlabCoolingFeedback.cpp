#include "tectonics/fn/TectonicsInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/ApproxAngle.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/type/IcoGrid.hpp"
#include "mantle/type/MantleState.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "rheology/fn/LidStrength.hpp"
#include "rheology/type/LidState.hpp"
#include "spectral/fn/SpectralBasis.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/fn/SlabGeometry.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <utility>
#include <vector>

namespace derivean::tectonics {

void depositSlabCoolingToMantle(const MantleFeedbackInput& in, std::vector<double>& slabCooling) {
    const auto samples = in.mantleSurfaceSamples;
    const spectral::SpectralBasis& mb = in.mantle.spectralBasis();
    const grid::IcoGrid& grid = *in.grid;
    const bool hasSlabThermal = in.tectonics.slabThermalDeficitJ.size() == std::size_t(grid.cells);
    const double tp = in.mantlePotentialKelvin;
    const double ts = in.surfaceKelvin;
    const double lidBottomK = std::min(petrology::PrimordialSolidusK, tp);
    const double deltaTLid = std::max(0.0, tp - 0.5 * (ts + lidBottomK));
    if (!hasSlabThermal && !(deltaTLid > 0.0)) return;

    struct SlabDepositWorkspace {
        int cachedNLat{0}, cachedNLon{0};
        std::vector<geometry::Vec3> nodeDirs;
        std::vector<std::pair<std::size_t, double>> hits;
    };
    static thread_local SlabDepositWorkspace tlsDep;

    // Exact thermal energy conservation for subducted slabs (McKenzie 1969; Stein & Stein 1996;
    // Syracuse et al. 2010; White, McKenzie & O'Nions 1992, credits/planet.md).
    constexpr double SlabDrainSec = DeepSlabResidenceYears * astronomy::JulianYear;
    constexpr double UpperMantleSlabFraction = 0.35;
    constexpr double StandardOceanBasaltM = 7000.0;
    constexpr double ArcAngle = petrology::SlabArcOffsetM / geometry::PlanetRadius;
    static const double cosArc = core::exact::cos(ArcAngle);
    static const double sinArc = core::exact::sin(ArcAngle);
    const double kernelRad = std::max(0.08, 1.15 * std::numbers::pi / double(mb.nLat));
    const double maxChord = 2.0 * core::exact::sin(0.5 * kernelRad);
    const double invMaxChordSq = 1.0 / (maxChord * maxChord);
    const double dLon = 2.0 * std::numbers::pi / double(mb.nLon);
    const double invDLon = double(mb.nLon) / (2.0 * std::numbers::pi);
    const double r2 = geometry::PlanetRadius * geometry::PlanetRadius;

    if (tlsDep.cachedNLat != mb.nLat || tlsDep.cachedNLon != mb.nLon || tlsDep.nodeDirs.size() != samples.size()) {
        tlsDep.cachedNLat = mb.nLat;
        tlsDep.cachedNLon = mb.nLon;
        tlsDep.nodeDirs.resize(samples.size());
        for (int j = 0; j < mb.nLat; ++j) {
            const double cosLat = mb.cosLat[std::size_t(j)], sinLat = mb.mu[std::size_t(j)];
            for (int lonIdx = 0; lonIdx < mb.nLon; ++lonIdx) {
                tlsDep.nodeDirs[std::size_t(j) * std::size_t(mb.nLon) + std::size_t(lonIdx)] =
                    {cosLat * mb.cosLon[std::size_t(lonIdx)], cosLat * mb.sinLon[std::size_t(lonIdx)], sinLat};
            }
        }
    }
    const auto& nodeDirs = tlsDep.nodeDirs;
    auto& hits = tlsDep.hits;
    if (hits.capacity() < 32) hits.reserve(32);

    for (int donor = 0; donor < grid.cells; ++donor) {
        const uint8_t deg = grid.degree[std::size_t(donor)];
        const auto& donorSlabs = in.tectonics.slabBasalt[std::size_t(donor)];
        bool anySlab = false;
        if (hasSlabThermal) {
            const auto& donorDeficits = in.tectonics.slabThermalDeficitJ[std::size_t(donor)];
            for (uint8_t k = 0; k < deg; ++k) {
                if (donorDeficits[k] > 0.0) { anySlab = true; break; }
            }
        } else {
            for (uint8_t k = 0; k < deg; ++k) {
                if (donorSlabs[k] > 0.0) { anySlab = true; break; }
            }
        }
        if (!anySlab) continue;

        double legacyCoeff = 0.0;
        if (!hasSlabThermal) {
            const double lidM = lithosphereDepthAt(in.lid, in.lithosphereM, std::size_t(donor));
            if (!(lidM > 0.0)) continue;
            const double area = grid.area[std::size_t(donor)];
            const double rawBasaltM = (!in.crust.basalt.empty() && area > 0.0) ? in.crust.basalt[std::size_t(donor)] / area : 0.0;
            const double hb = std::max(StandardOceanBasaltM, rawBasaltM);
            legacyCoeff = UpperMantleSlabFraction * petrology::MantleDensity * petrology::SilicateHeatCapacity
                * deltaTLid * (lidM / hb) / SlabDrainSec;
        }

        for (uint8_t k = 0; k < deg; ++k) {
            const double qDotW = hasSlabThermal
                ? (UpperMantleSlabFraction * in.tectonics.slabThermalDeficitJ[std::size_t(donor)][k] / SlabDrainSec)
                : (legacyCoeff * donorSlabs[k]);
            if (!(qDotW > 0.0)) continue;
            const int overriding = grid.neighbors[std::size_t(donor)][k];
            const geometry::Vec3 cDonor = grid.centre[std::size_t(donor)];
            const geometry::Vec3 cOver = grid.centre[std::size_t(overriding)];
            const geometry::Vec3 trenchMid = normalized(cDonor + cOver);
            const geometry::Vec3 rawToward = cOver - trenchMid * dot(cOver, trenchMid);
            const double towardLenSq = dot(rawToward, rawToward);
            const geometry::Vec3 dipCenter = towardLenSq > 0.0
                ? normalized(trenchMid * cosArc + rawToward * (sinArc / std::sqrt(towardLenSq)))
                : cOver;

            const double dipHoriz = std::sqrt(std::max(0.0, 1.0 - dipCenter.z * dipCenter.z));
            const double dipLon = dipHoriz > 1.0e-12 ? core::approx::atan2(dipCenter.y, dipCenter.x) : 0.0;
            const double wrappedLon = dipLon < 0.0 ? dipLon + 2.0 * std::numbers::pi : dipLon;
            const int centerLonIdx = int(std::floor(wrappedLon * invDLon + 0.5)) % mb.nLon;

            hits.clear();
            double weightSum = 0.0;
            std::size_t bestIdx = 0;
            double bestDot = -2.0;
            for (int j = 0; j < mb.nLat; ++j) {
                const double sinLat = mb.mu[std::size_t(j)];
                const double dZ = dipCenter.z - sinLat;
                if (dZ * dZ * invMaxChordSq > 1.0 && std::abs(sinLat) < 0.99) continue;
                const double cosLat = mb.cosLat[std::size_t(j)];
                const double nodeArea = mb.weight[std::size_t(j)] * dLon * r2;
                const double minCos = std::min(cosLat, dipHoriz);
                int lonHalfSpan = mb.nLon / 2;
                if (minCos > maxChord) {
                    const double lonAngle = core::approx::asin(std::min(1.0, maxChord / minCos));
                    lonHalfSpan = std::min(mb.nLon / 2, int(std::ceil(lonAngle * invDLon)) + 2);
                }
                const std::size_t rowBase = std::size_t(j) * std::size_t(mb.nLon);
                const int spanCount = (2 * lonHalfSpan + 1 >= mb.nLon) ? mb.nLon : (2 * lonHalfSpan + 1);
                const int startLon = spanCount == mb.nLon ? 0 : (centerLonIdx - lonHalfSpan + mb.nLon) % mb.nLon;
                for (int step = 0; step < spanCount; ++step) {
                    const int lonIdx = (startLon + step) % mb.nLon;
                    const std::size_t idx = rowBase + std::size_t(lonIdx);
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
                const std::size_t bestJ = bestIdx / std::size_t(mb.nLon);
                const double bestArea = mb.weight[bestJ] * dLon * r2;
                slabCooling[bestIdx] += qDotW / bestArea;
            }
        }
    }
}

void updateFaultPlasticSlip(const TectonicsContext& ctx, double dtYears,
                            const rheology::LidFlow& flow, std::span<const double> edgeClosing,
                            core::Workers* workers) {
    if (flow.localizedClosing.empty() && flow.localizedOpening.empty()) return;
    const grid::IcoGrid& grid = *ctx.grid;
    auto& history = ctx.tectonics.faultPlasticSlipM;
    if (history.size() != std::size_t(grid.cells)) history.assign(std::size_t(grid.cells), 0.0f);
    const bool hasClosing = flow.localizedClosing.size() == grid.edges.size();
    const bool hasOpening = flow.localizedOpening.size() == grid.edges.size();
    const bool hasMantleTemp = ctx.mantleTemp.size() == std::size_t(grid.cells);
    const bool hasDamage = ctx.tectonics.damage.size() == std::size_t(grid.cells);
    const auto updateFaultSlip = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double lidM = lithosphereDepthAt(ctx.lid, ctx.lithosphereM, std::size_t(i));
            if (lidM <= 0.0 || ctx.crust.magmaShare[std::size_t(i)] >= 1.0f) {
                history[std::size_t(i)] = 0.0f;
                continue;
            }
            double rate = 0.0;
            if (hasDamage && ctx.tectonics.damage[std::size_t(i)] > 0.0f) {
                const bool continentalRift = hasOpening && ctx.crust.felsic[std::size_t(i)] > 0.0;
                const uint8_t deg = grid.degree[std::size_t(i)];
                const auto& cEdges = grid.cellEdges[std::size_t(i)];
                for (uint8_t k = 0; k < deg; ++k) {
                    const std::size_t e = std::size_t(cEdges[k]);
                    if (hasClosing) {
                        const double locClose = flow.localizedClosing[e];
                        if (locClose > rate) {
                            const double closing = std::max(0.0, edgeClosing[e]);
                            const double edgeRate = std::min(locClose, closing);
                            if (edgeRate > rate) rate = edgeRate;
                        }
                    }
                    if (continentalRift) {
                        const double locOpen = flow.localizedOpening[e];
                        if (locOpen > rate) rate = locOpen;
                    }
                }
            }
            if (history[std::size_t(i)] == 0.0f && rate == 0.0) continue;
            const double anomaly = hasMantleTemp ? double(ctx.mantleTemp[std::size_t(i)]) : 0.0;
            const double localSurface = ctx.surfaceKelvin + ctx.surfaceThermalResponse * anomaly;
            const double ambientK = ctx.mantlePotentialKelvin + anomaly;
            const double interval = dtYears * rheology::lidDamageRecoveryPerYear(localSurface, ambientK);
            const double healed = -core::exact::expm1(-interval);
            const double added = rate * dtYears * (interval > 0.0 ? healed / interval : 1.0);
            const double next = double(history[std::size_t(i)]) * (1.0 - healed) + added;
            history[std::size_t(i)] = float(std::clamp(next, 0.0, rheology::FaultWeakeningSlipM));
        }
    };
    if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, updateFaultSlip, 512);
    else updateFaultSlip(0, grid.cells);
}

} // namespace derivean::tectonics
