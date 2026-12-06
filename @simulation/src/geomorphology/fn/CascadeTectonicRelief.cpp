#include "geomorphology/fn/CascadeRelief.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/ApproxAngle.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/Hash.hpp"
#include "core/fn/Noise.hpp"
#include "core/service/Workers.hpp"
#include "geometry/fn/CubedSphere.hpp"
#include "geometry/fn/Metric.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

namespace derivean::geomorphology::detail {
namespace {

template<typename Fn>
void runRows(int rows, core::Workers* workers, Fn&& body) {
    if (workers && workers->threads() > 0 && rows > 1) workers->parallelFor(rows, std::forward<Fn>(body), 1);
    else body(0, rows);
}

// Sharp-crested structural fold wavefield evaluated in strike/dip-aligned 3D space (zero periodic striping).
double structuralRidgeField(uint64_t seed, double sx, double sy, double sz) noexcept {
    const double n1 = core::gradientNoise3(seed, sx, sy, sz);
    const double n2 = core::gradientNoise3(seed ^ 0x9E3779B97F4A7C15ULL, sx * 2.05, sy * 2.05, sz * 2.05);
    const double r1 = 1.0 - 2.0 * std::abs(n1);
    const double r2 = 1.0 - 2.0 * std::abs(n2);
    return 0.68 * r1 + 0.32 * r2;
}

} // namespace

// Drives sphere-native mountain ridges, Andersonian fault-block escarpments + triangular facets,
// volcanic edifice spurs, and incised ravines directly from authoritative Planet structural &
// tectonic forcing (`CellFabric`, `AdvectedFault`, `CrustState`, `RollingHistoryWindow`) so smooth
// L6 planetary orogens develop genuine hundreds of meters of local relief across Region -> Local -> Site.
void applyStructuralTectonicRelief(CascadeTile& tile, const CascadeBuildScratch& scratch,
                                   const CascadeBuildOptions& options, core::Workers* workers) {
    const uint32_t s = tile.stride();
    const size_t n = tile.nodeCount();
    const geometry::Vec3 tileCenter = geometry::tileCenterUnit(tile.key);

    // Deterministic tile-wide structural strike orientation (area-weighted nematic mean) & spacing.
    geometry::Vec3 strikeSum{};
    double sumW = 0.0, sumStepM = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double w = tile.nodeWeight[i];
        if (!(w > 0.0)) continue;
        sumW += w;
        sumStepM += w * scratch.cellSpacingM[i];
        const auto& sf = tile.structural[i];
        if (sf.valid && geometry::length(sf.strikeAxis) > 0.5) {
            const double weight = w * (0.2 + sf.orogenIntensity + std::min(1.0, std::abs(sf.faultThrowM) / 1500.0));
            const geometry::Vec3 aligned = (geometry::dot(strikeSum, sf.strikeAxis) < 0.0)
                ? (sf.strikeAxis * -1.0) : sf.strikeAxis;
            strikeSum = strikeSum + aligned * weight;
        }
    }
    const double avgStepM = (sumW > 0.0) ? (sumStepM / sumW) : 100.0;
    const geometry::Vec3 fallbackStrike = (std::abs(tileCenter.z) < 0.9)
        ? geometry::normalized(geometry::cross({0.0, 0.0, 1.0}, tileCenter))
        : geometry::normalized(geometry::cross({1.0, 0.0, 0.0}, tileCenter));
    const geometry::Vec3 strikeTan = strikeSum - tileCenter * geometry::dot(strikeSum, tileCenter);
    const geometry::Vec3 tileStrike = (geometry::length(strikeTan) > 1.0e-9)
        ? geometry::normalized(strikeTan) : fallbackStrike;
    const geometry::Vec3 tileDip = geometry::normalized(geometry::cross(tileCenter, tileStrike));

    // Per-tier physical wavelengths & tectonic relief scaling (Region -> Local -> Site cascade).
    double dipWaveM = 58000.0, strikeWaveM = 165000.0, crossWaveM = 34000.0;
    double orogenAmpM = 480.0, faultAmpM = 280.0, volcanicAmpM = 320.0, scarpHalfW = 14000.0;
    if (tile.tier == CascadeTier::Local) {
        dipWaveM = 3400.0; strikeWaveM = 9200.0; crossWaveM = 2200.0;
        orogenAmpM = 340.0; faultAmpM = 210.0; volcanicAmpM = 220.0; scarpHalfW = 1600.0;
    } else if (tile.tier == CascadeTier::Site) {
        dipWaveM = 240.0; strikeWaveM = 560.0; crossWaveM = 135.0;
        orogenAmpM = 155.0; faultAmpM = 95.0; volcanicAmpM = 110.0; scarpHalfW = 160.0;
    }
    const double userScale = std::clamp(options.reliefAmplitudeM / 45.0, 0.25, 2.5);
    const uint64_t seedMain = core::stream(tile.seed, 0x544543544F4E4943ULL ^ uint64_t(tile.tier));
    const uint64_t seedSpur = core::stream(tile.seed, 0x5350555252494253ULL ^ uint64_t(tile.tier));
    const bool resolveFacets = (4.0 * avgStepM <= 4500.0);

    std::vector<double> dBed(n, 0.0), dSed(n, 0.0);
    runRows(int(s), workers, [&](int zBegin, int zEnd) {
        for (int gz = zBegin; gz < zEnd; ++gz) {
            for (int gx = 0; gx < int(s); ++gx) {
                const size_t i = size_t(gz) * size_t(s) + size_t(gx);
                const double m = scratch.boundaryMask[i];
                if (!(m > 0.0)) continue;
                const auto& sf = tile.structural[i];
                if (!sf.valid) continue;

                const double z0 = tile.bedrockM[i] + tile.sedimentM[i];
                const bool marineSub = tile.hasWaterIdentity
                    && tile.isMarineConnected[i] != 0u
                    && tile.marineHeadM[i] > CascadeDryHeadM * 0.5
                    && tile.marineHeadM[i] > z0 + 15.0;
                const double subSeaDamp = marineSub ? 0.08 : 1.0;

                const geometry::Vec3 u = scratch.unitDirs[i];
                const geometry::Vec3 pM = u * tile.planetRadiusM;
                const double coordStrike = geometry::dot(pM, tileStrike);
                const double coordDip = geometry::dot(pM, tileDip);
                const double coordRad = geometry::dot(pM, tileCenter);

                const double strength = std::clamp(1.0 - tile.lithology[i].shares[2], 0.15, 1.0);
                const double rockFactor = (0.55 + 0.65 * strength) * userScale * subSeaDamp;
                const double orogen = std::clamp(sf.orogenIntensity, 0.0, 1.0);
                const double volc = std::clamp(sf.volcanicEdificeM / 1800.0, 0.0, 1.0);

                // 1. Anisotropic strike-aligned structural ridges + transverse mountain spurs.
                const double rMain = structuralRidgeField(
                    seedMain, coordDip / dipWaveM, coordStrike / strikeWaveM, coordRad / dipWaveM);
                const double rSpur = structuralRidgeField(
                    seedSpur, coordStrike / crossWaveM, coordDip / (crossWaveM * 1.35), coordRad / crossWaveM);
                const double baseHill = (sf.regime == CascadeTectonicRegime::StableInterior
                                         || sf.regime == CascadeTectonicRegime::PassiveMargin)
                    ? (0.045 * orogenAmpM * rockFactor * rSpur) : 0.0;
                const double orogenRelief = (orogenAmpM * orogen + volcanicAmpM * volc * 0.65)
                    * rockFactor * (0.64 * rMain + 0.36 * rSpur);
                double bedDelta = baseHill + orogenRelief;

                // 2. Authoritative Andersonian fault-block escarpment, triangular facets & footwall fans.
                const double absThrow = std::abs(sf.faultThrowM);
                if (absThrow > 80.0 && !marineSub) {
                    const double faultGain = std::clamp(absThrow / 1800.0, 0.0, 1.0);
                    const double signThrow = (sf.faultThrowM >= 0.0) ? 1.0 : -1.0;
                    const double distNorm = sf.faultSignedDistM / scarpHalfW;
                    if (std::abs(distNorm) < 6.0) {
                        const double step = 0.5 * core::exact::tanh(distNorm) * signThrow;
                        const double scarpEnvelope = core::approx::exp(-0.22 * distNorm * distNorm);
                        bedDelta += faultAmpM * faultGain * rockFactor * step;
                        if (resolveFacets) {
                            const double spacing = std::clamp(1.8 * std::min(absThrow, 2200.0), 4.0 * avgStepM, 4500.0);
                            const double sinP = std::abs(core::approx::sin(std::numbers::pi * coordStrike / spacing));
                            bedDelta += faultAmpM * faultGain * rockFactor * scarpEnvelope * (0.45 * sinP - 0.25);
                            // Footwall alluvial fan apron below canyon mouths.
                            if (sf.faultSignedDistM * signThrow < 0.0) {
                                const double mouthW = (1.0 - sinP) * (1.0 - sinP);
                                dSed[i] += m * faultGain * (14.0 + 22.0 * mouthW) * scarpEnvelope * userScale;
                            }
                        }
                    }
                }

                dBed[i] += m * bedDelta;
                // Shed unstable surficial regolith off newly steepened crests onto valley floors.
                if (orogenRelief > 0.0 && tile.sedimentM[i] > 0.0) {
                    const double shed = std::min(tile.sedimentM[i] * 0.35, 0.12 * orogen * tile.sedimentM[i]);
                    dSed[i] -= m * shed;
                }
            }
        }
    });

    for (size_t i = 0; i < n; ++i) {
        tile.bedrockM[i] += dBed[i];
        tile.sedimentM[i] = std::max(0.0, tile.sedimentM[i] + dSed[i]);
        tile.elevationM[i] = tile.bedrockM[i] + tile.sedimentM[i] + tile.iceThicknessM[i];
    }
}

} // namespace derivean::geomorphology::detail
