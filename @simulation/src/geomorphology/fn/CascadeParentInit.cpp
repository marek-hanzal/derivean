#include "geomorphology/fn/CascadePasses.hpp"

#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/fn/CubedSphere.hpp"
#include "geometry/fn/Metric.hpp"
#include "geomorphology/fn/CascadeSample.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::geomorphology::detail {
namespace {

inline double smoothRamp(double t) noexcept {
    const double c = std::clamp(t, 0.0, 1.0);
    return c * c * (3.0 - 2.0 * c);
}

// Flat-top C^1 border transition: exact 0 value and 0 gradient on tile edges & apron for seamless
// cube-edge/corner continuity, while keeping ~75% of interior at full 1.0 relief amplitude.
inline double boundaryTaper(int ix, int iz, int intervals) noexcept {
    if (ix <= 0 || ix >= intervals || iz <= 0 || iz >= intervals) return 0.0;
    const double u = double(ix) / double(intervals);
    const double v = double(iz) / double(intervals);
    const double edgeW = std::min(0.15, std::max(0.10, 2.5 / double(std::max(intervals, 4))));
    return smoothRamp(std::min(u, 1.0 - u) / edgeW) * smoothRamp(std::min(v, 1.0 - v) / edgeW);
}

void allocateTileBuffers(CascadeTile& tile, CascadeBuildScratch& scratch, size_t n) {
    tile.elevationM.assign(n, 0.0);
    tile.bedrockM.assign(n, 0.0);
    tile.sedimentM.assign(n, 0.0);
    tile.waterDepthM.assign(n, 0.0);
    tile.marineHeadM.assign(n, CascadeDryHeadM);
    tile.freshwaterDepthM.assign(n, 0.0);
    tile.riverDepthM.assign(n, 0.0);
    tile.isMarineConnected.assign(n, 0u);
    tile.iceThicknessM.assign(n, 0.0);
    tile.riverDischargeM3Yr.assign(n, 0.0);
    tile.slope.assign(n, 0.0);
    tile.lithology.assign(n, CascadeLithology{});
    tile.topLayerCompetence.assign(n, 0.5);
    tile.subLayerCompetence.assign(n, 0.5);
    tile.contactDepthM.assign(n, 0.0);
    tile.structural.assign(n, CascadeStructuralForcing{});
    tile.nodeWeight.assign(n, 0.0);
    scratch.unitDirs.resize(n);
    scratch.boundaryMask.assign(n, 0.0);
    scratch.cellSpacingM.assign(n, 1.0);
    scratch.baseBedrockM.assign(n, 0.0);
    scratch.baseSedimentM.assign(n, 0.0);
    scratch.baseWaterDepthM.assign(n, 0.0);
    scratch.baseFreshwaterDepthM.assign(n, 0.0);
    scratch.baseRiverDepthM.assign(n, 0.0);
    scratch.baseIceThicknessM.assign(n, 0.0);
    scratch.baseDischargeM3Yr.assign(n, 0.0);
    scratch.baseLithology.assign(n, CascadeLithology{});
}

} // namespace

CascadeSurfaceSample ParentSampler::sample(geometry::Vec3 unitDir) const noexcept {
    if (parentTile) return sampleCascadeTile(*parentTile, unitDir);
    return (root && root->sampleFn) ? root->sampleFn(root->sampleCtx, unitDir) : CascadeSurfaceSample{};
}

void prepareTileGeometryAndParent(CascadeTile& tile, CascadeBuildScratch& scratch,
                                  const ParentSampler& sampler,
                                  std::span<const CascadeRiverCrossing> parentCrossings,
                                  core::Workers* workers) {
    const uint32_t s = tile.stride();
    const int apron = int(tile.apron);
    const int intervals = int(tile.intervals);
    const geometry::TileBounds b = geometry::tileBounds(tile.key);
    const double invInt = 1.0 / double(intervals);
    const size_t n = size_t(s) * size_t(s);
    allocateTileBuffers(tile, scratch, n);
    std::vector<uint8_t> nodeFlags(n, 0u); // bit0: waterId, bit1: strat, bit2: struct

    auto fillRows = [&](int zBegin, int zEnd) {
        for (int gz = zBegin; gz < zEnd; ++gz) {
            const int iz = gz - apron;
            for (int gx = 0; gx < int(s); ++gx) {
                const int ix = gx - apron;
                const size_t idx = size_t(gz) * size_t(s) + size_t(gx);
                const geometry::Vec3 unitDir = geometry::tileGridNodeUnit(tile.key, ix, iz, intervals);
                scratch.unitDirs[idx] = unitDir;
                scratch.boundaryMask[idx] = boundaryTaper(ix, iz, intervals);
                if (ix >= 0 && ix <= intervals && iz >= 0 && iz <= intervals) {
                    const double xi0 = b.xiMin + (b.xiMax - b.xiMin) * (std::max(0.0, double(ix) - 0.5) * invInt);
                    const double xi1 = b.xiMin + (b.xiMax - b.xiMin) * (std::min(double(intervals), double(ix) + 0.5) * invInt);
                    const double eta0 = b.etaMin + (b.etaMax - b.etaMin) * (std::max(0.0, double(iz) - 0.5) * invInt);
                    const double eta1 = b.etaMin + (b.etaMax - b.etaMin) * (std::min(double(intervals), double(iz) + 0.5) * invInt);
                    const geometry::Vec3 p00 = geometry::faceXiEtaToUnit(tile.key.face, xi0, eta0);
                    const geometry::Vec3 p10 = geometry::faceXiEtaToUnit(tile.key.face, xi1, eta0);
                    const geometry::Vec3 p11 = geometry::faceXiEtaToUnit(tile.key.face, xi1, eta1);
                    const geometry::Vec3 p01 = geometry::faceXiEtaToUnit(tile.key.face, xi0, eta1);
                    tile.nodeWeight[idx] = geometry::sphericalExcess(p00, p10, p11)
                                         + geometry::sphericalExcess(p00, p11, p01);
                }
                const CascadeSurfaceSample sample = sampler.sample(unitDir);
                const double sed = std::max(0.0, sample.sedimentM);
                const double ice = std::max(0.0, sample.iceThicknessM);
                const double bedrock = sample.elevationM - sed - ice;
                const double elev = bedrock + sed + ice;
                CascadeLithology lith = sample.lithology;
                double lithSum = 0.0;
                for (double& sh : lith.shares) { sh = std::max(0.0, sh); lithSum += sh; }
                if (lithSum > 1.0e-15) {
                    const double inv = 1.0 / lithSum;
                    for (double& sh : lith.shares) sh *= inv;
                } else lith = CascadeLithology{};

                tile.bedrockM[idx] = scratch.baseBedrockM[idx] = bedrock;
                tile.sedimentM[idx] = scratch.baseSedimentM[idx] = sed;
                tile.iceThicknessM[idx] = scratch.baseIceThicknessM[idx] = ice;
                tile.elevationM[idx] = elev;
                tile.riverDischargeM3Yr[idx] = scratch.baseDischargeM3Yr[idx] = std::max(0.0, sample.riverDischargeM3Yr);
                tile.lithology[idx] = scratch.baseLithology[idx] = lith;
                if (sample.hasWaterIdentity) {
                    nodeFlags[idx] |= 1u;
                    const double mHead = (std::isfinite(sample.marineHeadM) && sample.marineHeadM > CascadeDryHeadM * 0.5)
                        ? sample.marineHeadM : CascadeDryHeadM;
                    const double dMarine = (mHead > CascadeDryHeadM * 0.5 && mHead > elev) ? (mHead - elev) : 0.0;
                    const double dFresh = std::max(0.0, sample.freshwaterDepthM);
                    const double dRiver = (std::isfinite(sample.riverHeadM) && sample.riverHeadM > CascadeDryHeadM * 0.5
                                           && sample.riverHeadM > elev) ? (sample.riverHeadM - elev) : 0.0;
                    tile.marineHeadM[idx] = mHead;
                    tile.isMarineConnected[idx] = sample.isMarineConnected ? 1u : 0u;
                    tile.freshwaterDepthM[idx] = scratch.baseFreshwaterDepthM[idx] = dFresh;
                    tile.riverDepthM[idx] = scratch.baseRiverDepthM[idx] = dRiver;
                    tile.waterDepthM[idx] = scratch.baseWaterDepthM[idx] = std::max({dMarine, dFresh, dRiver});
                } else {
                    tile.waterDepthM[idx] = scratch.baseWaterDepthM[idx] = std::max(0.0, sample.waterDepthM);
                }
                if (sample.hasStratigraphy) {
                    nodeFlags[idx] |= 2u;
                    tile.topLayerCompetence[idx] = std::clamp(sample.topLayerCompetence, 0.05, 0.98);
                    tile.subLayerCompetence[idx] = std::clamp(sample.subLayerCompetence, 0.05, 0.98);
                    tile.contactDepthM[idx] = std::max(0.0, sample.contactDepthM);
                }
                if (sample.structural.valid) {
                    nodeFlags[idx] |= 4u;
                    tile.structural[idx] = sample.structural;
                }
            }
        }
    };
    if (workers && workers->threads() > 0 && s > 1u) workers->parallelFor(int(s), fillRows, 1);
    else fillRows(0, int(s));
    uint8_t allFlags = 0u;
    for (uint8_t f : nodeFlags) allFlags |= f;
    tile.hasWaterIdentity = (allFlags & 1u) != 0u;
    tile.hasStratigraphy = (allFlags & 2u) != 0u;
    tile.hasStructuralForcing = (allFlags & 4u) != 0u;

    const double radiusScale = tile.planetRadiusM / geometry::PlanetRadius;
    auto fillSpacing = [&](int zBegin, int zEnd) {
        for (int gz = zBegin; gz < zEnd; ++gz) {
            const int z1 = (gz + 1 < int(s)) ? (gz + 1) : std::max(0, gz - 1);
            for (int gx = 0; gx < int(s); ++gx) {
                const int x1 = (gx + 1 < int(s)) ? (gx + 1) : std::max(0, gx - 1);
                const size_t i = size_t(gz) * size_t(s) + size_t(gx);
                const double dx = geometry::distanceBetween(scratch.unitDirs[i], scratch.unitDirs[size_t(gz) * size_t(s) + size_t(x1)]) * radiusScale;
                const double dz = geometry::distanceBetween(scratch.unitDirs[i], scratch.unitDirs[size_t(z1) * size_t(s) + size_t(gx)]) * radiusScale;
                scratch.cellSpacingM[i] = std::max(1.0e-3, 0.5 * (dx + dz));
            }
        }
    };
    if (workers && workers->threads() > 0 && s > 1u) workers->parallelFor(int(s), fillSpacing, 1);
    else fillSpacing(0, int(s));

    tile.riverCrossings.clear();
    const geometry::Vec3 center = geometry::tileCenterUnit(tile.key);
    const double arcRad = std::min(std::numbers::pi, (geometry::tileChordRadiusM(tile.key) * 1.35) / geometry::PlanetRadius);
    const double cosCap = core::exact::cos(arcRad);
    for (const auto& rc : parentCrossings) {
        if (geometry::dot(geometry::normalized(rc.crossingDir), center) >= cosCap) tile.riverCrossings.push_back(rc);
    }
    tile.parentBudget = measureCascadeBudget(tile);
}

} // namespace derivean::geomorphology::detail
