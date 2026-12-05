#include "geomorphology/fn/CascadeBuild.hpp"

#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/fn/CubedSphere.hpp"
#include "geometry/fn/Metric.hpp"
#include "geomorphology/fn/CascadeGlacial.hpp"
#include "geomorphology/fn/CascadePasses.hpp"
#include "geomorphology/fn/CascadePipeline.hpp"
#include "geomorphology/fn/CascadeRelief.hpp"
#include "geomorphology/fn/CascadeSample.hpp"
#include "geomorphology/fn/CascadeStability.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <numbers>

namespace derivean::geomorphology {
namespace {

struct ParentSampler {
    const CascadeParentSource* root{nullptr};
    const CascadeTile* parentTile{nullptr};
    CascadeSurfaceSample sample(geometry::Vec3 unitDir) const noexcept {
        if (parentTile) return sampleCascadeTile(*parentTile, unitDir);
        return (root && root->sampleFn) ? root->sampleFn(root->sampleCtx, unitDir) : CascadeSurfaceSample{};
    }
};

inline double boundaryTaper(int ix, int iz, int intervals) noexcept {
    if (ix <= 0 || ix >= intervals || iz <= 0 || iz >= intervals) return 0.0;
    const double u = double(ix) / double(intervals);
    const double v = double(iz) / double(intervals);
    const double su = 4.0 * u * (1.0 - u);
    const double sv = 4.0 * v * (1.0 - v);
    return (su * su) * (sv * sv); // C^1 smooth in [0, 1], exact 0 value and 0 gradient on tile edges
}

void allocateTileBuffers(CascadeTile& tile, CascadeBuildScratch& scratch, size_t n) {
    tile.elevationM.assign(n, 0.0);
    tile.bedrockM.assign(n, 0.0);
    tile.sedimentM.assign(n, 0.0);
    tile.waterDepthM.assign(n, 0.0);
    tile.iceThicknessM.assign(n, 0.0);
    tile.riverDischargeM3Yr.assign(n, 0.0);
    tile.slope.assign(n, 0.0);
    tile.lithology.assign(n, CascadeLithology{});
    tile.nodeWeight.assign(n, 0.0);
    scratch.unitDirs.resize(n);
    scratch.boundaryMask.assign(n, 0.0);
    scratch.cellSpacingM.assign(n, 1.0);
    scratch.baseBedrockM.assign(n, 0.0);
    scratch.baseSedimentM.assign(n, 0.0);
    scratch.baseWaterDepthM.assign(n, 0.0);
    scratch.baseIceThicknessM.assign(n, 0.0);
    scratch.baseDischargeM3Yr.assign(n, 0.0);
    scratch.baseLithology.assign(n, CascadeLithology{});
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
    allocateTileBuffers(tile, scratch, size_t(s) * size_t(s));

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
                CascadeLithology lith = sample.lithology;
                double lithSum = 0.0;
                for (double& sh : lith.shares) { sh = std::max(0.0, sh); lithSum += sh; }
                if (lithSum > 1.0e-15) {
                    const double inv = 1.0 / lithSum;
                    for (double& sh : lith.shares) sh *= inv;
                } else {
                    lith = CascadeLithology{};
                }
                tile.bedrockM[idx] = scratch.baseBedrockM[idx] = bedrock;
                tile.sedimentM[idx] = scratch.baseSedimentM[idx] = sed;
                tile.waterDepthM[idx] = scratch.baseWaterDepthM[idx] = std::max(0.0, sample.waterDepthM);
                tile.iceThicknessM[idx] = scratch.baseIceThicknessM[idx] = ice;
                tile.riverDischargeM3Yr[idx] = scratch.baseDischargeM3Yr[idx] = std::max(0.0, sample.riverDischargeM3Yr);
                tile.elevationM[idx] = bedrock + sed + ice;
                tile.lithology[idx] = scratch.baseLithology[idx] = lith;
            }
        }
    };
    if (workers && workers->threads() > 0 && s > 1u) workers->parallelFor(int(s), fillRows, 1);
    else fillRows(0, int(s));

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

CascadePassFn findOverride(std::string_view id, std::span<const CascadePassBinding> overrides) noexcept {
    for (const auto& binding : overrides) {
        if (binding.nodeId == id && binding.fn != nullptr) return binding.fn;
    }
    return nullptr;
}

void dispatchCascadeNode(std::string_view id, CascadeTile& tile, CascadeBuildScratch& scratch,
                         const ParentSampler& sampler, std::span<const CascadeRiverCrossing> parentCrossings,
                         const CascadeBuildOptions& options, core::Workers* workers,
                         std::span<const CascadePassBinding> overrides) {
    if (const CascadePassFn custom = findOverride(id, overrides)) custom(tile, scratch, options, workers);
    else if (id == "boundary.sampleParent") prepareTileGeometryAndParent(tile, scratch, sampler, parentCrossings, workers);
    else if (id == "boundary.computeInitialSlope" || id == "equilibrate.slope") detail::runCascadeSlopePass(tile, scratch, workers);
    else if (id == "process.relief") detail::runCascadeReliefPass(tile, scratch, options, workers);
    else if (id == "process.fluvial") detail::runCascadeFluvialPass(tile, scratch, options, workers);
    else if (id == "process.glacial") detail::runCascadeGlacialPass(tile, scratch, options, workers);
    else if (id == "process.stability") detail::runCascadeStabilityPass(tile, scratch, options, workers);
    else if (id == "process.coastal") detail::runCascadeCoastalPass(tile, scratch, options, workers);
    else if (id == "process.volcanic") detail::runCascadeVolcanicPass(tile, scratch, options, workers);
    else if (id == "equilibrate.conserve") detail::runCascadeConservePass(tile, scratch, workers);
}

CascadeTile executeCascadeBuild(CascadeTile tile, const ParentSampler& sampler,
                                std::span<const CascadeRiverCrossing> parentCrossings,
                                const CascadeBuildOptions& options, const CompiledCascadePipeline* pipeline,
                                CascadeObserver* observer, core::Workers* workers,
                                std::span<const CascadePassBinding> overrides) {
    const CompiledCascadePipeline& plan = pipeline ? *pipeline : defaultCascadePipeline();
    if (!plan.valid || !geometry::isValidTileKey(tile.key)) return {};
    tile.intervals = std::max(2u, options.intervals);
    tile.apron = std::max(1u, options.apron);
    CascadeBuildScratch scratch;
    scratch.hasExplicitStabilityNode = (plan.indexOf("process.stability") >= 0);
    std::vector<double> beforeElev;

    for (size_t i = 0; i < plan.nodes.size(); ++i) {
        const auto& spec = plan.nodes[i];
        const bool enabled = i < plan.enabled.size() && plan.enabled[i] != 0u;
        CascadeNodeEvent ev{spec.id, spec.phase, spec.kind, enabled, 0u, 0.0};
        std::chrono::steady_clock::time_point t0{};
        if (observer) {
            if (enabled) beforeElev = tile.elevationM;
            observer->beforeNode(tile, ev);
            t0 = std::chrono::steady_clock::now();
        }
        if (enabled) dispatchCascadeNode(spec.id, tile, scratch, sampler, parentCrossings, options, workers, overrides);
        if (observer) {
            ev.elapsedUs = uint64_t(std::chrono::duration_cast<std::chrono::microseconds>(
                std::chrono::steady_clock::now() - t0).count());
            if (enabled && beforeElev.size() == tile.elevationM.size()) {
                double maxDelta = 0.0;
                for (size_t k = 0; k < tile.elevationM.size(); ++k) {
                    maxDelta = std::max(maxDelta, std::abs(tile.elevationM[k] - beforeElev[k]));
                }
                ev.maxAbsElevationDeltaM = maxDelta;
            }
            observer->afterNode(tile, ev);
        }
    }
    return tile;
}

} // namespace

CascadeTile buildCascadeRegionTile(geometry::TileKey key, const CascadeParentSource& source,
                                   const CascadeBuildOptions& options, const CompiledCascadePipeline* pipeline,
                                   CascadeObserver* observer, core::Workers* workers,
                                   std::span<const CascadePassBinding> overrides) {
    if (!geometry::isValidTileKey(key) || source.sampleFn == nullptr) return {};
    CascadeTile tile{};
    tile.key = key;
    tile.tier = cascadeTierForLevel(key.level);
    tile.seed = source.seed;
    tile.snapshotRevision = source.snapshotRevision;
    tile.physicsModelVersion = source.physicsModelVersion;
    tile.seaLevelM = source.seaLevelM;
    tile.planetRadiusM = source.planetRadiusM > 0.0 ? source.planetRadiusM : geometry::PlanetRadius;
    tile.ageYears = source.ageYears;
    return executeCascadeBuild(std::move(tile), ParentSampler{&source, nullptr}, source.riverCrossings,
                               options, pipeline, observer, workers, overrides);
}

CascadeTile buildCascadeChildTile(geometry::TileKey key, const CascadeTile& parentTile,
                                  const CascadeBuildOptions& options, const CompiledCascadePipeline* pipeline,
                                  CascadeObserver* observer, core::Workers* workers,
                                  std::span<const CascadePassBinding> overrides) {
    if (!parentTile.valid() || !geometry::isTileAncestor(parentTile.key, key) || key.level <= parentTile.key.level) {
        return {};
    }
    CascadeTile tile{};
    tile.key = key;
    tile.tier = cascadeTierForLevel(key.level);
    tile.seed = parentTile.seed;
    tile.snapshotRevision = parentTile.snapshotRevision;
    tile.physicsModelVersion = parentTile.physicsModelVersion;
    tile.seaLevelM = parentTile.seaLevelM;
    tile.planetRadiusM = parentTile.planetRadiusM;
    tile.ageYears = parentTile.ageYears;
    return executeCascadeBuild(std::move(tile), ParentSampler{nullptr, &parentTile}, parentTile.riverCrossings,
                               options, pipeline, observer, workers, overrides);
}

} // namespace derivean::geomorphology
