#include "geomorphology/fn/CascadeBuild.hpp"

#include "geometry/fn/CubedSphere.hpp"
#include "geomorphology/fn/CascadeGlacial.hpp"
#include "geomorphology/fn/CascadePasses.hpp"
#include "geomorphology/fn/CascadePipeline.hpp"
#include "geomorphology/fn/CascadeRelief.hpp"
#include "geomorphology/fn/CascadeStability.hpp"
#include "geomorphology/type/RollingHistory.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>

namespace derivean::geomorphology {
namespace {

CascadePassFn findOverride(std::string_view id, std::span<const CascadePassBinding> overrides) noexcept {
    for (const auto& b : overrides) if (b.nodeId == id && b.fn != nullptr) return b.fn;
    return nullptr;
}

void dispatchCascadeNode(std::string_view id, CascadeTile& tile, CascadeBuildScratch& scratch,
                         const detail::ParentSampler& sampler,
                         std::span<const CascadeRiverCrossing> parentCrossings,
                         const CascadeBuildOptions& options, core::Workers* workers,
                         std::span<const CascadePassBinding> overrides) {
    if (const CascadePassFn custom = findOverride(id, overrides)) custom(tile, scratch, options, workers);
    else if (id == "boundary.sampleParent") detail::prepareTileGeometryAndParent(tile, scratch, sampler, parentCrossings, workers);
    else if (id == "boundary.computeInitialSlope" || id == "equilibrate.slope") detail::runCascadeSlopePass(tile, scratch, workers);
    else if (id == "process.relief") detail::runCascadeReliefPass(tile, scratch, options, workers);
    else if (id == "process.fluvial") detail::runCascadeFluvialPass(tile, scratch, options, workers);
    else if (id == "process.glacial") detail::runCascadeGlacialPass(tile, scratch, options, workers);
    else if (id == "process.stability") detail::runCascadeStabilityPass(tile, scratch, options, workers);
    else if (id == "process.coastal") detail::runCascadeCoastalPass(tile, scratch, options, workers);
    else if (id == "process.volcanic") detail::runCascadeVolcanicPass(tile, scratch, options, workers);
    else if (id == "equilibrate.conserve") detail::runCascadeConservePass(tile, scratch, workers);
}

CascadeTile executeCascadeBuild(CascadeTile tile, const detail::ParentSampler& sampler,
                                std::span<const CascadeRiverCrossing> parentCrossings,
                                const CascadeBuildOptions& options, const CompiledCascadePipeline* pipeline,
                                CascadeObserver* observer, core::Workers* workers,
                                std::span<const CascadePassBinding> overrides) {
    const CompiledCascadePipeline& plan = pipeline ? *pipeline : defaultCascadePipeline();
    if (!plan.valid || !geometry::isValidTileKey(tile.key)) return {};
    tile.intervals = std::max(2u, options.intervalsForTier(tile.tier));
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
                for (size_t k = 0; k < tile.elevationM.size(); ++k)
                    maxDelta = std::max(maxDelta, std::abs(tile.elevationM[k] - beforeElev[k]));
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
    if (source.rollingHistory && !source.rollingHistory->empty()) {
        tile.historyStepCount = source.rollingHistory->count;
        const auto* oldest = rollingHistoryAt(*source.rollingHistory, 0u);
        const auto* latest = rollingHistoryLatest(*source.rollingHistory);
        if (oldest && latest) tile.historySeaLevelDeltaM = latest->seaLevelM - oldest->seaLevelM;
    }
    return executeCascadeBuild(std::move(tile), detail::ParentSampler{&source, nullptr}, source.riverCrossings,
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
    tile.historyStepCount = parentTile.historyStepCount;
    tile.historySeaLevelDeltaM = parentTile.historySeaLevelDeltaM;
    return executeCascadeBuild(std::move(tile), detail::ParentSampler{nullptr, &parentTile}, parentTile.riverCrossings,
                               options, pipeline, observer, workers, overrides);
}

} // namespace derivean::geomorphology
