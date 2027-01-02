// Cohesive @terrain hot/cold layout contracts and cache-line throughput benchmarks (340 lines): verifies split
// byte-size invariants and measures interleaved array-of-structures vs split hot scans across Meso, CollisionBubble,
// ClipmapScratch, and VoronoiStratigraphy pools.
#include "hot-cold-splitting/TerrainHotColdSplittingTests.hpp"

#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"
#include "meso-evolution/schema/LiveMesoCachedTileSlotCold.hpp"
#include "meso-evolution/schema/LiveMesoCachedTileSlotHot.hpp"
#include "sparse-sdf/schema/CachedVoronoiColumnStratigraphyCold.hpp"
#include "sparse-sdf/schema/CachedVoronoiColumnStratigraphyHot.hpp"
#include "sparse-sdf/schema/CollisionBubbleReadbackSlotCold.hpp"
#include "sparse-sdf/schema/CollisionBubbleReadbackSlotHot.hpp"
#include "sparse-sdf/schema/EvaluatedClipmapCellHotScratch.hpp"
#include "sparse-sdf/schema/GpuGeologicalStackRecipe.hpp"
#include "spatial-layout/SpatialLayoutBenchmarkHelpers.hpp"

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::terrain::test {
namespace {

using namespace derivean::terrain::meso_evolution;
using namespace derivean::terrain::sparseSdf;

struct InterleavedMesoTileSlotBefore {
    PlanetaryMesoTileKey tileKey{};
    MesoEvolutionRecipe compiledRecipe{};
    std::uint64_t lastUsedFrame = 0U;
    std::uint64_t activeGeneration = 0U;
    SDL_GPUBuffer* readbackGpuBuffer = nullptr;
    std::array<glm::vec4, liveMesoReadbackDimension * liveMesoReadbackDimension> cpuElevationEnvelope64x64{};
    bool valid = false;
    bool hasCompiledRecipe = false;
    bool hasSubaerialEvolution = false;
    bool hasCpuElevation = false;
    bool hasGpuReadback = false;
    bool bakedInCurrentUnsubmittedFrame = false;
    bool pendingDownload = false;
};

struct InterleavedCollisionReadbackSlotBefore {
    SDL_GPUBuffer* gpuStorageBuffer = nullptr;
    SDL_GPUTransferBuffer* downloadTransferBuffer = nullptr;
    SDL_GPUFence* pendingFence = nullptr;
    glm::vec3 originChartMeters{0.0f, 0.0f, 0.0f};
    glm::dvec3 chartUp{0.0, 1.0, 0.0};
    glm::dvec3 chartEast{1.0, 0.0, 0.0};
    double planetRadiusMeters = 0.0;
    std::uint64_t revision = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t liveOverlayRevision = 0U;
    bool inFlight = false;
};

struct InterleavedClipmapScratchBefore {
    GpuColumnContextCell cell{};
    GpuGeologicalStackRecipe packedRecipe{};
    std::uint64_t recipeHash = 0U;
    float upwardMarginMeters = 2.0f;
    float downwardMarginMeters = 2.0f;
    std::int32_t cachedStratigraphyColumnIndex = -1;
    std::int32_t fallbackStratigraphyIndex = -1;
    bool skipRecipeAndStratigraphy = false;
    bool hasActiveRecipe = false;
};

struct InterleavedVoronoiStratigraphyBefore {
    engine::terrainArchetypes::SharedColumnHorizonProfile horizons{};
    GpuColumnStratigraphyRecord packedRecord{};
    std::uint64_t packedHash = 0U;
    bool valid = false;
};

template <typename ScanCallable>
[[nodiscard]] double measureTerrainSplitMedianMilliseconds(std::uint32_t passesPerSample, std::uint64_t& checksumOut,
                                                           ScanCallable&& scanOnce) {
    checksumOut = scanOnce();
    preventDeadCodeElimination(checksumOut);
    return measureMedianMilliseconds(
        [&]() noexcept {
            std::uint64_t lastValue = 0U;
            for (std::uint32_t passIndex = 0U; passIndex < passesPerSample; ++passIndex) {
                lastValue = scanOnce();
                preventDeadCodeElimination(lastValue);
            }
            return lastValue;
        },
        7U);
}

void printTerrainHotColdSummary(const char* label, std::size_t slotCount, std::size_t originalBytes,
                                std::size_t hotBytes, std::size_t coldBytes, double interleavedMilliseconds,
                                double splitMilliseconds) {
    const double reductionPercent = (1.0 - static_cast<double>(hotBytes) / static_cast<double>(originalBytes)) * 100.0;
    const double speedupRatio = splitMilliseconds > 0.0 ? (interleavedMilliseconds / splitMilliseconds) : 0.0;
    std::printf("  [terrain-hot-cold] %-28s slots=%-6zu before=%-6zuB hot=%-4zuB cold=%-6zuB "
                "cacheLineReduction=%5.1f%% interleaved=%.3fms split=%.3fms speedup=%.2fx\n",
                label, slotCount, originalBytes, hotBytes, coldBytes, reductionPercent, interleavedMilliseconds,
                splitMilliseconds, speedupRatio);
}

[[nodiscard]] bool verifyTerrainHotColdLayoutContracts() {
    static_assert(sizeof(LiveMesoCachedTileSlotHot) == 56U);
    static_assert(sizeof(LiveMesoCachedTileSlotHot) <= 64U);
    static_assert(sizeof(CollisionBubbleReadbackSlotHot) == 24U);
    static_assert(sizeof(EvaluatedClipmapCellHotScratch) == 224U);
    static_assert(sizeof(CachedVoronoiColumnStratigraphyCold) == 544U);
    return sizeof(LiveMesoCachedTileSlotHot) < sizeof(InterleavedMesoTileSlotBefore) &&
           sizeof(CollisionBubbleReadbackSlotHot) < sizeof(InterleavedCollisionReadbackSlotBefore) &&
           sizeof(EvaluatedClipmapCellHotScratch) < sizeof(InterleavedClipmapScratchBefore) &&
           sizeof(CachedVoronoiColumnStratigraphyHot) < sizeof(InterleavedVoronoiStratigraphyBefore);
}

[[nodiscard]] bool benchmarkLiveMesoTileSlotScan() {
    constexpr std::size_t slotCount = 4'096U;
    constexpr std::uint32_t passesPerSample = 16U;
    std::vector<InterleavedMesoTileSlotBefore> interleavedSlots(slotCount);
    std::vector<LiveMesoCachedTileSlotHot> hotSlots(slotCount);
    for (std::size_t index = 0U; index < slotCount; ++index) {
        const PlanetaryMesoTileKey tileKey{
            .tileEastIndex = static_cast<std::int32_t>(index & 63U) - 32,
            .tileSouthIndex = static_cast<std::int32_t>(index >> 6U) - 32,
            .planetSeed = 42U,
            .sourceMatterRevision = 1U,
            .chartFrameHash = 0x1234'5678ULL,
        };
        const bool isValid = (index & 3U) != 0U;
        const bool hasSubaerial = (index & 1U) == 0U;
        const std::uint64_t frameStamp = 1000U + static_cast<std::uint64_t>(index);
        const std::uint64_t generation = static_cast<std::uint64_t>(index) + 1U;
        interleavedSlots[index].tileKey = tileKey;
        interleavedSlots[index].lastUsedFrame = frameStamp;
        interleavedSlots[index].activeGeneration = generation;
        interleavedSlots[index].valid = isValid;
        interleavedSlots[index].hasSubaerialEvolution = hasSubaerial;
        hotSlots[index] = LiveMesoCachedTileSlotHot{
            .tileKey = tileKey,
            .lastUsedFrame = frameStamp,
            .activeGeneration = generation,
            .valid = isValid,
            .hasSubaerialEvolution = hasSubaerial,
        };
    }

    const PlanetaryMesoTileKey queryKey{
        .tileEastIndex = 7,
        .tileSouthIndex = 3,
        .planetSeed = 42U,
        .sourceMatterRevision = 1U,
        .chartFrameHash = 0x1234'5678ULL,
    };
    std::uint64_t interleavedChecksum = 0U;
    const double interleavedMilliseconds =
        measureTerrainSplitMedianMilliseconds(passesPerSample, interleavedChecksum, [&]() noexcept {
            std::uint64_t sum = 0U;
            for (const InterleavedMesoTileSlotBefore& slot : interleavedSlots) {
                if (slot.valid && slot.hasSubaerialEvolution) {
                    sum += slot.lastUsedFrame + (slot.tileKey == queryKey ? 999U : 0U);
                }
            }
            return sum;
        });

    std::uint64_t splitChecksum = 0U;
    const double splitMilliseconds =
        measureTerrainSplitMedianMilliseconds(passesPerSample, splitChecksum, [&]() noexcept {
            std::uint64_t sum = 0U;
            for (const LiveMesoCachedTileSlotHot& hotSlot : hotSlots) {
                if (hotSlot.valid && hotSlot.hasSubaerialEvolution) {
                    sum += hotSlot.lastUsedFrame + (hotSlot.tileKey == queryKey ? 999U : 0U);
                }
            }
            return sum;
        });

    printTerrainHotColdSummary("LiveMesoCachedTileSlot", slotCount, sizeof(InterleavedMesoTileSlotBefore),
                               sizeof(LiveMesoCachedTileSlotHot), sizeof(LiveMesoCachedTileSlotCold),
                               interleavedMilliseconds, splitMilliseconds);
    return interleavedChecksum == splitChecksum && interleavedChecksum != 0U;
}

[[nodiscard]] bool benchmarkCollisionReadbackAndClipmapScratchScans() {
    constexpr std::size_t readbackSlotCount = 65'536U;
    constexpr std::uint32_t readbackPasses = 16U;
    std::vector<InterleavedCollisionReadbackSlotBefore> interleavedReadbacks(readbackSlotCount);
    std::vector<CollisionBubbleReadbackSlotHot> hotReadbacks(readbackSlotCount);
    for (std::size_t index = 0U; index < readbackSlotCount; ++index) {
        const bool inFlight = (index & 3U) == 1U;
        const std::uint64_t revision = static_cast<std::uint64_t>(index) + 1U;
        interleavedReadbacks[index].revision = revision;
        interleavedReadbacks[index].inFlight = inFlight;
        hotReadbacks[index] =
            CollisionBubbleReadbackSlotHot{.pendingFence = nullptr, .revision = revision, .inFlight = inFlight};
    }

    std::uint64_t interleavedReadbackChecksum = 0U;
    const double interleavedReadbackMilliseconds =
        measureTerrainSplitMedianMilliseconds(readbackPasses, interleavedReadbackChecksum, [&]() noexcept {
            std::uint64_t total = 0U;
            for (const InterleavedCollisionReadbackSlotBefore& slot : interleavedReadbacks) {
                if (slot.inFlight && slot.revision >= 128U) {
                    total += slot.revision;
                }
            }
            return total;
        });

    std::uint64_t splitReadbackChecksum = 0U;
    const double splitReadbackMilliseconds =
        measureTerrainSplitMedianMilliseconds(readbackPasses, splitReadbackChecksum, [&]() noexcept {
            std::uint64_t total = 0U;
            for (const CollisionBubbleReadbackSlotHot& hotSlot : hotReadbacks) {
                if (hotSlot.inFlight && hotSlot.revision >= 128U) {
                    total += hotSlot.revision;
                }
            }
            return total;
        });

    printTerrainHotColdSummary("CollisionBubbleReadbackSlot", readbackSlotCount,
                               sizeof(InterleavedCollisionReadbackSlotBefore), sizeof(CollisionBubbleReadbackSlotHot),
                               sizeof(CollisionBubbleReadbackSlotCold), interleavedReadbackMilliseconds,
                               splitReadbackMilliseconds);

    constexpr std::size_t clipmapCellCount = 65'536U;
    constexpr std::uint32_t clipmapPasses = 4U;
    std::vector<InterleavedClipmapScratchBefore> interleavedScratch(clipmapCellCount);
    std::vector<EvaluatedClipmapCellHotScratch> hotScratch(clipmapCellCount);
    std::vector<GpuColumnContextCell> destinationCells(clipmapCellCount);
    for (std::size_t index = 0U; index < clipmapCellCount; ++index) {
        const float elevation = static_cast<float>(index & 1023U) * 0.25f;
        const bool skipRecipe = true;
        interleavedScratch[index].cell.elevationAndWater.x = elevation;
        interleavedScratch[index].cell.clipmapSurfaceElevationMeters = elevation + 1.0f;
        interleavedScratch[index].upwardMarginMeters = 2.5f;
        interleavedScratch[index].downwardMarginMeters = 1.5f;
        interleavedScratch[index].skipRecipeAndStratigraphy = skipRecipe;
        hotScratch[index].cell.elevationAndWater.x = elevation;
        hotScratch[index].cell.clipmapSurfaceElevationMeters = elevation + 1.0f;
        hotScratch[index].upwardMarginMeters = 2.5f;
        hotScratch[index].downwardMarginMeters = 1.5f;
        hotScratch[index].skipRecipeAndStratigraphy = skipRecipe;
    }

    std::uint64_t interleavedScratchChecksum = 0U;
    const double interleavedScratchMilliseconds =
        measureTerrainSplitMedianMilliseconds(clipmapPasses, interleavedScratchChecksum, [&]() noexcept {
            std::uint64_t total = 0U;
            for (std::size_t index = 0U; index < clipmapCellCount; ++index) {
                const InterleavedClipmapScratchBefore& entry = interleavedScratch[index];
                destinationCells[index] = entry.cell;
                if (entry.skipRecipeAndStratigraphy) {
                    total += static_cast<std::uint64_t>(entry.cell.elevationAndWater.x + entry.upwardMarginMeters +
                                                        entry.downwardMarginMeters);
                }
            }
            const auto* destinationPointer = destinationCells.data();
            preventDeadCodeElimination(destinationPointer);
            return total + static_cast<std::uint64_t>(destinationCells.back().clipmapSurfaceElevationMeters);
        });

    std::uint64_t splitScratchChecksum = 0U;
    const double splitScratchMilliseconds =
        measureTerrainSplitMedianMilliseconds(clipmapPasses, splitScratchChecksum, [&]() noexcept {
            std::uint64_t total = 0U;
            for (std::size_t index = 0U; index < clipmapCellCount; ++index) {
                const EvaluatedClipmapCellHotScratch& entry = hotScratch[index];
                destinationCells[index] = entry.cell;
                if (entry.skipRecipeAndStratigraphy) {
                    total += static_cast<std::uint64_t>(entry.cell.elevationAndWater.x + entry.upwardMarginMeters +
                                                        entry.downwardMarginMeters);
                }
            }
            const auto* destinationPointer = destinationCells.data();
            preventDeadCodeElimination(destinationPointer);
            return total + static_cast<std::uint64_t>(destinationCells.back().clipmapSurfaceElevationMeters);
        });

    printTerrainHotColdSummary("EvaluatedClipmapCellScratch", clipmapCellCount, sizeof(InterleavedClipmapScratchBefore),
                               sizeof(EvaluatedClipmapCellHotScratch), sizeof(GpuGeologicalStackRecipe),
                               interleavedScratchMilliseconds, splitScratchMilliseconds);

    constexpr std::size_t voronoiColumnCount = 32'768U;
    constexpr std::uint32_t voronoiPasses = 8U;
    std::vector<InterleavedVoronoiStratigraphyBefore> interleavedVoronoi(voronoiColumnCount);
    std::vector<CachedVoronoiColumnStratigraphyHot> hotVoronoi(voronoiColumnCount);
    for (std::size_t index = 0U; index < voronoiColumnCount; ++index) {
        const bool isValid = (index & 1U) == 0U;
        const std::uint8_t horizonCount = static_cast<std::uint8_t>((index % 7U) + 1U);
        interleavedVoronoi[index].valid = isValid;
        interleavedVoronoi[index].horizons.horizonCount = horizonCount;
        hotVoronoi[index].valid = isValid;
        hotVoronoi[index].horizons.horizonCount = horizonCount;
    }

    std::uint64_t interleavedVoronoiChecksum = 0U;
    const double interleavedVoronoiMilliseconds =
        measureTerrainSplitMedianMilliseconds(voronoiPasses, interleavedVoronoiChecksum, [&]() noexcept {
            std::uint64_t total = 0U;
            for (const InterleavedVoronoiStratigraphyBefore& entry : interleavedVoronoi) {
                if (entry.valid) {
                    total += entry.horizons.horizonCount;
                }
            }
            return total;
        });

    std::uint64_t splitVoronoiChecksum = 0U;
    const double splitVoronoiMilliseconds =
        measureTerrainSplitMedianMilliseconds(voronoiPasses, splitVoronoiChecksum, [&]() noexcept {
            std::uint64_t total = 0U;
            for (const CachedVoronoiColumnStratigraphyHot& entry : hotVoronoi) {
                if (entry.valid) {
                    total += entry.horizons.horizonCount;
                }
            }
            return total;
        });

    printTerrainHotColdSummary("CachedVoronoiStratigraphy", voronoiColumnCount,
                               sizeof(InterleavedVoronoiStratigraphyBefore), sizeof(CachedVoronoiColumnStratigraphyHot),
                               sizeof(CachedVoronoiColumnStratigraphyCold), interleavedVoronoiMilliseconds,
                               splitVoronoiMilliseconds);

    return interleavedReadbackChecksum == splitReadbackChecksum && interleavedReadbackChecksum != 0U &&
           interleavedScratchChecksum == splitScratchChecksum && interleavedScratchChecksum != 0U &&
           interleavedVoronoiChecksum == splitVoronoiChecksum && interleavedVoronoiChecksum != 0U;
}

} // namespace

bool checkTerrainHotColdSplittingAndBenchmarks() {
    return verifyTerrainHotColdLayoutContracts() && benchmarkLiveMesoTileSlotScan() &&
           benchmarkCollisionReadbackAndClipmapScratchScans();
}

} // namespace derivean::terrain::test
