// Cohesive single-owner shared thread-safe LRU cache and single-flight synthesis coordinator for immutable 64x64
// two-scale dispersive ocean wave patches and modal spectra (268 lines).
#include "column-hydrosphere/fn/OceanWaveSharedPatchCache.hpp"

#include "column-hydrosphere/fn/OceanWaveSpectralBasis.hpp"
#include "column-hydrosphere/fn/OceanWaveSpectrumTileBuilder.hpp"

#include <array>
#include <atomic>
#include <cmath>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <mutex>
#include <numbers>
#include <shared_mutex>
#include <span>
#include <vector>

namespace derivean::simulation::columnHydrosphere::detail {
namespace {

template <typename KeyType, typename ValueType> struct SharedImmutableCacheEntry {
    bool valid = false;
    KeyType key{};
    std::uint64_t accessStamp = 0U;
    std::shared_ptr<const ValueType> value{};
};

template <typename KeyType, typename ValueType, std::size_t capacity, typename ValueBuilder>
[[nodiscard]] std::shared_ptr<const ValueType> acquireFromSharedImmutableCache(
    std::mutex& cacheMutex, std::uint64_t& accessClock,
    std::array<SharedImmutableCacheEntry<KeyType, ValueType>, capacity>& entries, const KeyType& key,
    ValueBuilder&& buildValue) {
    {
        const std::lock_guard lock{cacheMutex};
        for (auto& entry : entries) {
            if (entry.valid && entry.key == key) {
                entry.accessStamp = ++accessClock;
                return entry.value;
            }
        }
    }

    std::shared_ptr<const ValueType> builtValue = buildValue();
    const std::lock_guard lock{cacheMutex};
    std::size_t victimSlot = 0U;
    std::uint64_t oldestStamp = std::numeric_limits<std::uint64_t>::max();
    for (std::size_t slotIndex = 0U; slotIndex < capacity; ++slotIndex) {
        auto& entry = entries[slotIndex];
        if (entry.valid && entry.key == key) {
            entry.accessStamp = ++accessClock;
            return entry.value;
        }
        if (!entry.valid) {
            victimSlot = slotIndex;
            oldestStamp = 0U;
        } else if (entry.accessStamp < oldestStamp) {
            oldestStamp = entry.accessStamp;
            victimSlot = slotIndex;
        }
    }
    auto& target = entries[victimSlot];
    target.valid = true;
    target.key = key;
    target.accessStamp = ++accessClock;
    target.value = builtValue;
    return builtValue;
}

struct SharedSynthesizedPatchCacheEntry {
    bool valid = false;
    OceanWavePatchCacheKey key{};
    mutable std::atomic<std::uint64_t> accessStamp{0U};
    std::shared_ptr<const OceanWaveSynthesizedPatch> patch{};
};

struct InFlightOceanWavePatchSynthesis {
    OceanWavePatchCacheKey key{};
    std::mutex stateMutex;
    std::condition_variable completedCondition;
    bool completed = false;
    std::shared_ptr<const OceanWaveSynthesizedPatch> result{};
};

struct SharedOceanWavePatchCacheState {
    std::mutex seedBasisMutex;
    std::uint64_t seedBasisAccessClock = 0U;
    std::array<SharedImmutableCacheEntry<std::uint64_t, PreparedOceanWaveSeedBasis>,
               oceanWaveSharedSeedBasisCacheCapacity>
        seedBasisEntries{};
    std::mutex modalSpectrumMutex;
    std::uint64_t modalSpectrumAccessClock = 0U;
    std::array<SharedImmutableCacheEntry<OceanWaveModalSpectrumKey, OceanWavePreparedModalSpectrum>,
               oceanWaveSharedModalSpectrumCacheCapacity>
        modalSpectrumEntries{};
    std::shared_mutex patchMutex;
    std::atomic<std::uint64_t> patchAccessClock{0U};
    std::array<SharedSynthesizedPatchCacheEntry, oceanWaveSharedPatchCacheCapacity> patchEntries{};
    std::vector<std::shared_ptr<InFlightOceanWavePatchSynthesis>> inFlightSyntheses{};
};

[[nodiscard]] SharedOceanWavePatchCacheState& getSharedOceanWavePatchCacheState() noexcept {
    static SharedOceanWavePatchCacheState state{};
    return state;
}

[[nodiscard]] std::shared_ptr<const OceanWavePreparedModalSpectrum> acquireSharedOceanWaveModalSpectrum(
    SharedOceanWavePatchCacheState& state, const OceanWaveModalSpectrumKey& key) {
    const std::size_t faceIndex = static_cast<std::size_t>(key.faceIndex);
    if (faceIndex >= oceanWaveCubeFaceCount) {
        return std::make_shared<const OceanWavePreparedModalSpectrum>();
    }
    return acquireFromSharedImmutableCache(
        state.modalSpectrumMutex, state.modalSpectrumAccessClock, state.modalSpectrumEntries, key, [&, faceIndex]() {
            const auto seedBasis = acquireFromSharedImmutableCache(
                state.seedBasisMutex, state.seedBasisAccessClock, state.seedBasisEntries, key.planetSeed, [&]() {
                    auto builtBasis = std::make_shared<PreparedOceanWaveSeedBasis>();
                    ensurePreparedOceanWaveSeedBasis(*builtBasis, key.planetSeed);
                    return std::shared_ptr<const PreparedOceanWaveSeedBasis>(std::move(builtBasis));
                });
            const OceanWaveScaleGeometryTables& geometry = getOceanWaveScaleGeometryTables();
            const double inverseRootPeakWavenumber =
                1.0 /
                std::sqrt(std::exp(static_cast<double>(key.peakWavenumberBin) * logarithmicPeakWavenumberBinWidth));
            const double quantizedWindAngleRadians =
                (2.0 * std::numbers::pi) *
                (static_cast<double>(key.windAngleBin) / static_cast<double>(windAngleQuantizationBinCount));
            const double windCosine = std::cos(quantizedWindAngleRadians);
            const double windSine = std::sin(quantizedWindAngleRadians);
            auto builtSpectrum = std::make_shared<OceanWavePreparedModalSpectrum>();
            for (std::size_t scaleIndex = 0U; scaleIndex < oceanWaveScaleCount; ++scaleIndex) {
                const std::size_t modeCount = geometry.activeModeCounts[scaleIndex];
                buildTimeIndependentOceanWaveModalSpectrum(
                    std::span<const OceanWaveSpectralModeGeometry>(geometry.activeModes[scaleIndex].data(), modeCount),
                    std::span<const OceanWaveComplexSample>(
                        seedBasis->complexGaussianDraws[faceIndex][scaleIndex].data(), modeCount),
                    inverseRootPeakWavenumber, windCosine, windSine, builtSpectrum->activeModes[scaleIndex],
                    builtSpectrum->normalizationScales[scaleIndex], builtSpectrum->scalePopulated[scaleIndex]);
            }
            return std::shared_ptr<const OceanWavePreparedModalSpectrum>(std::move(builtSpectrum));
        });
}

[[nodiscard]] std::shared_ptr<const OceanWaveSynthesizedPatch> findCachedPatchLocked(
    SharedOceanWavePatchCacheState& state, const OceanWavePatchCacheKey& key) noexcept {
    for (const SharedSynthesizedPatchCacheEntry& entry : state.patchEntries) {
        if (entry.valid && entry.key == key) {
            entry.accessStamp.store(state.patchAccessClock.fetch_add(1U, std::memory_order_relaxed) + 1U,
                                    std::memory_order_relaxed);
            return entry.patch;
        }
    }
    return {};
}

} // namespace

std::shared_ptr<const OceanWaveSynthesizedPatch> acquireSharedOceanWaveSynthesizedPatch(
    const OceanWavePatchCacheKey& key) noexcept {
    static const OceanWaveSynthesizedPatch fallbackEmptyPatch{};
    const auto makeFallbackPatch = []() noexcept {
        return std::shared_ptr<const OceanWaveSynthesizedPatch>(std::shared_ptr<void>{}, &fallbackEmptyPatch);
    };
    SharedOceanWavePatchCacheState& state = getSharedOceanWavePatchCacheState();
    std::shared_ptr<InFlightOceanWavePatchSynthesis> ownInFlight;
    try {
        {
            const std::shared_lock sharedLock{state.patchMutex};
            if (auto cachedPatch = findCachedPatchLocked(state, key); cachedPatch) {
                return cachedPatch;
            }
        }

        std::shared_ptr<InFlightOceanWavePatchSynthesis> existingInFlight;
        {
            const std::unique_lock uniqueLock{state.patchMutex};
            if (auto cachedPatch = findCachedPatchLocked(state, key); cachedPatch) {
                return cachedPatch;
            }
            for (const std::shared_ptr<InFlightOceanWavePatchSynthesis>& candidate : state.inFlightSyntheses) {
                if (candidate->key == key) {
                    existingInFlight = candidate;
                    break;
                }
            }
            if (!existingInFlight) {
                ownInFlight = std::make_shared<InFlightOceanWavePatchSynthesis>();
                ownInFlight->key = key;
                state.inFlightSyntheses.push_back(ownInFlight);
            }
        }

        if (existingInFlight) {
            std::unique_lock waitLock{existingInFlight->stateMutex};
            existingInFlight->completedCondition.wait(waitLock, [&]() noexcept {
                return existingInFlight->completed;
            });
            return existingInFlight->result ? existingInFlight->result : makeFallbackPatch();
        }

        const auto publishAndNotify = [&](const std::shared_ptr<const OceanWaveSynthesizedPatch>& patch,
                                          bool cacheEntry) {
            {
                const std::unique_lock uniqueLock{state.patchMutex};
                if (cacheEntry) {
                    std::size_t victimSlot = 0U;
                    std::uint64_t oldestStamp = std::numeric_limits<std::uint64_t>::max();
                    for (std::size_t slotIndex = 0U; slotIndex < state.patchEntries.size(); ++slotIndex) {
                        const SharedSynthesizedPatchCacheEntry& entry = state.patchEntries[slotIndex];
                        if (!entry.valid) {
                            victimSlot = slotIndex;
                            break;
                        }
                        if (const std::uint64_t stamp = entry.accessStamp.load(std::memory_order_relaxed);
                            stamp < oldestStamp) {
                            oldestStamp = stamp;
                            victimSlot = slotIndex;
                        }
                    }
                    SharedSynthesizedPatchCacheEntry& target = state.patchEntries[victimSlot];
                    target.valid = true;
                    target.key = key;
                    target.accessStamp.store(state.patchAccessClock.fetch_add(1U, std::memory_order_relaxed) + 1U,
                                             std::memory_order_relaxed);
                    target.patch = patch;
                }
                std::erase(state.inFlightSyntheses, ownInFlight);
            }
            {
                const std::lock_guard notifyLock{ownInFlight->stateMutex};
                ownInFlight->result = patch;
                ownInFlight->completed = true;
            }
            ownInFlight->completedCondition.notify_all();
        };

        std::shared_ptr<const OceanWaveSynthesizedPatch> immutablePatch;
        try {
            const auto modalSpectrum = acquireSharedOceanWaveModalSpectrum(
                state, OceanWaveModalSpectrumKey{.planetSeed = key.planetSeed,
                                                 .peakWavenumberBin = key.peakWavenumberBin,
                                                 .windAngleBin = key.windAngleBin,
                                                 .faceIndex = key.faceIndex});
            auto builtPatch = std::make_shared<OceanWaveSynthesizedPatch>();
            for (std::size_t scaleIndex = 0U; scaleIndex < oceanWaveScaleCount; ++scaleIndex) {
                synthesizeOceanWaveScaleGridFromModalSpectrum(
                    modalSpectrum->activeModes[scaleIndex], modalSpectrum->normalizationScales[scaleIndex],
                    modalSpectrum->scalePopulated[scaleIndex], key.scaledElapsedTimeRootMeters,
                    builtPatch->spatialAnalyticGrids[scaleIndex], builtPatch->scalePopulated[scaleIndex]);
            }
            immutablePatch = std::move(builtPatch);
        } catch (...) {
            immutablePatch = makeFallbackPatch();
            publishAndNotify(immutablePatch, false);
            return immutablePatch;
        }

        publishAndNotify(immutablePatch, true);
        return immutablePatch;
    } catch (...) {
        return makeFallbackPatch();
    }
}

} // namespace derivean::simulation::columnHydrosphere::detail
