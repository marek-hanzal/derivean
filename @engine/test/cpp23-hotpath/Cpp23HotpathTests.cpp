#include "cpp23-hotpath/Cpp23HotpathTests.hpp"

#include "branchless-math/fn/CompileTimeMathematics.hpp"
#include "branchless-math/fn/CompilerAssumptions.hpp"
#include "concurrency/fn/WorkloadQualityOfServiceRouting.hpp"
#include "jolt/service/JoltLibrary.hpp"
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"
#include "surface-relief/constant/CoastalAndAeolianLandformConstants.hpp"
#include "surface-relief/fn/DiagnosticSurfacePalettes.hpp"

#include <Jolt/Core/TempAllocator.h>

#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <flat_map>
#include <flat_set>
#include <map>
#include <numbers>
#include <span>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace derivean::engine::test {
namespace {

enum class HotpathDispatchKind : std::uint8_t { Linear = 0U, Quadratic = 1U, Cubic = 2U, Quartic = 3U };

[[nodiscard]] constexpr std::uint32_t evaluateExhaustiveDispatch(HotpathDispatchKind kind,
                                                                 std::uint32_t operand) noexcept {
    switch (kind) {
    case HotpathDispatchKind::Linear:
        return operand + 1U;
    case HotpathDispatchKind::Quadratic:
        return operand * operand;
    case HotpathDispatchKind::Cubic:
        return operand * operand * operand;
    case HotpathDispatchKind::Quartic:
        return operand * operand * operand * operand;
    }
    branchlessMath::markUnreachable();
}

[[nodiscard]] std::uint64_t accumulateAssumedAlignedStride(std::span<const std::uint32_t> values) noexcept {
    const std::size_t count = values.size();
    if (count == 0U || (count & 15U) != 0U) {
        return 0ULL;
    }
    branchlessMath::assumeCondition((count & 15U) == 0U);
    const auto* const alignedValues = branchlessMath::assumeAlignedPointer<64U>(values.data());
    std::uint64_t accumulator = 0ULL;
    for (std::size_t index = 0U; index < count; ++index) {
        branchlessMath::assumeIndexInBounds(index, count);
        accumulator += static_cast<std::uint64_t>(alignedValues[index]) * 3U + 1U;
    }
    return accumulator;
}

[[nodiscard]] bool verifyConstevalMathTablesAgainstAnalyticFormulas() {
    constexpr auto phasors64 = branchlessMath::generateUnitCirclePhasorTable<64U>();
    for (std::size_t sampleIndex = 0U; sampleIndex < phasors64.size(); ++sampleIndex) {
        const double angleRadians = (2.0 * std::numbers::pi * static_cast<double>(sampleIndex)) / 64.0;
        if (std::abs(phasors64[sampleIndex].cosineValue - std::cos(angleRadians)) > 1.0e-14 ||
            std::abs(phasors64[sampleIndex].sineValue - std::sin(angleRadians)) > 1.0e-14) {
            return false;
        }
    }
    for (std::size_t angleIndex = 0U; angleIndex < surfaceExplorer::duneCornerUnitPhasors.size(); ++angleIndex) {
        const double angleRadians = (std::numbers::pi * static_cast<double>(angleIndex)) / 8.0;
        if (std::abs(surfaceExplorer::duneCornerUnitPhasors[angleIndex][0U] - std::cos(angleRadians)) > 1.0e-14 ||
            std::abs(surfaceExplorer::duneCornerUnitPhasors[angleIndex][1U] - std::sin(angleRadians)) > 1.0e-14) {
            return false;
        }
    }
    constexpr std::array<double, 5U> exponentialInputs{-12.5, -1.0, 0.0, 1.5, 10.25};
    constexpr std::array<double, 5U> precomputedExponentials{
        branchlessMath::constevalExponentialDouble(exponentialInputs[0U]),
        branchlessMath::constevalExponentialDouble(exponentialInputs[1U]),
        branchlessMath::constevalExponentialDouble(exponentialInputs[2U]),
        branchlessMath::constevalExponentialDouble(exponentialInputs[3U]),
        branchlessMath::constevalExponentialDouble(exponentialInputs[4U]),
    };
    for (std::size_t sampleIndex = 0U; sampleIndex < exponentialInputs.size(); ++sampleIndex) {
        const double reference = std::exp(exponentialInputs[sampleIndex]);
        if (std::abs(precomputedExponentials[sampleIndex] - reference) / reference > 1.0e-13) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool verifyCompilerAssumptionsAndExpectedCollisionBuilder() {
    if (evaluateExhaustiveDispatch(HotpathDispatchKind::Linear, 3U) != 4U ||
        evaluateExhaustiveDispatch(HotpathDispatchKind::Quadratic, 3U) != 9U ||
        evaluateExhaustiveDispatch(HotpathDispatchKind::Cubic, 3U) != 27U ||
        evaluateExhaustiveDispatch(HotpathDispatchKind::Quartic, 3U) != 81U ||
        concurrency::resolveThreadQualityOfService(
            concurrency::WorkloadQualityOfServiceClass::ForegroundCollisionPhysics) !=
            core::threading::ThreadQualityOfService::PerformanceCore ||
        concurrency::resolveThreadQualityOfService(
            concurrency::WorkloadQualityOfServiceClass::BackgroundDeltaAutosave) !=
            core::threading::ThreadQualityOfService::EfficiencyCore ||
        surfaceExplorer::detail::selectPaletteStops(surfaceExplorer::ScalarDiagnosticPalette::WaterDepth).size() !=
            5U) {
        return false;
    }
    alignas(64) std::array<std::uint32_t, 64U> alignedSamples{};
    std::uint64_t expectedSum = 0ULL;
    for (std::size_t index = 0U; index < alignedSamples.size(); ++index) {
        alignedSamples[index] = static_cast<std::uint32_t>(index * 7U + 5U);
        expectedSum += static_cast<std::uint64_t>(alignedSamples[index]) * 3U + 1U;
    }
    if (accumulateAssumedAlignedStride(alignedSamples) != expectedSum) {
        return false;
    }
    surfaceExplorer::SurfaceCollisionPatch uniformPatch{};
    for (auto& row : uniformPatch.tiles) {
        row.fill(12.5f);
    }
    const jolt::JoltLibrary joltLibrary;
    JPH::TempAllocatorImpl tempAllocator(1U << 20U);
    const auto expectedShape = surfaceExplorer::tryBuildSurfaceCollisionPatch(uniformPatch, tempAllocator);
    return expectedShape.has_value() && expectedShape.value() != nullptr;
}

template <typename MapType>
[[nodiscard]] double measureMapCopyAndScanMilliseconds(const MapType& source, std::size_t iterations,
                                                       std::uint64_t& checksumOut) {
    const auto start = std::chrono::steady_clock::now();
    std::uint64_t checksum = 0ULL;
    for (std::size_t iteration = 0U; iteration < iterations; ++iteration) {
        MapType localCopy = source;
        localCopy.emplace(static_cast<std::uint64_t>(iteration) | 1ULL, static_cast<std::uint32_t>(iteration));
        for (const auto [entryKey, entryValue] : localCopy) {
            checksum += (entryKey & 0xFFULL) + entryValue;
        }
    }
    checksumOut = checksum;
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
}

template <typename MapType>
[[nodiscard]] double measureMonotonicLifecycleMilliseconds(std::uint32_t entryCount, std::size_t iterations,
                                                           std::uint64_t& checksumOut) {
    const auto start = std::chrono::steady_clock::now();
    std::uint64_t checksum = 0ULL;
    for (std::size_t iteration = 0U; iteration < iterations; ++iteration) {
        MapType transientMap;
        for (std::uint32_t identifier = 0U; identifier < entryCount; ++identifier) {
            transientMap.emplace(identifier, identifier * 3U + 1U);
        }
        for (std::uint32_t identifier = 0U; identifier < entryCount; ++identifier) {
            if (const auto found = transientMap.find(identifier); found != transientMap.end()) {
                checksum += found->second;
            }
        }
    }
    checksumOut = checksum;
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
}

[[nodiscard]] bool verifyFlatContainersAndRunBenchmarks() {
    std::map<std::uint64_t, std::uint32_t> treeMap;
    std::unordered_map<std::uint64_t, std::uint32_t> hashMap;
    std::flat_map<std::uint64_t, std::uint32_t> flatMap;
    std::unordered_set<std::uint64_t> hashSet;
    std::flat_set<std::uint64_t> flatSet;
    std::vector<std::uint64_t> queryKeys;
    for (std::size_t index = 0U; index < 64U; ++index) {
        const std::uint64_t key = (static_cast<std::uint64_t>(index) * 0x9E3779B97F4A7C15ULL) ^ 0x55AA55AA12345678ULL;
        const auto value = static_cast<std::uint32_t>(index * 13U + 7U);
        treeMap.emplace(key, value);
        hashMap.emplace(key, value);
        flatMap.emplace(key, value);
        hashSet.insert(key);
        flatSet.insert(key);
        queryKeys.push_back(key);
        queryKeys.push_back(key ^ 1ULL);
    }
    for (const std::uint64_t queryKey : queryKeys) {
        const auto hashIterator = hashMap.find(queryKey);
        const auto flatIterator = flatMap.find(queryKey);
        if ((hashIterator != hashMap.end()) != (flatIterator != flatMap.end()) ||
            hashSet.contains(queryKey) != flatSet.contains(queryKey) ||
            (hashIterator != hashMap.end() && hashIterator->second != flatIterator->second)) {
            return false;
        }
    }

    std::uint64_t treeCopyChecksum = 0ULL;
    std::uint64_t hashCopyChecksum = 0ULL;
    std::uint64_t flatCopyChecksum = 0ULL;
    const double treeCopyMilliseconds = measureMapCopyAndScanMilliseconds(treeMap, 15'000U, treeCopyChecksum);
    const double hashCopyMilliseconds = measureMapCopyAndScanMilliseconds(hashMap, 15'000U, hashCopyChecksum);
    const double flatCopyMilliseconds = measureMapCopyAndScanMilliseconds(flatMap, 15'000U, flatCopyChecksum);

    std::uint64_t treeLifecycleChecksum = 0ULL;
    std::uint64_t hashLifecycleChecksum = 0ULL;
    std::uint64_t flatLifecycleChecksum = 0ULL;
    const double hashLifecycleMilliseconds =
        measureMonotonicLifecycleMilliseconds<std::unordered_map<std::uint32_t, std::uint32_t>>(32U, 20'000U,
                                                                                                hashLifecycleChecksum);
    const double treeLifecycleMilliseconds =
        measureMonotonicLifecycleMilliseconds<std::map<std::uint32_t, std::uint32_t>>(32U, 20'000U,
                                                                                      treeLifecycleChecksum);
    const double flatLifecycleMilliseconds =
        measureMonotonicLifecycleMilliseconds<std::flat_map<std::uint32_t, std::uint32_t>>(32U, 20'000U,
                                                                                           flatLifecycleChecksum);
    std::printf("[cpp23-hotpath] 64-entry copy+scan | std::map=%.2f ms unordered_map=%.2f ms flat_map=%.2f ms "
                "(%.2fx vs tree, %.2fx vs hash)\n",
                treeCopyMilliseconds, hashCopyMilliseconds, flatCopyMilliseconds,
                treeCopyMilliseconds / flatCopyMilliseconds, hashCopyMilliseconds / flatCopyMilliseconds);
    std::printf("[cpp23-hotpath] 32-entry monotonic build+lookup+destroy | unordered_map=%.2f ms std::map=%.2f ms "
                "flat_map=%.2f ms (%.2fx vs hash, %.2fx vs tree)\n",
                hashLifecycleMilliseconds, treeLifecycleMilliseconds, flatLifecycleMilliseconds,
                hashLifecycleMilliseconds / flatLifecycleMilliseconds,
                treeLifecycleMilliseconds / flatLifecycleMilliseconds);
    return treeCopyChecksum == flatCopyChecksum && hashCopyChecksum == flatCopyChecksum &&
           hashLifecycleChecksum == flatLifecycleChecksum && treeLifecycleChecksum == flatLifecycleChecksum;
}

} // namespace

bool checkCpp23HotpathPrimitivesAndBenchmarks() {
    return verifyConstevalMathTablesAgainstAnalyticFormulas() &&
           verifyCompilerAssumptionsAndExpectedCollisionBuilder() && verifyFlatContainersAndRunBenchmarks();
}

} // namespace derivean::engine::test
