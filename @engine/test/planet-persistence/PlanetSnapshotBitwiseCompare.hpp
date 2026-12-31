#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-persistence/fn/BinaryArchiveBuffer.hpp"
#include "planet-persistence/fn/BinaryArchiveVisitors.hpp"
#include "planet-persistence/fn/PlanetColumnsArrayVisitors.hpp"
#include "planet-persistence/fn/PlanetStateFieldVisitors.hpp"
#include "planet-run/schema/Snapshot.hpp"

#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <expected>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace derivean::engine::test {

template <typename Element>
[[nodiscard]] inline bool areVectorsBitwiseEqual(const std::vector<Element>& left,
                                                 const std::vector<Element>& right) noexcept {
    if (left.size() != right.size()) {
        return false;
    }
    if (left.empty()) {
        return true;
    }
    return std::memcmp(static_cast<const void*>(left.data()), static_cast<const void*>(right.data()),
                       left.size() * sizeof(Element)) == 0;
}

template <typename Scalar> [[nodiscard]] inline std::uint64_t scalarBitPattern(Scalar value) noexcept {
    if constexpr (std::is_same_v<Scalar, double>) {
        return std::bit_cast<std::uint64_t>(value);
    } else if constexpr (std::is_same_v<Scalar, float>) {
        return static_cast<std::uint64_t>(std::bit_cast<std::uint32_t>(value));
    } else if constexpr (std::is_same_v<Scalar, bool>) {
        return value ? 1U : 0U;
    } else if constexpr (std::is_enum_v<Scalar>) {
        return static_cast<std::uint64_t>(static_cast<std::underlying_type_t<Scalar>>(value));
    } else {
        return static_cast<std::uint64_t>(value);
    }
}

struct BitTokenCollector {
    std::vector<std::uint64_t>& tokens;

    template <typename Scalar> [[nodiscard]] std::expected<void, std::string> operator()(const Scalar& value) const {
        tokens.push_back(scalarBitPattern(value));
        return {};
    }
};

struct Vector3BitTokenCollector {
    std::vector<std::uint64_t>& tokens;

    [[nodiscard]] std::expected<void, std::string> operator()(const core::Vector3Double& vector) const {
        tokens.push_back(scalarBitPattern(vector.coordinateX));
        tokens.push_back(scalarBitPattern(vector.coordinateY));
        tokens.push_back(scalarBitPattern(vector.coordinateZ));
        return {};
    }
};

[[nodiscard]] inline std::vector<std::uint64_t> collectSnapshotScalarBitTokens(const planetRun::Snapshot& snapshot) {
    std::vector<std::uint64_t> tokens;
    tokens.reserve(128U);
    const BitTokenCollector collectScalar{tokens};
    const Vector3BitTokenCollector collectVector3{tokens};
    const auto clock = snapshot.sample->time.elapsedSeconds.toSimulationClock();
    tokens.push_back(scalarBitPattern(clock.epochSeconds));
    tokens.push_back(scalarBitPattern(clock.localSeconds));
    planetPersistence::detail::ignoreExpected(
        planetPersistence::detail::visitSurfaceReferenceFields(snapshot.reference, collectScalar));
    planetPersistence::detail::ignoreExpected(
        planetPersistence::detail::visitPlanetColumnBalanceFields(snapshot.balance, collectScalar, collectVector3));
    const auto& columns = *snapshot.sample->columns;
    planetPersistence::detail::ignoreExpected(
        planetPersistence::detail::visitPlanetParametersFields(columns.parameters, collectScalar, collectScalar));
    planetPersistence::detail::ignoreExpected(
        planetPersistence::detail::visitPlanetCoreFields(columns.core, collectScalar));
    planetPersistence::detail::ignoreExpected(
        planetPersistence::detail::visitPlanetAtmosphereFields(columns.atmosphere, collectScalar));
    planetPersistence::detail::ignoreExpected(
        planetPersistence::detail::visitPlanetColumnsCumulativeLedgers(columns, collectScalar));
    planetPersistence::detail::ignoreExpected(
        planetPersistence::detail::visitBolideLedgerFields(columns.bolideLedger, collectScalar, collectVector3));
    return tokens;
}

[[nodiscard]] inline bool areSnapshotsBitwiseEqual(const planetRun::Snapshot& left, const planetRun::Snapshot& right) {
    if (!left.sample || !right.sample || !left.sample->columns || !right.sample->columns) {
        return false;
    }
    if (left.version != right.version || left.initialPointCount != right.initialPointCount ||
        left.planetSeed != right.planetSeed || left.sample->time != right.sample->time) {
        std::fprintf(stderr, "[planet-persistence-test] Snapshot metadata or SampleTime mismatch.\n");
        return false;
    }
    const auto& leftColumns = *left.sample->columns;
    const auto& rightColumns = *right.sample->columns;
    if (leftColumns.revision != rightColumns.revision || leftColumns.columnCount() != rightColumns.columnCount()) {
        std::fprintf(stderr, "[planet-persistence-test] PlanetColumns revision or column count mismatch.\n");
        return false;
    }
    if (collectSnapshotScalarBitTokens(left) != collectSnapshotScalarBitTokens(right)) {
        std::fprintf(stderr, "[planet-persistence-test] Snapshot scalar/ledger/core/atmosphere bitwise mismatch.\n");
        return false;
    }

    // Compare all 56 SoA column arrays bitwise by collecting raw spans through the canonical visitor.
    std::vector<std::pair<const void*, std::size_t>> leftSpans;
    std::vector<std::pair<const void*, std::size_t>> rightSpans;
    auto collectSpans = [](auto& spans) {
        return [&](const auto& vector) -> std::expected<void, std::string> {
            using ValueType = typename std::decay_t<decltype(vector)>::value_type;
            spans.emplace_back(vector.data(), vector.size() * sizeof(ValueType));
            return {};
        };
    };
    planetPersistence::detail::ignoreExpected(
        planetPersistence::detail::visitPlanetColumnArrays(leftColumns, collectSpans(leftSpans)));
    planetPersistence::detail::ignoreExpected(
        planetPersistence::detail::visitPlanetColumnArrays(rightColumns, collectSpans(rightSpans)));
    if (leftSpans.size() != rightSpans.size()) {
        return false;
    }
    for (std::size_t arrayIndex = 0U; arrayIndex < leftSpans.size(); ++arrayIndex) {
        if (leftSpans[arrayIndex].second != rightSpans[arrayIndex].second ||
            (leftSpans[arrayIndex].second > 0U && std::memcmp(leftSpans[arrayIndex].first, rightSpans[arrayIndex].first,
                                                              leftSpans[arrayIndex].second) != 0)) {
            std::fprintf(stderr, "[planet-persistence-test] PlanetColumns SoA array %zu bitwise mismatch.\n",
                         arrayIndex);
            return false;
        }
    }

    // Compare ColumnStratigraphyState bitwise across all allocated horizons.
    const auto& leftStratigraphy = leftColumns.stratigraphy;
    const auto& rightStratigraphy = rightColumns.stratigraphy;
    if (leftStratigraphy.columnCount != rightStratigraphy.columnCount ||
        leftStratigraphy.deferExposedSurfaceRefresh != rightStratigraphy.deferExposedSurfaceRefresh ||
        !areVectorsBitwiseEqual(leftStratigraphy.activeUnitCount, rightStratigraphy.activeUnitCount) ||
        !areVectorsBitwiseEqual(leftStratigraphy.erosionHiatusPending, rightStratigraphy.erosionHiatusPending) ||
        leftStratigraphy.layers.size() != rightStratigraphy.layers.size()) {
        std::fprintf(stderr, "[planet-persistence-test] ColumnStratigraphy metadata mismatch.\n");
        return false;
    }
    for (std::size_t layerIndex = 0U; layerIndex < leftStratigraphy.layers.size(); ++layerIndex) {
        leftSpans.clear();
        rightSpans.clear();
        planetPersistence::detail::ignoreExpected(planetPersistence::detail::visitStratigraphicHorizonLayerArrays(
            leftStratigraphy.layers[layerIndex], collectSpans(leftSpans)));
        planetPersistence::detail::ignoreExpected(planetPersistence::detail::visitStratigraphicHorizonLayerArrays(
            rightStratigraphy.layers[layerIndex], collectSpans(rightSpans)));
        for (std::size_t arrayIndex = 0U; arrayIndex < leftSpans.size(); ++arrayIndex) {
            if (leftSpans[arrayIndex].second != rightSpans[arrayIndex].second ||
                (leftSpans[arrayIndex].second > 0U &&
                 std::memcmp(leftSpans[arrayIndex].first, rightSpans[arrayIndex].first, leftSpans[arrayIndex].second) !=
                     0)) {
                std::fprintf(stderr, "[planet-persistence-test] Stratigraphy layer %zu array %zu bitwise mismatch.\n",
                             layerIndex, arrayIndex);
                return false;
            }
        }
    }

    leftSpans.clear();
    rightSpans.clear();
    planetPersistence::detail::ignoreExpected(
        planetPersistence::detail::visitExposedSurfaceAndTotalsArrays(leftStratigraphy, collectSpans(leftSpans)));
    planetPersistence::detail::ignoreExpected(
        planetPersistence::detail::visitExposedSurfaceAndTotalsArrays(rightStratigraphy, collectSpans(rightSpans)));
    for (std::size_t arrayIndex = 0U; arrayIndex < leftSpans.size(); ++arrayIndex) {
        if (leftSpans[arrayIndex].second != rightSpans[arrayIndex].second ||
            (leftSpans[arrayIndex].second > 0U && std::memcmp(leftSpans[arrayIndex].first, rightSpans[arrayIndex].first,
                                                              leftSpans[arrayIndex].second) != 0)) {
            std::fprintf(stderr, "[planet-persistence-test] Stratigraphy summary array %zu bitwise mismatch.\n",
                         arrayIndex);
            return false;
        }
    }

    if (!(leftColumns.impactCraters == rightColumns.impactCraters)) {
        std::fprintf(stderr, "[planet-persistence-test] ImpactCraterCatalog mismatch.\n");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test
