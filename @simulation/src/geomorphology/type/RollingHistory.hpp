#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::geomorphology {

// Compact committed planetary step record captured in the rolling history ring buffer for
// transient geomorphic forcing and future P1-3 checkpoint persistence.
struct RollingHistoryStep {
    double ageYears{};
    double dtYears{};
    double seaLevelM{};
    double tidalRangeM{};
    uint64_t snapshotRevision{};
    std::vector<float> upliftM;
    std::vector<float> volcanicFeedM3;
    std::vector<float> divergence;
    std::vector<float> precipMYr;

    bool operator==(const RollingHistoryStep&) const noexcept = default;
};

// Fixed-capacity ring buffer of recent committed planetary steps.
// Oldest entry sits at logical index 0; newest entry sits at logical index (count - 1).
struct RollingHistoryWindow {
    uint32_t capacity{16u};
    uint32_t count{0u};
    uint32_t writeIndex{0u};
    std::vector<RollingHistoryStep> slots;

    [[nodiscard]] bool empty() const noexcept { return count == 0u; }
    [[nodiscard]] size_t size() const noexcept { return size_t(count); }

    [[nodiscard]] size_t physicalIndex(size_t logicalIndex) const noexcept {
        if (count == 0u || slots.empty()) return 0u;
        const size_t cap = slots.size();
        const size_t oldest = (count < cap) ? 0u : size_t(writeIndex);
        return (oldest + logicalIndex) % cap;
    }

    // Canonical logical comparison oldest-to-newest (independent of ring wrap offset).
    bool operator==(const RollingHistoryWindow& o) const noexcept {
        if (capacity != o.capacity || count != o.count) return false;
        for (size_t i = 0; i < size_t(count); ++i) {
            if (!(slots[physicalIndex(i)] == o.slots[o.physicalIndex(i)])) return false;
        }
        return true;
    }
};

inline void clearRollingHistory(RollingHistoryWindow& win) noexcept {
    win.count = 0u;
    win.writeIndex = 0u;
    win.slots.clear();
}

inline void pushRollingHistory(RollingHistoryWindow& win, RollingHistoryStep step) {
    if (win.capacity == 0u) return;
    if (win.slots.size() < size_t(win.capacity)) {
        win.slots.push_back(std::move(step));
        win.count = uint32_t(win.slots.size());
        win.writeIndex = win.count % win.capacity;
        return;
    }
    const size_t idx = size_t(win.writeIndex % win.capacity);
    win.slots[idx] = std::move(step);
    win.writeIndex = uint32_t((idx + 1u) % size_t(win.capacity));
    if (win.count < win.capacity) ++win.count;
}

inline const RollingHistoryStep* rollingHistoryAt(const RollingHistoryWindow& win, size_t logicalIndex) noexcept {
    if (logicalIndex >= size_t(win.count) || win.slots.empty()) return nullptr;
    return &win.slots[win.physicalIndex(logicalIndex)];
}

inline const RollingHistoryStep* rollingHistoryLatest(const RollingHistoryWindow& win) noexcept {
    if (win.count == 0u) return nullptr;
    return rollingHistoryAt(win, size_t(win.count - 1u));
}

} // namespace derivean::geomorphology
