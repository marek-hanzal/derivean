#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>

namespace derivean::sim {

// Original lithology equivalents and liquid-equivalent water, all in m³.
struct SlabPathMaterial {
    double basalt{}, basaltSediment{}, felsicSediment{}, residue{};
    double shallowWater{}, buriedWater{};
    double carbonateMol{}; // mol of carbonate and its associated calcium carried with the rock

    bool operator==(const SlabPathMaterial&) const = default;
};

struct SlabPathIntake {
    SlabPathMaterial material;
    double basaltTopPressurePa{}, basaltBasePressurePa{};
    double basaltKelvin{};
    double thermalExcessKg{}; // the cold mantle root, separate from the rock inventory
    double thermalThicknessM{};

    bool operator==(const SlabPathIntake&) const = default;
};

struct SlabPathParcel {
    double nearM{}, farM{}; // current length interval along the descending slab
    SlabPathIntake intake;

    bool operator==(const SlabPathParcel&) const = default;
};

// Small-buffer head-indexed queue replacing std::deque and avoiding heap allocations
// for typical 1-2 parcel shallow trenches while preserving contiguous queue semantics.
struct SlabParcelQueue {
    static constexpr size_t InlineCap = 2;
    std::array<SlabPathParcel, InlineCap> inlineBuf{};
    std::vector<SlabPathParcel> heap;
    size_t head{};
    size_t inlineSize{};
    bool useHeap{};

    SlabParcelQueue() = default;
    SlabParcelQueue(const SlabParcelQueue&) = default;
    SlabParcelQueue& operator=(const SlabParcelQueue&) = default;
    SlabParcelQueue(SlabParcelQueue&& other) noexcept
        : inlineBuf(other.inlineBuf), heap(std::move(other.heap)),
          head(other.head), inlineSize(other.inlineSize), useHeap(other.useHeap) {
        other.head = 0;
        other.inlineSize = 0;
        other.useHeap = false;
    }
    SlabParcelQueue& operator=(SlabParcelQueue&& other) noexcept {
        if (this != &other) {
            inlineBuf = other.inlineBuf;
            heap = std::move(other.heap);
            other.heap.clear();
            head = other.head;
            inlineSize = other.inlineSize;
            useHeap = other.useHeap;
            other.head = 0;
            other.inlineSize = 0;
            other.useHeap = false;
        }
        return *this;
    }

    SlabPathParcel* data() { return useHeap ? heap.data() : inlineBuf.data(); }
    const SlabPathParcel* data() const { return useHeap ? heap.data() : inlineBuf.data(); }
    size_t totalCount() const { return useHeap ? heap.size() : inlineSize; }

    bool empty() const { return head >= totalCount(); }
    size_t size() const { return totalCount() - head; }
    SlabPathParcel& front() { return data()[head]; }
    const SlabPathParcel& front() const { return data()[head]; }
    SlabPathParcel& back() { return data()[totalCount() - 1]; }
    const SlabPathParcel& back() const { return data()[totalCount() - 1]; }
    SlabPathParcel* begin() { return data() + head; }
    SlabPathParcel* end() { return data() + totalCount(); }
    const SlabPathParcel* begin() const { return data() + head; }
    const SlabPathParcel* end() const { return data() + totalCount(); }
    void reserve(size_t count) {
        if (count > InlineCap && !useHeap) {
            heap.reserve(count);
            for (size_t i = head; i < inlineSize; ++i) heap.push_back(inlineBuf[i]);
            head = 0;
            inlineSize = 0;
            useHeap = true;
        } else if (useHeap) {
            heap.reserve(head + count);
        }
    }
    void push_back(const SlabPathParcel& p) {
        if (!useHeap) {
            if (inlineSize == InlineCap && head > 0) {
                const size_t count = inlineSize - head;
                for (size_t i = 0; i < count; ++i) inlineBuf[i] = inlineBuf[head + i];
                inlineSize = count;
                head = 0;
            }
            if (inlineSize < InlineCap) {
                inlineBuf[inlineSize++] = p;
                return;
            }
            heap.reserve(8);
            for (size_t i = head; i < inlineSize; ++i) heap.push_back(inlineBuf[i]);
            head = 0;
            inlineSize = 0;
            useHeap = true;
        }
        heap.push_back(p);
    }
    void pop_front() {
        ++head;
        if (!useHeap) {
            if (head >= inlineSize) {
                inlineSize = 0;
                head = 0;
            }
        } else if (head >= heap.size()) {
            heap.clear();
            head = 0;
        } else if (head >= 8 && head * 2 >= heap.size()) {
            heap.erase(heap.begin(), heap.begin() + ptrdiff_t(head));
            head = 0;
        }
    }
    void pop_back() {
        if (!useHeap) {
            --inlineSize;
            if (head >= inlineSize) {
                inlineSize = 0;
                head = 0;
            }
        } else {
            heap.pop_back();
            if (head >= heap.size()) {
                heap.clear();
                head = 0;
            }
        }
    }
    void clear() {
        heap.clear();
        head = 0;
        inlineSize = 0;
        useHeap = false;
    }
    bool operator==(const SlabParcelQueue& other) const {
        return size() == other.size() && std::equal(begin(), end(), other.begin());
    }
};

struct SlabPath {
    SlabParcelQueue pending; // oldest and deepest first
    double signedAttachedKg{};

    bool operator==(const SlabPath&) const = default;
};

struct SlabPathAdvance {
    SlabPathMaterial delivered;
    double deliveredExcessKg{};
};

struct SlabPathReturn {
    SlabPathMaterial material;
    double areaM2{};
    double lidVolumeM3{};
};

// Syracuse & Abers (2006), credits/planet.md. Shares the arc footprint geometry.
inline constexpr double SlabArcOffsetM = 227'500.0;

double slabPathBurialM(double acceptedDistanceM);
SlabPathMaterial slabPathInventory(const SlabPath& path);

// Material enters at the trench and travels only with accepted underthrusting.
// Only the portion that passes the represented arc depth enters deep transit.
SlabPathAdvance advanceSlabPath(SlabPath& path, double acceptedDistanceM, SlabPathIntake intake,
                                double dtYears, double ambientKelvin);

// Buoyant exhumation back up the dipping interface when net buoyancy exceeds
// trench compression plus attached deep pull, conserving rock, water, carbon, and lid.
SlabPathReturn retreatSlabPath(SlabPath& path, double distanceM, double trenchLengthM,
                               double dtYears, double ambientKelvin);

} // namespace derivean::sim
