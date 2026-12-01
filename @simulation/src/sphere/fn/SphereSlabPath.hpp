#pragma once

#include <algorithm>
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

// Contiguous head-indexed queue replacing std::deque to avoid 4 KB block
// allocations per subduction contact while preserving queue semantics.
struct SlabParcelQueue {
    std::vector<SlabPathParcel> items;
    size_t head{};

    bool empty() const { return head >= items.size(); }
    size_t size() const { return items.size() - head; }
    SlabPathParcel& front() { return items[head]; }
    const SlabPathParcel& front() const { return items[head]; }
    SlabPathParcel& back() { return items.back(); }
    const SlabPathParcel& back() const { return items.back(); }
    auto begin() { return items.begin() + ptrdiff_t(head); }
    auto end() { return items.end(); }
    auto begin() const { return items.begin() + ptrdiff_t(head); }
    auto end() const { return items.end(); }
    void push_back(const SlabPathParcel& p) { items.push_back(p); }
    void pop_front() {
        ++head;
        if (head >= items.size()) {
            items.clear();
            head = 0;
        } else if (head >= 8 && head * 2 >= items.size()) {
            items.erase(items.begin(), items.begin() + ptrdiff_t(head));
            head = 0;
        }
    }
    void pop_back() {
        items.pop_back();
        if (head >= items.size()) {
            items.clear();
            head = 0;
        }
    }
    void clear() { items.clear(); head = 0; }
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
