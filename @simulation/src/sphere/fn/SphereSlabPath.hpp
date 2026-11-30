#pragma once

#include <deque>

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

struct SlabPath {
    std::deque<SlabPathParcel> pending; // oldest and deepest first
    double signedAttachedKg{};

    bool operator==(const SlabPath&) const = default;
};

struct SlabPathAdvance {
    SlabPathMaterial delivered;
    double deliveredExcessKg{};
};

// Syracuse & Abers (2006), credits/planet.md. Shares the arc footprint geometry.
inline constexpr double SlabArcOffsetM = 227'500.0;

double slabPathBurialM(double acceptedDistanceM);
SlabPathMaterial slabPathInventory(const SlabPath& path);

// Material enters at the trench and travels only with accepted underthrusting.
// Only the portion that passes the represented arc depth enters deep transit.
SlabPathAdvance advanceSlabPath(SlabPath& path, double acceptedDistanceM, SlabPathIntake intake,
                                double dtYears, double ambientKelvin);

} // namespace derivean::sim
