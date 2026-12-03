#pragma once

namespace derivean::tectonics {

// Original lithology equivalents and liquid-equivalent water, all in m³.
struct SlabPathMaterial {
    double basalt{}, basaltSediment{}, felsicSediment{}, residue{};
    double shallowWater{}, buriedWater{};
    double shallowFluidWater{}, buriedFluidWater{};
    double carbonateMol{}; // mol of carbonate and its associated calcium carried with the rock

    bool operator==(const SlabPathMaterial&) const = default;
};

struct SlabPathIntake {
    SlabPathMaterial material;
    double basaltTopPressurePa{}, basaltBasePressurePa{};
    double basaltKelvin{}, basaltTemperatureSpanK{};
    double shallowBasaltShare{-1.0}; // <0 disables P-T MORB dehydration fallback
    double thermalExcessKg{};        // the cold mantle root, separate from the rock inventory
    double thermalThicknessM{};

    bool operator==(const SlabPathIntake&) const = default;
};

struct SlabPathParcel {
    double nearM{}, farM{}; // current length interval along the descending slab
    SlabPathIntake intake;

    bool operator==(const SlabPathParcel&) const = default;
};

} // namespace derivean::tectonics
