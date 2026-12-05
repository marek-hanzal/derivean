#pragma once

#include <vector>

namespace derivean::carbon {

struct CarbonState {
    double inventoryMol{};          // total modeled carbon, including atmospheric CO₂
    double mantleMol{};
    double dissolvedMol{};          // dissolved inorganic carbon in the ocean
    double carbonateMol{};          // reactive marine surface CaCO₃ (pelagic / upper-crustal pool)
    double buriedCarbonateMol{};    // buried continental/shelf limestone isolated from ocean dissolution
    double slabMol{};               // solid CaCO₃ in sinking crust
    double calciumInventoryMol{};
    double silicateCalciumMol{};    // reactive Ca bound in silicate rock
    double dissolvedCalciumMol{};   // weathered Ca, including the nonvolatile stock during dry intervals
    double reactiveSeafloorCaMol{}; // uncarbonated Ca in upper ~600 m submarine basalt (sum of reactiveSeafloorCaCellMol)
    double oceanPH{};               // zero without a liquid solvent
    double calciteSaturation{};
    double equilibratingMol{};      // part of mantleMol in melt connected to the atmosphere
    std::vector<double> reactiveSeafloorCaCellMol; // per-TectonicGrid-cell reactive seafloor basalt Ca stock (mol)

    bool operator==(const CarbonState&) const = default;
};

} // namespace derivean::carbon
