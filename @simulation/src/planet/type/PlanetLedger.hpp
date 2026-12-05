#pragma once

namespace derivean::planet {

// Solid ledgers use m³ of original rock per lithology. The water ledger uses m³ of liquid equivalent.
struct PlanetLedger {
    double initialFelsic{};      // m³ initial felsic crust inventory (0 at post-Theia Year Zero; fixtures may seed synthetic caps)
    double initialBasalt{};      // m³ total finite basalt inventory (crust + interior)
    double interiorFelsic{};     // m³ recycled felsic returned to the mantle by subduction, delamination, or remelting
    double interiorBasalt{};     // m³ mafic mantle reservoir
    double waterInventory{};     // m³ liquid equivalent, all H₂O in the planet
    double dissolvedWater{};     // m³ liquid equivalent, dissolved in mantle melt
    double trappedWater{};       // m³ liquid equivalent, retained in mantle cumulates
    double boundWater{};         // m³ liquid equivalent, bound in altered crust
    double slabWater{};          // m³ liquid equivalent in sinking crust above the mantle reservoir
    double magmaticWater{};      // m³ liquid equivalent dissolved in crustal magma
    double iceSheetWater{};      // m³ liquid equivalent locked in continental ice sheets / glaciers
    double escapedWater{};       // m³ liquid equivalent irreversibly lost to space via moist/runaway H escape
    double oceanSaltKg{};        // kg conserved dissolved marine salt inventory (salinity = oceanSaltKg / marineVolume)
    double felsicFromBasalt{};   // m³ felsic extracted from a mass-equivalent portion of the mafic inventory
    double differentiated{};     // m³ cumulative felsic extraction from both sources
    double erupted{};            // m³ basalt emplaced at ridges & hotspots
    double eroded{};             // m³ rock weathered into sediment
    double deposited{};          // m³ sediment transported & deposited
    double liveVolcanicFelsic{}; // m³ felsic rock debited into live volcanic deposits and airborne ash
    double liveVolcanicBasalt{}; // m³ basalt rock debited into live volcanic deposits and airborne ash
    bool operator==(const PlanetLedger&) const = default;
};

} // namespace derivean::planet
